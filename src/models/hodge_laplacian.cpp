#include "gemina/models/hodge_laplacian.hpp"

#include <algorithm>
#include <cmath>

#include <declib/operators/derived.hpp>
#include <declib/operators/essential.hpp>
#include <declib/operators/exterior_derivative.hpp>
#include <petscsys.h>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/ic/initial_condition.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("hodge-laplacian: PETSc error in ") + what);
}

// Insert -<prefix><name> <value> into the options database unless it is set.
void default_option(const std::string& prefix, const char* name, const char* value)
{
    const std::string key = "-" + prefix + name;
    PetscBool set;
    check(PetscOptionsHasName(nullptr, nullptr, key.c_str(), &set), "PetscOptionsHasName");
    if (!set) check(PetscOptionsSetValue(nullptr, key.c_str(), value), "PetscOptionsSetValue");
}

// The diagonal operator that zeroes the essential values of @p V.
declib::OpPtr free_values_mask(const declib::SpacePtr& V)
{
    declib::Form mask = V->zeros();
    mask.fill(1);
    for (const auto& c : V->essential_conditions()) {
        IS is = V->boundary_indices(c.region);
        check(VecISSet(mask.global_vec(), is, 0), "VecISSet");
        check(ISDestroy(&is), "ISDestroy");
    }
    return declib::diagonal(std::move(mask));
}

Real relative(Real err2, Real ref2) { return ref2 > 1e-24 ? std::sqrt(err2 / ref2) : std::sqrt(err2); }

} // namespace

HodgeLaplacian::HodgeLaplacian(std::shared_ptr<const DecContext> ctx, const Config& model)
    : ctx_(std::move(ctx)), vars_(ctx_), path_(model.path())
{
    model.expect_keys({"type", "variables", "source", "formulation", "primal_operator", "coefficients"});
    ctx_->check_boundary_types({BoundaryType::Essential, BoundaryType::Natural}, "hodge-laplacian");
    const int n = ctx_->dim();

    declib::FormType type{0, declib::Orientation::Straight, declib::Bundle::scalar()};
    if (model.has("variables")) {
        const Config vs = model.child("variables");
        if (!vs.is_map()) throw ConfigError(vs.path(), "expected {u: {degree, orientation}}");
        vs.expect_keys({"u"});
        const Config u = vs.child("u");
        u.expect_keys({"degree", "orientation"});
        type.degree = u.get<int>("degree", 0);
        if (type.degree < 0 || type.degree > n)
            throw ConfigError(u.child("degree").path(), "must be between 0 and the dimension " + std::to_string(n));
        const auto o = u.get<std::string>("orientation", "straight");
        if (o == "twisted") type.orientation = declib::Orientation::Twisted;
        else if (o != "straight") throw ConfigError(u.child("orientation").path(), "must be straight or twisted");
    }
    for (int a = 0; a < n; ++a)
        for (int side = 0; side < 2; ++side)
            if (ctx_->boundary(a, side) == BoundaryType::Mixed) {
                const auto segs = ctx_->segments(a, side);
                throw ConfigError(segs.empty() ? "mesh.boundaries" : segs.front()->path,
                                  "hodge-laplacian takes one boundary type per face (essential or natural)");
            }
    plan_ = HodgePlan::make(*ctx_, type);
    uname_ = plan_.hodge_dual ? "star_u" : "u";
    coefficients_ = HodgeCoefficients::read(model.child_or_empty("coefficients"), *ctx_);
    weights_ = HodgeWeights::build(coefficients_, n, type, plan_.solve_type);

    const auto formulation = model.get<std::string>("formulation", "primal");
    if (formulation != "primal" && formulation != "mixed")
        throw ConfigError(model.child("formulation").path(), "must be primal or mixed");
    mixed_ = formulation == "mixed";
    if (mixed_ && plan_.solve_type.degree == 0)
        throw ConfigError(model.child("formulation").path(),
                          "the mixed formulation needs a k-form with k >= 1 (the solved form " + uname_ +
                              " is a 0-form)");
    const auto op = model.get<std::string>("primal_operator", "declib");
    if (op != "declib" && op != "composed") throw ConfigError(model.child("primal_operator").path(), "must be declib or composed");
    primal_op_ = op == "composed" ? HodgePrimalOperator::Composed : HodgePrimalOperator::DecLib;
    if (mixed_ && model.has("primal_operator"))
        throw ConfigError(model.child("primal_operator").path(), "belongs to formulation: primal");

    if (mixed_)
        vars_.add({"sigma",
                   declib::FormType{plan_.solve_type.degree - 1, plan_.solve_type.orientation, declib::Bundle::scalar()},
                   Role::Active, "", ""},
                  path_ + ".formulation");
    vars_.add({uname_, plan_.solve_type, Role::Active, "", ""}, path_ + ".variables");

    source_ = model.child_or_empty("source");
    if (!source_.is_null()) {
        bool ok = false, number = false;
        try {
            const auto s = source_.as<std::string>();
            ok = s == "none" || s == "manufactured";
            if (!ok) (void)source_.as<Real>(), ok = number = true;
        } catch (const std::exception&) {
            ok = false;
        }
        if (!ok) throw ConfigError(source_.path(), "must be none, manufactured or a number");
        if (number && type.degree != 0)
            throw ConfigError(source_.path(), "a constant source is for 0-forms; use manufactured for a " +
                                                  std::to_string(type.degree) + "-form");
        if (!number && source_.as<std::string>() == "manufactured" && !coefficients_.smooth())
            throw ConfigError(source_.path(), "a manufactured source needs smooth coefficients (numbers and sine "
                                              "profiles); layers, steps, other profiles and checkpoints are for "
                                              "eigen runs and other sources");
    }
}

HodgeLaplacian::~HodgeLaplacian() = default;

const HodgeProblem& HodgeLaplacian::problem() const
{
    if (!problem_) throw Error("hodge-laplacian: the discrete problem is built by initialize()");
    return *problem_;
}

void HodgeLaplacian::build(const InitialCondition* ic) const
{
    lin_point_.reset();
    std::optional<ManufacturedForm> exact;
    if (ic && ic->has_exact_solution()) exact = ic->manufactured_form(plan_.requested_type.degree);
    manufactured_ = !source_.is_null() && source_.as<std::string>() == "manufactured";
    if (manufactured_ && !exact)
        throw ConfigError(source_.path(), "manufactured: the initial condition has no manufactured form "
                                          "(use hodge-manufactured)");
    problem_ = std::make_unique<HodgeProblem>(ctx_, plan_.requested_type, exact, coefficients_);
    const HodgeProblem& P = *problem_;
    const declib::SpacePtr& V = P.space();

    f_ = std::make_unique<declib::Form>(V->zeros());
    if (manufactured_) check(VecCopy(P.source().global_vec(), f_->global_vec()), "VecCopy");
    else if (!source_.is_null() && source_.as<std::string>() != "none") f_->fill(source_.as<Real>());

    const auto f = declib::Expr::constant(f_->copy(), "f");
    if (!mixed_) {
        X_ = declib::MultiFormSpace::create({V}, {uname_});
        const auto u = declib::Expr::argument(V, uname_);
        tendency_ = declib::ComposedOperator::create(
            {(*free_values_mask(V))(f - declib::hodge_laplacian(u, P.materials()))}, {u}, "hodge-laplacian tendency");
    } else {
        X_ = declib::MultiFormSpace::create({P.sigma_space(), V}, {"sigma", uname_});
        const auto s = declib::Expr::argument(P.sigma_space(), "sigma");
        const auto u = declib::Expr::argument(V, uname_);
        const auto t = declib::hodge_laplacian_terms(u, P.materials());
        declib::Expr r1 = f - (*declib::ExteriorDerivative::create(P.sigma_space()))(s);
        if (t.codifferential_of_derivative) r1 = r1 - t.codifferential_of_derivative;
        tendency_ = declib::ComposedOperator::create(
            {(*free_values_mask(P.sigma_space()))(t.codifferential - s), (*free_values_mask(V))(r1)}, {s, u},
            "mixed hodge-laplacian residual");
    }

    // The heat flow of an eigenform with no source: u(t) = e^{-l_e t} E + e^{-l_c t} C, with the exact part
    // E = d delta u / l and the coexact part C = delta d u / l of the solved form, which constant scalar
    // weights scale differently.
    decay_.reset();
    const bool no_source = source_.is_null() || source_.as<std::string>() == "none";
    const std::optional<Real> lambda = ic ? ic->manufactured_eigenvalue(plan_.requested_type.degree) : std::nullopt;
    if (no_source && lambda && P.exact() && !mixed_ && (!weights_.active() || weights_.scalar_constant())) {
        const ManufacturedForm& s = *P.exact();
        const int k = P.degree();
        const auto project = [&](const ManufacturedForm& g) {
            return std::make_unique<declib::Form>(g.empty() ? P.plain_space()->zeros()
                                                            : P.plain_space()->from_function(g.function(), g.field_kind()));
        };
        Decay d;
        if (*lambda == 0) {
            d.exact_part = project(ManufacturedForm(s.dimension(), k, s.origin()));
            d.coexact_part = project(s);
        } else {
            const ManufacturedForm zero(s.dimension(), k, s.origin());
            d.exact_part = project(k > 0 ? s.codifferential().d().combine(1 / *lambda, zero, 0) : zero);
            d.coexact_part = project(k < s.dimension() ? s.d().codifferential().combine(1 / *lambda, zero, 0) : zero);
            d.exact_rate = *lambda * weights_.constant_value(k) / weights_.constant_value(k - 1);
            d.coexact_rate = *lambda * weights_.constant_value(k + 1) / weights_.constant_value(k);
        }
        decay_ = std::move(d);
    }

    harmonic_states_.clear();
    for (const auto& h : P.harmonic()) {
        declib::MultiForm v = vars_.make_state();
        v.fill(0);
        check(VecCopy(h.global_vec(), v[iu()].global_vec()), "VecCopy");
        harmonic_states_.push_back(std::move(v));
    }
}

declib::MultiForm HodgeLaplacian::with_data(const State& x) const
{
    const HodgeProblem& P = problem();
    declib::MultiForm y = X_->zeros();
    check(VecCopy(x.global_vec(), y.global_vec()), "VecCopy");
    if (!plan_.primal) declib::set_natural_values(*P.space(), y[iu()]);
    if (mixed_ && P.sigma_space()->cells().complex == declib::Complex::Dual && !P.sigma_space()->natural_conditions().empty())
        declib::set_natural_values(*P.sigma_space(), y[0]);
    return y;
}

void HodgeLaplacian::initialize(const InitialCondition& ic, State& x) const
{
    build(&ic);
    x.fill(0);
    const HodgeProblem& P = *problem_;
    if (P.exact()) {
        check(VecCopy(P.solution().global_vec(), x[iu()].global_vec()), "VecCopy");
        if (mixed_ && P.weighted_data()) {
            declib::Form g = P.low_space()->from_function(P.weighted_exact().codifferential(),
                                                          form_field_kind(P.dimension(), P.degree() - 1));
            check(VecCopy(g.global_vec(), x[0].global_vec()), "VecCopy");
        }
    }
    constrain(0, x);
}

void HodgeLaplacian::decaying_solution(Real t, declib::Form& u) const
{
    check(VecAXPBYPCZ(u.global_vec(), std::exp(-decay_->exact_rate * t), std::exp(-decay_->coexact_rate * t), 0,
                      decay_->exact_part->global_vec(), decay_->coexact_part->global_vec()),
          "VecAXPBYPCZ");
}

bool HodgeLaplacian::exact_state(const InitialCondition& ic, Real t, State& x) const
{
    (void)ic;
    if (decay_) {
        decaying_solution(t, x[iu()]);
        return true;
    }
    // The manufactured u is steady: the solution of L u = f and of the heat flow it starts.
    if (!manufactured_ || !problem_ || !problem_->exact()) return false;
    const HodgeProblem& P = *problem_;
    check(VecCopy(P.solution().global_vec(), x[iu()].global_vec()), "VecCopy");
    if (mixed_) {
        declib::Form g = P.low_space()->from_function(P.weighted_exact().codifferential(),
                                                      form_field_kind(P.dimension(), P.degree() - 1));
        check(VecCopy(g.global_vec(), x[0].global_vec()), "VecCopy");
    }
    return true;
}

void HodgeLaplacian::rhs(Real t, const State& x, State& xdot) const
{
    (void)t;
    const declib::MultiForm y = with_data(x);
    tendency_->apply(y, xdot);
}

bool HodgeLaplacian::constrained() const { return plan_.uses(HodgeMechanism::EssentialDofs); }

void HodgeLaplacian::constrain(Real t, State& x) const
{
    (void)t;
    if (!constrained()) return;
    const HodgeProblem& P = problem();
    declib::set_essential_values(*P.space(), x[iu()]);
    if (mixed_) declib::set_essential_values(*P.sigma_space(), x[0]);
}

Real HodgeLaplacian::max_wavespeed(Real t, const State& x) const
{
    (void)t, (void)x;
    return 0;
}

void HodgeLaplacian::statistics(Real t, const State& x, StatsRow& row) const
{
    const HodgeProblem& P = problem();
    const declib::Form& u = x[iu()];
    PetscReal lo, hi;
    check(VecMin(u.global_vec(), nullptr, &lo), "VecMin");
    check(VecMax(u.global_vec(), nullptr, &hi), "VecMax");
    row.add(uname_ + "_min", lo);
    row.add(uname_ + "_max", hi);
    row.add(uname_ + "_norm", std::sqrt(std::max<Real>(0, weighted_dot(P.weights(), u, u))));
    if (decay_) {
        // The heat flow of an eigenform: errors against its exact decay.
        declib::Form exact = P.plain_space()->zeros(), e = P.plain_space()->zeros();
        decaying_solution(t, exact);
        check(VecWAXPY(e.global_vec(), -1, exact.global_vec(), u.global_vec()), "VecWAXPY");
        row.add("error_weighted_" + uname_,
                relative(weighted_dot(P.weights(), e, e), weighted_dot(P.weights(), exact, exact)));
        row.add("error_max_" + uname_, e.norm_max() / std::max<Real>(exact.norm_max(), 1e-300));
        return;
    }
    if (!manufactured_) return;
    const ManufacturedForm& w = *P.exact();
    declib::Form v = P.space()->zeros();
    check(VecCopy(u.global_vec(), v.global_vec()), "VecCopy");
    {
        declib::Form e = P.plain_space()->zeros();
        check(VecWAXPY(e.global_vec(), -1, P.solution().global_vec(), u.global_vec()), "VecWAXPY");
        row.add("error_weighted_" + uname_,
                relative(weighted_dot(P.weights(), e, e), weighted_dot(P.weights(), P.solution(), P.solution())));
        row.add("error_max_" + uname_, e.norm_max() / std::max<Real>(P.solution().norm_max(), 1e-300));
    }
    if (P.high_space()) {
        const ManufacturedForm dw = w.d();
        const declib::Form exact = P.high_space()->from_function(dw.function(), dw.field_kind());
        declib::Form e = P.derivative_of(v);
        e.axpy(-1, exact);
        row.add("error_du", relative(weighted_dot(*P.high_weights(), e, e), weighted_dot(*P.high_weights(), exact, exact)));
    }
    if (P.low_space()) {
        const declib::Form exact = P.low_space()->from_function(P.weighted_exact().codifferential(),
                                                                form_field_kind(P.dimension(), P.degree() - 1));
        declib::Form e = P.low_space()->zeros();
        if (mixed_) check(VecCopy(x[0].global_vec(), e.global_vec()), "VecCopy");
        else check(VecCopy(P.codifferential_of(v).global_vec(), e.global_vec()), "VecCopy");
        e.axpy(-1, exact);
        row.add("error_delta_u",
                relative(weighted_dot(*P.low_weights(), e, e), weighted_dot(*P.low_weights(), exact, exact)));
    }
}

void HodgeLaplacian::check_run_kind(const std::string& kind, const Config& config) const
{
    (void)config;
    if (mixed_ && kind == "timestepping")
        throw ConfigError(path_ + ".formulation", "the mixed formulation runs steady and eigen only, not timestepping");
}

declib::MultiOpPtr HodgeLaplacian::linearization(Real t, const State& x) const
{
    (void)t;
    // The Jacobian holds its point by reference: keep it in a member, refreshed on every call.
    if (!lin_point_) lin_point_ = std::make_unique<declib::MultiForm>(X_->zeros());
    const declib::MultiForm y = with_data(x);
    check(VecCopy(y.global_vec(), lin_point_->global_vec()), "VecCopy");
    return tendency_->jacobian(*lin_point_);
}

bool HodgeLaplacian::linear() const
{
    // Affine with boundary data or a source: rhs(t, 0) is not zero then.
    const State zero = vars_.make_state();
    State r = vars_.make_state();
    rhs(0, zero, r);
    return r.norm2() == 0;
}

declib::NullSpace HodgeLaplacian::null_space() const
{
    if (harmonic_states_.empty()) return {};
    std::vector<const declib::MultiForm*> v;
    for (const auto& h : harmonic_states_) v.push_back(&h);
    return declib::NullSpace::from_forms(v);
}

std::shared_ptr<declib::LinearProblem> HodgeLaplacian::steady_problem(Real t) const
{
    (void)t;
    const HodgeProblem& P = problem();
    declib::Form b = f_->copy();
    check(VecPointwiseMult(b.global_vec(), b.global_vec(), P.weights().global_vec()), "VecPointwiseMult");
    if (!mixed_) {
        auto problem = declib::LinearProblem::create(P.primal_affine_operator(primal_op_), b);
        if (!P.harmonic().empty()) problem->set_null_space(P.harmonic_null_space(), P.harmonic_null_space());
        return problem;
    }
    const declib::ComposedPtr G = P.mixed_affine_operator();
    declib::MultiForm rhs = G->ranges()->zeros();
    check(VecCopy(b.global_vec(), rhs[1].global_vec()), "VecCopy");
    auto problem = declib::LinearProblem::create(G, rhs);
    // Eliminating sigma (A00 = -W_{k-1} is diagonal) gives K exactly: precondition with it.
    problem->set_schur_preconditioner(declib::schur_complement(problem->op()));
    if (!P.harmonic().empty()) {
        std::vector<declib::MultiForm> h;
        for (const auto& hf : P.harmonic()) {
            declib::MultiForm v = G->domains()->zeros();
            check(VecCopy(hf.global_vec(), v[1].global_vec()), "VecCopy");
            h.push_back(std::move(v));
        }
        std::vector<const declib::MultiForm*> ptrs;
        for (const auto& v : h) ptrs.push_back(&v);
        problem->set_null_space(declib::NullSpace::from_forms(ptrs), declib::NullSpace::from_forms(ptrs));
    }
    return problem;
}

void HodgeLaplacian::steady_solver_options(declib::LinearSolverOptions& options) const
{
    if (!mixed_) {
        // K is symmetric positive semi-definite.
        options.ksp_type = KSPCG;
        options.pc_type = PCGAMG;
        return;
    }
    options.mat_type.clear(); // MATNEST of the blocks, for the field split
    options.ksp_type = KSPFGMRES;
    const std::string& p = options.prefix;
    default_option(p, "ksp_gmres_restart", "200");
    default_option(p, "pc_fieldsplit_schur_fact_type", "full");
    default_option(p, "fieldsplit_sigma_ksp_type", "preonly");
    default_option(p, "fieldsplit_sigma_pc_type", "jacobi");
    // The splits are named after the components: sigma and u (or star_u).
    const std::string u = "fieldsplit_" + uname_ + "_";
    default_option(p, (u + "ksp_type").c_str(), "cg");
    default_option(p, (u + "pc_type").c_str(), "gamg");
    default_option(p, (u + "ksp_rtol").c_str(), "1e-13");
}

void HodgeLaplacian::steady_solution(Real t, State& x) const
{
    (void)t;
    problem().fix_harmonic_part(x[iu()]);
}

declib::MultiOpPtr HodgeLaplacian::stiffness(Real t) const
{
    (void)t;
    const HodgeProblem& P = problem();
    if (mixed_) return P.mixed_operator(true);
    return declib::MultiOperator::from(P.primal_operator(primal_op_, P.homogeneous_space()));
}

declib::MultiOpPtr HodgeLaplacian::mass(Real t) const
{
    (void)t;
    const HodgeProblem& P = problem();
    if (mixed_) return P.mixed_mass();
    return declib::MultiOperator::from(HodgeProblem::weight_operator(P.homogeneous_space(), P.weights()));
}

std::vector<Real> HodgeLaplacian::exact_eigenvalues(std::size_t count) const
{
    if (ctx_->mapped() || count == 0) return {};
    std::vector<ExactMode> modes;
    if (!weights_.active()) {
        modes = exact_modes(BoxDomain::of(*ctx_), plan_.requested_type.degree, static_cast<int>(count));
    } else if (weights_.scalar_constant()) {
        // Each eigenspace of the solved form splits into exact and coexact forms, scaled by the weights.
        BoxDomain box = BoxDomain::of(*ctx_);
        if (plan_.hodge_dual) box.boundary = hodge_dual(box.boundary);
        const int k = plan_.solve_type.degree;
        modes = weighted_exact_modes(box, k, static_cast<int>(count), weights_.constant_value(k - 1),
                                     weights_.constant_value(k), weights_.constant_value(k + 1));
    } else {
        return {};
    }
    std::vector<Real> out;
    for (const auto& m : modes) out.push_back(m.lambda);
    out.resize(std::min(out.size(), count));
    return out;
}

std::vector<std::pair<std::string, declib::Form>> HodgeLaplacian::static_fields() const
{
    std::vector<std::pair<std::string, declib::Form>> out;
    for (const auto& [name, c] : coefficients_.by_name) {
        declib::MaterialOptions o;
        o.average = coefficients_.average;
        out.emplace_back("coefficient_" + name, coefficient_material(c, *ctx_, o)->cell_values(ctx_->manifold()));
    }
    return out;
}

} // namespace gemina
