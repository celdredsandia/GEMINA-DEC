#include "gemina/models/hodge_laplacian.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <string>

#include <declib/operators/derived.hpp>
#include <declib/operators/essential.hpp>
#include <declib/operators/exterior_derivative.hpp>
#include <petscmat.h>
#include <petscsys.h>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/models/hodge_preconditioner.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("hodge-laplacian: PETSc error in ") + what);
}

// Insert -<prefix><name> <value> into the options database unless the user set it. A default of an earlier problem in
// this process, whose Hodge star may have wanted another value, is replaced.
void default_option(const std::string& prefix, const char* name, const char* value)
{
    static std::map<std::string, std::string> defaults;
    const std::string key = "-" + prefix + name;
    char current[256] = "";
    PetscBool set;
    check(PetscOptionsGetString(nullptr, nullptr, key.c_str(), current, sizeof(current), &set), "PetscOptionsGetString");
    if (set) {
        const auto it = defaults.find(key);
        if (it == defaults.end() || it->second != current) return;
    }
    check(PetscOptionsSetValue(nullptr, key.c_str(), value), "PetscOptionsSetValue");
    defaults[key] = value;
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
    model.expect_keys({"type", "variables", "source", "formulation", "primal_operator", "coefficients",
                       "hodge_star", "preconditioner", "preconditioner_star", "measures"});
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

    star_ = read_hodge_options(model.child_or_empty("hodge_star"));
    if (!star_.is_diagonal()) {
        const std::string path = model.child("hodge_star").path();
        if (!plan_.primal && star_.scheme == declib::HodgeScheme::HighOrder)
            throw ConfigError(path, "the high-order variants need a solved form on the primal complex (" +
                                        declib::to_string(plan_.solve_type) + " is on the dual one with this grid_mapping)");
        if (plan_.solve_type.degree > 0 && !mixed_)
            throw ConfigError(model.has("formulation") ? model.child("formulation").path() : path,
                              "a star that is not diagonal needs formulation: mixed for k >= 1");
        if (model.has("primal_operator"))
            throw ConfigError(model.child("primal_operator").path(), "belongs to the diagonal star");
    }
    if (model.has("preconditioner_star")) {
        if (star_.is_diagonal())
            throw ConfigError(model.child("preconditioner_star").path(), "belongs to a hodge_star that is not diagonal");
        preconditioner_star_ = read_hodge_options(model.child("preconditioner_star"));
        if (!plan_.primal && preconditioner_star_->scheme == declib::HodgeScheme::HighOrder)
            throw ConfigError(model.child("preconditioner_star").path(),
                              "the high-order variants need a solved form on the primal complex");
    }
    auxiliary_space_ = mixed_ && n == 3 && !star_.is_diagonal() && auxiliary_space_available();
    if (model.has("preconditioner")) {
        const Config c = model.child("preconditioner");
        const auto kind = c.as<std::string>();
        if (kind != "schur-complement" && kind != "auxiliary-space") throw ConfigError(c.path(), "must be schur-complement or auxiliary-space");
        if (!mixed_ || star_.is_diagonal()) throw ConfigError(c.path(), "belongs to formulation: mixed with a hodge_star that is not diagonal");
        auxiliary_space_ = kind == "auxiliary-space";
        if (auxiliary_space_ && !auxiliary_space_available()) throw ConfigError(c.path(), "auxiliary-space needs PETSc with hypre");
    }
    if (auxiliary_space_ && !preconditioner_star_) {
        preconditioner_star_ = declib::HodgeOptions(declib::HodgeScheme::Galerkin);
        preconditioner_star_->sparse_from.fill(declib::Complex::Primal);
    }
    using Scheme = declib::HodgeScheme;
    const bool couples = star_.scheme == Scheme::Galerkin || star_.scheme == Scheme::DiscreteGeometric ||
                         star_.scheme == Scheme::MetricAveraged || star_.scheme == Scheme::Collocation;
    for (const auto& [name, c] : coefficients_.by_name)
        if (!couples && c.couples_axes(n))
            throw ConfigError(c.path, "a tensor with off-diagonal entries needs a hodge_star that couples the axes (galerkin, "
                                      "discrete-geometric, metric-averaged or collocation)");

    if (model.has("measures")) {
        const Config m = model.child("measures");
        if (!m.is_map()) throw ConfigError(m.path(), "expected a map {common_norm, wall_layer} (or {} for the defaults)");
        m.expect_keys({"common_norm", "wall_layer"});
        if (m.has("common_norm")) {
            common_star_ = read_hodge_options(m.child("common_norm"));
        } else {
            common_star_.emplace(declib::HodgeScheme::Galerkin);
            common_star_->order = 6;
        }
        // The mass matrix of a form is sparse with the metric on its own complex.
        if (!common_star_->is_diagonal()) common_star_->sparse_from.fill(plan_.primal ? declib::Complex::Primal : declib::Complex::Dual);
        if (!plan_.primal && common_star_->scheme == declib::HodgeScheme::HighOrder)
            throw ConfigError(m.child("common_norm").path(), "the high-order variants need a solved form on the primal complex");
        wall_layer_ = m.get<Real>("wall_layer", 0.0);
        if (!(wall_layer_ >= 0 && wall_layer_ < 0.5)) throw ConfigError(m.child("wall_layer").path(), "must be at least 0 and less than 0.5");
    }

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
    if (star_.is_diagonal()) {
        const auto map = ctx_->geometry().type;
        if (ctx_->mapped() && map != MeshGeometry::Type::Stretched && map != MeshGeometry::Type::Annulus)
            throw ConfigError(path_ + ".hodge_star", "the diagonal star needs an orthogonal mesh, not " + ctx_->geometry().name +
                                                         "; choose metric-averaged, discrete-geometric, galerkin or collocation");
        problem_ = std::make_unique<HodgeProblem>(ctx_, plan_.requested_type, exact, coefficients_);
    } else {
        // DecLib++ refuses grids that are too small, stencils that are too wide and geometries a star does not take.
        try {
            problem_ = std::make_unique<HodgeProblem>(ctx_, plan_.requested_type, exact, coefficients_, star_);
        } catch (const std::exception& e) {
            throw ConfigError(path_ + ".hodge_star", e.what());
        }
    }
    const HodgeProblem& P = *problem_;
    const declib::SpacePtr& V = P.space();

    f_ = std::make_unique<declib::Form>(V->zeros());
    if (manufactured_) check(VecCopy(P.source().global_vec(), f_->global_vec()), "VecCopy");
    else if (!source_.is_null() && source_.as<std::string>() != "none") f_->fill(source_.as<Real>());
    if (!star_.is_diagonal() && !plan_.primal) {
        // The mass matrix reads the source at the walls.
        if (manufactured_) P.set_wall_values(*f_, P.weighted_exact().laplacian());
        else if (!source_.is_null() && source_.as<std::string>() != "none")
            P.set_wall_values(*f_, [c = source_.as<Real>()](std::span<const Real>, std::span<Scalar> v) { v[0] = c; });
    }

    const auto f = declib::Expr::constant(f_->copy(), "f");
    if (!star_.is_diagonal()) {
        // The residuals of the weak equations over the diagonals of the mass matrices, so that no solve is needed.
        const int k = P.degree();
        const auto over = [](const declib::Form& w, const declib::SpacePtr& space) {
            declib::Form r = w.copy();
            check(VecReciprocal(r.global_vec()), "VecReciprocal");
            return free_values_mask(space) * HodgeProblem::weight_operator(space, r);
        };
        const auto u = declib::Expr::argument(V, uname_);
        const auto Mf = declib::Expr::constant((*P.mass_operator(k, V))(*f_), "M f");
        const auto rhs = P.load() ? Mf + declib::Expr::constant(P.load()->copy(), "data of *du") : Mf;
        if (!mixed_) {
            X_ = declib::MultiFormSpace::create({V}, {uname_});
            tendency_ = declib::ComposedOperator::create({(*over(P.weights(), V))(rhs - (*P.primal_operator(primal_op_))(u))}, {u},
                                                         "hodge-laplacian residual");
        } else {
            X_ = P.mixed_space();
            const auto s = declib::Expr::argument(P.sigma_space(), "sigma");
            const declib::OpPtr M = P.mass_operator(k, V), D = declib::ExteriorDerivative::create(P.sigma_space());
            const declib::OpPtr M0 = P.mass_operator(k - 1, P.sigma_space());
            declib::Expr r1 = rhs - (*M)((*D)(s));
            if (P.high_space()) {
                const declib::OpPtr Du = declib::ExteriorDerivative::create(V);
                r1 = r1 - (*(declib::transpose(Du) * P.mass_operator(k + 1) * Du))(u);
            }
            declib::Expr r0 = (*(declib::transpose(D) * M))(u) - (*M0)(s);
            if (P.low_load()) r0 = r0 - declib::Expr::constant(P.low_load()->copy(), "data of *u");
            tendency_ = declib::ComposedOperator::create(
                {(*over(*P.low_weights(), P.sigma_space()))(r0), (*over(P.weights(), V))(r1)}, {s, u}, "mixed hodge-laplacian residual");
        }
    } else if (!mixed_) {
        X_ = declib::MultiFormSpace::create({V}, {uname_});
        const auto u = declib::Expr::argument(V, uname_);
        tendency_ = declib::ComposedOperator::create(
            {(*free_values_mask(V))(f - declib::hodge_laplacian(u, P.materials()) -
                                    declib::Expr::constant(P.laplacian_data(), "natural data"))},
            {u}, "hodge-laplacian tendency");
    } else {
        X_ = declib::MultiFormSpace::create({P.sigma_space(), V}, {"sigma", uname_});
        const auto s = declib::Expr::argument(P.sigma_space(), "sigma");
        const auto u = declib::Expr::argument(V, uname_);
        const auto t = declib::hodge_laplacian_terms(u, P.materials());
        declib::Expr r1 = f - (*declib::ExteriorDerivative::create(P.sigma_space()))(s);
        if (t.codifferential_of_derivative)
            r1 = r1 - t.codifferential_of_derivative - declib::Expr::constant(P.codifferential_of_derivative_data(), "data of *du");
        const declib::Expr delta = t.codifferential + declib::Expr::constant(P.codifferential_data(), "data of *u");
        tendency_ = declib::ComposedOperator::create(
            {(*free_values_mask(P.sigma_space()))(delta - s), (*free_values_mask(V))(r1)}, {s, u},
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

    common_ = {};
    if (common_star_ && (manufactured_ || decay_)) {
        const std::array<declib::SpacePtr, 3> spaces{P.low_space(), P.plain_space(), P.high_space()};
        for (std::size_t i = 0; i < 3; ++i) {
            if (!spaces[i] || (i != 1 && !manufactured_)) continue;
            try {
                common_[i] = std::make_unique<CommonMeasure>(
                    CommonMeasure{CommonNorm(spaces[i], *common_star_), interior_mask(spaces[i], *ctx_, wall_layer_)});
            } catch (const std::exception& e) {
                throw ConfigError(path_ + ".measures.common_norm", e.what());
            }
        }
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

void HodgeLaplacian::add_common_error(StatsRow& row, const std::string& name, int degree, const declib::Form& e,
                                      const declib::Form& exact) const
{
    const auto& common = common_[static_cast<std::size_t>(degree - problem().degree() + 1)];
    if (!common) return;
    const Real size = common->norm(exact);
    const auto add = [&](const char* where, const declib::Form& part) {
        const Real n = common->norm(part);
        row.add(std::string("error_") + where + "_" + name, relative(n * n, size * size));
    };
    add("common", e);
    if (wall_layer_ == 0) return;
    declib::Form inside = entrywise_product(e, common->interior), wall = e.copy();
    wall.axpy(-1, inside);
    add("wall", wall);
    add("interior", inside);
}

void HodgeLaplacian::statistics(Real t, const State& x, StatsRow& row) const
{
    const HodgeProblem& P = problem();
    const int k = P.degree();
    const declib::Form& u = x[iu()];
    PetscReal lo, hi;
    check(VecMin(u.global_vec(), nullptr, &lo), "VecMin");
    check(VecMax(u.global_vec(), nullptr, &hi), "VecMax");
    row.add(uname_ + "_min", lo);
    row.add(uname_ + "_max", hi);
    row.add(uname_ + "_norm", std::sqrt(std::max<Real>(0, P.norm2(k, u))));
    if (decay_) {
        // The heat flow of an eigenform: errors against its exact decay.
        declib::Form exact = P.plain_space()->zeros(), e = P.plain_space()->zeros();
        decaying_solution(t, exact);
        check(VecWAXPY(e.global_vec(), -1, exact.global_vec(), u.global_vec()), "VecWAXPY");
        row.add("error_weighted_" + uname_,
                relative(P.norm2(k, e), P.norm2(k, exact)));
        row.add("error_max_" + uname_, e.norm_max() / std::max<Real>(exact.norm_max(), 1e-300));
        add_common_error(row, uname_, k, e, exact);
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
                relative(P.norm2(k, e), P.norm2(k, P.solution())));
        row.add("error_max_" + uname_, e.norm_max() / std::max<Real>(P.solution().norm_max(), 1e-300));
        add_common_error(row, uname_, k, e, P.solution());
    }
    if (P.high_space()) {
        const ManufacturedForm dw = w.d();
        const declib::Form exact = P.high_space()->from_function(dw.function(), dw.field_kind());
        declib::Form e = P.derivative_of(v);
        e.axpy(-1, exact);
        row.add("error_du", relative(P.norm2(k + 1, e), P.norm2(k + 1, exact)));
        add_common_error(row, "du", k + 1, e, exact);
    }
    if (P.low_space()) {
        const declib::Form exact = P.low_space()->from_function(P.weighted_exact().codifferential(),
                                                                form_field_kind(P.dimension(), P.degree() - 1));
        declib::Form e = P.low_space()->zeros();
        if (mixed_) check(VecCopy(x[0].global_vec(), e.global_vec()), "VecCopy");
        else check(VecCopy(P.codifferential_of(v).global_vec(), e.global_vec()), "VecCopy");
        e.axpy(-1, exact);
        row.add("error_delta_u",
                relative(P.norm2(k - 1, e), P.norm2(k - 1, exact)));
        add_common_error(row, "delta_u", k - 1, e, exact);
    }
}

void HodgeLaplacian::check_run_kind(const std::string& kind, const Config& config) const
{
    (void)config;
    if (mixed_ && kind == "timestepping")
        throw ConfigError(path_ + ".formulation", "the mixed formulation runs steady and eigen only, not timestepping");
    if (!star_.is_diagonal() && kind == "timestepping")
        throw ConfigError(path_ + ".hodge_star", "a star that is not diagonal runs steady and eigen only, not timestepping");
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
    const declib::Form b = (*P.mass_operator(P.degree(), P.space()))(*f_);
    if (!mixed_) {
        auto problem = declib::LinearProblem::create(P.primal_affine_operator(primal_op_), b);
        if (preconditioner_star_) problem->set_preconditioner(P.primal_preconditioner(*preconditioner_star_));
        if (!P.harmonic().empty()) problem->set_null_space(P.harmonic_null_space(), P.harmonic_null_space());
        return problem;
    }
    std::shared_ptr<declib::LinearProblem> problem;
    declib::MultiForm rhs = P.mixed_space()->zeros();
    check(VecCopy(b.global_vec(), rhs[1].global_vec()), "VecCopy");
    if (star_.is_diagonal()) {
        problem = declib::LinearProblem::create(P.mixed_affine_operator(), rhs);
        // Lumping changes nothing here, so this is the complement K itself. declib::schur_complement(problem->op()) is not:
        // it keeps the essential values of sigma, which the solver eliminates.
        problem->set_schur_preconditioner(P.lumped_schur_complement());
    } else {
        // The first row is negated.
        if (P.low_load()) check(VecAXPY(rhs[0].global_vec(), -1, P.low_load()->global_vec()), "VecAXPY");
        if (P.load()) check(VecAXPY(rhs[1].global_vec(), 1, P.load()->global_vec()), "VecAXPY");
        problem = declib::LinearProblem::create(P.mixed_positive_operator(), rhs);
        if (!auxiliary_space_) problem->set_schur_preconditioner(P.lumped_schur_complement(preconditioner_star_));
    }
    if (!P.harmonic().empty()) {
        std::vector<declib::MultiForm> h;
        for (const auto& hf : P.harmonic()) {
            declib::MultiForm v = rhs.space_ptr()->zeros();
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
        // The Chebyshev smoother with Jacobi makes the V-cycle indefinite on some small grids with this matrix.
        if (preconditioner_star_) default_option(options.prefix, "mg_levels_pc_type", "sor");
        return;
    }
    options.mat_type.clear(); // MATNEST of the blocks, for the field split
    options.ksp_type = KSPFGMRES;
    const std::string& p = options.prefix;
    default_option(p, "ksp_gmres_restart", "200");
    if (auxiliary_space_) {
        options.pc_type = PCNONE; // until steady_solver_setup()
        // The blocks differ in scale by the contrast squared: without this the basis loses its orthogonality, and the
        // iteration stalls until it restarts.
#if PETSC_VERSION_LT(3, 26, 0)
        default_option(p, "ksp_gmres_cgs_refinement_type", "refine_always");
#else
        default_option(p, "ksp_orthogonalization_cgs_refinement_type", "refine_always");
#endif
        return;
    }
    default_option(p, "pc_fieldsplit_schur_fact_type", "full");
    // The splits are named after the components, sigma and u (or star_u). The operator of the diagonal star is a composed
    // one, whose arguments DecLib++ numbers.
    const bool diagonal = star_.is_diagonal();
    const std::string low = std::string("fieldsplit_") + (diagonal ? "0" : "sigma") + "_";
    const std::string u = "fieldsplit_" + (diagonal ? std::string("1") : uname_) + "_";
    // M_{k-1} is inverted by one division (diagonal star) or by CG.
    default_option(p, (low + "ksp_type").c_str(), diagonal ? "preonly" : "cg");
    if (!diagonal) default_option(p, (low + "ksp_rtol").c_str(), "1e-13");
    default_option(p, (low + "pc_type").c_str(), "jacobi");
    default_option(p, (u + "ksp_type").c_str(), "cg");
    // A factorization of the (lumped) complement keeps the iterations independent of the grid and of the coefficients. 3D
    // fill-in is too large for it. Smoothed aggregation turns indefinite there for some stars, plain aggregation does not.
#if defined(PETSC_HAVE_MUMPS)
    const bool factor = ctx_->dim() < 3;
#else
    const bool factor = false;
#endif
    default_option(p, (u + "pc_type").c_str(), factor ? "lu" : "gamg");
    if (factor) {
        default_option(p, (u + "pc_factor_mat_solver_type").c_str(), MATSOLVERMUMPS);
        default_option(p, (u + "mat_mumps_icntl_14").c_str(), "200");
    } else {
        default_option(p, (u + "pc_gamg_agg_nsmooths").c_str(), diagonal ? "1" : "0");
    }
    default_option(p, (u + "ksp_rtol").c_str(), diagonal && !factor ? "1e-13" : "1e-5");
}

void HodgeLaplacian::steady_solver_setup(KSP ksp) const
{
    if (auxiliary_space_) set_auxiliary_space_preconditioner(ksp, problem(), *preconditioner_star_, uname_);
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
    return declib::MultiOperator::from(P.mass_operator(P.degree(), P.homogeneous_space()));
}

std::vector<Real> HodgeLaplacian::exact_eigenvalues(std::size_t count, Real target) const
{
    if (count == 0) return {};
    for (std::size_t lowest = count;; lowest *= 2) {
        std::vector<Real> out;
        if (!weights_.active()) out = exact_spectrum(*ctx_, plan_.requested_type.degree, static_cast<int>(lowest));
        else
            for (const auto& m : exact_box_modes(lowest)) out.push_back(m.lambda);
        if (out.empty() && weights_.active() && !weights_.scalar_constant() && ctx_->keeps_box()) {
            BoxDomain box = BoxDomain::of(*ctx_);
            if (plan_.hodge_dual) box.boundary = hodge_dual(box.boundary);
            out = weights_.exact_spectrum(box, plan_.solve_type.degree, static_cast<int>(lowest));
        }
        const auto above = out.end() - std::lower_bound(out.begin(), out.end(), target);
        if (out.empty() || above >= static_cast<std::ptrdiff_t>(count)) return out;
    }
}

std::vector<ExactMode> HodgeLaplacian::exact_box_modes(std::size_t count) const
{
    if (!ctx_->keeps_box() || (weights_.active() && !weights_.scalar_constant())) return {};
    BoxDomain box = BoxDomain::of(*ctx_);
    if (plan_.hodge_dual) box.boundary = hodge_dual(box.boundary);
    const int k = plan_.solve_type.degree;
    if (!weights_.active()) return exact_modes(box, k, static_cast<int>(count));
    // Each eigenspace of the solved form splits into exact and coexact forms, scaled by the weights.
    return weighted_exact_modes(box, k, static_cast<int>(count), weights_.constant_value(k - 1), weights_.constant_value(k),
                                weights_.constant_value(k + 1));
}

PetscInt HodgeLaplacian::mode_count() const
{
    const declib::SpacePtr& V = problem().homogeneous_space();
    declib::Form ones = V->zeros();
    ones.fill(1);
    PetscScalar sum = 0;
    check(VecSum((*free_values_mask(V))(ones).global_vec(), &sum), "VecSum");
    return static_cast<PetscInt>(std::lround(PetscRealPart(sum)));
}

std::vector<std::pair<std::string, std::vector<double>>>
HodgeLaplacian::describe_modes(const std::vector<Real>& values, Real target, std::vector<State>& modes) const
{
    if (!common_star_ || values.empty()) return {};
    const HodgeProblem& P = problem();
    const int k = P.degree();
    const std::size_t n = values.size();
    const auto form = [&](std::size_t i) -> const declib::Form& { return modes[i][iu()]; };
    // The harmonic modes are those in the span of the discrete harmonic forms.
    std::vector<double> kind(n, 0), share(n, 0);
    std::vector<bool> harmonic(n, false);
    for (std::size_t i = 0; i < n; ++i) {
        Real inside = 0;
        for (const auto& h : P.harmonic()) inside += std::pow(P.inner(k, h, form(i)), 2);
        harmonic[i] = inside > 0.5;
    }
    Real scale = 0;
    for (const Real l : values) scale = std::max(scale, std::abs(l));
    const auto derivative = [&](const declib::Form& u) {
        declib::Form v = P.homogeneous_space()->zeros();
        check(VecCopy(u.global_vec(), v.global_vec()), "VecCopy");
        return (*declib::ExteriorDerivative::create(P.homogeneous_space()))(v);
    };
    // By value, since eigenvalues at the same distance on both sides of the target may alternate.
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) { return values[i] < values[j]; });
    const auto value = [&](std::size_t i) { return values[order[i]]; };
    for (std::size_t a = 0, b = 0; a < n; a = b) {
        b = a + 1;
        if (harmonic[order[a]]) continue;
        while (b < n && !harmonic[order[b]] && value(b) - value(b - 1) <= 1e-8 * std::abs(value(b)) + 1e-13 * scale) ++b;
        const int m = static_cast<int>(b - a);
        // The matrix of ||Du||^2 / lambda on the eigenspace: 1 for coexact and 0 for exact forms.
        std::vector<Real> c(static_cast<std::size_t>(m * m), 0);
        if (P.high_space()) {
            std::vector<declib::Form> du;
            for (std::size_t i = a; i < b; ++i) du.push_back(derivative(form(order[i])));
            for (int i = 0; i < m; ++i)
                for (int j = 0; j <= i; ++j)
                    c[static_cast<std::size_t>(i * m + j)] = c[static_cast<std::size_t>(j * m + i)] =
                        P.inner(k + 1, du[static_cast<std::size_t>(i)], du[static_cast<std::size_t>(j)]) / value(a);
        }
        Real off = 0;
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < i; ++j) off = std::max(off, std::abs(c[static_cast<std::size_t>(i * m + j)]));
        std::vector<Real> shares;
        if (off < 1e-9) {
            for (int i = 0; i < m; ++i) shares.push_back(c[static_cast<std::size_t>(i * m + i)]);
        } else {
            // Copies that mix the two kinds: rotate them apart.
            auto [mu, v] = symmetric_eigen(m, c);
            std::vector<State> rotated;
            for (int j = 0; j < m; ++j) {
                State r = vars_.make_state();
                r.fill(0);
                for (int i = 0; i < m; ++i)
                    r.axpy(v[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)], modes[order[a + static_cast<std::size_t>(i)]]);
                rotated.push_back(std::move(r));
            }
            for (int j = 0; j < m; ++j)
                check(VecCopy(rotated[static_cast<std::size_t>(j)].global_vec(), modes[order[a + static_cast<std::size_t>(j)]].global_vec()),
                      "VecCopy");
            shares = std::move(mu);
        }
        for (std::size_t i = a; i < b; ++i) {
            share[order[i]] = shares[i - a];
            kind[order[i]] = shares[i - a] > 0.5 ? 2 : 1;
        }
    }
    std::vector<std::pair<std::string, std::vector<double>>> out;
    out.emplace_back("kind", std::move(kind));
    out.emplace_back("coexact_share", std::move(share));

    // The angles between each exact eigenspace and the modes paired with it.
    const std::vector<ExactMode> exact = exact_box_modes(exact_eigenvalues(n, target).size());
    if (exact.empty()) return out;
    std::vector<Real> lambdas;
    for (const auto& e : exact) lambdas.push_back(e.lambda);
    std::vector<double> angle(n, std::numeric_limits<double>::quiet_NaN());
    const declib::OpPtr M = P.mass_operator(k);
    std::vector<std::ptrdiff_t> computed(exact.size(), -1); // the mode paired with each exact one
    const std::vector<int> pairs = pair_eigenvalues(values, lambdas, target);
    for (std::size_t i = 0; i < n; ++i)
        if (pairs[i] >= 0) computed[static_cast<std::size_t>(pairs[i])] = static_cast<std::ptrdiff_t>(i);
    for (const auto& [first, last] : eigenspaces(lambdas)) {
        if (std::any_of(computed.begin() + first, computed.begin() + last, [](std::ptrdiff_t i) { return i < 0; })) continue;
        std::vector<declib::Form> e, u;
        for (int i = first; i < last; ++i) {
            const ManufacturedForm& g = exact[static_cast<std::size_t>(i)].form;
            e.push_back(P.plain_space()->from_function(g.function(), g.field_kind()));
            u.push_back(P.plain_space()->zeros());
            check(VecCopy(form(static_cast<std::size_t>(computed[static_cast<std::size_t>(i)])).global_vec(), u.back().global_vec()), "VecCopy");
        }
        const Real theta = largest_angle(e, u, M);
        for (int i = first; i < last; ++i) angle[static_cast<std::size_t>(computed[static_cast<std::size_t>(i)])] = theta;
    }
    out.emplace_back("angle", std::move(angle));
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
