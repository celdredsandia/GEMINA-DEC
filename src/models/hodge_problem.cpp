#include "gemina/models/hodge_problem.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <sstream>

#include <declib/operators/derived.hpp>
#include <declib/operators/essential.hpp>
#include <declib/operators/exterior_derivative.hpp>
#include <declib/operators/hodge_star.hpp>
#include <declib/operators/pairing.hpp>
#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("hodge-laplacian: PETSc error in ") + what);
}

// The constant form dx^A.
ManufacturedForm constant_form(int n, unsigned mask, const std::vector<Real>& origin)
{
    ManufacturedForm c(n, degree_of(mask), origin);
    TrigTerm t;
    t.phase = {std::numbers::pi / 2, std::numbers::pi / 2, std::numbers::pi / 2};
    c.add(component_index(n, mask), t);
    return c;
}

} // namespace

std::string to_string(HodgeMechanism m)
{
    switch (m) {
    case HodgeMechanism::EssentialDofs: return "essential dofs";
    case HodgeMechanism::ImplicitNatural: return "implicit natural";
    case HodgeMechanism::DualBoundaryCells: return "dual boundary cells";
    }
    return "?";
}

// ---------------------------------------------------------------- plan

HodgePlan HodgePlan::make(const DecContext& ctx, const declib::FormType& type)
{
    HodgePlan p;
    const int n = ctx.dim();
    p.requested_type = type;
    p.requested_primal = ctx.space(type)->cells().complex == declib::Complex::Primal;
    bool natural = false;
    for (int a = 0; a < n; ++a)
        for (int side = 0; side < 2; ++side)
            if (ctx.boundary(a, side) == BoundaryType::Natural) natural = true;
    // A dual-hosted form takes no natural condition directly: solve for *u.
    p.hodge_dual = !p.requested_primal && natural;
    p.solve_type = type;
    if (p.hodge_dual) {
        p.solve_type.degree = n - type.degree;
        p.solve_type.orientation = type.orientation == declib::Orientation::Straight ? declib::Orientation::Twisted
                                                                                     : declib::Orientation::Straight;
    }
    p.primal = ctx.space(p.solve_type)->cells().complex == declib::Complex::Primal;
    for (int a = 0; a < n; ++a) {
        if (ctx.periodic()[static_cast<std::size_t>(a)]) continue;
        for (int side = 0; side < 2; ++side) {
            HodgeFacePlan f{a, side, declib::BoundaryRegion::face(a, side == 0 ? declib::Side::Low : declib::Side::High)};
            f.requested = ctx.boundary(a, side);
            f.imposed = p.hodge_dual ? gemina::hodge_dual(f.requested) : f.requested;
            if (p.primal)
                f.mechanism = f.imposed == BoundaryType::Essential ? HodgeMechanism::EssentialDofs
                                                                   : HodgeMechanism::ImplicitNatural;
            else if (f.imposed == BoundaryType::Essential)
                f.mechanism = HodgeMechanism::DualBoundaryCells;
            else
                throw Error("hodge-laplacian: no mechanism for a natural face of a dual-hosted form");
            p.faces.push_back(f);
        }
    }
    return p;
}

bool HodgePlan::uses(HodgeMechanism m) const
{
    for (const auto& f : faces)
        if (f.mechanism == m) return true;
    return false;
}

std::string HodgePlan::describe() const
{
    std::ostringstream s;
    s << "u: " << declib::to_string(requested_type) << " on the " << (requested_primal ? "primal" : "dual")
      << " complex\n";
    if (hodge_dual)
        s << "solved for *u: " << declib::to_string(solve_type) << " on the " << (primal ? "primal" : "dual")
          << " complex, face types swapped\n";
    if (faces.empty()) s << "boundary: periodic\n";
    for (const auto& f : faces)
        s << "  " << DecContext::face_name(f.axis, f.side) << ": " << gemina::to_string(f.requested) << " -> "
          << to_string(f.mechanism) << "\n";
    return s.str();
}

// ---------------------------------------------------------------- weights

declib::Form inner_product_weights(const declib::SpacePtr& space, declib::MaterialPtr material)
{
    const auto M = declib::HodgeStar::create(space, declib::HodgeOptions{}, std::move(material));
    declib::Form ones = space->zeros();
    ones.fill(1);
    declib::Form w = (*M)(ones);
    Vec signs = declib::TopologicalPairing::signs(*space);
    check(VecPointwiseMult(w.global_vec(), signs, w.global_vec()), "VecPointwiseMult");
    check(VecDestroy(&signs), "VecDestroy");
    return w;
}

Real weighted_dot(const declib::Form& w, const declib::Form& a, const declib::Form& b)
{
    declib::Form t = a.copy();
    check(VecPointwiseMult(t.global_vec(), t.global_vec(), w.global_vec()), "VecPointwiseMult");
    PetscScalar r;
    check(VecDot(t.global_vec(), b.global_vec(), &r), "VecDot");
    return PetscRealPart(r);
}

// ---------------------------------------------------------------- problem

HodgeProblem::HodgeProblem(std::shared_ptr<const DecContext> ctx, const declib::FormType& type,
                           const std::optional<ManufacturedForm>& exact_u, const HodgeCoefficients& coefficients,
                           const declib::HodgeOptions& star)
    : ctx_(std::move(ctx)), plan_(HodgePlan::make(*ctx_, type)), n_(ctx_->dim()), k_(plan_.solve_type.degree),
      star_(star)
{
    star_ = on_solved_complex(star_);
    if (exact_u) exact_ = plan_.hodge_dual ? exact_u->star() : *exact_u;
    solve_boundary_ = axis_boundaries(*ctx_);
    if (plan_.hodge_dual) solve_boundary_ = hodge_dual(solve_boundary_);
    weights_ = std::make_shared<const HodgeWeights>(HodgeWeights::build(coefficients, n_, type, plan_.solve_type));
    materials_ = weights_->materials(*ctx_);

    // tr u comes from the exact solution; the weighted traces and the source need smooth coefficients too.
    const bool data = exact_.has_value();
    data_ = data && weights_->smooth();
    const ManufacturedForm zero(n_, k_, ctx_->origin());
    const ManufacturedForm& u = data ? *exact_ : zero;
    const WeightedForm we(u, weights_);
    const auto kind = [this](int j) { return form_field_kind(n_, j); };

    // The conditions carry the four traces of the exact solution.
    V0_ = ctx_->space(plan_.solve_type);
    std::vector<declib::EssentialCondition> essential, homogeneous;
    std::vector<declib::NaturalCondition> natural;
    for (const auto& f : plan_.faces) {
        if (f.mechanism == HodgeMechanism::EssentialDofs) {
            declib::EssentialCondition c;
            c.region = f.region;
            declib::EssentialCondition z = c;
            homogeneous.push_back(std::move(z));
            if (data) c.value = u.function(), c.kind = u.field_kind();
            if (data_ && k_ > 0) c.codifferential_value = we.codifferential(), c.codifferential_kind = kind(k_ - 1);
            essential.push_back(std::move(c));
        } else if (f.mechanism == HodgeMechanism::ImplicitNatural) {
            declib::NaturalCondition c;
            c.region = f.region; // its data are in low_load() and load()
            natural.push_back(std::move(c));
        } else {
            declib::NaturalCondition c;
            c.region = f.region;
            if (data && k_ < n_) c.value = u.function(), c.kind = u.field_kind();
            if (data_ && k_ > 0) c.codifferential_value = we.codifferential(), c.codifferential_kind = kind(k_ - 1);
            natural.push_back(std::move(c));
        }
    }
    V_ = V0_;
    if (!essential.empty()) V_ = V_->with_essential(essential);
    if (!natural.empty()) V_ = V_->with_natural(natural);
    V_traces_ = V_;
    // With the star on the dual complex the traces enter through low_load() and load(), as with any natural data.
    const bool dual_star = !diagonal_star() && !plan_.primal;
    if (dual_star) V_ = V0_;
    Vh_ = homogeneous.empty() ? V0_ : V0_->with_essential(homogeneous);

    const auto o = plan_.solve_type.orientation;
    if (k_ > 0) {
        V_low_ = ctx_->space(declib::FormType{k_ - 1, o, declib::Bundle::scalar()});
        // sigma = delta u carries tr delta u: essential values on the essential faces, natural data of a
        // dual-hosted sigma.
        std::vector<declib::EssentialCondition> se;
        std::vector<declib::NaturalCondition> sn;
        for (const auto& c : V_->essential_conditions()) {
            declib::EssentialCondition e;
            e.region = c.region;
            e.value = c.codifferential_value;
            e.kind = c.codifferential_kind;
            se.push_back(std::move(e));
        }
        if (V_low_->cells().complex == declib::Complex::Dual)
            for (const auto& c : V_->natural_conditions()) {
                declib::NaturalCondition d;
                d.region = c.region;
                d.value = c.codifferential_value;
                d.kind = c.codifferential_kind;
                sn.push_back(std::move(d));
            }
        V_sigma_ = V_low_;
        if (!se.empty()) V_sigma_ = V_sigma_->with_essential(se);
        if (!sn.empty()) V_sigma_ = V_sigma_->with_natural(sn);
    }
    if (k_ < n_) V_high_ = ctx_->space(declib::FormType{k_ + 1, o, declib::Bundle::scalar()});

    const auto weights = [this](const declib::SpacePtr& space, int j) {
        if (diagonal_star()) return std::make_unique<declib::Form>(inner_product_weights(space, materials_[j]));
        declib::OpPtr& M = mass_[static_cast<std::size_t>(j - k_ + 1)];
        M = mass_matrix(space, star_, materials_[j]);
        return std::make_unique<declib::Form>(diagonal_of(M));
    };
    w_ = weights(V0_, k_);
    if (V_low_) {
        w_low_ = weights(V_low_, k_ - 1);
        p_low_ = std::make_unique<declib::Form>(V_low_->zeros());
        p_low_->fill(1);
        for (const auto& c : essential) {
            IS is = V_low_->boundary_indices(c.region);
            check(VecISSet(p_low_->global_vec(), is, 0), "VecISSet");
            check(ISDestroy(&is), "ISDestroy");
        }
    }
    if (V_high_) w_high_ = weights(V_high_, k_ + 1);
    for (const declib::Form* w : {w_.get(), w_low_.get(), w_high_.get()}) {
        if (!w) continue;
        PetscReal lo;
        check(VecMin(w->global_vec(), nullptr, &lo), "VecMin");
        if (!(lo > 0))
            throw Error("hodge-laplacian: the inner-product weights of " + declib::to_string(w->space().type()) +
                        " are not positive (min " + std::to_string(lo) + ")");
    }

    // The data of *u and *du: boundary integrals with the basis of the star, wall by wall.
    // DecLib++ has no boundary star for the high-order stars other than Sbp: only data that are zero, seen with the
    // diagonal star.
    const bool no_boundary_star =
        star_.scheme == declib::HodgeScheme::HighOrder && star_.variant != declib::HighOrderVariant::Sbp;
    const declib::HodgeOptions wall_star = no_boundary_star ? declib::HodgeOptions(declib::HodgeScheme::Diagonal) : star_;
    const auto add_load = [&](std::unique_ptr<declib::Form>& sum, const declib::SpacePtr& space, const declib::BoundaryRegion& wall,
                              const declib::FormFunction& omega, declib::FieldKind omega_kind) {
        declib::Form l = declib::natural_load(space, wall, omega, omega_kind, wall_star);
        if (no_boundary_star) {
            if (l.norm_max() > 1e-9)
                throw Error("the high-order variants pam and full take no natural data other than zero (the exact solution "
                            "has nonzero traces of *u or *du on a natural face); choose variant sbp or another star");
            return;
        }
        if (sum) sum->axpy(1, l);
        else sum = std::make_unique<declib::Form>(std::move(l));
    };
    for (const auto& f : plan_.faces) {
        if (!data_ || f.mechanism != HodgeMechanism::ImplicitNatural) continue;
        if (k_ > 0) add_load(low_load_, V_low_, f.region, we.star(), kind(n_ - k_));
        if (k_ < n_) add_load(load_, V0_, f.region, we.star_d(), kind(n_ - k_ - 1));
    }

    if (dual_star && data && !plan_.faces.empty()) make_dual_loads(we);

    source_ = std::make_unique<declib::Form>(data_ ? V0_->from_function(we.laplacian(), u.field_kind())
                                                   : V0_->zeros());
    solution_ = std::make_unique<declib::Form>(data ? V0_->from_function(u.function(), u.field_kind()) : V0_->zeros());

    // Harmonic forms: the constant forms dx^A, orthogonal in the diagonal inner product; with a variable
    // mass weight, another star or a map corrected to weighted harmonic forms. On a mapped mesh the start is
    // d xi^A of the reference coordinates: closed, with zero trace on the essential faces however they bend.
    const bool correct = k_ > 0 && (!weights_->constant(k_) || !diagonal_star() || ctx_->mapped());
    for (unsigned A : harmonic_masks(solve_boundary_, k_)) {
        const ManufacturedForm c = constant_form(n_, A, ctx_->origin());
        declib::Form h = V0_->zeros();
        const declib::SpacePtr reference = ctx_->reference_manifold().space(plan_.solve_type);
        check(VecCopy(reference->from_function(c.function(), c.field_kind()).global_vec(), h.global_vec()), "VecCopy");
        if (correct && k_ == n_) {
            // D h = 0 holds for every n-form, and P D^T W h = 0 when W h is the constant 1 on the oriented cells,
            // the signs of h0: h = W^{-1} sign(h0), pointwise with the diagonal star.
            declib::Form size = h.copy();
            check(VecAbs(size.global_vec()), "VecAbs");
            check(VecPointwiseDivide(h.global_vec(), h.global_vec(), size.global_vec()), "VecPointwiseDivide");
            if (diagonal_star()) {
                check(VecPointwiseDivide(h.global_vec(), h.global_vec(), w_->global_vec()), "VecPointwiseDivide");
            } else {
                declib::LinearSolverOptions options;
                options.prefix = "hodge_harmonic_";
                options.rtol = 1e-14;
                options.atol = 1e-50;
                options.mat_type = MATAIJ;
                options.ksp_type = KSPCG;
                options.pc_type = PCJACOBI;
                declib::LinearSolver solver(ctx_->comm(), options);
                const declib::Form b = h.copy();
                solver.set_problem(declib::LinearProblem::create(mass_operator(k_), b));
                (void)solver.solve(h);
            }
        } else if (correct) {
            make_weighted_harmonic(h);
        }
        for (const auto& q : harmonic_) h.axpy(-inner(k_, q, h), q);
        h.scale(1 / std::sqrt(norm2(k_, h)));
        harmonic_.push_back(std::move(h));
    }
}

HodgeProblem::~HodgeProblem() = default;

declib::HodgeOptions HodgeProblem::on_solved_complex(declib::HodgeOptions star) const
{
    if (star.is_diagonal() || plan_.primal) return star;
    if (star.scheme == declib::HodgeScheme::HighOrder)
        throw Error("the high-order variants need a solved form on the primal complex (" + declib::to_string(plan_.solve_type) +
                    " is on the dual one); choose galerkin, collocation, metric-averaged or discrete-geometric");
    star.sparse_from.fill(declib::Complex::Dual);
    return star;
}

void HodgeProblem::set_wall_values(declib::Form& x, const declib::FormFunction& omega) const
{
    if (plan_.primal || plan_.faces.empty() || x.space().type().degree == n_) return;
    x.set_boundary_values(declib::BoundaryRegion::all(), omega, form_field_kind(n_, x.space().type().degree), star_);
}

void HodgeProblem::make_dual_loads(const WeightedForm& we)
{
    // The equations with the wall values l_u of u and l_s of sigma, which are not unknowns:
    //   M_{k-1} (sigma + l_s) = D^T M_k (u + l_u),   M_k D (sigma + l_s) + D^T M_{k+1} D (u + l_u) = M_k f,
    // where every form that a mass matrix reads carries its own wall values.
    const auto add = [](std::unique_ptr<declib::Form>& sum, declib::Form l, Real scale) {
        if (!sum) sum = std::make_unique<declib::Form>(l.space_ptr()->zeros());
        sum->axpy(scale, l);
    };
    const auto wall = [this](const declib::SpacePtr& space, const declib::FormFunction& omega) {
        declib::Form l = space->zeros();
        set_wall_values(l, omega);
        return l;
    };
    const auto derivative = [this](const declib::OpPtr& D, const declib::Form& l, const declib::FormFunction& omega) {
        declib::Form dl = (*D)(l);
        set_wall_values(dl, omega);
        return dl;
    };
    const declib::Form lu = wall(V0_, we.form().function());
    if (V_high_) {
        const declib::OpPtr D = declib::ExteriorDerivative::create(V0_);
        add(load_, (*declib::transpose(D))((*mass_operator(k_ + 1))(derivative(D, lu, we.derivative()))), -1);
    }
    if (V_low_) {
        const declib::OpPtr D = declib::ExteriorDerivative::create(V_low_);
        add(low_load_, (*declib::transpose(D))((*mass_operator(k_))(lu)), -1);
        if (!data_) return;
        const declib::Form ls = wall(V_low_, we.codifferential());
        add(low_load_, (*mass_operator(k_ - 1))(ls), 1);
        add(load_, (*mass_operator(k_))(derivative(D, ls, we.d_codifferential())), -1);
    }
}

const declib::Form& HodgeProblem::level_weights(int j) const
{
    const auto& w = j == k_ ? w_ : j == k_ - 1 ? w_low_ : w_high_;
    if (std::abs(j - k_) > 1 || !w) throw Error("hodge-laplacian: no inner product of degree " + std::to_string(j));
    return *w;
}

declib::OpPtr HodgeProblem::mass_operator(int j, declib::SpacePtr space) const
{
    const declib::Form& w = level_weights(j);
    const declib::SpacePtr& plain = j == k_ ? V0_ : j == k_ - 1 ? V_low_ : V_high_;
    if (!space) space = plain;
    if (diagonal_star()) return weight_operator(space, w);
    return space == plain ? mass_[static_cast<std::size_t>(j - k_ + 1)] : mass_matrix(space, star_, materials_[j]);
}

Real HodgeProblem::inner(int j, const declib::Form& a, const declib::Form& b) const
{
    if (diagonal_star()) return weighted_dot(level_weights(j), a, b);
    const declib::OpPtr M = mass_operator(j);
    declib::Form x = M->domain()->zeros(), y = M->range()->zeros();
    check(VecCopy(b.global_vec(), x.global_vec()), "VecCopy");
    M->apply(x, y);
    PetscScalar r;
    check(VecDot(a.global_vec(), y.global_vec(), &r), "VecDot");
    return PetscRealPart(r);
}

declib::Form HodgeProblem::codifferential_data() const
{
    declib::Form c = V_low_->zeros();
    if (low_load_) {
        check(VecPointwiseDivide(c.global_vec(), low_load_->global_vec(), w_low_->global_vec()), "VecPointwiseDivide");
        c.scale(-1);
    }
    return c;
}

declib::Form HodgeProblem::codifferential_of_derivative_data() const
{
    declib::Form c = V0_->zeros();
    if (load_) {
        check(VecPointwiseDivide(c.global_vec(), load_->global_vec(), w_->global_vec()), "VecPointwiseDivide");
        c.scale(-1);
    }
    return c;
}

declib::Form HodgeProblem::laplacian_data() const
{
    // L u = delta du + D P delta u, with P the mask of the values of the essential faces.
    declib::Form c = codifferential_of_derivative_data();
    if (low_load_) {
        declib::Form s = codifferential_data();
        check(VecPointwiseMult(s.global_vec(), s.global_vec(), p_low_->global_vec()), "VecPointwiseMult");
        c.axpy(1, (*declib::ExteriorDerivative::create(V_low_))(s));
    }
    return c;
}

WeightedForm HodgeProblem::weighted_exact() const
{
    if (!exact_) throw Error("hodge-laplacian: no exact solution");
    return WeightedForm(*exact_, weights_);
}

void HodgeProblem::make_weighted_harmonic(declib::Form& h) const
{
    // Correct the constant form h to a weighted harmonic form h + D phi with P D^T W_k (h + D phi) = 0:
    // MINRES on (P D^T W_k D P + I - P) phi = -P D^T W_k h.
    const declib::OpPtr D = declib::ExteriorDerivative::create(V_low_);
    const declib::OpPtr Pp = weight_operator(V_low_, *p_low_);
    const declib::OpPtr W = mass_operator(k_);
    declib::Form q = V_low_->zeros();
    q.fill(1);
    q.axpy(-1, *p_low_);
    const declib::OpPtr K = Pp * declib::transpose(D) * W * D * Pp + weight_operator(V_low_, q);
    const declib::OpPtr R = Pp * declib::transpose(D) * W; // r(h) = P D^T W_k h, the harmonic condition
    declib::Form b = (*R)(h);
    b.scale(-1);
    const Real b0 = b.norm2();
    // On a translation-invariant grid h is harmonic already: nothing but round-off is left to correct.
    const Real roundoff = 1e-13 * (*W)(h).norm2();
    if (b0 <= roundoff) return;
    auto problem = declib::LinearProblem::create(K, b);
    // MINRES: the system is singular (D P vanishes on closed forms) but consistent.
    declib::LinearSolverOptions o;
    o.prefix = "hodge_harmonic_";
    o.rtol = std::max<Real>(1e-12, 0.1 * roundoff / b0); // no further than round-off: the system is singular
    o.atol = 1e-50;
    o.max_it = 100000;
    o.strategy = declib::SolverStrategy::Krylov;
    o.throw_on_divergence = false;
    o.mat_type = MATAIJ;
    o.ksp_type = KSPMINRES;
    o.pc_type = PCJACOBI;
    declib::LinearSolver solver(ctx_->comm(), o);
    solver.set_problem(problem);
    declib::Form phi = V_low_->zeros();
    const declib::SolveResult res = solver.solve(phi);
    h.axpy(1, (*D)(phi));
    const Real r = (*R)(h).norm2();
    if (r > std::max(1e-8 * b0, roundoff))
        throw Error("hodge-laplacian: weighted harmonic forms: MINRES left |P D^T W h| = " + std::to_string(r) + " of " +
                    std::to_string(b0) + " (reason " + std::to_string(res.reason) + ")");
}

declib::NullSpace HodgeProblem::harmonic_null_space() const
{
    std::vector<const declib::Form*> v;
    for (const auto& h : harmonic_) v.push_back(&h);
    return declib::NullSpace::from_forms(v);
}

void HodgeProblem::fix_harmonic_part(declib::Form& x) const
{
    for (const auto& h : harmonic_) x.axpy(-(inner(k_, h, x) - inner(k_, h, *solution_)), h);
}

declib::Form HodgeProblem::codifferential_of(const declib::Form& x) const
{
    if (!V_low_) throw Error("hodge-laplacian: a 0-form has no codifferential");
    const auto u = declib::Expr::argument(V_, "u");
    const auto t = declib::hodge_laplacian_terms(u, materials_);
    declib::Form s = (*declib::ComposedOperator::create(t.codifferential, {u}, "delta u"))(x);
    if (low_load_) s.axpy(1, codifferential_data());
    check(VecPointwiseMult(s.global_vec(), s.global_vec(), p_low_->global_vec()), "VecPointwiseMult");
    declib::set_essential_values(*V_sigma_, s);
    return s;
}

declib::Form HodgeProblem::derivative_of(const declib::Form& x) const
{
    if (!V_high_) throw Error("hodge-laplacian: an n-form has no exterior derivative");
    declib::Form u = V_->zeros();
    check(VecCopy(x.global_vec(), u.global_vec()), "VecCopy");
    declib::set_natural_values(*V_traces_, u);
    return (*declib::ExteriorDerivative::create(V0_))(u);
}

declib::OpPtr HodgeProblem::weight_operator(const declib::SpacePtr& space, const declib::Form& w, Real scale)
{
    declib::Form d = space->zeros();
    check(VecCopy(w.global_vec(), d.global_vec()), "VecCopy");
    if (scale != 1) d.scale(scale);
    return declib::diagonal(std::move(d));
}

declib::OpPtr HodgeProblem::primal_operator(HodgePrimalOperator op, declib::SpacePtr U) const
{
    if (!U) U = V_;
    if (!diagonal_star()) {
        if (k_ > 0) throw Error("hodge-laplacian: a star that is not diagonal needs the mixed formulation for k >= 1");
        const declib::OpPtr D = declib::ExteriorDerivative::create(U);
        return declib::transpose(D) * mass_operator(1) * D;
    }
    const declib::OpPtr W = weight_operator(U, *w_);
    if (op == HodgePrimalOperator::DecLib) return W * declib::hodge_laplacian(U, materials_);
    declib::OpPtr K;
    if (V_low_) {
        // W_k D P W_{k-1}^{-1} D^T W_k, with P W^{-1} one diagonal.
        declib::Form s = p_low_->copy();
        check(VecPointwiseDivide(s.global_vec(), s.global_vec(), w_low_->global_vec()), "VecPointwiseDivide");
        const declib::OpPtr D = declib::ExteriorDerivative::create(V_low_);
        K = W * D * weight_operator(V_low_, s) * declib::transpose(D) * W;
    }
    if (V_high_) {
        const declib::OpPtr D = declib::ExteriorDerivative::create(U);
        const declib::OpPtr upper = declib::transpose(D) * weight_operator(V_high_, *w_high_) * D;
        K = K ? K + upper : upper;
    }
    return K;
}

declib::ComposedPtr HodgeProblem::primal_affine_operator(HodgePrimalOperator op) const
{
    const auto u = declib::Expr::argument(V_, "u");
    if (!diagonal_star()) {
        declib::Expr K = (*primal_operator(op))(u);
        if (load_) K = K - declib::Expr::constant(load_->copy(), "natural data");
        return declib::ComposedOperator::create(K, {u}, "K u");
    }
    const declib::OpPtr W = weight_operator(V_, *w_);
    const declib::Expr data = declib::Expr::constant(laplacian_data(), "natural data");
    const auto G = declib::ComposedOperator::create((*W)(declib::hodge_laplacian(u, materials_) + data), {u}, "W L u");
    if (op == HodgePrimalOperator::DecLib) return G;
    // The hand-built linear part with the constant part of the DecLib++ operator: G(0) holds only the data
    // that the conditions declare on intermediate forms.
    const declib::Form c = (*G)(V_->zeros());
    return declib::ComposedOperator::create((*primal_operator(op))(u) + declib::Expr::constant(c.copy(), "data"), {u},
                                            "K u + data");
}

declib::MultiSpacePtr HodgeProblem::mixed_space(bool homogeneous) const
{
    if (!V_low_) throw Error("hodge-laplacian: the mixed formulation needs a k-form with k >= 1");
    if (!homogeneous) return declib::MultiFormSpace::create({V_sigma_, V_}, {"sigma", "u"});
    declib::SpacePtr S = V_low_;
    std::vector<declib::EssentialCondition> zero;
    for (const auto& c : V_->essential_conditions()) {
        declib::EssentialCondition z;
        z.region = c.region;
        zero.push_back(std::move(z));
    }
    if (!zero.empty()) S = V_low_->with_essential(zero);
    return declib::MultiFormSpace::create({S, Vh_}, {"sigma", "u"});
}

declib::MultiOpPtr HodgeProblem::mixed_operator(bool homogeneous) const
{
    const auto X = mixed_space(homogeneous);
    const declib::SpacePtr& S = X->component(0);
    const declib::OpPtr W = mass_operator(k_, X->component(1));
    const declib::OpPtr D = declib::ExteriorDerivative::create(S);
    const declib::OpPtr A00 = diagonal_star() ? weight_operator(S, *w_low_, -1) : -1.0 * mass_operator(k_ - 1, S);
    const declib::OpPtr A10 = W * D;
    const declib::OpPtr A01 = declib::transpose(D) * W;
    declib::OpPtr A11;
    if (V_high_) {
        const declib::OpPtr Du = declib::ExteriorDerivative::create(X->component(1));
        A11 = declib::transpose(Du) * mass_operator(k_ + 1) * Du;
    }
    return declib::MultiOperator::create({{A00, A01}, {A10, A11}}, X);
}

declib::ComposedPtr HodgeProblem::mixed_affine_operator() const
{
    const auto X = mixed_space();
    const auto s = declib::Expr::argument(X->component(0), "sigma");
    const auto u = declib::Expr::argument(X->component(1), "u");
    const auto t = declib::hodge_laplacian_terms(u, materials_);
    const declib::OpPtr W = weight_operator(V_, *w_);
    const declib::OpPtr W0 = weight_operator(V_low_, *w_low_);
    const declib::OpPtr D = declib::ExteriorDerivative::create(X->component(0));
    // -W_{k-1} sigma + W_{k-1} delta u  and  W_k d sigma + W_k delta d u, with the data of *u and *du in the
    // codifferentials; the solver writes the data of sigma and u themselves.
    declib::Expr row0 = (*weight_operator(V_low_, *w_low_, -1))(s) + (*W0)(t.codifferential);
    declib::Expr row1 = (*W)((*D)(s));
    if (t.codifferential_of_derivative) row1 = row1 + (*W)(t.codifferential_of_derivative);
    if (low_load_) row0 = row0 - declib::Expr::constant(low_load_->copy(), "data of *u");
    if (load_) row1 = row1 - declib::Expr::constant(load_->copy(), "data of *du");
    return declib::ComposedOperator::create({row0, row1}, {s, u}, "mixed W L");
}

declib::MultiOpPtr HodgeProblem::mixed_mass() const
{
    const auto X = mixed_space(true);
    return declib::MultiOperator::create({{nullptr, nullptr}, {nullptr, mass_operator(k_, X->component(1))}}, X, X);
}

declib::MultiOpPtr HodgeProblem::mixed_positive_operator() const
{
    const auto X = mixed_space();
    const declib::SpacePtr &S = X->component(0), &V = X->component(1);
    const declib::OpPtr M = mass_operator(k_, V);
    const declib::OpPtr D = declib::ExteriorDerivative::create(S);
    declib::OpPtr A11;
    if (V_high_) {
        const declib::OpPtr Du = declib::ExteriorDerivative::create(V);
        A11 = declib::transpose(Du) * mass_operator(k_ + 1) * Du;
    }
    return declib::MultiOperator::create({{mass_operator(k_ - 1, S), -1.0 * (declib::transpose(D) * M)}, {M * D, A11}}, X);
}

declib::OpPtr HodgeProblem::lumped_schur_complement(const std::optional<declib::HodgeOptions>& star) const
{
    const auto mass = [&](int j, const declib::SpacePtr& space) {
        return star ? mass_matrix(space, on_solved_complex(*star), materials_[j]) : mass_operator(j, space);
    };
    const declib::OpPtr M = mass(k_, V_);
    const declib::OpPtr D = declib::ExteriorDerivative::create(V_low_);
    declib::Form s = p_low_->copy();
    const declib::Form lumped = star ? diagonal_of(mass(k_ - 1, V_low_)) : w_low_->copy();
    check(VecPointwiseDivide(s.global_vec(), s.global_vec(), lumped.global_vec()), "VecPointwiseDivide");
    declib::OpPtr S = M * D * weight_operator(V_low_, s) * declib::transpose(D) * M;
    if (V_high_) {
        const declib::OpPtr Du = declib::ExteriorDerivative::create(V_);
        S = S + declib::transpose(Du) * mass(k_ + 1, V_high_) * Du;
    }
    if (harmonic_.empty()) return S;
    // Multigrid breaks down on a singular matrix. diag(S) / diag(M) is about 1 / h^2, so this shift is about 1 / L^2, below
    // the lowest nonzero eigenvalue.
    PetscReal s1, m1;
    check(VecNorm(diagonal_of(S).global_vec(), NORM_1, &s1), "VecNorm");
    check(VecNorm(w_->global_vec(), NORM_1, &m1), "VecNorm");
    const Real cells = static_cast<Real>(*std::max_element(ctx_->cells().begin(), ctx_->cells().end()));
    return S + (s1 / (m1 * cells * cells)) * M;
}

declib::OpPtr HodgeProblem::primal_preconditioner(const declib::HodgeOptions& star) const
{
    if (k_ != 0) throw Error("hodge-laplacian: primal_preconditioner is for 0-forms");
    const declib::OpPtr D = declib::ExteriorDerivative::create(V_);
    return declib::transpose(D) * mass_matrix(V_high_, on_solved_complex(star), materials_[1]) * D;
}

} // namespace gemina
