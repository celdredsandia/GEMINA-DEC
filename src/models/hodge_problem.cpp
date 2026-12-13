#include "gemina/models/hodge_problem.hpp"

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

declib::Form inner_product_weights(const declib::SpacePtr& space)
{
    const auto M = declib::HodgeStar::create(space, declib::HodgeScheme::Diagonal);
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
                           const std::optional<ManufacturedForm>& exact_u)
    : ctx_(std::move(ctx)), plan_(HodgePlan::make(*ctx_, type)), n_(ctx_->dim()), k_(plan_.solve_type.degree)
{
    if (exact_u) exact_ = plan_.hodge_dual ? exact_u->star() : *exact_u;
    solve_boundary_ = axis_boundaries(*ctx_);
    if (plan_.hodge_dual) solve_boundary_ = hodge_dual(solve_boundary_);

    const bool data = exact_.has_value();
    const ManufacturedForm zero(n_, k_);
    const ManufacturedForm& u = data ? *exact_ : zero;
    const ManufacturedForm du = u.d(), su = u.star(), sdu = du.star();
    const ManufacturedForm delta = u.codifferential();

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
            if (data) {
                c.value = u.function(), c.kind = u.field_kind();
                if (k_ > 0) c.codifferential_value = delta.function(), c.codifferential_kind = delta.field_kind();
            }
            essential.push_back(std::move(c));
        } else if (f.mechanism == HodgeMechanism::ImplicitNatural) {
            declib::NaturalCondition c;
            c.region = f.region;
            if (data && k_ > 0) c.star_value = su.function(), c.star_kind = su.field_kind();
            if (data && k_ < n_) c.star_derivative_value = sdu.function(), c.star_derivative_kind = sdu.field_kind();
            natural.push_back(std::move(c));
        } else {
            declib::NaturalCondition c;
            c.region = f.region;
            if (data && k_ < n_) c.value = u.function(), c.kind = u.field_kind();
            if (data && k_ > 0) c.codifferential_value = delta.function(), c.codifferential_kind = delta.field_kind();
            natural.push_back(std::move(c));
        }
    }
    V_ = V0_;
    if (!essential.empty()) V_ = V_->with_essential(essential);
    if (!natural.empty()) V_ = V_->with_natural(natural);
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

    w_ = std::make_unique<declib::Form>(inner_product_weights(V0_));
    if (V_low_) {
        w_low_ = std::make_unique<declib::Form>(inner_product_weights(V_low_));
        p_low_ = std::make_unique<declib::Form>(V_low_->zeros());
        p_low_->fill(1);
        for (const auto& c : essential) {
            IS is = V_low_->boundary_indices(c.region);
            check(VecISSet(p_low_->global_vec(), is, 0), "VecISSet");
            check(ISDestroy(&is), "ISDestroy");
        }
    }
    if (V_high_) w_high_ = std::make_unique<declib::Form>(inner_product_weights(V_high_));
    for (const declib::Form* w : {w_.get(), w_low_.get(), w_high_.get()}) {
        if (!w) continue;
        PetscReal lo;
        check(VecMin(w->global_vec(), nullptr, &lo), "VecMin");
        if (!(lo > 0))
            throw Error("hodge-laplacian: the inner-product weights of " + declib::to_string(w->space().type()) +
                        " are not positive (min " + std::to_string(lo) + ")");
    }

    source_ = std::make_unique<declib::Form>(data ? V0_->from_function(u.laplacian().function(), u.field_kind())
                                                  : V0_->zeros());
    solution_ = std::make_unique<declib::Form>(data ? V0_->from_function(u.function(), u.field_kind()) : V0_->zeros());

    // Harmonic forms: the constant forms dx^A, orthogonal in the diagonal inner product.
    for (unsigned A : harmonic_masks(solve_boundary_, k_)) {
        const ManufacturedForm c = constant_form(n_, A, ctx_->origin());
        declib::Form h = V0_->from_function(c.function(), c.field_kind());
        for (const auto& q : harmonic_) h.axpy(-weighted_dot(*w_, q, h), q);
        h.scale(1 / std::sqrt(weighted_dot(*w_, h, h)));
        harmonic_.push_back(std::move(h));
    }
}

HodgeProblem::~HodgeProblem() = default;

declib::NullSpace HodgeProblem::harmonic_null_space() const
{
    std::vector<const declib::Form*> v;
    for (const auto& h : harmonic_) v.push_back(&h);
    return declib::NullSpace::from_forms(v);
}

void HodgeProblem::fix_harmonic_part(declib::Form& x) const
{
    for (const auto& h : harmonic_) x.axpy(-(weighted_dot(*w_, h, x) - weighted_dot(*w_, h, *solution_)), h);
}

declib::Form HodgeProblem::codifferential_of(const declib::Form& x) const
{
    if (!V_low_) throw Error("hodge-laplacian: a 0-form has no codifferential");
    const auto u = declib::Expr::argument(V_, "u");
    const auto t = declib::hodge_laplacian_terms(u);
    declib::Form s = (*declib::ComposedOperator::create(t.codifferential, {u}, "delta u"))(x);
    check(VecPointwiseMult(s.global_vec(), s.global_vec(), p_low_->global_vec()), "VecPointwiseMult");
    declib::set_essential_values(*V_sigma_, s);
    return s;
}

declib::Form HodgeProblem::derivative_of(const declib::Form& x) const
{
    if (!V_high_) throw Error("hodge-laplacian: an n-form has no exterior derivative");
    declib::Form u = V_->zeros();
    check(VecCopy(x.global_vec(), u.global_vec()), "VecCopy");
    declib::set_natural_values(*V_, u);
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
    const declib::OpPtr W = weight_operator(U, *w_);
    if (op == HodgePrimalOperator::DecLib) return W * declib::hodge_laplacian(U);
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
    const declib::OpPtr W = weight_operator(V_, *w_);
    const auto G = declib::ComposedOperator::create((*W)(declib::hodge_laplacian(u)), {u}, "W L u");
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
    const declib::OpPtr W = weight_operator(X->component(1), *w_);
    const declib::OpPtr D = declib::ExteriorDerivative::create(S);
    const declib::OpPtr A00 = weight_operator(S, *w_low_, -1);
    const declib::OpPtr A10 = W * D;
    const declib::OpPtr A01 = declib::transpose(D) * W;
    declib::OpPtr A11;
    if (V_high_) {
        const declib::OpPtr Du = declib::ExteriorDerivative::create(X->component(1));
        A11 = declib::transpose(Du) * weight_operator(V_high_, *w_high_) * Du;
    }
    return declib::MultiOperator::create({{A00, A01}, {A10, A11}}, X);
}

declib::ComposedPtr HodgeProblem::mixed_affine_operator() const
{
    const auto X = mixed_space();
    const auto s = declib::Expr::argument(X->component(0), "sigma");
    const auto u = declib::Expr::argument(X->component(1), "u");
    const auto t = declib::hodge_laplacian_terms(u);
    const declib::OpPtr W = weight_operator(V_, *w_);
    const declib::OpPtr W0 = weight_operator(V_low_, *w_low_);
    const declib::OpPtr D = declib::ExteriorDerivative::create(X->component(0));
    // -W_{k-1} sigma + W_{k-1} delta u  and  W_k d sigma + W_k delta d u, with the data of *u and *du in the
    // codifferentials; the solver writes the data of sigma and u themselves.
    declib::Expr row0 = (*weight_operator(V_low_, *w_low_, -1))(s) + (*W0)(t.codifferential);
    declib::Expr row1 = (*W)((*D)(s));
    if (t.codifferential_of_derivative) row1 = row1 + (*W)(t.codifferential_of_derivative);
    return declib::ComposedOperator::create({row0, row1}, {s, u}, "mixed W L");
}

declib::MultiOpPtr HodgeProblem::mixed_mass() const
{
    const auto X = mixed_space(true);
    return declib::MultiOperator::create({{nullptr, nullptr}, {nullptr, weight_operator(X->component(1), *w_)}}, X, X);
}

} // namespace gemina
