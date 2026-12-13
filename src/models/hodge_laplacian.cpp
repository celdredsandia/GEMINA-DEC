#include "gemina/models/hodge_laplacian.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

#include <declib/operators/derived.hpp>
#include <declib/operators/essential.hpp>
#include <declib/operators/hodge_star.hpp>
#include <declib/operators/pairing.hpp>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/ic/initial_condition.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("hodge-laplacian: PETSc error in ") + what);
}

// The eigenvalues of -d^2/dx^2 on one axis, lowest first, at least @p count of them.
std::vector<Real> axis_spectrum(bool periodic, BoundaryType low, BoundaryType high, Real length, std::size_t count)
{
    std::vector<Real> v;
    const Real pi = std::numbers::pi;
    for (std::size_t m = 0; v.size() < count; ++m) {
        const Real mm = static_cast<Real>(m);
        if (periodic) {
            const Real k = 2 * pi * mm / length;
            v.push_back(k * k);
            if (m > 0) v.push_back(k * k);
        } else if (low == BoundaryType::Essential && high == BoundaryType::Essential) {
            const Real k = pi * (mm + 1) / length;
            v.push_back(k * k);
        } else if (low == BoundaryType::Natural && high == BoundaryType::Natural) {
            const Real k = pi * mm / length;
            v.push_back(k * k);
        } else {
            const Real k = pi * (mm + 0.5) / length;
            v.push_back(k * k);
        }
    }
    return v;
}

} // namespace

HodgeLaplacian::HodgeLaplacian(std::shared_ptr<const DecContext> ctx, const Config& model)
    : ctx_(std::move(ctx)), vars_(ctx_), path_(model.path())
{
    model.expect_keys({"type", "variables", "source"});
    ctx_->check_boundary_types({BoundaryType::Essential, BoundaryType::Natural}, "hodge-laplacian");

    declib::FormType type{0, declib::Orientation::Straight, declib::Bundle::scalar()};
    if (model.has("variables")) {
        const Config vs = model.child("variables");
        if (!vs.is_map()) throw ConfigError(vs.path(), "expected {u: {degree, orientation}}");
        vs.expect_keys({"u"});
        const Config u = vs.child("u");
        u.expect_keys({"degree", "orientation"});
        const int k = u.get<int>("degree", 0);
        if (k != 0) throw ConfigError(u.child("degree").path(), "hodge-laplacian takes 0-forms (degree 0)");
        const auto o = u.get<std::string>("orientation", "straight");
        if (o == "twisted") type.orientation = declib::Orientation::Twisted;
        else if (o != "straight") throw ConfigError(u.child("orientation").path(), "must be straight or twisted");
    }
    vars_.add({"u", type, Role::Active, "", ""}, path_ + ".variables");

    primal_host_ = ctx_->space(type)->cells().complex == declib::Complex::Primal;
    for (int a = 0; a < ctx_->dim(); ++a)
        for (int side = 0; side < 2; ++side) {
            const BoundaryType b = ctx_->boundary(a, side);
            if (b == BoundaryType::Periodic) continue;
            const auto segs = ctx_->segments(a, side);
            const std::string where = segs.empty() ? "mesh.boundaries" : segs.front()->path;
            if (b == BoundaryType::Mixed)
                throw ConfigError(where, "hodge-laplacian takes one boundary type per face (essential or natural)");
            if (b == BoundaryType::Essential) has_essential_ = true;
            if (b == BoundaryType::Natural && !primal_host_)
                throw ConfigError(where, "a 0-form hosted on the dual complex takes essential faces only; use a straight "
                                         "0-form with mesh.grid_mapping: straight-on-primal for natural faces");
        }
    has_essential_dofs_ = has_essential_ && primal_host_;

    source_ = model.child_or_empty("source");
    if (!source_.is_null()) {
        bool ok = false;
        try {
            const auto s = source_.as<std::string>();
            ok = s == "none" || s == "manufactured";
            if (!ok) (void)source_.as<Real>(), ok = true;
        } catch (const std::exception&) {
            ok = false;
        }
        if (!ok) throw ConfigError(source_.path(), "must be none, manufactured or a number");
    }
}

HodgeLaplacian::~HodgeLaplacian() = default;

void HodgeLaplacian::build(const InitialCondition* ic) const
{
    lin_point_.reset();
    const auto V0 = vars_.space("u");
    InitialCondition::ScalarFunction u;
    InitialCondition::VectorFunction grad;
    const bool data = ic && ic->has_exact_solution() && ic->scalar_at("u", 0, u);
    const bool flux = data && ic->vector_field("grad_u", 0, grad);

    std::vector<declib::EssentialCondition> essential;
    std::vector<declib::NaturalCondition> natural;
    for (const auto& r : ctx_->regions(BoundaryType::Essential)) {
        if (primal_host_) {
            declib::EssentialCondition c;
            c.region = r;
            if (data) c.value = [u](std::span<const Real> x, std::span<Scalar> v) { v[0] = u(x); };
            essential.push_back(std::move(c));
        } else {
            // A dual-hosted 0-form: its value on the extended dual boundary cells.
            declib::NaturalCondition c;
            c.region = r;
            if (data) c.value = [u](std::span<const Real> x, std::span<Scalar> v) { v[0] = u(x); };
            natural.push_back(std::move(c));
        }
    }
    for (const auto& r : ctx_->regions(BoundaryType::Natural)) {
        declib::NaturalCondition c;
        c.region = r;
        if (flux) {
            // tr *du, the (n-1)-form i_{grad u} vol.
            c.star_derivative_value = [grad](std::span<const Real> x, std::span<Scalar> v) { grad(x, v); };
            c.star_derivative_kind = declib::FieldKind::NMinusOneForm;
        }
        natural.push_back(std::move(c));
    }
    V_ = V0;
    if (!essential.empty()) V_ = V_->with_essential(std::move(essential));
    if (!natural.empty()) V_ = V_->with_natural(std::move(natural));
    X_ = declib::MultiFormSpace::create({V_}, {"u"});

    // The weights of the inner product: the pairing signs times the diagonal star.
    {
        const auto star = declib::HodgeStar::create(V0, declib::HodgeScheme::Diagonal);
        declib::Form ones = V0->zeros();
        ones.fill(1);
        declib::Form m = (*star)(ones);
        Vec signs = declib::TopologicalPairing::signs(*V0);
        w_ = std::make_unique<declib::Form>(V_->zeros());
        check(VecPointwiseMult(w_->global_vec(), signs, m.global_vec()), "VecPointwiseMult");
        check(VecDestroy(&signs), "VecDestroy");
        PetscReal wmax;
        check(VecMax(w_->global_vec(), nullptr, &wmax), "VecMax");
        flip_ = wmax < 0;
        if (flip_) w_->scale(-1);
    }
    W_ = declib::diagonal(w_->copy());

    // The source.
    f_ = std::make_unique<declib::Form>(V_->zeros());
    if (!source_.is_null()) {
        const auto s = source_.as<std::string>();
        if (s == "manufactured") {
            InitialCondition::ScalarFunction fs;
            if (!ic || !ic->scalar_at("source", 0, fs))
                throw ConfigError(source_.path(), "manufactured: the initial condition has no scalar 'source' "
                                                  "(use hodge-manufactured)");
            declib::Form g = V_->from_function([fs](std::span<const Real> x, std::span<Scalar> v) { v[0] = fs(x); });
            check(VecCopy(g.global_vec(), f_->global_vec()), "VecCopy");
        } else if (s != "none") {
            f_->fill(source_.as<Real>());
        }
    }

    // The mask of the free values: zero on the essential dofs.
    declib::Form mask = V_->zeros();
    mask.fill(1);
    if (has_essential_dofs_)
        for (const auto& r : ctx_->regions(BoundaryType::Essential)) {
            IS is = V_->boundary_indices(r);
            check(VecISSet(mask.global_vec(), is, 0), "VecISSet");
            check(ISDestroy(&is), "ISDestroy");
        }
    const declib::OpPtr M = declib::diagonal(std::move(mask));

    const auto ue = declib::Expr::argument(V_, "u");
    const declib::Expr Lu = declib::hodge_laplacian(ue);
    tendency_ = declib::ComposedOperator::create({(*M)(declib::Expr::constant(f_->copy(), "f") - Lu)}, {ue},
                                                 "hodge-laplacian tendency");
    stiffness_affine_ = declib::ComposedOperator::create({(*W_)(Lu)}, {ue}, "W L u");
    L_ = declib::hodge_laplacian(V_);
}

declib::MultiForm HodgeLaplacian::with_data(const State& x) const
{
    declib::MultiForm y = X_->zeros();
    check(VecCopy(x.global_vec(), y.global_vec()), "VecCopy");
    if (!primal_host_) declib::set_natural_values(*V_, y[0]);
    return y;
}

void HodgeLaplacian::initialize(const InitialCondition& ic, State& x) const
{
    build(&ic);
    x.fill(0);
    InitialCondition::ScalarFunction u;
    if (ic.scalar_at("u", 0, u)) {
        declib::Form g = V_->from_function([u](std::span<const Real> p, std::span<Scalar> v) { v[0] = u(p); });
        check(VecCopy(g.global_vec(), x[0].global_vec()), "VecCopy");
    }
    constrain(0, x);
}

bool HodgeLaplacian::exact_state(const InitialCondition& ic, Real t, State& x) const
{
    // The manufactured u is steady: the solution of L u = f and of the heat flow it starts.
    if (source_.is_null() || source_.as<std::string>() != "manufactured" || !ic.has_exact_solution()) return false;
    InitialCondition::ScalarFunction u;
    if (!ic.scalar_at("u", t, u)) return false;
    declib::Form g = vars_.space("u")->from_function([u](std::span<const Real> p, std::span<Scalar> v) { v[0] = u(p); });
    check(VecCopy(g.global_vec(), x[0].global_vec()), "VecCopy");
    return true;
}

void HodgeLaplacian::rhs(Real t, const State& x, State& xdot) const
{
    (void)t;
    const declib::MultiForm y = with_data(x);
    tendency_->apply(y, xdot);
}

void HodgeLaplacian::constrain(Real t, State& x) const
{
    (void)t;
    if (has_essential_dofs_) declib::set_essential_values(*V_, x[0]);
}

Real HodgeLaplacian::max_wavespeed(Real t, const State& x) const
{
    (void)t, (void)x;
    return 0;
}

void HodgeLaplacian::statistics(Real t, const State& x, StatsRow& row) const
{
    (void)t;
    PetscReal lo, hi;
    check(VecMin(x[0].global_vec(), nullptr, &lo), "VecMin");
    check(VecMax(x[0].global_vec(), nullptr, &hi), "VecMax");
    declib::Form wu = x[0].copy();
    check(VecPointwiseMult(wu.global_vec(), wu.global_vec(), w_->global_vec()), "VecPointwiseMult");
    PetscScalar s;
    check(VecDot(wu.global_vec(), x[0].global_vec(), &s), "VecDot");
    row.add("u_min", lo);
    row.add("u_max", hi);
    row.add("u_norm", std::sqrt(std::max<Real>(0, PetscRealPart(s))));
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
    if (has_essential_) return {};
    return declib::NullSpace::constants(vars_.state_space(), 0);
}

std::shared_ptr<declib::LinearProblem> HodgeLaplacian::steady_problem(Real t) const
{
    (void)t;
    declib::Form b = (*W_)(*f_);
    auto problem = declib::LinearProblem::create(stiffness_affine_, b);
    if (!has_essential_) {
        const auto kernel = declib::NullSpace::constants(V_);
        problem->set_null_space(kernel, kernel);
    }
    return problem;
}

declib::MultiOpPtr HodgeLaplacian::stiffness(Real t) const
{
    (void)t;
    return declib::MultiOperator::from(W_ * L_);
}

declib::MultiOpPtr HodgeLaplacian::mass(Real t) const
{
    (void)t;
    return declib::MultiOperator::from(W_);
}

std::vector<Real> HodgeLaplacian::exact_eigenvalues(std::size_t count) const
{
    if (ctx_->mapped() || count == 0) return {};
    std::vector<Real> sums{0};
    for (int a = 0; a < ctx_->dim(); ++a) {
        const auto ia = static_cast<std::size_t>(a);
        const auto axis = axis_spectrum(ctx_->periodic()[ia], ctx_->boundary(a, 0), ctx_->boundary(a, 1),
                                        ctx_->lengths()[ia], count);
        std::vector<Real> next;
        for (Real s : sums)
            for (std::size_t m = 0; m < count && m < axis.size(); ++m) next.push_back(s + axis[m]);
        std::sort(next.begin(), next.end());
        next.resize(std::min(next.size(), count));
        sums = std::move(next);
    }
    return sums;
}

} // namespace gemina
