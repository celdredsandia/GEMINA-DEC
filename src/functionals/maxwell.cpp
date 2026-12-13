#include "gemina/functionals/maxwell.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mpi.h>
#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

MaxwellHamiltonian::MaxwellHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "epsilon", "mu", "internal_energy"});
    if (ctx_->dim() != 3)
        throw ConfigError(block.path(), "maxwell needs dim 3, the mesh has dim " + std::to_string(ctx_->dim()));
    eps_ = read_coefficient(block, "epsilon");
    mu_ = read_coefficient(block, "mu");
    if (block.has("internal_energy")) {
        const Config u = block.child("internal_energy");
        if (!u.is_map() && !u.is_null()) throw ConfigError(u.path(), "expected a block");
        u.expect_keys({"heat_capacity", "reference_temperature"});
        thermal_ = true;
        heat_capacity_ = u.get<Real>("heat_capacity", 1.0);
        T0_ = u.get<Real>("reference_temperature", 1.0);
        if (!(heat_capacity_ > 0)) throw ConfigError(u.path() + ".heat_capacity", "must be positive");
        if (!(T0_ > 0)) throw ConfigError(u.path() + ".reference_temperature", "must be positive");
    }
}

MaxwellHamiltonian::~MaxwellHamiltonian()
{
    if (s_sign_) VecDestroy(&s_sign_);
}

std::vector<std::string> MaxwellHamiltonian::required_variables() const
{
    if (thermal_) return {"D", "B", "s"};
    return {"D", "B"};
}

std::vector<StateVariable> MaxwellHamiltonian::variables() const
{
    if (!thermal_) return {};
    StateVariable s{"s", declib::FormType{3, declib::Orientation::Twisted, declib::Bundle::scalar()}, Role::Active, "T",
                    ""};
    return {s};
}

MaxwellHamiltonian::Coefficient MaxwellHamiltonian::read_coefficient(const Config& block, const std::string& key) const
{
    Coefficient c;
    if (!block.has(key)) return c;
    const Config v = block.child(key);
    if (v.is_map()) {
        c.profile = make_scalar_field(v, *ctx_);
    } else {
        c.value = v.as<Real>();
        if (!(c.value > 0)) throw ConfigError(v.path(), "must be positive");
    }
    return c;
}

std::shared_ptr<const declib::Material> MaxwellHamiltonian::material(const Coefficient& c) const
{
    const auto& geom = ctx_->manifold().geometry_ptr();
    if (!c.profile) return declib::Material::constant(geom, c.value);
    const ScalarField* f = c.profile.get();
    return declib::Material::from_function(geom, [f](std::span<const Real> x, std::span<Real> v) { v[0] = (*f)(x); });
}

void MaxwellHamiltonian::bind(const VariableSet& vars)
{
    iD_ = vars.index("D");
    iB_ = vars.index("B");
    auto eps = material(eps_);
    auto mu = material(mu_);
    starE_ = declib::HodgeStar::create(vars.space("D"), declib::HodgeScheme::Diagonal, eps->reciprocal());
    starH_ = declib::HodgeStar::create(vars.space("B"), declib::HodgeScheme::Diagonal, mu->reciprocal());

    std::vector<declib::BoundaryRegion> walls;
    for (int a = 0; a < 3; ++a)
        if (!ctx_->periodic()[a]) {
            for (int side = 0; side < 2; ++side)
                if (ctx_->boundary(a, side) != BoundaryType::SlipWall)
                    throw ConfigError("mesh.boundaries." + DecContext::face_name(a, side),
                                      "Maxwell supports only slip-wall (perfectly conducting) boundaries, not " +
                                          to_string(ctx_->boundary(a, side)));
            walls.push_back(declib::BoundaryRegion::face(a, declib::Side::Low));
            walls.push_back(declib::BoundaryRegion::face(a, declib::Side::High));
        }
    if (!walls.empty()) {
        try {
            projection_ = declib::boundary_projection(vars.dual_space("D"), walls);
        } catch (const declib::Error& e) {
            throw ConfigError(path_, "perfectly conducting walls need mesh.grid_mapping: straight-on-primal (" +
                                         std::string(e.what()) + ")");
        }
    }
    if (projection_) {
        // D (on the dual faces of the primal edges) and E (on the primal edges)
        // share their dof layout with the Yee mapping, so one mask zeroes both.
        const auto& sD = *vars.space("D");
        const auto& sE = *vars.dual_space("D");
        if (sD.global_size() != sE.global_size() || sD.local_size() != sE.local_size())
            throw ConfigError(path_, "perfectly conducting walls need D and E to share their layout (straight-on-primal)");
        declib::Form ones = vars.dual_space("D")->zeros();
        ones.fill(1);
        wall_mask_ = std::make_unique<declib::Form>(vars.dual_space("D")->zeros());
        projection_->apply(ones, *wall_mask_);
        declib::Form mD = vars.space("D")->zeros();
        PetscCallAbort(PETSC_COMM_WORLD, VecCopy(wall_mask_->global_vec(), mD.global_vec()));
        wall_mask_D_ = declib::diagonal(std::move(mD));
    }
    pairD_ = declib::TopologicalPairing::create(vars.space("D"));
    pairB_ = declib::TopologicalPairing::create(vars.space("B"));
    if (thermal_) {
        is_ = vars.index("s");
        const auto& space = vars.space("s");
        volume_ = std::make_unique<declib::Form>(
            space->from_function([](std::span<const Real>, std::span<Scalar> v) { v[0] = 1; }));
        s_sign_ = declib::TopologicalPairing::signs(*space);
        abs_volume_ = std::make_unique<declib::Form>(declib::valuewise::abs(*volume_));
        inv_cV_ = std::make_unique<declib::Form>(declib::valuewise::divide(1.0 / heat_capacity_, *volume_));
    }
    E_ = std::make_unique<declib::Form>(vars.dual_space("D")->zeros());
    H_ = std::make_unique<declib::Form>(vars.dual_space("B")->zeros());

    // Fastest light speed 1 / sqrt(eps mu), bounded by the smallest coefficients.
    auto min_of = [this](const Coefficient& c, const std::shared_ptr<const declib::Material>& m) {
        if (!c.profile) return c.value;
        declib::Form cells = m->cell_values(ctx_->manifold());
        PetscReal v = 0;
        PetscCallAbort(PETSC_COMM_WORLD, VecMin(cells.global_vec(), nullptr, &v));
        return static_cast<Real>(v);
    };
    speed_ = 1.0 / std::sqrt(min_of(eps_, eps) * min_of(mu_, mu));
}

void MaxwellHamiltonian::electric(const State& x, declib::Form& E) const
{
    starE_->apply(x[iD_], E);
    if (projection_) {
        declib::Form tmp = E.copy();
        projection_->apply(tmp, E);
    }
}

void MaxwellHamiltonian::constrain(declib::MultiForm& v, const std::vector<std::size_t>& vars) const
{
    if (!wall_mask_) return;
    for (const std::size_t i : vars)
        if (i == iD_) {
            Vec x = v[iD_].global_vec();
            PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(x, wall_mask_->global_vec(), x));
        }
}

void MaxwellHamiltonian::magnetic(const State& x, declib::Form& H) const { starH_->apply(x[iB_], H); }

Real MaxwellHamiltonian::internal(const State& x, declib::Form* g, Real* min_T, Real* max_T) const
{
    // U = sum |V_i| u(s_i / V_i) with u = c T0 exp(s / c); dU/ds_i = sign(V_i) T_i, and the
    // gradient in the pairing is that times the pairing sign.
    const PetscScalar *s = nullptr, *V = nullptr, *sg = nullptr;
    PetscScalar* out = nullptr;
    PetscInt n = 0;
    PetscCallAbort(PETSC_COMM_WORLD, VecGetLocalSize(x[is_].global_vec(), &n));
    PetscCallAbort(PETSC_COMM_WORLD, VecGetArrayRead(x[is_].global_vec(), &s));
    PetscCallAbort(PETSC_COMM_WORLD, VecGetArrayRead(volume_->global_vec(), &V));
    PetscCallAbort(PETSC_COMM_WORLD, VecGetArrayRead(s_sign_, &sg));
    if (g) PetscCallAbort(PETSC_COMM_WORLD, VecGetArray(g->global_vec(), &out));
    Real U = 0, lo = std::numeric_limits<Real>::max(), hi = std::numeric_limits<Real>::lowest();
    for (PetscInt i = 0; i < n; ++i) {
        const Real v = PetscRealPart(V[i]);
        const Real T = T0_ * std::exp(PetscRealPart(s[i]) / v / heat_capacity_);
        U += std::abs(v) * heat_capacity_ * T;
        lo = std::min(lo, T);
        hi = std::max(hi, T);
        if (out) out[i] = PetscRealPart(sg[i]) * (v < 0 ? -T : T);
    }
    if (g) PetscCallAbort(PETSC_COMM_WORLD, VecRestoreArray(g->global_vec(), &out));
    PetscCallAbort(PETSC_COMM_WORLD, VecRestoreArrayRead(s_sign_, &sg));
    PetscCallAbort(PETSC_COMM_WORLD, VecRestoreArrayRead(volume_->global_vec(), &V));
    PetscCallAbort(PETSC_COMM_WORLD, VecRestoreArrayRead(x[is_].global_vec(), &s));
    Real sum = 0;
    MPI_Allreduce(&U, &sum, 1, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD);
    if (min_T) MPI_Allreduce(&lo, min_T, 1, MPIU_REAL, MPI_MIN, PETSC_COMM_WORLD);
    if (max_T) MPI_Allreduce(&hi, max_T, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
    return sum;
}

Real MaxwellHamiltonian::value(const State& x) const
{
    electric(x, *E_);
    magnetic(x, *H_);
    Real H = 0.5 * PetscRealPart((*pairD_)(x[iD_], *E_)) + 0.5 * PetscRealPart((*pairB_)(x[iB_], *H_));
    if (thermal_) H += internal(x, nullptr);
    return H;
}

std::optional<declib::ScalarExpr> MaxwellHamiltonian::expression(const StateExprs& x) const
{
    namespace vw = declib::valuewise;
    const declib::Expr& D = x.at(iD_);
    const declib::Expr& B = x.at(iB_);
    declib::Expr E = (*starE_)(D);
    if (projection_) E = (*projection_)(E);
    declib::ScalarExpr H = 0.5 * declib::pair(D, E) + 0.5 * declib::pair(B, (*starH_)(B));
    if (thermal_) {
        // U = c T0 sum_i |V_i| exp(s_i / (c V_i)), one fused value-wise chain.
        const declib::Expr u = vw::multiply(declib::Expr::constant(abs_volume_->copy(), "|V|"),
                                            vw::exp(vw::multiply(declib::Expr::constant(inv_cV_->copy(), "1/(cV)"),
                                                                 x.at(is_))));
        H = H + (heat_capacity_ * T0_) * declib::sum_of(u);
    }
    return H;
}

std::vector<declib::Expr> MaxwellHamiltonian::constraint_expression(const StateExprs& v,
                                                                    const std::vector<std::size_t>& vars) const
{
    if (!wall_mask_D_) return {};
    StateExprs out = v;
    for (const std::size_t i : vars)
        if (i == iD_) out[i] = (*wall_mask_D_)(v[i]);
    return out;
}

void MaxwellHamiltonian::gradient(const State& x, Gradient& g) const
{
    g.fill(0);
    electric(x, g[iD_]);
    magnetic(x, g[iB_]);
    if (thermal_) internal(x, &g[is_]);
}

void MaxwellHamiltonian::partial_gradient(const State& x, const std::vector<std::size_t>& vars, Gradient& g) const
{
    for (std::size_t v : vars) {
        if (v == iD_) electric(x, g[iD_]);
        else if (v == iB_) magnetic(x, g[iB_]);
        else if (thermal_ && v == is_) internal(x, &g[is_]);
    }
}

bool MaxwellHamiltonian::separable(const std::vector<std::size_t>& group) const
{
    return group.size() == 1 && (group[0] == iD_ || group[0] == iB_);
}

Real MaxwellHamiltonian::max_wavespeed(const State&) const { return speed_; }

void MaxwellHamiltonian::statistics(const State& x, StatsRow& row) const
{
    electric(x, *E_);
    magnetic(x, *H_);
    row.add("electric_energy", 0.5 * PetscRealPart((*pairD_)(x[iD_], *E_)));
    row.add("magnetic_energy", 0.5 * PetscRealPart((*pairB_)(x[iB_], *H_)));
    if (thermal_) {
        Real lo = 0, hi = 0;
        row.add("internal_energy", internal(x, nullptr, &lo, &hi));
        row.add("min_T", lo);
        row.add("max_T", hi);
    }
}

bool MaxwellHamiltonian::discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const
{
    if (thermal_ && var == is_) {
        if (t > 0) return false;
        // s = c ln(T / T0) per unit volume, integrated over the dual cells; T0 without an initial T.
        const ScalarField* T = ic.scalar("T");
        if (!T) {
            out.fill(0);
            return true;
        }
        const Real c = heat_capacity_, T0 = T0_;
        declib::Form g = out.space().from_function([T, c, T0](std::span<const Real> x, std::span<Scalar> v) {
            const Real Tx = (*T)(x);
            if (!(Tx > 0)) throw ConfigError("initial-conditions", "the initial temperature T must be positive");
            v[0] = c * std::log(Tx / T0);
        });
        out.fill(0).axpy(1, g);
        return true;
    }
    if (var != iD_ && var != iB_) return false;
    const bool electric_field = var == iD_;
    // Most exact solutions are for uniform media: in an inhomogeneous one they only start the run.
    if (t > 0 && (eps_.profile || mu_.profile) && !ic.exact_in_medium()) return false;
    if (electric_field) {
        // An electrostatic potential phi: E = -d phi on the primal edges (exactly curl-free), D = star_eps E.
        InitialCondition::ScalarFunction phi;
        if (ic.scalar_at("phi", t, phi)) {
            auto vertices = ctx_->space(declib::FormType{0, declib::Orientation::Straight, declib::Bundle::scalar()});
            declib::Form p = vertices->from_function([&phi](std::span<const Real> x, std::span<Scalar> v) { v[0] = phi(x); });
            auto d0 = declib::ExteriorDerivative::create(vertices);
            declib::Form E = d0->range()->zeros();
            d0->apply(p, E);
            E.scale(-1);
            auto star = declib::HodgeStar::create(d0->range(), declib::HodgeScheme::Diagonal, material(eps_));
            declib::Form D = star->range()->zeros();
            star->apply(E, D);
            if (D.space().global_size() != out.space().global_size() || D.space().local_size() != out.space().local_size())
                throw ConfigError("initial-conditions", "an electrostatic potential needs mesh.grid_mapping: straight-on-primal");
            PetscCallAbort(PETSC_COMM_WORLD, VecCopy(D.global_vec(), out.global_vec()));
            return true;
        }
    }
    InitialCondition::VectorFunction f;
    if (!ic.vector_field(electric_field ? "E" : "H", t, f)) {
        if (t > 0) return false;
        throw ConfigError("initial-conditions",
                          std::string("maxwell needs the field '") + (electric_field ? "E" : "H") +
                              "' from the initial condition");
    }
    const Coefficient& c = electric_field ? eps_ : mu_;
    if (c.profile) {
        // In a varying medium D = star_eps E and B = star_mu H with the intensity taken as line integrals on
        // the (primal or dual) edges: then E = star_eps^-1 D returns exactly those integrals. The flux
        // integral of eps E over a face that straddles a jump in eps would sample eps at the jump and
        // spoil the convergence near material interfaces (an O(1) error in one row of cells).
        const auto& star = electric_field ? starE_ : starH_;
        declib::Form w = star->range()->from_vector_field(f, declib::FieldKind::OneForm);
        auto forward = declib::HodgeStar::create(star->range(), declib::HodgeScheme::Diagonal, material(c));
        forward->apply(w, out);
        return true;
    }
    declib::Form g = out.space().from_vector_field(
        [&f, &c](std::span<const Real> x, std::span<Scalar> v) {
            f(x, v);
            const Real w = c(x);
            for (auto& vi : v) vi *= w;
        },
        declib::FieldKind::NMinusOneForm);
    out.fill(0).axpy(1, g);
    return true;
}

} // namespace gemina
