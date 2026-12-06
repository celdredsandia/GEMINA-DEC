#include "gemina/functionals/maxwell.hpp"

#include <algorithm>
#include <cmath>
#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

MaxwellHamiltonian::MaxwellHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "epsilon", "mu"});
    if (ctx_->dim() != 3)
        throw ConfigError(block.path(), "maxwell needs dim 3, the mesh has dim " + std::to_string(ctx_->dim()));
    eps_ = read_coefficient(block, "epsilon");
    mu_ = read_coefficient(block, "mu");
}

MaxwellHamiltonian::~MaxwellHamiltonian() = default;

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
    }
    pairD_ = declib::TopologicalPairing::create(vars.space("D"));
    pairB_ = declib::TopologicalPairing::create(vars.space("B"));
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

Real MaxwellHamiltonian::value(const State& x) const
{
    electric(x, *E_);
    magnetic(x, *H_);
    return 0.5 * PetscRealPart((*pairD_)(x[iD_], *E_)) + 0.5 * PetscRealPart((*pairB_)(x[iB_], *H_));
}

void MaxwellHamiltonian::gradient(const State& x, Gradient& g) const
{
    g.fill(0);
    electric(x, g[iD_]);
    magnetic(x, g[iB_]);
}

void MaxwellHamiltonian::partial_gradient(const State& x, const std::vector<std::size_t>& vars, Gradient& g) const
{
    for (std::size_t v : vars) {
        if (v == iD_) electric(x, g[iD_]);
        else if (v == iB_) magnetic(x, g[iB_]);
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
}

bool MaxwellHamiltonian::discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const
{
    if (var != iD_ && var != iB_) return false;
    const bool electric_field = var == iD_;
    // The exact solutions are for uniform media: in an inhomogeneous one they only start the run.
    if (t > 0 && (eps_.profile || mu_.profile)) return false;
    InitialCondition::VectorFunction f;
    if (!ic.vector_field(electric_field ? "E" : "H", t, f)) {
        if (t > 0) return false;
        throw ConfigError("initial-conditions",
                          std::string("maxwell needs the field '") + (electric_field ? "E" : "H") +
                              "' from the initial condition");
    }
    const Coefficient& c = electric_field ? eps_ : mu_;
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
