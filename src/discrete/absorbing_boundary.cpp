#include "gemina/discrete/absorbing_boundary.hpp"

#include <array>
#include <cmath>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/sampled_material.hpp"
#include "gemina/functionals/maxwell.hpp"

namespace gemina {

namespace {

declib::BoundaryRegion face(const BoundarySegment& s)
{
    return declib::BoundaryRegion::face(s.axis, s.side == 0 ? declib::Side::Low : declib::Side::High);
}

/// The signs of the duality pairing of @p space, as a diagonal operator on it.
declib::OpPtr pairing_signs(const declib::SpacePtr& space)
{
    declib::Form signs = space->zeros();
    Vec s = declib::TopologicalPairing::signs(*space);
    PetscCallAbort(PETSC_COMM_WORLD, VecCopy(s, signs.global_vec()));
    PetscCallAbort(PETSC_COMM_WORLD, VecDestroy(&s));
    return declib::diagonal(std::move(signs));
}

/// The mean of @p f along each edge, weighted by the squares of the components of its tangent.
declib::Form edge_means(const declib::SpacePtr& edges, const std::function<Real(std::span<const Real>)>& f)
{
    namespace vw = declib::valuewise;
    declib::Form top = edges->zeros(), bottom = edges->zeros();
    for (int a = 0; a < 3; ++a) {
        const auto along = [a](std::span<const Real>, std::span<Scalar> v) {
            v[0] = v[1] = v[2] = 0;
            v[a] = 1;
        };
        const auto weighted = [a, &f](std::span<const Real> x, std::span<Scalar> v) {
            v[0] = v[1] = v[2] = 0;
            v[a] = f(x);
        };
        const declib::Form t = edges->from_vector_field(along, declib::FieldKind::OneForm);
        top.axpy(1, vw::multiply(t, edges->from_vector_field(weighted, declib::FieldKind::OneForm)));
        bottom.axpy(1, vw::multiply(t, t));
    }
    return vw::divide(top, bottom);
}

} // namespace

AbsorbingBoundary::AbsorbingBoundary(std::shared_ptr<const DecContext> ctx, const declib::SpacePtr& flux, const MaxwellHamiltonian& H)
    : ctx_(std::move(ctx)), H_(&H), star_(H.stars().electric), flux_(flux), edges_(H.electric_star()->range())
{
    for (const auto& s : ctx_->boundary_segments()) {
        if (ctx_->boundary(s.axis, s.side) == BoundaryType::Mixed || (s.type == BoundaryType::Inflow && ctx_->segments(s.axis, s.side).size() > 1))
            throw ConfigError(s.path, "Maxwell's equations need one boundary type and state for all of a face");
    }
    ctx_->check_inflow_grid("maxwell");
    to_flux_ = pairing_signs(flux_) * declib::layout_identity(edges_, flux_);

    try {
        const auto trace = declib::Trace::create(edges_);
        const auto star = declib::BoundaryHodgeStar::create(trace->range(), star_);
        // The star is the mass matrix times the signs of the pairing on the boundary.
        const declib::OpPtr mass = pairing_signs(trace->range()) * declib::layout_identity(star->range(), trace->range()) * star;
        K_ = declib::transpose(trace) * mass * trace;
    } catch (const declib::Error& e) {
        throw ConfigError("model.hamiltonian.hodge_star", std::string("open boundaries need a star with a boundary mass matrix: ") + e.what());
    }
    if (const auto Y = H.uniform_admittance()) {
        K_ = *Y * K_;
    } else {
        const declib::OpPtr p = declib::diagonal(edge_means(edges_, sampled_function(*ctx_, [this](std::span<const Real> x) { return std::sqrt(admittance_at(x)); },
                                                                                     InterfaceMean::Arithmetic)));
        K_ = p * K_ * p;
    }
    if (ctx_->has_inflow()) source_ = std::make_shared<declib::Form>(flux_->zeros());
}

Real AbsorbingBoundary::admittance_at(std::span<const Real> x) const { return std::sqrt(H_->permittivity(x) / H_->permeability(x)); }

declib::Expr AbsorbingBoundary::outflow(const declib::Expr& E) const { return -(*to_flux_)((*K_)(E)); }

void AbsorbingBoundary::set_incoming(std::size_t segment, const InitialCondition& wave, Real t) const
{
    const auto& s = ctx_->boundary_segments().at(segment);
    InitialCondition::VectorFunction E, H;
    if (!wave.vector_field("E", t, E) || !wave.vector_field("H", t, H))
        throw ConfigError(s.path, "an incoming wave needs a state with the fields E and H");
    const auto Y = sampled_function(*ctx_, [this](std::span<const Real> x) { return admittance_at(x); }, InterfaceMean::Arithmetic);
    // g = H - Y n x E; the normal part of H does not enter.
    const auto g = [&](std::span<const Real> x, std::span<Scalar> v) {
        std::array<Real, 3> n{};
        std::array<Scalar, 3> e{};
        ctx_->outward_normal(s.axis, s.side, x, n);
        E(x, e);
        H(x, v);
        const Real y = Y(x);
        for (int a = 0; a < 3; ++a) v[a] -= y * (n[(a + 1) % 3] * e[(a + 2) % 3] - n[(a + 2) % 3] * e[(a + 1) % 3]);
    };
    const declib::Form load = declib::natural_load(edges_, face(s), g, declib::FieldKind::OneForm, star_);
    const auto [at, fresh] = loads_.try_emplace(segment, flux_->zeros());
    to_flux_->apply(load, at->second);
    source_->fill(0);
    for (const auto& [k, l] : loads_) source_->axpy(-1, l);
}

} // namespace gemina
