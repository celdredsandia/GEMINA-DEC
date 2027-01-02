/**
 * @file absorbing_boundary.hpp
 * @brief The first-order absorbing condition of Maxwell's equations on the open faces of the domain.
 */
#pragma once

#include <map>
#include <memory>
#include <vector>

#include <declib/declib.hpp>

#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/initial_condition.hpp"

namespace gemina {

class MaxwellHamiltonian;

/**
 * @brief The Silver-Müller condition on the faces that are `transmissive` or `inflow` in `mesh.boundaries`.
 *
 * With n the outward normal and the admittance Y = sqrt(eps / mu) of the medium at the face, a wave that leaves along n has
 * H_t = Y n x E, and the condition asks it of the difference to a given incoming wave:
 *
 *     H_t = Y n x E + g,     g = H_in,t - Y n x E_in     (g = 0 on `transmissive` faces).
 *
 * It is the natural boundary value of H in the weak form of D_t = d H. With the boundary mass matrix M of the star of the
 * electric energy (declib::BoundaryHodgeStar) and the trace tr it adds to the tendency of D the covector
 *
 *     -K E - int W ^ g,     K = tr^T p M p tr,   p = sqrt(Y) on the boundary edges,
 *
 * so that an outgoing wave takes the power E^T K E >= 0 out of the domain, exactly. K acts on the edges of every open face; a
 * face is conducting or open as a whole, and on the edges that an open face shares with a conducting wall E = 0.
 *
 * A plane wave that meets the face at the angle theta to the normal is reflected with the coefficient
 * (1 - cos theta) / (1 + cos theta), nothing at normal incidence and 3 % (0.1 % of the energy) at 20 degrees.
 */
class AbsorbingBoundary {
public:
    /**
     * @brief Build the operators on the open faces of @p ctx.
     * @param ctx    The mesh.
     * @param flux   The space of D.
     * @param H      The energy, bound: its medium and electric star.
     * @throws ConfigError for a face that is open in part, an `inflow` on a grid whose walls are curved (but for the annulus), or
     *         a star without a boundary mass matrix.
     */
    AbsorbingBoundary(std::shared_ptr<const DecContext> ctx, const declib::SpacePtr& flux, const MaxwellHamiltonian& H);

    /// @brief K, from the edge values of E to a covector on them: symmetric and positive semidefinite, with a sparse matrix.
    [[nodiscard]] const declib::OpPtr& admittance() const noexcept { return K_; }
    /// @brief The tendency -K E of D, without the incoming wave.
    [[nodiscard]] declib::Expr outflow(const declib::Expr& E) const;
    /// @brief The tendency of D by the incoming waves at the time last set, or null without `inflow` faces.
    [[nodiscard]] const std::shared_ptr<declib::Form>& incoming() const noexcept { return source_; }
    /**
     * @brief Set the wave that enters through the `inflow` segment @p segment to the fields E and H of @p wave at time @p t.
     * @throws ConfigError if @p wave has no such fields.
     */
    void set_incoming(std::size_t segment, const InitialCondition& wave, Real t) const;

private:
    [[nodiscard]] Real admittance_at(std::span<const Real> x) const;

    std::shared_ptr<const DecContext> ctx_;
    const MaxwellHamiltonian* H_;
    declib::HodgeOptions star_;
    declib::SpacePtr flux_, edges_;
    declib::OpPtr K_, to_flux_; // to_flux_: a covector on the edges as a D
    std::shared_ptr<declib::Form> source_;
    mutable std::map<std::size_t, declib::Form> loads_; // of each inflow segment
};

} // namespace gemina
