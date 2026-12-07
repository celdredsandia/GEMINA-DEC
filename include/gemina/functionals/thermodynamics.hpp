/**
 * @file thermodynamics.hpp
 * @brief The pointwise thermodynamic fields of a fluid Hamiltonian, for metric brackets.
 */
#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "gemina/core/types.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

/**
 * @brief Point values at the cell centers of a fluid state (one entry per
 *        owned cell, in the layout of the densities).
 */
struct CellThermodynamics {
    std::vector<Real> density;       ///< mass per unit volume, rho
    std::vector<Real> temperature;   ///< T = dU/ds
    std::vector<Real> sound_speed2;  ///< c^2
    std::vector<Real> heat_capacity; ///< T (ds/dT) at fixed rho, per unit volume (rho c_v for an ideal gas)
    std::vector<Real> pressure;      ///< p
    std::vector<Real> energy;        ///< total energy per unit volume, |m|^2 / (2 rho) + U
};

/**
 * @brief A Hamiltonian of a fluid with a mass density and an entropy
 *        density, which a thermodynamically compatible metric bracket reads.
 *
 * The kinetic energy must be |m|^2 / (2 rho) with m the momentum density of
 * the `lie-poisson` bracket and rho the mass density, so that the velocity
 * is u = m / rho and the gradient in rho is -|u|^2 / 2 + dU/drho.
 */
class FluidHamiltonian {
public:
    virtual ~FluidHamiltonian() = default;
    /// @brief Name of the mass density variable.
    [[nodiscard]] virtual std::string mass_variable() const = 0;
    /// @brief Name of the entropy density variable.
    [[nodiscard]] virtual std::string entropy_variable() const = 0;
    /// @brief Point values of the thermodynamic fields at @p x.
    virtual void thermodynamics(const State& x, CellThermodynamics& out) const = 0;
};

/**
 * @brief The cellwise change of variables between the entropy density s and
 *        the total energy density E = |m|^2 / (2 rho) + U(rho, s), at fixed
 *        rho and m, for integrators that step a fluid in energy coordinates.
 *
 * The map is a bijection on every cell with rho > 0 and positive internal
 * energy, since dE/ds = T > 0. The tendency maps with the chain rule,
 * dE/dt = B_rho drho/dt + u . dm/dt + T ds/dt, which is the cell's share of
 * <dH, x_t>: a model whose brackets conserve energy has tendencies whose
 * energy rates sum to zero, so any Runge-Kutta method in these coordinates
 * conserves the total energy exactly.
 */
class EnergyCoordinates {
public:
    virtual ~EnergyCoordinates() = default;
    /// @brief Replace the entropy density of @p x by the total energy density (cell integrals).
    virtual void to_energy(State& x) const = 0;
    /// @brief Replace the entropy rate of the tendency @p k at @p x by the energy rate (cell integrals).
    virtual void energy_rate(const State& x, State& k) const = 0;
    /**
     * @brief Replace the total energy density of @p x by the entropy density.
     *
     * With @p sigma_min (one specific entropy per owned cell), the entropy
     * density is max(s(rho, m, E), sigma_min rho), and sigma_min rho where
     * the internal energy is not positive: the floor adds energy to those
     * cells. Without it, a cell with nonpositive internal energy throws.
     *
     * @return the number of floored cells and the energy the floor added (local to this rank)
     */
    virtual std::pair<std::size_t, Real> from_energy(State& x, const std::vector<Real>* sigma_min) const = 0;
    /**
     * @brief The lower bound of the specific entropy s / rho per owned cell:
     *        the minimum over the cell and its face neighbours (@p local), or
     *        over the whole domain.
     */
    virtual void specific_entropy_bound(const State& x, bool local, std::vector<Real>& sigma_min) const = 0;
};

} // namespace gemina
