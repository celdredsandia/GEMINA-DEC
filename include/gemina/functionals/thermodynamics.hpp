/**
 * @file thermodynamics.hpp
 * @brief The pointwise thermodynamic fields of a fluid Hamiltonian, for metric brackets.
 */
#pragma once

#include <string>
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
    std::vector<Real> pressure_temperature; ///< (dp/dT) at fixed rho (rho R for an ideal gas)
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
    /**
     * @brief The point values of the state with chemical potential @p mu
     *        (= dU/drho) and temperature @p T: density @p rho, entropy
     *        density @p s and pressure @p p, so that dp = rho dmu + s dT.
     *        Returns false if the equation of state cannot invert (mu, T);
     *        the default does not.
     */
    virtual bool intensive_state(Real mu, Real T, Real& rho, Real& s, Real& p) const
    {
        (void)mu, (void)T, (void)rho, (void)s, (void)p;
        return false;
    }
};

} // namespace gemina
