/**
 * @file thermodynamics.hpp
 * @brief The pointwise thermodynamic fields of a fluid Hamiltonian, for metric brackets.
 */
#pragma once

#include <limits>
#include <string>
#include <vector>

#include "gemina/core/types.hpp"
#include "gemina/system/point_nodes.hpp"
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
 * @brief The first and second derivatives of the density rho(mu, T) and the entropy density
 *        s(mu, T) of the states of FluidHamiltonian::intensive_state() (rho = dp/dmu and
 *        s = dp/dT, so the first derivatives are the Hessian of the pressure p(mu, T)).
 */
struct IntensiveDerivatives {
    Real rho_mu = 0, rho_T = 0, s_mu = 0, s_T = 0;
    Real rho_mumu = 0, rho_muT = 0, rho_TT = 0; ///< second derivatives of rho
    Real s_mumu = 0, s_muT = 0, s_TT = 0;       ///< second derivatives of s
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
     * @brief The fields of thermodynamics() as point nodes of the state @p x (one expression per
     *        variable, in the order of the state), with exact first and second derivatives: density,
     *        temperature, sound_speed2, heat_capacity, pressure, energy and pressure_temperature, in
     *        the order of CellThermodynamics, each a form of the mass density's space whose values
     *        are the point values (not integrals). Empty where the fluid gives none (the default).
     * @param x     the state, one expression per variable
     * @param mode  how the nodes apply their first derivatives
     */
    [[nodiscard]] virtual std::vector<declib::Expr> thermodynamics_nodes(const std::vector<declib::Expr>& x,
                                                                         PointJacobians mode) const
    {
        (void)x, (void)mode;
        return {};
    }
    /**
     * @brief The point values of the state with chemical potential @p mu
     *        (= dU/drho) and temperature @p T: density @p rho, entropy
     *        density @p s and pressure @p p, so that dp = rho dmu + s dT,
     *        and, if @p p_thermal is given, the thermal pressure (p minus its
     *        temperature-independent part; p itself for an ideal gas), a
     *        positive pressure scale. A positive, finite @p rho on entry is a
     *        starting guess: where an isotherm is not monotone (van der Waals
     *        below its critical temperature) the state nearest to it is
     *        returned. Returns false if the equation of state cannot invert
     *        (mu, T); the default does not.
     */
    virtual bool intensive_state(Real mu, Real T, Real& rho, Real& s, Real& p, Real* p_thermal = nullptr) const
    {
        (void)mu, (void)T, (void)rho, (void)s, (void)p, (void)p_thermal;
        return false;
    }
    /// @brief The internal energy per unit volume U(rho, s) of the point state with mass density @p rho
    ///        and entropy density @p s (NaN where the equation of state has no such state).
    [[nodiscard]] virtual Real internal_energy(Real rho, Real s) const = 0;
    /// @brief The entropy density of the point state with mass density @p rho and internal energy per unit
    ///        volume @p U, found from the guess @p s_guess (which may be NaN). NaN if there is no such
    ///        state, or if the fluid cannot invert its energy (the default).
    [[nodiscard]] virtual Real entropy_at_energy(Real rho, Real U, Real s_guess) const
    {
        (void)rho, (void)U, (void)s_guess;
        return std::numeric_limits<Real>::quiet_NaN();
    }
    /// @brief Whether intensive_state() can invert (mu, T).
    [[nodiscard]] virtual bool has_intensive_state() const { return false; }
    /**
     * @brief The derivatives of the state of intensive_state() with density @p rho and temperature
     *        @p T in (mu, T), by the implicit function theorem. Returns false where the fluid does not
     *        give them (the default) or the state is not a strict minimum of the Helmholtz energy in rho.
     */
    virtual bool intensive_derivatives(Real rho, Real T, IntensiveDerivatives& d) const
    {
        (void)rho, (void)T, (void)d;
        return false;
    }
    /// @brief If the fluid is an ideal gas: true, with its ratio of specific heats and gas constant.
    virtual bool ideal_gas(Real& gamma, Real& R) const
    {
        (void)gamma, (void)R;
        return false;
    }
};

} // namespace gemina
