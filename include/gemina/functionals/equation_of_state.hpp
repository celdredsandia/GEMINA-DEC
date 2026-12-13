/**
 * @file equation_of_state.hpp
 * @brief Equations of state of a single fluid as fundamental relations e(rho, eta).
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include <declib/operators/composed.hpp>

#include "gemina/core/config.hpp"
#include "gemina/core/types.hpp"

namespace gemina {

/**
 * @brief A complete equation of state: the specific internal energy e as a
 *        function of the density rho and the specific entropy eta.
 *
 * Everything else follows from the fundamental relation: the temperature
 * T = de/deta, the pressure p = rho^2 de/drho, the chemical potential (Gibbs
 * energy per unit mass) mu = e + p / rho - T eta, the adiabatic sound speed
 * c^2 = (dp/drho)_eta, the specific heat c_v = T / (dT/deta)_rho and
 * (dp/dT)_rho. The compressible Euler Hamiltonian uses U(rho, s) = rho e(rho,
 * s / rho), whose gradient is (mu, T).
 *
 * evaluate() takes Scalar arguments so that complex-step derivatives pass
 * through it; the other members work on real values.
 */
class EquationOfState {
public:
    virtual ~EquationOfState() = default;

    /// @brief The `type` name of the equation of state.
    [[nodiscard]] virtual std::string type() const = 0;

    /// @brief e, T and p at (rho, eta).
    virtual void evaluate(Scalar rho, Scalar eta, Scalar& e, Scalar& T, Scalar& p) const = 0;

    /// @brief The chemical potential mu = e + p / rho - T eta from the values of evaluate().
    [[nodiscard]] virtual Scalar chemical_potential(Scalar rho, Scalar eta, Scalar e, Scalar T, Scalar p) const
    {
        return e + p / rho - T * eta;
    }

    /// @brief c^2 = (dp/drho)_eta, c_v = T / (dT/deta)_rho and p_T = (dp/dT)_rho at (rho, eta).
    virtual void response(Real rho, Real eta, Real& c2, Real& cv, Real& pT) const = 0;

    /// @brief The specific entropy of the state (rho, p). Returns false if no state with positive
    ///        temperature has this density and pressure.
    [[nodiscard]] virtual bool entropy(Real rho, Real p, Real& eta) const = 0;

    /**
     * @brief The state (rho, eta) with chemical potential @p mu and temperature @p T. Returns false
     *        if there is none (or it cannot be found). The default solves mu(rho, T) = mu for rho by
     *        a safeguarded Newton iteration in ln rho, which needs (dp/drho)_T > 0. A positive,
     *        finite @p rho on entry inside the domain is the starting guess; where the isotherm is not
     *        monotone (van der Waals below its critical temperature, where several densities share
     *        mu and T) the iteration then stays on the branch of the guess.
     */
    virtual bool intensive_state(Real mu, Real T, Real& rho, Real& eta) const;

    /// @brief The temperature of the state (rho, eta), for intensive_state().
    [[nodiscard]] virtual Real temperature(Real rho, Real eta) const;
    /// @brief The specific entropy of the state (rho, T), for intensive_state().
    [[nodiscard]] virtual Real entropy_at_temperature(Real rho, Real T) const = 0;
    /// @brief (dp/drho)_T at (rho, T), for intensive_state().
    [[nodiscard]] virtual Real isothermal_stiffness(Real rho, Real T) const = 0;

    /// @brief The supremum of admissible densities (the inverse covolume), infinity if unbounded.
    [[nodiscard]] virtual Real max_density() const;
    /// @brief The infimum of admissible densities (zero unless the equation of state is tabulated).
    [[nodiscard]] virtual Real min_density() const;

    /// @brief The part of the pressure that does not depend on the temperature at @p rho (zero
    ///        for the ideal gas, -p_inf for the stiffened gas), so that p - cold_pressure() > 0 is the
    ///        thermal pressure T (dp/dT)_rho of the Gruneisen family.
    [[nodiscard]] virtual Real cold_pressure(Real rho) const { (void)rho; return 0; }

    /// @brief If this is the ideal gas: true, with its ratio of specific heats and gas constant.
    virtual bool ideal_gas(Real& gamma, Real& R) const
    {
        (void)gamma, (void)R;
        return false;
    }

    /**
     * @brief The specific internal energy e(rho, eta) as an expression of two value forms of one
     *        space (the density and the specific entropy, cell by cell), or an empty Expr when the
     *        equation of state has none. Its derivatives are the graph's: e_rho = p / rho^2 and
     *        e_eta = T to round-off.
     */
    [[nodiscard]] virtual declib::Expr specific_energy(const declib::Expr& rho, const declib::Expr& eta) const
    {
        (void)rho, (void)eta;
        return {};
    }

    /// @brief The pressure and the chemical potential at (rho, eta) (from evaluate()).
    void pressure_and_potential(Real rho, Real eta, Real& p, Real& mu) const;

    /**
     * @brief Build from an `eos` block: `type` is `ideal-gas`, `stiffened-gas`, `noble-abel`,
     *        `noble-abel-stiffened-gas`, `van-der-waals`, `jwl` or `mie-gruneisen`.
     * @throws ConfigError on unknown types, keys or invalid values.
     */
    static std::unique_ptr<EquationOfState> create(const Config& block);

    /// @brief The ideal gas p = rho R T, e = c_v T (the legacy `gamma` and `gas_constant` keys).
    static std::unique_ptr<EquationOfState> make_ideal_gas(Real gamma, Real gas_constant);

    /// @brief The names accepted by create().
    static std::vector<std::string> types();
};

/**
 * @brief The equations of state of create(): a cold curve plus a thermal part with a constant
 *        specific heat and a Gruneisen coefficient that depends on the density only,
 *
 *     e(rho, eta) = e_c(rho) + c_v T,   T = exp(L(rho) + eta / c_v),
 *     p = p_c(rho) + Gamma(rho) rho c_v T,   p_c = rho^2 e_c',   Gamma = rho L',
 *
 * so that (dp/dT)_rho = Gamma rho c_v. Subclasses give e_c and L with two derivatives.
 */
class GruneisenEquationOfState : public EquationOfState {
public:
    /// @brief e_c, L and their first two derivatives in rho.
    struct Curves {
        Scalar ec = 0, ec1 = 0, ec2 = 0, L = 0, L1 = 0, L2 = 0;
    };

    explicit GruneisenEquationOfState(Real cv) : cv_(cv) {}

    /// @brief The cold curve and the log characteristic temperature at @p rho.
    virtual void curves(Scalar rho, Curves& c) const = 0;

    void evaluate(Scalar rho, Scalar eta, Scalar& e, Scalar& T, Scalar& p) const override;
    /// @brief e_c(rho) + c_v exp(L(rho) + eta / c_v).
    [[nodiscard]] declib::Expr specific_energy(const declib::Expr& rho, const declib::Expr& eta) const override;
    /// @brief e_c of a value form of densities as an expression; empty when it is zero.
    [[nodiscard]] virtual declib::Expr cold_energy(const declib::Expr& rho) const = 0;
    /// @brief L of a value form of densities as an expression.
    [[nodiscard]] virtual declib::Expr log_temperature(const declib::Expr& rho) const = 0;
    void response(Real rho, Real eta, Real& c2, Real& cv, Real& pT) const override;
    [[nodiscard]] bool entropy(Real rho, Real p, Real& eta) const override;
    [[nodiscard]] Real temperature(Real rho, Real eta) const override;
    [[nodiscard]] Real entropy_at_temperature(Real rho, Real T) const override;
    [[nodiscard]] Real isothermal_stiffness(Real rho, Real T) const override;
    [[nodiscard]] Real cold_pressure(Real rho) const override;

    /// @brief The constant specific heat at constant volume.
    [[nodiscard]] Real cv() const noexcept { return cv_; }

protected:
    Real cv_;
};

} // namespace gemina
