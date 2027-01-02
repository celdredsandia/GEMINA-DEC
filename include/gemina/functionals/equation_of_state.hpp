/**
 * @file equation_of_state.hpp
 * @brief Equations of state of a single fluid as fundamental relations e(rho, eta).
 */
#pragma once

#include <memory>
#include <string>
#include <variant>
#include <vector>

#include <declib/operators/composed.hpp>
#include <declib/operators/kernel_function.hpp>

#include "gemina/core/config.hpp"
#include "gemina/core/dual.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/core/types.hpp"
#include "gemina/kernels/eos.hpp"

namespace gemina {

/// @brief The derivatives of the Helmholtz energy per unit volume (EquationOfState::helmholtz()).
using HelmholtzDerivatives = kernels::HelmholtzDerivatives;

/// @brief The point values of an equation of state at (rho, eta) (EquationOfState::point_values()).
template <class S>
using EosPointValues = kernels::PointValues<S>;

/// @brief The equations of state that generated kernels can contain; empty (monostate) for one that is called.
using KernelEos = std::variant<std::monostate, kernels::IdealGas, kernels::Nasg, kernels::VanDerWaals, kernels::Jwl,
                               kernels::MieGruneisen>;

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
     * @brief The second and third derivatives of the Helmholtz energy per unit volume
     *        F(rho, T) = rho e - T s at (@p rho, @p T), from which the derivatives of the states of
     *        intensive_state() follow (FluidHamiltonian::intensive_derivatives()). Returns false
     *        when the equation of state does not give them (the default).
     */
    virtual bool helmholtz(Real rho, Real T, HelmholtzDerivatives& h) const
    {
        (void)rho, (void)T, (void)h;
        return false;
    }

    /**
     * @brief e, T, p, c^2 and p_T at (@p rho, @p eta) in Real, Dual or HyperDual numbers: the values
     *        of evaluate() and response() with exact first and second derivatives (the cell nodes of
     *        the metric brackets). Returns false when the equation of state does not give them (the
     *        default), or a specific heat that is not constant.
     */
    /// True if point_values() gives the values (in every number type, at every state in range).
    [[nodiscard]] virtual bool has_point_values() const noexcept { return false; }
    virtual bool point_values(const Real& rho, const Real& eta, EosPointValues<Real>& v) const
    {
        (void)rho, (void)eta, (void)v;
        return false;
    }
    /// @copydoc point_values(const Real&, const Real&, EosPointValues<Real>&) const
    virtual bool point_values(const Dual& rho, const Dual& eta, EosPointValues<Dual>& v) const
    {
        (void)rho, (void)eta, (void)v;
        return false;
    }
    /// @copydoc point_values(const Real&, const Real&, EosPointValues<Real>&) const
    virtual bool point_values(const HyperDual& rho, const HyperDual& eta, EosPointValues<HyperDual>& v) const
    {
        (void)rho, (void)eta, (void)v;
        return false;
    }

    /// @brief The equation of state as a plain type for generated kernels (GPUs included), with the values of
    ///        evaluate(), response() and point_values(). Empty by default: kernels then call this object on the host.
    [[nodiscard]] virtual KernelEos kernel() const { return {}; }
    /// @brief kernel() with its pointers to KernelTable::device() of tables().
    [[nodiscard]] virtual KernelEos device_kernel() const { return kernel(); }
    /// @brief The tables that kernel() points into.
    [[nodiscard]] virtual std::vector<declib::KernelTable> tables() const { return {}; }

    /// @brief The message for a density that kernel() has no values at (in_table() is false).
    [[nodiscard]] virtual std::string outside(Real rho) const
    {
        return type() + ": density " + std::to_string(rho) + " outside the equation of state";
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

    /// @brief The sizes by which scaled() divides: of densities, energies per mass and entropies per mass. The
    ///        pressure is then over density x energy and the temperature over energy / entropy.
    struct Sizes {
        Real density = 1, energy = 1, entropy = 1;
    };

    /**
     * @brief This equation of state in variables over @p size, which is one of the same type with other
     *        constants: e'(rho', eta') = e(size.density rho', size.entropy eta') / size.energy. The entropy keeps
     *        its zero, so that a constant factor stays in the temperature.
     */
    [[nodiscard]] virtual std::unique_ptr<EquationOfState> scaled(const Sizes& size) const = 0;

    /// @brief The specific heat at constant volume (constant in every equation of state of create()).
    [[nodiscard]] virtual Real specific_heat() const = 0;

    /**
     * @brief Build from an `eos` block: `type` is `ideal-gas`, `stiffened-gas`, `noble-abel`,
     *        `noble-abel-stiffened-gas`, `van-der-waals`, `jwl` or `mie-gruneisen`.
     * @throws ConfigError on unknown types, keys or invalid values.
     */
    static std::unique_ptr<EquationOfState> create(const Config& block);

    /// @brief The ideal gas p = rho R T, e = c_v T (the legacy `gamma` and `gas_constant` keys).
    static std::unique_ptr<EquationOfState> make_ideal_gas(Real gamma, Real gas_constant);

    /// @brief The equation of state of a `compressible-euler` block: create() of its `eos`, or the ideal gas of its
    ///        keys `gamma` and `gas_constant`.
    static std::unique_ptr<EquationOfState> of_hamiltonian(const Config& block);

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
 * so that (dp/dT)_rho = Gamma rho c_v. Subclasses give e_c and L with three derivatives. In variables over other
 * sizes (scaled()) L changes by a constant, which each of them adds to its own.
 */
class GruneisenEquationOfState : public EquationOfState {
public:
    /// @brief e_c, L and their first four derivatives in rho.
    using Curves = kernels::Curves;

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
    bool helmholtz(Real rho, Real T, HelmholtzDerivatives& h) const override;
    [[nodiscard]] bool has_point_values() const noexcept override { return true; }
    bool point_values(const Real& rho, const Real& eta, EosPointValues<Real>& v) const override;
    bool point_values(const Dual& rho, const Dual& eta, EosPointValues<Dual>& v) const override;
    bool point_values(const HyperDual& rho, const HyperDual& eta, EosPointValues<HyperDual>& v) const override;

    /// @brief The constant specific heat at constant volume.
    [[nodiscard]] Real cv() const noexcept { return cv_; }
    [[nodiscard]] Real specific_heat() const override { return cv_; }

protected:
    Real cv_;
};

/**
 * @brief Any EquationOfState with the interface of the plain types of KernelEos: the point kernels of an equation of
 *        state without kernel() call it through this, on the host.
 */
struct CalledEos {
    const EquationOfState* eos;

    template <class S>
    void point_values(const S& rho, const S& eta, kernels::PointValues<S>& v) const
    {
        if (!eos->point_values(rho, eta, v)) throw Error("no point values of the equation of state " + eos->type());
    }
    void energy(Real rho, Real eta, Real& e, Real& T, Real& cv) const
    {
        Real p, c2, pT;
        eos->evaluate(rho, eta, e, T, p);
        eos->response(rho, eta, c2, cv, pT);
    }
    [[nodiscard]] bool entropy(Real rho, Real p, Real& eta) const { return eos->entropy(rho, p, eta); }
    [[nodiscard]] Real entropy_at_temperature(Real rho, Real T) const { return eos->entropy_at_temperature(rho, T); }
    [[nodiscard]] Real isothermal_stiffness(Real rho, Real T) const { return eos->isothermal_stiffness(rho, T); }
    void pressure_and_potential(Real rho, Real eta, Real& p, Real& mu) const { eos->pressure_and_potential(rho, eta, p, mu); }
    [[nodiscard]] Real pressure(Real rho, Real eta, Real T) const
    {
        Real gamma, R;
        if (eos->ideal_gas(gamma, R)) return rho * R * T;
        Real e, t, p;
        eos->evaluate(rho, eta, e, t, p);
        return p;
    }
    [[nodiscard]] Real cold_pressure(Real rho) const { return eos->cold_pressure(rho); }
    [[nodiscard]] Real min_density() const { return eos->min_density(); }
    [[nodiscard]] Real max_density() const { return eos->max_density(); }
    [[nodiscard]] bool intensive_state(Real mu, Real T, Real& rho, Real& eta) const { return eos->intensive_state(mu, T, rho, eta); }
    [[nodiscard]] bool helmholtz(Real rho, Real T, HelmholtzDerivatives& h) const { return eos->helmholtz(rho, T, h); }
    /// The object throws its own message (EquationOfState::outside()).
    [[nodiscard]] bool in_table(Real) const { return true; }
};

} // namespace gemina
