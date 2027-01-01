/**
 * @file compressible_euler.hpp
 * @brief The energy of the compressible Euler equations of a general fluid, and the total entropy.
 */
#pragma once

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "gemina/functionals/equation_of_state.hpp"
#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

/**
 * @brief `compressible-euler`: the energy of a compressible fluid in
 *        Lie-Poisson form, in the mass density rho, the entropy density s and
 *        the momentum density m (from the `lie-poisson` bracket),
 *
 *     H = integral |m|^2 / (2 rho) + U(rho, s),   U = rho e(rho, s / rho),
 *
 * with e(rho, eta) the specific internal energy of an EquationOfState. The
 * gradient is
 *
 *     u = m / rho,   B_rho = -|u|^2 / 2 + mu,   B_s = T,
 *
 * point values at the cell centers (straight 0-forms, the dual of the
 * twisted n-forms rho, s and m), with mu = e + p / rho - T eta the chemical
 * potential and T = de/deta the temperature.
 *
 * YAML: either `eos` (a block for EquationOfState::create(): `ideal-gas`,
 * `stiffened-gas`, `noble-abel`, `noble-abel-stiffened-gas`,
 * `van-der-waals`, `jwl`, `mie-gruneisen`) or the ideal-gas shorthand
 * `gamma` (default 1.4) and `gas_constant` R (default 1). For the ideal gas
 * p = rho^gamma exp(s / (rho c_v)), c_v = R / (gamma - 1), so the specific
 * entropy is measured from the state with p = rho = 1.
 *
 * With a `scales` block the equation of state is EquationOfState::scaled(): rho, m and s are over their
 * scales, energies per mass over the square of the velocity scale, and the specific entropy keeps its zero.
 *
 * Initial conditions supply the scalars `rho` and `p` and the velocity
 * vector field `u`; rho is discretized as cell integrals, s as the cell
 * integrals of rho eta(rho, p), and m as those of rho u. Initial
 * conditions with an exact solution give it through
 * InitialCondition::scalar_at() and vector_field() at t > 0.
 *
 * Statistics: `kinetic_energy`, `internal_energy`, `min_rho`, `min_T`,
 * `min_p`, `max_mach`, `momentum_x` (and `_y`, `_z`).
 */
class CompressibleEulerHamiltonian final : public Hamiltonian, public FluidHamiltonian {
public:
    /// @brief Build from the `hamiltonian` block. @throws ConfigError on bad keys or values.
    CompressibleEulerHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block);

    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"m", "rho", "s"}; }
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    /**
     * @brief The energy as a scalar expression: 1/2 sum_c |m_c|^2 / rho_c + sum_c rho_c e(rho_c / |c|,
     *        s_c / rho_c), with e the equation of state's specific_energy().
     */
    [[nodiscard]] std::optional<declib::ScalarExpr> expression(const StateExprs& x) const override;
    [[nodiscard]] bool supports_scales() const override { return true; }
    void statistics(const State& x, StatsRow& row) const override;
    [[nodiscard]] Real max_wavespeed(const State& x) const override;
    bool discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const override;

    [[nodiscard]] std::string mass_variable() const override { return "rho"; }
    [[nodiscard]] std::string entropy_variable() const override { return "s"; }
    void thermodynamics(const State& x, CellThermodynamics& out) const override;
    [[nodiscard]] std::vector<declib::Expr> thermodynamics_nodes(const std::vector<declib::Expr>& x,
                                                                 PointJacobians mode) const override;
    bool intensive_state(Real mu, Real T, Real& rho, Real& s, Real& p, Real* p_thermal = nullptr) const override;
    [[nodiscard]] bool has_intensive_state() const override { return true; }
    bool intensive_derivatives(Real rho, Real T, IntensiveDerivatives& d) const override;
    bool ideal_gas(Real& gamma, Real& R) const override { return eos_->ideal_gas(gamma, R); }
    [[nodiscard]] Real internal_energy(Real rho, Real s) const override;
    [[nodiscard]] Real entropy_at_energy(Real rho, Real U, Real s_guess) const override;

    [[nodiscard]] bool has_local_energy() const override { return true; }
    /// @brief The entropy of every cell from its energy balance: e(rho, eta) = (H_c(x0) + <g, x - x0>_c
    ///        - |m|^2 / (2 rho)) / rho, solved for eta by Newton's method in ln(e - e_0), with e_0 the
    ///        energy at zero temperature estimated from c_v T (one step for a constant c_v).
    Real restore_local_energy(const State& x0, const Gradient& g, State& x) const override;

    /// @brief True if every density is positive and every entry of @p x is finite.
    [[nodiscard]] bool admissible(const State& x) const override;
    /// @brief Per cell, 1 / q^2 with q = rho for the mass, sqrt(2 rho E) for every momentum component and
    ///        U / T for the entropy (cell integrals; E the cell's energy, U its internal energy).
    void state_weights(const State& x, State& w) const override;

    /// @brief The equation of state.
    [[nodiscard]] const EquationOfState& eos() const noexcept { return *eos_; }
    /// @brief The entropy density rho eta(rho, p) of the point state (rho, p).
    /// @throws ConfigError if the equation of state has no such state, unless @p bad is given: then
    ///         the first such message is kept there and NaN returned.
    [[nodiscard]] Real entropy_density(Real rho, Real p, std::string* bad = nullptr) const;

    [[nodiscard]] declib::Expr sound_speed(const StateExprs& x) const override;

private:
    [[nodiscard]] declib::Expr inverse_volume() const; ///< 1 / |c|
    /// The gradient (g_rho, g_s, g_m) paired with a tendency cell by cell: times the pairing signs, in the layouts of
    /// the variables.
    [[nodiscard]] StateExprs cell_gradient(const GradientExprs& g) const;
    [[nodiscard]] declib::Expr density(const StateExprs& x) const;         ///< rho_c / |c|
    [[nodiscard]] declib::Expr specific_energy(const StateExprs& x) const; ///< e(rho_c / |c|, s_c / rho_c)
    /// e(rho, eta) = target solved for eta from the guess in @p eta (from @p fallback if that guess is not
    /// a state); @p T is the temperature of the solution. False if there is none.
    bool solve_entropy(Real rho, Real target, Real fallback, Real& eta, Real& T) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    std::unique_ptr<EquationOfState> eos_;
    std::size_t im_ = 0, irho_ = 0, is_ = 0;
    std::vector<declib::SpacePtr> spaces_;      // of the state's variables
    std::unique_ptr<declib::Form> inv_vol_rho_; // 1 / |cell| in the layout of rho
    declib::OpPtr fiber_sum_, fiber_copy_;      // m -> rho (sum of components) and rho -> m (copy)
    std::vector<declib::OpPtr> component_;      // m -> its a-th component, in the layout of rho
    ScalarNodes stats_;                         // statistics and admissibility as scalar graphs
    FormNodes forms_;                           // point values, weights and the energy balance as graphs
};

/**
 * @brief `total-entropy`: S = integral s, the total of an entropy density.
 *
 * YAML: `variable` (default `s`). Linear, so its gradient is the constant
 * dual form of ones (with the pairing signs).
 */
class TotalEntropy final : public Entropy {
public:
    /// @brief Build from the `entropy` block.
    TotalEntropy(std::shared_ptr<const DecContext> ctx, const Config& block);
    [[nodiscard]] std::vector<std::string> required_variables() const override { return {name_}; }
    void bind(const VariableSet& vars) override;
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] Unit unit() const override { return Unit::value(name_) * Unit::length(ctx_->dim()); }
    [[nodiscard]] int polynomial_degree() const override { return 1; }
    /// @brief S = sum of the values of the density, a scalar node.
    [[nodiscard]] std::optional<declib::ScalarExpr> expression(const StateExprs& x) const override;

private:
    std::shared_ptr<const DecContext> ctx_;
    std::string name_;
    std::size_t index_ = 0;
};

} // namespace gemina
