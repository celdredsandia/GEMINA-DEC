/**
 * @file compressible_euler.hpp
 * @brief The energy of the compressible Euler equations of an ideal gas, and the total entropy.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

/**
 * @brief `compressible-euler`: the energy of an ideal gas in Lie-Poisson
 *        form, in the mass density rho, the entropy density s and the
 *        momentum density m (from the `lie-poisson` bracket),
 *
 *     H = integral |m|^2 / (2 rho) + U(rho, s),   U = p / (gamma - 1),
 *     p = rho^gamma exp(s / (rho c_v)),   c_v = R / (gamma - 1).
 *
 * The specific entropy eta = s / rho is measured from the state with
 * p = rho = 1. The temperature is T = p / (rho R) = dU/ds and the gradient is
 *
 *     u = m / rho,   B_rho = -|u|^2 / 2 + (c_p - eta) T,   B_s = T,
 *
 * point values at the cell centers (straight 0-forms, the dual of the
 * twisted n-forms rho, s and m), with c_p = gamma c_v. The sound speed is
 * c = sqrt(gamma p / rho).
 *
 * YAML: `gamma` (default 1.4), `gas_constant` R (default 1).
 *
 * Initial conditions supply the scalars `rho` and `p` and the velocity
 * vector field `u`; rho is discretized as cell integrals, s as the cell
 * integrals of rho c_v ln(p / rho^gamma), and m as those of rho u. Initial
 * conditions with an exact solution give it through
 * InitialCondition::scalar_at() and vector_field() at t > 0.
 *
 * Energy coordinates (EnergyCoordinates): s <-> E = |m|^2 / (2 rho) + p / (gamma - 1)
 * cell by cell, with s = rho c_v ln((gamma - 1) (E - |m|^2 / (2 rho)) / rho^gamma).
 * Statistics: `kinetic_energy`, `internal_energy`, `min_rho`, `min_T`,
 * `max_mach`, `momentum_x` (and `_y`, `_z`).
 */
class CompressibleEulerHamiltonian final : public Hamiltonian, public FluidHamiltonian, public EnergyCoordinates {
public:
    /// @brief Build from the `hamiltonian` block. @throws ConfigError on bad keys or values.
    CompressibleEulerHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~CompressibleEulerHamiltonian() override;

    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"m", "rho", "s"}; }
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    [[nodiscard]] Real value(const State& x) const override;
    void gradient(const State& x, Gradient& g) const override;
    void statistics(const State& x, StatsRow& row) const override;
    [[nodiscard]] Real max_wavespeed(const State& x) const override;
    bool discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const override;

    [[nodiscard]] std::string mass_variable() const override { return "rho"; }
    [[nodiscard]] std::string entropy_variable() const override { return "s"; }
    void thermodynamics(const State& x, CellThermodynamics& out) const override;

    void to_energy(State& x) const override;
    void energy_rate(const State& x, State& k) const override;
    std::pair<std::size_t, Real> from_energy(State& x, const std::vector<Real>* sigma_min) const override;
    void specific_entropy_bound(const State& x, bool local, std::vector<Real>& sigma_min) const override;

    /// @brief The ratio of specific heats.
    [[nodiscard]] Real gamma() const noexcept { return gamma_; }
    /// @brief The specific heat at constant volume.
    [[nodiscard]] Real cv() const noexcept { return cv_; }
    /// @brief The entropy density rho c_v ln(p / rho^gamma) of the point state (rho, p).
    [[nodiscard]] Real entropy_density(Real rho, Real p) const;

private:
    struct Parts {
        Real kinetic = 0, internal = 0, min_rho = 0, min_T = 0, max_mach = 0, speed = 0;
        Real momentum[3] = {0, 0, 0};
    };
    [[nodiscard]] Parts parts(const State& x) const;

    struct Neighbours;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    std::unique_ptr<Neighbours> nb_; // face operators of specific_entropy_bound()
    Real gamma_ = 1.4, R_ = 1, cv_ = 2.5;
    std::size_t im_ = 0, irho_ = 0, is_ = 0;
    Real volume_ = 1;
    Vec sign_m_ = nullptr, sign_rho_ = nullptr;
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
    ~TotalEntropy() override;
    [[nodiscard]] std::vector<std::string> required_variables() const override { return {name_}; }
    void bind(const VariableSet& vars) override;
    [[nodiscard]] Real value(const State& x) const override;
    void gradient(const State& x, Gradient& g) const override;
    [[nodiscard]] int polynomial_degree() const override { return 1; }

private:
    std::shared_ptr<const DecContext> ctx_;
    std::string name_;
    std::size_t index_ = 0;
    Vec sign_ = nullptr;
};

} // namespace gemina
