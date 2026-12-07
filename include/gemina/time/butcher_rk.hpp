/**
 * @file butcher_rk.hpp
 * @brief Explicit Runge-Kutta methods from a tableau.
 */
#pragma once

#include <mpi.h>
#include <vector>

#include "gemina/time/integrator.hpp"
#include "gemina/time/tableaux.hpp"

namespace gemina {

class EnergyCoordinates;

/**
 * @brief An explicit Runge-Kutta method.
 *
 * Methods with a Shu-Osher form (the SSP methods) step in that form, so each
 * stage is a convex combination of forward Euler steps and inherits their
 * positivity and TVD properties. The others step in Butcher form, one rhs
 * evaluation per stage plus axpy on the MultiForm. DEC tendencies are
 * explicit with diagonal stars, so no stage needs a linear solve.
 *
 * **Energy coordinates** (`coordinates: energy`, fluid models whose
 * Hamiltonian provides EnergyCoordinates, such as `compressible-euler`):
 * every stage combination is formed in (rho, m, E) instead of (rho, m, s),
 * with the tendency of E the cell's energy rate B_rho rho_t + u . m_t + T s_t,
 * and s is recovered cell by cell from E. The semi-discrete system is the
 * same; only the coordinates the method is applied in change, so the order
 * is unchanged. Since the energy rates of a model with energy-conserving
 * brackets sum to zero (and telescope into face fluxes), the total energy
 * is conserved to round-off by every explicit method, and locally.
 *
 * **Entropy floor** (`entropy_floor`, energy coordinates only): `local`
 * replaces s by max(s, sigma_min rho) after each stage, with sigma_min the
 * smallest specific entropy s / rho over the cell and its face neighbours in
 * the states the stage combines (`global`: over the domain). This is the
 * local minimum entropy principle of the Euler equations; it also keeps the
 * internal energy positive. A floored cell gains energy; the statistics
 * report how much.
 *
 * YAML (method block, such as `timestepping.ssprk3`): `coordinates`
 * (`state`, default, or `energy`), `entropy_floor` (`none`, default,
 * `local` or `global`).
 *
 * Statistics with energy coordinates: `entropy_floor_cells` (floored cells
 * in the last step, over its stages) and `entropy_floor_energy` (the energy
 * the floor has added since the start).
 */
class ButcherRK final : public Integrator {
public:
    /// @brief Where the floor's lower bound of the specific entropy comes from.
    enum class Floor { None, Local, Global };
    /// @brief Method options.
    struct Options {
        bool energy_coordinates = false;
        Floor floor = Floor::None;
    };

    /// @brief Integrator for @p tableau, stepping in the state's own coordinates.
    explicit ButcherRK(Tableau tableau);
    /// @brief Integrator for @p tableau with @p options.
    ButcherRK(Tableau tableau, Options options);
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return tableau_.name; }
    [[nodiscard]] Real stability_hint() const override { return tableau_.imaginary_stability; }
    void check(const System& system, const std::string& path) const override;
    void statistics(StatsRow& row) const override;
    /// @brief The tableau.
    [[nodiscard]] const Tableau& tableau() const noexcept { return tableau_; }
    /// @brief The options.
    [[nodiscard]] const Options& options() const noexcept { return opt_; }

private:
    void allocate(const State& x);
    void step_butcher(const System& system, State& x, Real t, Real dt);
    void step_shu_osher(const System& system, State& x, Real t, Real dt);
    void step_energy_butcher(const System& system, State& x, Real t, Real dt);
    void step_energy_shu_osher(const System& system, State& x, Real t, Real dt);
    /// E -> s on @p y with the floor min over @p bounds (the specific entropy bounds of the combined
    /// states); returns the energy the floor added (global).
    Real recover(State& y, const std::vector<const std::vector<Real>*>& bounds);

    Tableau tableau_;
    Options opt_;
    std::vector<State> k_;  // stage derivatives F(u^(j))
    std::vector<State> u_;  // Shu-Osher stage values
    std::vector<State> e_;  // stage values in energy coordinates
    std::vector<std::vector<Real>> bound_; // specific entropy bounds of the stage values
    std::vector<Real> floor_;
    std::unique_ptr<State> y_;
    const EnergyCoordinates* coords_ = nullptr;
    std::size_t floored_ = 0;
    Real floor_energy_ = 0;
    MPI_Comm comm_ = MPI_COMM_NULL;
};

/// @brief Parse the ButcherRK options `coordinates` and `entropy_floor` of a method block.
[[nodiscard]] ButcherRK::Options butcher_rk_options(const Config& block);

} // namespace gemina
