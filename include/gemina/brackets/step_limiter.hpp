/**
 * @file step_limiter.hpp
 * @brief Bounds inside a time step for the densities a bracket carries with its mass flux.
 */
#pragma once

#include <map>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/bounded_stage.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/variables/variable_set.hpp"

namespace declib {
class FluxLimiter;
class StencilOperator;
}

namespace gemina {

/// @brief What a bounded stage puts in place of a bracket's own face values.
struct LimitedRatios {
    declib::Expr side;                    ///< the flux variable whose signs pick the sides of the momentum and of densities with a force
    std::map<std::size_t, declib::Expr> of; ///< the face ratio to h of the limited densities, by their index
};

/**
 * @brief The key `step_limiter` of `curl-form` and `lie-poisson`: keeps the
 *        ratios a / h of densities in bounds in every sweep of
 *        `energy-conserving` with `solver: sweeps`.
 *
 * A bracket moves h and every other density a with one mass flux M, h_t = -d M
 * and a_t = -d (sigma_a M), and sigma_a also multiplies d(dH/da) in the
 * equation of the velocity or momentum. The limiter replaces sigma_a by
 *
 *     sigma_a = c_up + theta (sigma^H_a - c_up),    0 <= theta <= 1,
 *
 * with sigma^H_a the bracket's own face value, c_up the ratio a / h at the
 * start of the step in the cell that M leaves, and theta declib::FluxLimiter's
 * largest factors for which the step a_1 = a_0 - dt d (sigma_a M) stays
 * between c_min h_1 and c_max h_1. Since sigma_a is a coefficient of a skew
 * operator, the energy does not change whatever theta is.
 *
 * That holds for every mass flux that takes at most h_0 out of a cell in the
 * step (the outflow number, dt sum_out |M| / h_0, is at most 1), so for every
 * sweep of the iteration, converged or not. For a larger outflow number c_up
 * is the mean over donor-cell substeps, as many as the bounds need.
 *
 * Bounds of a variable:
 * - `positive`: a >= 0;
 * - `local`: the smallest and largest a / h at the start of the step among
 *   the cell and the cells that share a face with it;
 * - `global`: the numbers `lower` and `upper`, or without them those of the
 *   initial state;
 * - `none`: the variable is not limited. Its statistics are still written.
 * Bounds other than 0 are widened by 1e-14 of themselves, so that round-off in
 * a steady state does not switch the limiter on.
 *
 * To let the iteration settle, theta does not increase from the fourth sweep
 * on, and the sides that the face values of h, of the momentum and of the
 * buoyancy S are upwinded to are held: the force sigma_S d(dH/dS) jumps where a
 * side changes. S is then within its bounds up to the flux through the faces
 * whose flow turns after the third sweep. The other densities (water and
 * passive tracers) exert no force, keep their sides, and are bounded
 * without exception.
 *
 * The metric brackets draw on what the transport leaves in every cell. With `equilibrium: cap` they also
 * stop at the equilibrium of the step (PhaseChangeBracket, MoistDiffusionBracket): without that a step longer than the
 * time of a phase change or of the diffusion between two cells overshoots it, with bounds and energy intact.
 *
 * YAML: `default` and `per_variable: {<name>: ...}`, each `{bounds, lower, upper}`; `equilibrium`: `cap` (default)
 * or `none`.
 *
 * Outside a step the bracket is unchanged. Inside one the factors, the donor values and the sides are
 * expressions of the graph of the stage (BoundedStage), with derivatives in the state, the gradients and the step.
 *
 * Statistics: `max_outflow_number` and `mean_limiter_theta_<a>` (of the limited
 * densities) of the last step, `min_ratio_<a>` and `max_ratio_<a>` of the state.
 */
class StepLimiter {
public:
    /// @brief The bounds of one variable.
    struct Bounds {
        enum class Kind { None, Positive, Local, Global } kind = Kind::Positive;
        bool given = false;       ///< Global: `lower` and `upper` are in the configuration
        Real lower = 0, upper = 0;
    };
    /// @brief A limited density.
    struct Density {
        std::size_t index = 0; ///< in the state
        std::string name;
        Bounds bounds;
        bool active = false;                 ///< exerts a force: its sides are held
        std::shared_ptr<declib::Form> theta; ///< the factors of the last sweep
    };
    /// @brief The fluxes of a bracket before they are limited.
    struct Fluxes {
        declib::Expr mass, unit;                ///< of h, and of h for the unit flux variable with the same face values
        std::vector<declib::Expr> flux, units;  ///< the same two of every limited density, in their order
    };

    /// @brief Read the block. @throws ConfigError for unknown keys and bounds.
    explicit StepLimiter(const Config& block);
    ~StepLimiter();

    /**
     * @brief Set up for the densities @p names of @p vars, carried with `h`.
     * @throws ConfigError if there is no `h`, a name of `per_variable` is not among them or the mesh is not supported.
     */
    void bind(const VariableSet& vars, const std::vector<std::string>& names);

    /// @brief The limited densities, in the order of the names (those with bounds `none` left out).
    [[nodiscard]] const std::vector<Density>& densities() const noexcept { return densities_; }
    /// @brief The names and indices of every density that moves with h, limited or not.
    [[nodiscard]] const std::vector<std::pair<std::string, std::size_t>>& carried() const noexcept { return carried_; }
    /// @brief The limited density of the variable @p index, or null.
    [[nodiscard]] const Density* find(std::size_t index) const;
    /// @brief True if the step keeps variable @p index non-negative.
    [[nodiscard]] bool keeps_positive(std::size_t index) const;

    /// @brief True for `equilibrium: cap`.
    [[nodiscard]] bool caps_sources() const noexcept { return caps_sources_; }

    /**
     * @brief The limited face ratios of every limited density in a bounded stage, by their index.
     * The bounds `global` without numbers are those that initialized() recorded.
     */
    [[nodiscard]] std::map<std::size_t, declib::Expr> ratios(StageGraph& stage, const Fluxes& f) const;
    /**
     * @brief The donor-cell substeps that the last evaluation of the stage needs so that none takes more than it holds out of a cell.
     * @throws Error if the stage takes the last mass out of a cell, or needs more substeps than there are.
     */
    [[nodiscard]] int substeps_needed() const;

    /// @brief Records the bounds `global` without numbers.
    void initialized(const State& x);

    /// @brief See the class.
    void statistics(const State& x, StatsRow& row) const;

private:
    std::string path_;
    Bounds default_;
    bool caps_sources_ = true;
    std::vector<std::pair<std::string, Bounds>> per_variable_;
    std::size_t ih_ = 0;
    declib::SpacePtr cells_, faces_;
    std::shared_ptr<const declib::FluxLimiter> limiter_;
    std::shared_ptr<const declib::StencilOperator> upwind_, minimum_, maximum_;
    declib::OpPtr d_;
    std::vector<std::pair<std::string, std::size_t>> carried_;
    std::vector<Density> densities_;
    // Of the last evaluation: the mass that moves in the step, and h at its ends.
    std::shared_ptr<declib::Form> moved_, h0_, h1_;
    std::unique_ptr<declib::Form> outflow_, scratch_;
    mutable Real outflow_number_ = 0;
    ScalarNodes stats_;
};

} // namespace gemina
