/**
 * @file step_limiter.hpp
 * @brief Bounds inside a time step for the densities a bracket carries with its mass flux.
 */
#pragma once

#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/variables/variable_set.hpp"

namespace declib {
class FluxLimiter;
class StencilOperator;
}

namespace gemina {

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
 * Outside a step the bracket is unchanged. The factors, the donor values and
 * the held sides are parameters of the bracket's expression graph.
 *
 * Statistics: `max_outflow_number` and `mean_limiter_theta_<a>` (of the limited
 * densities) of the last step, `min_ratio_<a>` and `max_ratio_<a>` of the state.
 */
class StepLimiter {
public:
    /// @brief The first sweep, counted from 0, from which factors only decrease and sides are held.
    static constexpr int settle_sweep = 3;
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
        bool active = false;                  ///< exerts a force: its sides are held
        std::shared_ptr<declib::Form> sigma;  ///< its limited face ratio inside a step, 0 outside
        std::unique_ptr<declib::Form> a0, c0; ///< the density and its ratio to h at the start of the step
        std::unique_ptr<declib::Form> theta;  ///< the factors of the last sweep
        std::unique_ptr<declib::Form> trace;  ///< what the last sweep leaves in a cell at least, against round-off
        Real mean_theta = 1;
    };

    /// @brief Read the block. @throws ConfigError for unknown keys and bounds.
    explicit StepLimiter(const Config& block);
    ~StepLimiter();

    /**
     * @brief Set up for the densities @p names of @p vars, carried with `h`.
     * @param side The space of the flux variable whose sign picks the upwind sides (dH/dv or dH/dm).
     * @throws ConfigError if there is no `h`, a name of `per_variable` is not among them or the mesh is not supported.
     */
    void bind(const VariableSet& vars, const std::vector<std::string>& names, const declib::SpacePtr& side);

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

    /// @brief 1 outside a step and 0 inside, a parameter in @p space: the weight of the bracket's own terms.
    [[nodiscard]] declib::Expr free(const declib::SpacePtr& space) const;
    /// @brief The limited face ratio of @p q inside a step and 0 outside, a parameter on the faces.
    [[nodiscard]] declib::Expr ratio(const Density& q) const;
    /// @brief The flux variable whose signs pick the sides of densities with a force: @p u outside a step,
    ///        and inside one the @p u of the third sweep from the fourth sweep on.
    [[nodiscard]] declib::Expr side(const declib::Expr& u) const;

    /// @brief Records the bounds `global` without numbers.
    void initialized(const State& x);
    /// @brief The next sweep of a step of size @p dt from @p x0, or its end (@p sweep < 0).
    void step_sweep(int sweep, Real dt, const State& x0) const;
    [[nodiscard]] bool in_step() const noexcept { return sweep_ >= 0; }
    /// @brief Hold or follow the sides of the flux variable @p u (before the fluxes of the sweep are computed).
    void follow(const declib::Form& u) const;
    /// @brief limit() with the fluxes of the graph @p G of (@p Y, the flux variable @p u), evaluated into @p fluxes:
    ///        M, the unlimited flux of every limited density, and all of them again for the unit flux variable.
    void limit(const declib::ComposedOperator& G, const State& Y, const declib::Form& u, std::vector<declib::Form>& fluxes) const;
    /**
     * @brief The limited ratios of this sweep.
     * @param M The mass flux.
     * @param unit The mass flux of the unit flux variable with the same face values of h.
     * @param fluxes Of every limited density its unlimited flux.
     * @param units Of every limited density its unlimited flux of the unit flux variable.
     * @throws Error if the sweep takes the last mass out of a cell.
     */
    void limit(const declib::Form& M, const declib::Form& unit, std::span<const declib::Form> fluxes,
               std::span<const declib::Form> units) const;

    /// @brief See the class.
    void statistics(const State& x, StatsRow& row) const;

    /// @brief Subtract from the densities of @p budget the trace that the limiter left in every cell.
    void withhold(State& budget) const;

private:
    /// The bounds of @p q from the ratio @p c, taken into @p lower and @p upper (the wider of the two if @p widen).
    void bounds_of(const Density& q, const declib::Form& c, bool widen) const;

    std::string path_;
    Bounds default_;
    bool caps_sources_ = true;
    std::vector<std::pair<std::string, Bounds>> per_variable_;
    std::size_t ih_ = 0;
    declib::SpacePtr cells_, faces_;
    std::shared_ptr<const declib::FluxLimiter> limiter_;
    std::shared_ptr<const declib::StencilOperator> upwind_, minimum_, maximum_;
    declib::OpPtr d_;
    mutable std::vector<std::pair<declib::SpacePtr, std::shared_ptr<declib::Form>>> free_;
    std::shared_ptr<declib::Form> side_;            // the held flux variable, 0 outside a step
    std::unique_ptr<declib::Form> mass_side_;       // the mass flux whose signs c_up of a density with a force follows
    std::vector<std::pair<std::string, std::size_t>> carried_;
    mutable std::vector<Density> densities_;
    mutable int sweep_ = -1;
    mutable int substeps_ = 1;
    mutable Real dt_ = 0, outflow_number_ = 0;
    struct Work;
    std::unique_ptr<Work> w_;
    ScalarNodes stats_;
};

} // namespace gemina
