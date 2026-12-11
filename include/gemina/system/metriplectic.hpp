/**
 * @file metriplectic.hpp
 * @brief MetriplecticSystem: x_t = sum_i J_i(x) dH + sum_j M_j(x; dH) dS, assembled from YAML.
 */
#pragma once

#include <algorithm>
#include <memory>
#include <vector>

#include "gemina/system/bracket.hpp"
#include "gemina/system/forcing.hpp"
#include "gemina/system/functional.hpp"
#include "gemina/system/system.hpp"

namespace gemina {

/**
 * @brief A system whose variables split into two groups, each group's tendency
 *        depending only on the other group (x_0' = f_0(x_1), x_1' = f_1(x_0)).
 *
 * Staggered integrators (Störmer-Verlet, Yee, compositions,
 * modified-equation leapfrog) need this structure.
 */
class PartitionedSystem {
public:
    virtual ~PartitionedSystem() = default;
    /// @brief True when the system has the structure (some systems only have it for some configurations).
    [[nodiscard]] virtual bool is_partitioned() const = 0;
    /// @brief The variable indices of group @p g (0 or 1).
    [[nodiscard]] virtual const std::vector<std::size_t>& group(std::size_t g) const = 0;
    /// @brief Overwrite the components of group @p g in @p xdot with f_g(x).
    virtual void group_tendency(std::size_t g, const State& x, State& xdot) const = 0;
    /// @brief True when f_0 and f_1 are linear (needed by the modified-equation leapfrog).
    [[nodiscard]] virtual bool is_linear() const = 0;
    /// @brief Why the system is not partitioned, for error messages.
    [[nodiscard]] virtual std::string partition_obstacle() const = 0;
    /// @brief True when forcings take part in the substeps (see Forcing::staggered()).
    [[nodiscard]] virtual bool forced() const { return false; }
    /**
     * @brief Complete a substep of group @p g over an interval of length @p h
     *        with midpoint @p t: @p before is the state before it, @p x the
     *        state after the group's bracket update. Adds the forcings' part.
     */
    virtual void forcing_substep(std::size_t g, Real t, Real h, const State& before, State& x) const
    {
        (void)g, (void)t, (void)h, (void)before, (void)x;
    }
    /// @brief @p out += the @p k-th time derivative of the forcings' tendency at @p t (Forcing::derivative()).
    virtual void forcing_derivative(Real t, int k, State& out) const { (void)t, (void)k, (void)out; }
    /// @brief Advance the forcings' accumulators over a fourth-order update of group @p g (Forcing::accumulate()).
    virtual void forcing_accumulate(std::size_t g, const ForcingInterval& update, State& x) const
    {
        (void)g, (void)update, (void)x;
    }
    /// @brief The variables the forcings introduced (accumulators), in neither group.
    [[nodiscard]] virtual std::vector<std::size_t> forcing_variables() const { return {}; }
};

/**
 * @brief The semi-discrete metriplectic system of a model.
 *
 * YAML (`model` block, `type: metriplectic` or no type):
 * - `poisson_brackets`: list of bracket blocks, each with its `type`,
 * - `metric_brackets`: list of metric bracket blocks (optional),
 * - `hamiltonian`: block with its `type`,
 * - `entropy`: block with its `type` (required with metric brackets),
 * - `variables`: `{tracers: [{name, degree, orientation}, ...]}`, passive tracers,
 * - `forcings`: list of forcing blocks, each with its `type`.
 *
 * The brackets declare their momentum or field variables, the Hamiltonian
 * and the entropy their active quantities, `variables.tracers` the passive
 * ones; every component then checks the variables it reads and binds to the
 * assembled VariableSet.
 *
 * The right-hand side is a sum of terms: `model` (the brackets, and the
 * boundary term of open faces, see boundary_term()) and one per forcing,
 * named by its type. rhs_terms() evaluates a subset, which is what
 * split integrators advance separately.
 */
class MetriplecticSystem final : public System, public PartitionedSystem {
public:
    /// @brief Assemble from the `model` block.
    MetriplecticSystem(std::shared_ptr<const DecContext> ctx, const Config& model);

    [[nodiscard]] const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition& ic, State& x) const override;
    bool exact_state(const InitialCondition& ic, Real t, State& x) const override;
    [[nodiscard]] bool has_exact_variable(std::size_t var) const override
    {
        return !is_accumulator(var) && H_->exact_variable(var);
    }
    /// @brief True for a variable that a forcing introduced (an accumulator).
    [[nodiscard]] bool is_accumulator(std::size_t var) const
    {
        return std::find(accumulators_.begin(), accumulators_.end(), var) != accumulators_.end();
    }
    void rhs(Real t, const State& x, State& xdot) const override;
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override;
    void statistics(Real t, const State& x, StatsRow& row) const override;

    /// @brief Overwrite @p xdot with the selected terms (index 0 = `model`, then the forcings in order).
    void rhs_terms(Real t, const State& x, State& xdot, const std::vector<bool>& terms) const;
    /// @brief Term names: `model`, then the forcings' types.
    [[nodiscard]] const std::vector<std::string>& term_names() const noexcept { return term_names_; }
    /// @brief Every term switched on.
    [[nodiscard]] std::vector<bool> all_terms() const;
    /// @brief The terms named in @p names. @throws ConfigError (naming @p path) for an unknown name.
    [[nodiscard]] std::vector<bool> select_terms(const std::vector<std::string>& names, const std::string& path) const;
    /// @brief True when the model has forcings.
    [[nodiscard]] bool has_forcings() const noexcept { return !forcings_.empty(); }

    /// @brief xdot = sum_i J_i(Y) g + sum_j M_j(Y; g) sigma, the bracket part with frozen gradients.
    void rhs_frozen(const State& Y, const Gradient& g, const Gradient* sigma, State& xdot) const;

    /**
     * @brief Announce to the metric brackets that the next rhs_frozen() is
     *        sweep @p sweep (from 0) of an iteration for one step of size
     *        @p dt (MetricBracket::step_sweep()); a negative @p sweep ends
     *        the step. Returns true if a bracket limits inside the step.
     */
    bool step_sweep(int sweep, Real dt) const;
    /// @brief True when the Hamiltonian can restore the cells' energy balance (Hamiltonian::has_local_energy()).
    [[nodiscard]] bool has_local_energy() const;
    /// @brief Hamiltonian::restore_local_energy() of the model's energy.
    Real restore_local_energy(const State& x0, const Gradient& g, State& x) const;
    /// @brief Hamiltonian::admissible() of the model's energy and, inside a step, MetricBracket::step_admissible()
    ///        of every metric bracket.
    [[nodiscard]] bool admissible(const State& x) const;
    /// @brief Hamiltonian::state_weights() of the model's energy.
    void state_weights(const State& x, State& w) const;

    /**
     * @brief Overwrite @p beta with the boundary term of the open faces
     *        (`transmissive`, `inflow`), the part of the tendency outside the
     *        brackets. Returns false when the model has none.
     */
    bool boundary_term(const State& x, State& beta) const;
    /// @brief Discretize every variable from the fields of @p ic at time 0 (no side effects).
    void discretize_state(const InitialCondition& ic, State& x) const;
    /// @brief Discretize every variable from the fields of @p ic at time @p t; false if a field is not defined then.
    bool discretize_state_at(const InitialCondition& ic, Real t, State& x) const;
    /// @brief Bring the exterior states of the `moving` inflow segments to time @p t (once per time).
    void update_inflow(Real t) const;

    /// @brief H(x).
    [[nodiscard]] Real energy(const State& x) const;
    /// @brief S(x), or 0 without an entropy.
    [[nodiscard]] Real entropy(const State& x) const;
    /// @brief Gradient of H.
    void energy_gradient(const State& x, Gradient& g) const;
    /// @brief Gradient of S (zero without an entropy).
    void entropy_gradient(const State& x, Gradient& g) const;
    /// @brief True when the model has metric brackets.
    [[nodiscard]] bool has_metric() const noexcept { return !metric_.empty(); }
    /// @brief Largest polynomial degree of H and S, or -1 if either is not a polynomial.
    [[nodiscard]] int functional_degree() const;
    /// @brief The Hamiltonian.
    [[nodiscard]] const Hamiltonian& hamiltonian() const noexcept { return *H_; }
    /// @brief The metric brackets, in the order of `model.metric_brackets`.
    [[nodiscard]] const std::vector<std::unique_ptr<MetricBracket>>& metric_brackets() const noexcept { return metric_; }
    /// @brief The entropy, or null.
    [[nodiscard]] const Entropy* entropy_functional() const noexcept { return S_.get(); }
    /// @brief The Poisson brackets, in the order of `model.poisson_brackets`.
    [[nodiscard]] const std::vector<std::unique_ptr<PoissonBracket>>& poisson_brackets() const noexcept { return poisson_; }

    /// @brief <a, P J(x) P b> summed over the Poisson brackets, P the Hamiltonian's constraint (for tests).
    [[nodiscard]] Real poisson_bilinear(const State& x, const Gradient& a, const Gradient& b) const;
    /// @brief Sum of <x_i, g_i> over the variables: the pairing of a state with a gradient.
    [[nodiscard]] Real pair(const State& x, const Gradient& g) const;

    // PartitionedSystem
    [[nodiscard]] bool is_partitioned() const override { return partitioned_ && forcings_staggered(all_terms()); }
    [[nodiscard]] bool forced() const override { return partitioned_ && !forcings_.empty(); }
    void forcing_substep(std::size_t g, Real t, Real h, const State& before, State& x) const override
    {
        forcing_substep(g, t, h, before, x, all_terms());
    }
    /// @brief forcing_substep() with the forcings selected by @p terms.
    void forcing_substep(std::size_t g, Real t, Real h, const State& before, State& x,
                         const std::vector<bool>& terms) const;
    void forcing_derivative(Real t, int k, State& out) const override { forcing_derivative(t, k, out, all_terms()); }
    void forcing_accumulate(std::size_t g, const ForcingInterval& update, State& x) const override
    {
        forcing_accumulate(g, update, x, all_terms());
    }
    [[nodiscard]] std::vector<std::size_t> forcing_variables() const override { return accumulators_; }
    /// @brief forcing_derivative() with the forcings selected by @p terms.
    void forcing_derivative(Real t, int k, State& out, const std::vector<bool>& terms) const;
    /// @brief forcing_accumulate() with the forcings selected by @p terms.
    void forcing_accumulate(std::size_t g, const ForcingInterval& update, State& x,
                            const std::vector<bool>& terms) const;
    /// @brief True when every forcing selected by @p terms can join staggered substeps.
    [[nodiscard]] bool forcings_staggered(const std::vector<bool>& terms) const;
    /// @brief True when the bracket part alone is partitioned (forcings aside).
    [[nodiscard]] bool brackets_partitioned() const noexcept { return partitioned_; }
    [[nodiscard]] const std::vector<std::size_t>& group(std::size_t g) const override { return groups_.at(g); }
    void group_tendency(std::size_t g, const State& x, State& xdot) const override;
    [[nodiscard]] bool is_linear() const override { return linear_; }
    [[nodiscard]] std::string partition_obstacle() const override
    {
        if (partitioned_ && !forcings_staggered(all_terms()))
            return "the model has a forcing that depends on the state, which staggered methods do not advance; use "
                   "a split integrator";
        return obstacle_;
    }

private:
    std::shared_ptr<const DecContext> ctx_;
    VariableSet vars_;
    std::vector<std::unique_ptr<PoissonBracket>> poisson_;
    std::vector<std::unique_ptr<MetricBracket>> metric_;
    std::unique_ptr<Hamiltonian> H_;
    std::unique_ptr<Entropy> S_;
    std::vector<std::unique_ptr<Forcing>> forcings_;
    std::vector<std::size_t> accumulators_; // variables introduced by forcings
    std::vector<std::string> term_names_;
    std::vector<std::shared_ptr<const declib::TopologicalPairing>> pairings_;
    std::unique_ptr<Gradient> scratch_dH_, scratch_dS_;
    std::vector<std::vector<std::size_t>> groups_;
    std::vector<std::size_t> all_;
    bool partitioned_ = false, linear_ = false;
    std::string obstacle_;
    mutable Real H0_ = 0;
    mutable bool have_H0_ = false;
    // Inflow segments and the sources of their exterior states.
    struct Inflow {
        std::size_t segment = 0;
        const InitialCondition* source = nullptr;
        bool moving = false;
        std::string name;
        mutable Real speed = 0; // largest characteristic speed of the exterior state
    };
    void set_inflow(const Inflow& in, Real t) const;
    mutable std::vector<Inflow> inflows_;
    mutable std::vector<std::unique_ptr<InitialCondition>> inflow_sources_;
    mutable bool any_moving_ = false;
    mutable Real inflow_time_ = 0;
    mutable std::unique_ptr<State> inflow_scratch_;
    mutable std::unique_ptr<Gradient> inflow_dH_;
};

/**
 * @brief A MetriplecticSystem restricted to some of its terms, for split integrators.
 *
 * rhs() evaluates the selected terms only; everything else forwards to the
 * full system. It is partitioned when only `model` is selected and the
 * brackets are.
 */
class TermSubsystem final : public System, public PartitionedSystem {
public:
    /// @brief The terms @p terms of @p system (held by reference).
    TermSubsystem(const MetriplecticSystem& system, std::vector<bool> terms);

    [[nodiscard]] const VariableSet& variables() const override { return sys_.variables(); }
    void initialize(const InitialCondition& ic, State& x) const override { sys_.initialize(ic, x); }
    bool exact_state(const InitialCondition& ic, Real t, State& x) const override { return sys_.exact_state(ic, t, x); }
    [[nodiscard]] bool has_exact_variable(std::size_t var) const override { return sys_.has_exact_variable(var); }
    void rhs(Real t, const State& x, State& xdot) const override { sys_.rhs_terms(t, x, xdot, terms_); }
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override { return sys_.max_wavespeed(t, x); }
    void statistics(Real t, const State& x, StatsRow& row) const override { sys_.statistics(t, x, row); }

    /// @brief The full system.
    [[nodiscard]] const MetriplecticSystem& base() const noexcept { return sys_; }
    /// @brief The selected terms (index 0 = `model`, then the forcings).
    [[nodiscard]] const std::vector<bool>& terms() const noexcept { return terms_; }
    /// @brief True when only the `model` term is selected.
    [[nodiscard]] bool brackets_only() const noexcept;

    [[nodiscard]] bool is_partitioned() const override
    {
        return !terms_.empty() && terms_[0] && sys_.brackets_partitioned() && sys_.forcings_staggered(terms_);
    }
    [[nodiscard]] bool forced() const override { return is_partitioned() && !brackets_only(); }
    void forcing_substep(std::size_t g, Real t, Real h, const State& before, State& x) const override
    {
        sys_.forcing_substep(g, t, h, before, x, terms_);
    }
    void forcing_derivative(Real t, int k, State& out) const override { sys_.forcing_derivative(t, k, out, terms_); }
    void forcing_accumulate(std::size_t g, const ForcingInterval& update, State& x) const override
    {
        sys_.forcing_accumulate(g, update, x, terms_);
    }
    [[nodiscard]] std::vector<std::size_t> forcing_variables() const override { return sys_.forcing_variables(); }
    [[nodiscard]] const std::vector<std::size_t>& group(std::size_t g) const override { return sys_.group(g); }
    void group_tendency(std::size_t g, const State& x, State& xdot) const override { sys_.group_tendency(g, x, xdot); }
    [[nodiscard]] bool is_linear() const override { return sys_.is_linear(); }
    [[nodiscard]] std::string partition_obstacle() const override;

private:
    const MetriplecticSystem& sys_;
    std::vector<bool> terms_;
};

/**
 * @brief The metriplectic system behind @p system (itself or a TermSubsystem's
 *        base), or null, and whether only its brackets are being advanced.
 */
struct MetriplecticTarget {
    const MetriplecticSystem* system = nullptr;
    bool brackets_only = false;
};

/// @brief See MetriplecticTarget.
[[nodiscard]] MetriplecticTarget metriplectic_target(const System& system);

} // namespace gemina
