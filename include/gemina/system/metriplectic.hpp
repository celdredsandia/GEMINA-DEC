/**
 * @file metriplectic.hpp
 * @brief MetriplecticSystem: x_t = sum_i J_i(x) dH + sum_j M_j(x; dH) dS, assembled from YAML.
 */
#pragma once

#include <memory>
#include <vector>

#include "gemina/system/bracket.hpp"
#include "gemina/system/functional.hpp"
#include "gemina/system/system.hpp"

namespace gemina {

/**
 * @brief A system whose variables split into two groups, each group's tendency
 *        depending only on the other group (x_0' = f_0(x_1), x_1' = f_1(x_0)).
 *
 * Staggered integrators (Störmer-Verlet, compositions, staggered
 * Adams-Bashforth, leapfrog) need this structure.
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
};

/**
 * @brief The semi-discrete metriplectic system of a model.
 *
 * YAML (`model` block, `type: metriplectic` or no type):
 * - `poisson_brackets`: list of bracket blocks, each with its `type`,
 * - `metric_brackets`: list of metric bracket blocks (optional),
 * - `hamiltonian`: block with its `type`,
 * - `entropy`: block with its `type` (required with metric brackets).
 *
 * The brackets declare their variables, the Hamiltonian checks that the
 * variables it reads exist, and every component then binds to the
 * assembled VariableSet.
 */
class MetriplecticSystem final : public System, public PartitionedSystem {
public:
    /// @brief Assemble from the `model` block.
    MetriplecticSystem(std::shared_ptr<const DecContext> ctx, const Config& model);

    [[nodiscard]] const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition& ic, State& x) const override;
    bool exact_state(const InitialCondition& ic, Real t, State& x) const override;
    void rhs(Real t, const State& x, State& xdot) const override;
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override;
    void statistics(Real t, const State& x, StatsRow& row) const override;

    /// @brief xdot = sum_i J_i(Y) g + sum_j M_j(Y; g) sigma, the bracket part with frozen gradients.
    void rhs_frozen(const State& Y, const Gradient& g, const Gradient* sigma, State& xdot) const;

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

    /// @brief <a, P J(x) P b> summed over the Poisson brackets, P the Hamiltonian's constraint (for tests).
    [[nodiscard]] Real poisson_bilinear(const State& x, const Gradient& a, const Gradient& b) const;
    /// @brief Sum of <x_i, g_i> over the variables: the pairing of a state with a gradient.
    [[nodiscard]] Real pair(const State& x, const Gradient& g) const;

    // PartitionedSystem
    [[nodiscard]] bool is_partitioned() const override { return partitioned_; }
    [[nodiscard]] const std::vector<std::size_t>& group(std::size_t g) const override { return groups_.at(g); }
    void group_tendency(std::size_t g, const State& x, State& xdot) const override;
    [[nodiscard]] bool is_linear() const override { return linear_; }
    [[nodiscard]] std::string partition_obstacle() const override { return obstacle_; }

private:
    std::shared_ptr<const DecContext> ctx_;
    VariableSet vars_;
    std::vector<std::unique_ptr<PoissonBracket>> poisson_;
    std::vector<std::unique_ptr<MetricBracket>> metric_;
    std::unique_ptr<Hamiltonian> H_;
    std::unique_ptr<Entropy> S_;
    std::vector<std::shared_ptr<const declib::TopologicalPairing>> pairings_;
    std::unique_ptr<Gradient> scratch_dH_, scratch_dS_;
    std::vector<std::vector<std::size_t>> groups_;
    std::vector<std::size_t> all_;
    bool partitioned_ = false, linear_ = false;
    std::string obstacle_;
    mutable Real H0_ = 0;
    mutable bool have_H0_ = false;
};

} // namespace gemina
