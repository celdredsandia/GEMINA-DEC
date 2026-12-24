/**
 * @file split.hpp
 * @brief Operator splitting over the terms of a metriplectic model.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/system/metriplectic.hpp"
#include "gemina/time/integrator.hpp"

namespace gemina {

/**
 * @brief Lie or Strang splitting over groups of terms, each group with its
 *        own integrator and number of subcycles (DIMSWE's LieSplit).
 *
 * YAML (`timestepping.split` block):
 * - `scheme` (`lie`): `lie` (groups in order, each over dt) or `strang`
 *   (groups 1..m-1 over dt/2, group m over dt, then back over dt/2),
 * - `groups`: list of `{terms: [...], method: ..., subcycles: 1, <method>: {...}}`.
 *   `terms` names `model` (the brackets), forcings by type and metric
 *   brackets by type; every term must be in exactly one group. A metric
 *   bracket that a group names is taken out of `model`; the others stay in
 *   it.
 *
 * A typical moist run advances the brackets with an energy-conserving or
 * Runge-Kutta method and the phase changes with SaturationAdjustment, so
 * both steps conserve energy. Statistics of the group integrators are
 * prefixed with `group<i>_`.
 */
class SplitIntegrator final : public Integrator {
public:
    /// @brief Build from the `split` block.
    explicit SplitIntegrator(const Config& block);
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "split"; }
    /// @brief False: the groups' integrators are checked with their own terms.
    [[nodiscard]] bool uses_tendency() const override { return false; }
    void check(const System& system, const std::string& path) const override;
    void statistics(StatsRow& row) const override;

private:
    struct Group {
        std::vector<std::string> terms;
        std::string terms_path;
        int subcycles = 1;
        std::unique_ptr<Integrator> integrator;
    };
    void build_views(const MetriplecticSystem& sys, const std::string& path) const;
    void advance(std::size_t g, State& x, Real t, Real dt);

    bool strang_ = false;
    std::vector<Group> groups_;
    mutable const MetriplecticSystem* viewed_ = nullptr;
    mutable std::vector<std::unique_ptr<TermSubsystem>> views_;
};

/// @brief Register `split`.
void register_split_integrator();

} // namespace gemina
