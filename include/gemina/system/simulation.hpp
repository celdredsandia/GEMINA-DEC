/**
 * @file simulation.hpp
 * @brief A run assembled from a configuration: context, model, initial state, integrator and output.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/io/field_writer.hpp"
#include "gemina/system/run.hpp"
#include "gemina/time/integrator.hpp"

namespace gemina {

/**
 * @brief Everything gemina-run does, as a class that tests can drive directly.
 *
 * The time run of a configuration with a `timestepping` block (see
 * ModelRun for the shared sections). Construction builds and validates every
 * component (so `--validate` is construction without run()); run() advances
 * the state and writes statistics, fields and provenance.
 *
 * `timestepping` keys: `method`, an optional block named after the method,
 * `dt` or `cfl` (dt = cfl h / wavespeed), and `num_steps` or `final_time`
 * (with `final_time`, dt is shortened so that the steps end on it).
 *
 * `output` keys: `directory` (empty or absent: nothing written), `stats_every`
 * (default 1), `fields_every` (default 0: initial and final state only),
 * `exact_fields`, `log_level`.
 *
 * When the model has an exact solution, each statistics row holds, per
 * variable, `error_<var>` (the relative coefficient 2-norm of the error) and,
 * on rectilinear meshes, `error_l1_<var>`, `error_l2_<var>` and
 * `error_linf_<var>` (FormMeasures), with `error_l1_<var>_<c>` and so on per
 * fiber component c of bundles of rank above 1. Where the exact solution is
 * known at some times only (System::exact_at_some_times_only()) the errors
 * are NaN at the other times.
 */
class Simulation final : public ModelRun {
public:
    /// @brief Assemble a run. @throws ConfigError for any problem in @p config.
    Simulation(MPI_Comm comm, const Config& config, std::string config_path = "");
    ~Simulation() override;

    /// @brief Run to the end and write all output. @throws Error if the state stops being finite.
    void run() override;

    /// @brief The time step (with `timestepping.adaptive`: of the last step taken, or the first before run()).
    [[nodiscard]] Real dt() const noexcept { return dt_; }
    /// @brief Number of steps run() takes (with `timestepping.adaptive`: an estimate before run(), the count after).
    [[nodiscard]] long num_steps() const noexcept { return num_steps_; }

private:
    StatsRow collect(long step) const;

    std::unique_ptr<Integrator> integrator_;
    Real dt_ = 0;
    long num_steps_ = 0;
    bool adaptive_ = false; ///< timestepping.adaptive: dt from cfl and the current wave speeds before every step
    Real cfl_ = 0, final_time_ = 0;
};

} // namespace gemina
