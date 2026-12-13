/**
 * @file simulation.hpp
 * @brief A run assembled from a configuration: context, model, initial state, integrator and output.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/discrete/form_measures.hpp"
#include "gemina/io/field_writer.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/system.hpp"
#include "gemina/time/integrator.hpp"

namespace gemina {

/**
 * @brief Everything gemina-run does, as a class that tests can drive directly.
 *
 * Top-level sections: `mesh`, `model`, `initial-conditions`, `timestepping`,
 * `output`, `petsc`. Construction builds and validates every component (so
 * `--validate` is construction without run()); run() advances the state and
 * writes statistics, fields and provenance.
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
class Simulation {
public:
    /// @brief Assemble a run. @throws ConfigError for any problem in @p config.
    Simulation(MPI_Comm comm, const Config& config, std::string config_path = "");
    ~Simulation();

    /// @brief Run to the end and write all output. @throws Error if the state stops being finite.
    void run();
    /**
     * @brief On more than one rank, abort the job (MPI_Abort) when a step fails on some ranks,
     *        after writing run-metadata.yaml from the failing rank, instead of throwing (the other
     *        ranks would wait forever in a collective call). gemina-run sets it; the default
     *        (false) throws, as tests expect.
     */
    void set_abort_on_local_error(bool on) noexcept { abort_on_local_error_ = on; }

    /// @brief The model.
    [[nodiscard]] const System& system() const noexcept { return *system_; }
    /// @brief The mesh and its boundaries.
    [[nodiscard]] const DecContext& context() const noexcept { return *ctx_; }
    /// @brief The current state.
    [[nodiscard]] State& state() noexcept { return *state_; }
    /// @brief The initial condition of the run (also the source of its exact solution).
    [[nodiscard]] const InitialCondition& initial_condition() const noexcept { return *ic_; }
    /// @brief The time step (with `timestepping.adaptive`: of the last step taken, or the first before run()).
    [[nodiscard]] Real dt() const noexcept { return dt_; }
    /// @brief Number of steps run() takes (with `timestepping.adaptive`: an estimate before run(), the count after).
    [[nodiscard]] long num_steps() const noexcept { return num_steps_; }
    /// @brief Model time.
    [[nodiscard]] Real time() const noexcept { return t_; }
    /// @brief Statistics rows written so far (kept in memory as well).
    [[nodiscard]] const std::vector<StatsRow>& history() const noexcept { return history_; }
    /// @brief The resolved configuration.
    [[nodiscard]] const Config& config() const noexcept { return config_; }

private:
    StatsRow collect(long step) const;

    MPI_Comm comm_;
    bool abort_on_local_error_ = false;
    Config config_;
    std::string config_path_;
    std::shared_ptr<const DecContext> ctx_;
    std::unique_ptr<System> system_;
    std::unique_ptr<InitialCondition> ic_;
    std::unique_ptr<Integrator> integrator_;
    std::unique_ptr<State> state_;
    std::unique_ptr<State> exact_;
    bool has_exact_ = false;
    bool exact_now_ = false; ///< the exact solution is known at t_ (exact_ holds it)
    std::vector<std::unique_ptr<FormMeasures>> measures_; ///< per variable, for the error norms (rectilinear meshes)
    bool exact_fields_ = false; ///< output.exact_fields: also write the exact solution to exact.h5
    Real dt_ = 0, t_ = 0;
    long num_steps_ = 0;
    bool adaptive_ = false; ///< timestepping.adaptive: dt from cfl and the current wave speeds before every step
    Real cfl_ = 0, final_time_ = 0;
    int stats_every_ = 1, fields_every_ = 0;
    std::string directory_;
    std::vector<StatsRow> history_;
};

} // namespace gemina
