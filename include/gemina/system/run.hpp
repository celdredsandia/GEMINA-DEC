/**
 * @file run.hpp
 * @brief What every kind of run shares (context, model, initial state, exact solution, output), and make_run().
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/discrete/form_measures.hpp"
#include "gemina/io/output_frame.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/system.hpp"

namespace gemina {

/**
 * @brief The construction that the three kinds of run share.
 *
 * A configuration has the sections `mesh`, `model`, `initial-conditions`,
 * `output`, `petsc` and exactly one run block: `timestepping` (Simulation),
 * `steady` (SteadyRun) or `eigen` (EigenRun). The constructor reads
 * `output` and `petsc`, builds the mesh, the model and the initial
 * condition, fills the initial state and, when the model knows it, the
 * exact solution at the start; the derived class reads its own block.
 *
 * With a `scales` block (Scales, time runs only) the mesh, the model and the state are in scaled variables,
 * while times, the time step and, unless `output.units` is `scaled`, all output are in the configuration's units.
 *
 * `output` keys: `units` (`physical`, the default, or `scaled`), `directory` (empty or absent: nothing written),
 * `stats_every` and `fields_every` (time runs), `exact_fields`, `log_level`.
 */
class ModelRun {
public:
    virtual ~ModelRun();
    ModelRun(const ModelRun&) = delete;
    ModelRun& operator=(const ModelRun&) = delete;

    /// @brief Run and write all output. @throws Error if the run fails.
    virtual void run() = 0;
    /**
     * @brief On more than one rank, abort the job (MPI_Abort) when the run fails on some ranks
     *        only, after writing run-metadata.yaml from the failing rank, instead of throwing.
     *        gemina-run sets it; the default (false) throws, as tests expect.
     */
    void set_abort_on_local_error(bool on) noexcept { abort_on_local_error_ = on; }

    /// @brief The model.
    [[nodiscard]] const System& system() const noexcept { return *system_; }
    /// @brief The mesh and its boundaries.
    [[nodiscard]] const DecContext& context() const noexcept { return *ctx_; }
    /// @brief The current state (the initial state before run()), in scaled variables with a `scales` block.
    [[nodiscard]] State& state() noexcept { return *state_; }
    /// @brief The initial condition of the run (also the source of its exact solution).
    [[nodiscard]] const InitialCondition& initial_condition() const noexcept { return *ic_; }
    /// @brief Model time, in the configuration's units.
    [[nodiscard]] Real time() const noexcept { return t_; }
    /// @brief Statistics rows written so far (kept in memory as well).
    [[nodiscard]] const std::vector<StatsRow>& history() const noexcept { return history_; }
    /// @brief The resolved configuration.
    [[nodiscard]] const Config& config() const noexcept { return config_; }

protected:
    /// @brief Shared construction; @p kind is the run block the derived class reads.
    /// @throws ConfigError if the configuration's run block is not @p kind, or for any shared problem.
    ModelRun(MPI_Comm comm, const Config& config, std::string config_path, const std::string& kind);

    /**
     * @brief Add the error columns against the exact solution at the current time:
     *        `error_<var>` (relative coefficient 2-norm) and
     *        `error_l1_<var>`, `error_l2_<var>`, `error_linf_<var>` (per fiber component
     *        too for bundles), NaN where the exact solution is not known now.
     */
    void add_errors(StatsRow& row) const;
    /// @brief The size of the solver's unit of time: 1 without scales.
    [[nodiscard]] Real time_size() const { return ctx_->size(Unit::time()); }
    /// @brief Update the exact solution to time @p t (in the configuration's units); true when it is known there.
    bool refresh_exact(Real t);
    /// @brief Create the output directory (collective).
    void make_directory() const;
    /// @brief Throw if a statistic other than an unknown error is not finite.
    void check_finite(const StatsRow& row, const std::string& where) const;

    MPI_Comm comm_;
    bool abort_on_local_error_ = false;
    Config config_;
    std::string config_path_;
    std::shared_ptr<const DecContext> ctx_;
    std::unique_ptr<System> system_;
    std::unique_ptr<OutputFrame> frame_; ///< the units of the output
    bool scaled_output_ = false;         ///< output.units: scaled
    std::unique_ptr<InitialCondition> ic_;
    std::unique_ptr<State> state_;
    std::unique_ptr<State> exact_;
    bool has_exact_ = false;
    Real exact_time_ = 0;    ///< the time of exact_, in the solver's variables
    bool exact_now_ = false; ///< the exact solution is known at t_ (exact_ holds it)
    std::vector<std::unique_ptr<FormMeasures>> measures_; ///< per variable, for the error norms
    std::vector<std::unique_ptr<declib::Form>> interior_;  ///< per variable, interior_mask() with `output.wall_layer`; else empty
    bool exact_fields_ = false; ///< output.exact_fields: also write the exact solution to exact.h5
    Real t_ = 0;
    int stats_every_ = 1, fields_every_ = 0;
    std::string directory_;
    std::vector<StatsRow> history_;
};

/**
 * @brief The run a configuration asks for: a Simulation (`timestepping`),
 *        a SteadyRun (`steady`) or an EigenRun (`eigen`).
 * @throws ConfigError unless exactly one of the three blocks is given, or for any problem in @p config.
 */
[[nodiscard]] std::unique_ptr<ModelRun> make_run(MPI_Comm comm, const Config& config, std::string config_path = "");

} // namespace gemina
