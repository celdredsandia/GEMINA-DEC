#include "gemina/system/simulation.hpp"

#include <cstdio>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>
#include <sstream>

#include "gemina/core/logging.hpp"
#include "gemina/core/petsc_options.hpp"
#include "gemina/io/metadata.hpp"
#include "gemina/system/components.hpp"

namespace gemina {

Simulation::Simulation(MPI_Comm comm, const Config& config, std::string config_path)
    : ModelRun(comm, config, std::move(config_path), "timestepping")
{
    const Config ts = config_.child("timestepping");
    const auto method = ts.get<std::string>("method");
    std::vector<std::string> allowed{"method", "dt", "cfl", "adaptive", "num_steps", "final_time", method};
    ts.expect_keys(allowed);
    integrator_ = IntegratorRegistry::instance().create(method, ts.child("method").path(), ts.child_or_empty(method));
    check_integrator(*integrator_, *system_, ts.child("method").path());

    // A null value counts as absent, so a sweep can switch from cfl to dt with "cfl: null".
    auto given = [&ts](const char* key) { return ts.has(key) && !ts.child(key).is_null(); };
    if (given("dt") == given("cfl")) throw ConfigError(ts.path(), "give exactly one of dt and cfl");
    if (given("dt")) {
        dt_ = ts.get<Real>("dt");
    } else {
        const Real cfl = ts.get<Real>("cfl");
        const Real speed = system_->max_wavespeed(0.0, *state_);
        if (!(speed > 0)) throw ConfigError(ts.child("cfl").path(), "the model has no wave speed; give dt instead");
        dt_ = cfl * ctx_->min_spacing() / speed * time_size();
    }
    if (!(dt_ > 0)) throw ConfigError(ts.path(), "the time step must be positive");
    if (given("num_steps") == given("final_time"))
        throw ConfigError(ts.path(), "give exactly one of num_steps and final_time");
    if (given("num_steps")) {
        num_steps_ = ts.get<long>("num_steps");
        if (num_steps_ < 0) throw ConfigError(ts.child("num_steps").path(), "must be 0 or more");
    } else {
        const Real T = ts.get<Real>("final_time");
        if (!(T >= 0)) throw ConfigError(ts.child("final_time").path(), "must be 0 or more");
        num_steps_ = static_cast<long>(std::ceil(T / dt_ - 1e-12));
        if (num_steps_ > 0) dt_ = T / static_cast<Real>(num_steps_);
        final_time_ = T;
    }
    // adaptive: the step follows the wave speeds of the current state.
    adaptive_ = ts.get<bool>("adaptive", false);
    if (adaptive_) {
        const std::string where = ts.child("adaptive").path();
        if (!given("cfl")) throw ConfigError(where, "an adaptive step needs cfl");
        if (!given("final_time")) throw ConfigError(where, "an adaptive step needs final_time");
        if (!integrator_->variable_step())
            throw ConfigError(where, "'" + method + "' needs steps of equal length");
        cfl_ = ts.get<Real>("cfl");
    }
    if (frame_->converts()) (void)collect(0); // a statistic without a unit stops the run now
}

Simulation::~Simulation() = default;

StatsRow Simulation::collect(long step) const
{
    StatsRow row;
    // Times are in the configuration's units here; the model and the integrator see them over the time scale.
    const Real T = time_size(), shown = scaled_output_ ? T : 1;
    row.add("step", static_cast<double>(step), Unit::one());
    row.add("time", t_ / shown, Unit::one());
    row.add("dt", dt_ / shown, Unit::one());
    system_->statistics(t_ / T, *state_, row);
    integrator_->statistics(row);
    integrator_->state_statistics(*system_, *state_, t_ / T, dt_ / T, row);
    if (row.contains("shadow_energy")) {
        // Relative to the first row (the initial state); 0 on that row.
        const Real s = row.get("shadow_energy");
        const Real unit = scaled_output_ ? 1 : ctx_->size(Unit::energy()); // the history is in the units of the output
        const Real s0 = history_.empty() ? s : history_.front().get("shadow_energy") / unit;
        row.add("shadow_energy_change", s0 != 0 ? (s - s0) / std::abs(s0) : s - s0, s0 != 0 ? Unit::one() : Unit::energy());
    }
    add_errors(row);
    return frame_->row(row);
}

void Simulation::run()
{
    RunMetadata meta;
    meta.config_path = config_path_;
    if (const Scales* s = ctx_->scales()) {
        meta.scales = s->summary();
        meta.output_units = scaled_output_ ? "scaled" : "physical";
    }
    meta.started_at = utc_now();
    make_directory();
    StatisticsWriter stats(comm_, directory_.empty() ? "" : directory_ + "/statistics.h5");
    const Real T = time_size(), shown = scaled_output_ ? T : 1;
    FieldWriter fields(frame_->variables(), directory_);
    FieldWriter exact_fields(frame_->variables(), exact_fields_ ? directory_ : std::string(), "exact");
    // The exact solution at the current time, next to the state in fields.h5.
    auto write_fields = [&]() {
        if (!fields.enabled()) return;
        fields.write(frame_->state(*state_), t_ / shown);
        for (const auto& f : system_->diagnostic_fields(*state_))
            fields.write_form(frame_->field(f.form, f.unit), f.name, t_ / shown);
        if (exact_fields_ && system_->exact_state(*ic_, t_ / T, *exact_))
            exact_fields.write(frame_->state(*exact_), t_ / shown);
    };
    {
        std::ostringstream msg;
        msg << "gemina-run: " << system_->variables().size() << " variable(s), " << integrator_->name() << ", dt = " << dt_
            << ", " << num_steps_ << " steps" << (adaptive_ ? " (adaptive: of the initial state)" : "");
        log(comm_, LogLevel::Info, msg.str());
    }

    auto record = [&](long step) {
        refresh_exact(t_);
        StatsRow row = collect(step);
        check_finite(row, "at step " + std::to_string(step));
        stats.write(row);
        history_.push_back(std::move(row));
    };

    const auto start = std::chrono::steady_clock::now();
    meta.status = "running";
    try {
        record(0);
        write_fields();
        for (const auto& [name, f] : system_->static_fields()) fields.write_form(f, name);
        for (long n = 1; adaptive_ ? t_ < final_time_ : n <= num_steps_; ++n) {
            if (adaptive_) {
                // The rest of the run in equal steps within the budget of the current state.
                const Real speed = system_->max_wavespeed(t_ / T, *state_);
                if (!(speed > 0)) throw Error("adaptive time step: the state has no wave speed");
                const Real left = final_time_ - t_;
                const Real k = std::max<Real>(1, std::ceil(left * speed / (cfl_ * ctx_->min_spacing() * T) - 1e-12));
                dt_ = left / k;
                num_steps_ = n + static_cast<long>(k) - 1;
            }
            try {
                integrator_->step(*system_, *state_, t_ / T, dt_ / T);
            } catch (const std::exception& e) {
                // A failure inside a step (a state leaving the equation of state's domain) is usually
                // seen by some ranks only, while the others wait in a collective call: record it from
                // this rank and abort, rather than hang.
                int size = 1, rank = 0;
                MPI_Comm_size(comm_, &size);
                MPI_Comm_rank(comm_, &rank);
                if (abort_on_local_error_ && size > 1) {
                    meta.status = "failed (rank " + std::to_string(rank) + "): " + e.what();
                    meta.steps = n - 1;
                    meta.final_time = t_;
                    meta.finished_at = utc_now();
                    write_run_files(MPI_COMM_SELF, directory_, config_, meta);
                    std::fprintf(stderr, "error (rank %d): %s\n", rank, e.what());
                    std::fflush(stderr);
                    MPI_Abort(comm_, 1);
                }
                throw;
            }
            const bool last = n == num_steps_;
            t_ = adaptive_ ? (last ? final_time_ : t_ + dt_) : n * dt_;
            if (n % stats_every_ == 0 || last) record(n);
            if ((fields_every_ > 0 && n % fields_every_ == 0) || (last && (fields_every_ == 0 || n % fields_every_ != 0)))
                write_fields();
        }
        meta.status = "completed";
    } catch (const std::exception& e) {
        meta.status = std::string("failed: ") + e.what();
        meta.steps = static_cast<long>(history_.empty() ? 0 : history_.back().get("step"));
        meta.finished_at = utc_now();
        meta.final_time = t_;
        stats.flush();
        write_run_files(comm_, directory_, config_, meta);
        throw;
    }
    stats.close();
    fields.close();
    exact_fields.close();
    meta.wall_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    meta.steps = num_steps_;
    meta.final_time = t_;
    meta.finished_at = utc_now();
    write_run_files(comm_, directory_, config_, meta);
    std::ostringstream msg;
    msg << "gemina-run: finished " << num_steps_ << " steps in " << meta.wall_seconds << " s";
    log(comm_, LogLevel::Info, msg.str());
}

} // namespace gemina
