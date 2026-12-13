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
    : comm_(comm), config_(config), config_path_(std::move(config_path))
{
    register_builtin_components();
    Config::clear_defaults_used();
    config_.expect_keys({"mesh", "model", "initial-conditions", "timestepping", "output", "petsc"});

    const Config output = config_.child_or_empty("output");
    output.expect_keys({"directory", "stats_every", "fields_every", "exact_fields", "log_level"});
    if (output.has("log_level")) set_log_level(parse_log_level(output.get<std::string>("log_level")));
    directory_ = output.get<std::string>("directory", "");
    stats_every_ = output.get<int>("stats_every", 1);
    fields_every_ = output.get<int>("fields_every", 0);
    if (stats_every_ < 1) throw ConfigError(output.child("stats_every").path(), "must be at least 1");
    if (fields_every_ < 0) throw ConfigError(output.child("fields_every").path(), "must be 0 or more");
    exact_fields_ = output.get<bool>("exact_fields", false);

    insert_petsc_options(config_.child_or_empty("petsc"));

    ctx_ = DecContext::create(comm_, config_.child("mesh"));

    const Config model = config_.child("model");
    const std::string type = model.get<std::string>("type", "metriplectic");
    system_ = SystemRegistry::instance().create(type, model.has("type") ? model.child("type").path() : model.path(), ctx_,
                                                model);

    const Config icc = config_.child("initial-conditions");
    icc.expect_keys({"name", "params"});
    ic_ = InitialConditionRegistry::instance().create(icc.get<std::string>("name"), icc.child("name").path(), ctx_,
                                                      icc.child_or_empty("params"));

    state_ = std::make_unique<State>(system_->variables().make_state());
    system_->initialize(*ic_, *state_);
    exact_ = std::make_unique<State>(system_->variables().make_state());
    // An exact solution has to hold after the start too: in an inhomogeneous medium the Maxwell
    // initial conditions only give the initial state.
    // A flow map known at multiples of its period only gives the exact solution at those times.
    has_exact_ = (system_->exact_state(*ic_, 1.0, *exact_) || system_->exact_at_some_times_only()) &&
                 system_->exact_state(*ic_, 0.0, *exact_);
    exact_now_ = has_exact_;
    if (has_exact_ && FormMeasures::available(*ctx_)) {
        try {
            for (const auto& v : system_->variables().all())
                measures_.push_back(std::make_unique<FormMeasures>(ctx_->space(v.type)));
        } catch (const std::exception&) {
            // A space whose dual cells are laid out differently has no measures: only error_<var> then.
            measures_.clear();
        }
    }
    if (exact_fields_ && !has_exact_)
        throw ConfigError(output.child("exact_fields").path(), "the initial condition has no exact solution to write");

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
        dt_ = cfl * ctx_->min_spacing() / speed;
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
}

Simulation::~Simulation() = default;

StatsRow Simulation::collect(long step) const
{
    StatsRow row;
    row.add("step", static_cast<double>(step));
    row.add("time", t_);
    row.add("dt", dt_);
    system_->statistics(t_, *state_, row);
    integrator_->statistics(row);
    integrator_->state_statistics(*system_, *state_, t_, dt_, row);
    if (row.contains("shadow_energy")) {
        // Relative to the first row (the initial state); 0 on that row.
        const Real s = row.get("shadow_energy");
        const Real s0 = history_.empty() ? s : history_.front().get("shadow_energy");
        row.add("shadow_energy_change", s0 != 0 ? (s - s0) / std::abs(s0) : s - s0);
    }
    if (has_exact_) {
        for (std::size_t i = 0; i < system_->variables().size(); ++i) {
            if (!system_->has_exact_variable(i)) continue;
            const std::string& name = system_->variables()[i].name;
            const FormMeasures* m = measures_.empty() ? nullptr : measures_[i].get();
            const int r = m ? m->rank() : 1;
            if (!exact_now_) {
                const Real nan = std::numeric_limits<Real>::quiet_NaN();
                row.add("error_" + name, nan);
                if (!m) continue;
                for (const char* norm : {"l1", "l2", "linf"}) {
                    row.add(std::string("error_") + norm + "_" + name, nan);
                    for (int c = 0; c < r && r > 1; ++c)
                        row.add(std::string("error_") + norm + "_" + name + "_" + std::to_string(c), nan);
                }
                continue;
            }
            declib::Form diff = (*state_)[i].copy();
            diff.axpy(-1, (*exact_)[i]);
            const Real ref = (*exact_)[i].norm2();
            row.add("error_" + name, ref > 0 ? diff.norm2() / ref : diff.norm2());
            if (!m) continue;
            const std::vector<std::pair<const char*, std::vector<Real>>> fibers{
                {"l1", r > 1 ? m->fiber_l1(diff) : std::vector<Real>{}},
                {"l2", r > 1 ? m->fiber_l2(diff) : std::vector<Real>{}},
                {"linf", r > 1 ? m->fiber_linf(diff) : std::vector<Real>{}}};
            row.add("error_l1_" + name, m->l1(diff));
            row.add("error_l2_" + name, m->l2(diff));
            row.add("error_linf_" + name, m->linf(diff));
            for (const auto& [norm, values] : fibers)
                for (std::size_t c = 0; c < values.size(); ++c)
                    row.add(std::string("error_") + norm + "_" + name + "_" + std::to_string(c), values[c]);
        }
    }
    return row;
}

void Simulation::run()
{
    RunMetadata meta;
    meta.config_path = config_path_;
    meta.started_at = utc_now();
    if (!directory_.empty()) {
        int rank = 0;
        MPI_Comm_rank(comm_, &rank);
        if (rank == 0) std::filesystem::create_directories(directory_);
        MPI_Barrier(comm_);
    }
    StatisticsWriter stats(comm_, directory_.empty() ? "" : directory_ + "/statistics.h5");
    FieldWriter fields(system_->variables(), directory_);
    FieldWriter exact_fields(system_->variables(), exact_fields_ ? directory_ : std::string(), "exact");
    // The exact solution at the current time, next to the state in fields.h5.
    auto write_fields = [&]() {
        fields.write(*state_, t_);
        if (exact_fields_ && system_->exact_state(*ic_, t_, *exact_)) exact_fields.write(*exact_, t_);
    };
    {
        std::ostringstream msg;
        msg << "gemina-run: " << system_->variables().size() << " variable(s), " << integrator_->name() << ", dt = " << dt_
            << ", " << num_steps_ << " steps" << (adaptive_ ? " (adaptive: of the initial state)" : "");
        log(comm_, LogLevel::Info, msg.str());
    }

    auto record = [&](long step) {
        exact_now_ = has_exact_ && system_->exact_state(*ic_, t_, *exact_);
        StatsRow row = collect(step);
        for (const auto& [k, v] : row.entries()) {
            // Errors are NaN where the exact solution is not known.
            if (!exact_now_ && k.rfind("error_", 0) == 0) continue;
            if (!std::isfinite(v)) throw Error("statistic '" + k + "' is not finite at step " + std::to_string(step));
        }
        stats.write(row);
        history_.push_back(std::move(row));
    };

    const auto start = std::chrono::steady_clock::now();
    meta.status = "running";
    try {
        record(0);
        write_fields();
        for (long n = 1; adaptive_ ? t_ < final_time_ : n <= num_steps_; ++n) {
            if (adaptive_) {
                // The rest of the run in equal steps within the budget of the current state.
                const Real speed = system_->max_wavespeed(t_, *state_);
                if (!(speed > 0)) throw Error("adaptive time step: the state has no wave speed");
                const Real left = final_time_ - t_;
                const Real k = std::max<Real>(1, std::ceil(left * speed / (cfl_ * ctx_->min_spacing()) - 1e-12));
                dt_ = left / k;
                num_steps_ = n + static_cast<long>(k) - 1;
            }
            try {
                integrator_->step(*system_, *state_, t_, dt_);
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
