#include "gemina/system/steady_run.hpp"

#include <chrono>
#include <sstream>

#include <declib/solvers/nonlinear_solver.hpp>
#include <petscsnes.h>

#include "gemina/core/logging.hpp"
#include "gemina/io/field_writer.hpp"
#include "gemina/io/metadata.hpp"
#include "gemina/system/linearizable.hpp"
#include "gemina/system/steady.hpp"
#include "solver_cost.hpp"

namespace gemina {

SteadyRun::SteadyRun(MPI_Comm comm, const Config& config, std::string config_path)
    : ModelRun(comm, config, std::move(config_path), "steady")
{
    const Config s = config_.child("steady");
    if (!s.is_null() && !s.is_map()) throw ConfigError(s.path(), "expected a map (or {} for the defaults)");
    if (!s.is_null()) s.expect_keys({"time", "rtol", "atol", "max_iterations", "cost"});
    t_ = s.is_null() ? 0 : s.get<Real>("time", 0.0);
    rtol_ = s.is_null() ? rtol_ : s.get<Real>("rtol", rtol_);
    atol_ = s.is_null() ? atol_ : s.get<Real>("atol", atol_);
    max_iterations_ = s.is_null() ? max_iterations_ : s.get<int>("max_iterations", max_iterations_);
    cost_ = !s.is_null() && s.get<bool>("cost", false);
    if (cost_ && !dynamic_cast<const SteadySystem*>(system_.get()))
        throw ConfigError(s.child("cost").path(), "needs a model with a linear steady problem of its own (hodge-laplacian)");
    if (!(rtol_ > 0)) throw ConfigError(s.child("rtol").path(), "must be positive");
    if (!(atol_ >= 0)) throw ConfigError(s.child("atol").path(), "must not be negative");
    if (max_iterations_ < 1) throw ConfigError(s.child("max_iterations").path(), "must be at least 1");
    if (!dynamic_cast<const SteadySystem*>(system_.get()) && !as_linearizable(*system_))
        throw ConfigError(s.path(), "a steady run needs a model with a linearization: " +
                                        linearization_obstacle(*system_));
}

SteadyRun::~SteadyRun() = default;

void SteadyRun::solve()
{
    const MPI_Comm comm = comm_;
    State& x = *state_;
    if (const auto* own = dynamic_cast<const SteadySystem*>(system_.get())) {
        const auto problem = own->steady_problem(t_);
        declib::LinearSolverOptions options{
            .prefix = "steady_",
            .rtol = rtol_,
            .atol = atol_,
            .max_it = 10000,
            .throw_on_divergence = false,
            .initial_guess_nonzero = false,
            .mat_type = MATAIJ,
            .field_splits = {},
        };
        own->steady_solver_options(options);
        declib::LinearSolver solver(comm, options);
        cost_row_.clear();
        using Clock = std::chrono::steady_clock;
        const auto seconds = [comm](Clock::time_point from) {
            double s = std::chrono::duration<double>(Clock::now() - from).count();
            MPI_Allreduce(MPI_IN_PLACE, &s, 1, MPI_DOUBLE, MPI_MAX, comm);
            return s;
        };
        auto start = Clock::now();
        solver.set_problem(problem);
        const KSP ksp = reinterpret_cast<KSP>(solver.ksp());
        if (ksp) own->steady_solver_setup(ksp);
        if (cost_) {
            // The factorizations, which would otherwise be part of the first solve.
            if (ksp && (KSPSetUp(ksp) || KSPSetUpOnBlocks(ksp))) throw Error("steady run: PETSc error in KSPSetUp");
            cost_row_.emplace_back("setup_seconds", seconds(start));
            start = Clock::now();
        }
        declib::MultiForm u = problem->domain()->zeros();
        declib::SolveResult r;
        if (problem->is_single()) {
            declib::Form v = problem->domain()->component(0)->zeros();
            r = solver.solve(v);
            VecCopy(v.global_vec(), u.global_vec());
        } else {
            r = solver.solve(u);
        }
        if (cost_) {
            cost_row_.emplace_back("solve_seconds", seconds(start));
            Mat A = nullptr;
            if (ksp && KSPGetOperators(ksp, &A, nullptr)) throw Error("steady run: PETSc error in KSPGetOperators");
            cost_row_.emplace_back("nonzeros", stored_nonzeros(A));
            if (ksp) {
                const auto blocks = block_iterations(ksp);
                for (std::size_t i = 0; i < blocks.size(); ++i)
                    cost_row_.emplace_back("block_" + std::to_string(i) + "_iterations", blocks[i]);
            }
        }
        PetscInt nu, nx;
        VecGetSize(u.global_vec(), &nu);
        VecGetSize(x.global_vec(), &nx);
        if (nu != nx) throw Error("steady run: the model's steady problem does not have the state's layout");
        VecCopy(u.global_vec(), x.global_vec());
        own->steady_solution(t_, x);
        nonlinear_iterations_ = 1;
        linear_iterations_ = r.iterations;
        converged_ = r.converged;
        return;
    }
    const auto& lin = *as_linearizable(*system_);
    const auto& W = x.space_ptr();
    const Real t = t_;
    const auto F = declib::NonlinearOperator::from_functions(
        W, W, [this, t](const declib::MultiForm& y, declib::MultiForm& f) { system_->rhs(t, y, f); },
        [&lin, t](const declib::MultiForm& y) { return lin.linearization(t, y); },
        // A dense linearization (the domain-mean WENO epsilon) is applied matrix-free, preconditioned by the
        // sparse approximate one.
        lin.dense_linearization() ? declib::NonlinearOperator::MultiFormJacobian(
                                        [&lin, t](const declib::MultiForm& y) { return lin.approximate_linearization(t, y); })
                                  : declib::NonlinearOperator::MultiFormJacobian{},
        lin.linear() ? declib::Structure::Linear : declib::Structure::Nonlinear, "model tendency");
    const declib::MultiForm zero = W->zeros();
    auto problem = declib::NonlinearProblem::create(F, zero);
    if (lin.dense_linearization()) problem->set_jacobian(declib::JacobianMode::ExactMatrixFree);
    if (const auto kernel = lin.null_space(); !kernel.empty()) problem->set_null_space(kernel, kernel);
    declib::NonlinearSolver newton(comm, declib::NonlinearSolverOptions{
                                             .prefix = "steady_",
                                             .rtol = rtol_,
                                             .atol = atol_,
                                             .stol = 0,
                                             .max_it = max_iterations_,
                                             .linear_rtol = 1e-12,
                                             .throw_on_divergence = false,
                                             .essential_conditions = false,
                                             .mat_type = MATAIJ,
                                             .field_splits = {},
                                         });
    newton.set_problem(problem);
    const declib::NonlinearSolveResult r = newton.solve(x);
    nonlinear_iterations_ = r.iterations;
    linear_iterations_ = r.linear_iterations;
    converged_ = r.converged;
}

void SteadyRun::run()
{
    RunMetadata meta;
    meta.config_path = config_path_;
    meta.started_at = utc_now();
    make_directory();
    StatisticsWriter stats(comm_, directory_.empty() ? "" : directory_ + "/statistics.h5");
    FieldWriter fields(system_->variables(), directory_);
    FieldWriter exact_fields(system_->variables(), exact_fields_ ? directory_ : std::string(), "exact");
    const auto start = std::chrono::steady_clock::now();
    meta.status = "running";
    try {
        solve();
        system_->constrain(t_, *state_);
        State f = system_->variables().make_state();
        system_->rhs(t_, *state_, f);
        refresh_exact(t_);
        StatsRow row;
        row.add("time", t_);
        system_->statistics(t_, *state_, row);
        add_errors(row);
        row.add("nonlinear_iterations", static_cast<double>(nonlinear_iterations_));
        row.add("linear_iterations", static_cast<double>(linear_iterations_));
        row.add("residual", f.norm2());
        for (const auto& [name, value] : cost_row_) row.add(name, value);
        row.add("converged", converged_ ? 1.0 : 0.0);
        check_finite(row, "at the steady state");
        stats.write(row);
        history_.push_back(std::move(row));
        fields.write(*state_, t_);
        for (const auto& [name, f] : system_->static_fields()) fields.write_form(f, name);
        if (exact_fields_ && exact_now_) exact_fields.write(*exact_, t_);
        if (!converged_) {
            std::ostringstream msg;
            msg << "steady run: the solve did not converge (" << nonlinear_iterations_ << " nonlinear, "
                << linear_iterations_ << " linear iterations, residual " << history_.back().get("residual")
                << "); adjust steady.rtol, steady.max_iterations or the steady_ solver options";
            throw Error(msg.str());
        }
        meta.status = "completed";
    } catch (const std::exception& e) {
        meta.status = std::string("failed: ") + e.what();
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
    meta.final_time = t_;
    meta.finished_at = utc_now();
    write_run_files(comm_, directory_, config_, meta);
    std::ostringstream msg;
    msg << "gemina-run: steady state in " << nonlinear_iterations_ << " nonlinear and " << linear_iterations_
        << " linear iterations, " << meta.wall_seconds << " s";
    log(comm_, LogLevel::Info, msg.str());
}

} // namespace gemina
