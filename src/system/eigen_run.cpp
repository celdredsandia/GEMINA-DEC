#include "gemina/system/eigen_run.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <sstream>

#include <declib/solvers/eigen_solver.hpp>
#include <petscmat.h>

#include "gemina/core/logging.hpp"
#include "gemina/ic/manufactured_form.hpp"
#include "gemina/io/field_writer.hpp"
#include "gemina/io/metadata.hpp"
#include "gemina/system/linearizable.hpp"
#include "gemina/system/steady.hpp"
#include "solver_cost.hpp"

namespace gemina {

namespace {

// `count: all` stores a Krylov basis as large as the space, and its work grows with the cube of the size.
constexpr PetscInt max_whole = 5000;

void check(PetscErrorCode ierr)
{
    if (ierr != PETSC_SUCCESS) throw Error("eigen run: PETSc error " + std::to_string(ierr));
}

// The assembled matrix of J in PETSc's binary format (petsc4py, PetscBinaryIO).
void write_matrix(const declib::MultiOpPtr& J, const std::string& path)
{
    Mat M = J->assemble(MATAIJ);
    PetscViewer viewer;
    check(PetscViewerBinaryOpen(PetscObjectComm(reinterpret_cast<PetscObject>(M)), path.c_str(), FILE_MODE_WRITE, &viewer));
    check(MatView(M, viewer));
    check(PetscViewerDestroy(&viewer));
    check(MatDestroy(&M));
}

} // namespace

EigenRun::EigenRun(MPI_Comm comm, const Config& config, std::string config_path)
    : ModelRun(comm, config, std::move(config_path), "eigen")
{
    const Config e = config_.child("eigen");
    if (!e.is_null() && !e.is_map()) throw ConfigError(e.path(), "expected a map (or {} for the defaults)");
    auto get = [&e](const char* key, auto fallback) {
        return e.is_null() ? fallback : e.get<decltype(fallback)>(key, fallback);
    };
    if (!e.is_null())
        e.expect_keys({"count", "which", "target", "time", "tol", "max_iterations", "complete_eigenspaces",
                       "check_multiplicity", "dense_size", "write_modes", "write_matrix", "cost"});
    const std::string which = get("which", std::string("nearest"));
    if (which != "nearest" && which != "fastest-growing")
        throw ConfigError(e.child("which").path(), "expected nearest or fastest-growing, not " + which);
    growing_ = which == "fastest-growing";
    all_ = !e.is_null() && e.has("count") && e.get<std::string>("count", "") == "all";
    if (!all_) count_ = get("count", count_);
    write_modes_ = get("write_modes", !all_);
    cost_ = get("cost", cost_);
    target_ = get("target", target_);
    t_ = get("time", Real(0));
    tol_ = get("tol", tol_);
    max_iterations_ = get("max_iterations", max_iterations_);
    complete_ = get("complete_eigenspaces", complete_);
    check_multiplicity_ = get("check_multiplicity", check_multiplicity_);
    if (all_) {
        for (const char* key : {"complete_eigenspaces", "check_multiplicity"})
            if (e.has(key)) throw ConfigError(e.child(key).path(), "does not apply to count: all");
        complete_ = check_multiplicity_ = false;
        if (!dynamic_cast<const SymmetricSystem*>(system_.get()))
            throw ConfigError(e.child("count").path(), "all: needs a model with a symmetric eigenproblem (hodge-laplacian)");
        PetscInt unknowns = 0;
        VecGetSize(state_->global_vec(), &unknowns);
        if (unknowns > max_whole)
            throw ConfigError(e.child("count").path(), "all: the whole spectrum takes at most " + std::to_string(max_whole) +
                                                           " unknowns, not " + std::to_string(unknowns));
    }
    dense_size_ = get("dense_size", dense_size_);
    if (growing_) {
        for (const char* key : {"target", "complete_eigenspaces", "check_multiplicity"})
            if (e.has(key)) throw ConfigError(e.child(key).path(), "does not apply to which: fastest-growing");
        if (all_) throw ConfigError(e.child("count").path(), "all: does not apply to which: fastest-growing");
        if (dynamic_cast<const SymmetricSystem*>(system_.get()))
            throw ConfigError(e.child("which").path(), "fastest-growing: the modes of a model with a symmetric eigenproblem do not grow");
        complete_ = check_multiplicity_ = false;
    } else if (!e.is_null() && e.has("dense_size")) {
        throw ConfigError(e.child("dense_size").path(), "applies to which: fastest-growing only");
    }
    if (dense_size_ < 0) throw ConfigError(e.child("dense_size").path(), "must not be negative");
    write_matrix_ = get("write_matrix", write_matrix_);
    if (write_matrix_ && dynamic_cast<const SymmetricSystem*>(system_.get()))
        throw ConfigError(e.child("write_matrix").path(), "applies to a model without a symmetric eigenproblem only");
    if (write_matrix_ && directory_.empty()) throw ConfigError(e.child("write_matrix").path(), "needs output.directory");
    if (count_ < (write_matrix_ ? 0 : 1))
        throw ConfigError(e.child("count").path(), write_matrix_ ? "must not be negative" : "must be at least 1");
    if (!(tol_ > 0)) throw ConfigError(e.child("tol").path(), "must be positive");
    if (max_iterations_ < 1) throw ConfigError(e.child("max_iterations").path(), "must be at least 1");
    if (!declib::EigenSolver::available())
        throw ConfigError(config_.child("eigen").path(), "eigen runs need DecLib++ built with SLEPc (DECLIB_ENABLE_SLEPC)");
    if (!dynamic_cast<const SymmetricSystem*>(system_.get()) && !as_linearizable(*system_))
        throw ConfigError(config_.child("eigen").path(),
                          "an eigen run needs a model with a linearization: " + linearization_obstacle(*system_));
    // The rates of a linearization with held weights are not those of the scheme.
    if (growing_ && as_linearizable(*system_)->linearization_quality() == LinearizationQuality::Approximate)
        throw ConfigError(e.child("which").path(),
                          "fastest-growing: needs the derivative of the tendency, and the model's linearization is approximate");
}

EigenRun::~EigenRun() = default;

void EigenRun::run()
{
    RunMetadata meta;
    meta.config_path = config_path_;
    meta.started_at = utc_now();
    make_directory();
    StatisticsWriter stats(comm_, directory_.empty() ? "" : directory_ + "/statistics.h5");
    FieldWriter fields(system_->variables(), directory_);
    for (const auto& [name, f] : system_->static_fields()) fields.write_form(f, name);
    const auto start = std::chrono::steady_clock::now();
    meta.status = "running";
    try {
        const auto* sym = dynamic_cast<const SymmetricSystem*>(system_.get());
        declib::OpPtr A, B;
        declib::EigenProblemPtr problem;
        if (sym) {
            A = sym->stiffness(t_);
            B = sym->mass(t_);
            problem = declib::EigenProblem::create(A, B, declib::EigenProblemType::Hermitian);
        } else {
            const declib::MultiOpPtr J = as_linearizable(*system_)->linearization(t_, *state_);
            A = -1.0 * J;
            if (write_matrix_) {
                write_matrix(J, directory_ + "/matrix.petsc");
                if (count_ == 0) {
                    StatsRow row;
                    row.add("time", t_);
                    system_->statistics(t_, *state_, row);
                    stats.write(row);
                    history_.push_back(std::move(row));
                    stats.close();
                    fields.close();
                    meta.status = "completed";
                    meta.wall_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                    meta.final_time = t_;
                    meta.finished_at = utc_now();
                    write_run_files(comm_, directory_, config_, meta);
                    return;
                }
            }
            problem = declib::EigenProblem::create(growing_ ? J : A, nullptr, declib::EigenProblemType::NonHermitian);
        }
        if (all_) count_ = static_cast<int>(sym->mode_count());
        declib::EigenSolver solver(comm_, declib::EigenSolverOptions{
                                              .count = count_,
                                              .target = target_,
                                              .prefix = "eigen_",
                                              .tol = tol_,
                                              .max_it = max_iterations_,
                                              .complete_eigenspaces = complete_,
                                              .check_multiplicity = check_multiplicity_,
                                              .which = growing_ ? declib::EigenWhich::LargestReal : declib::EigenWhich::NearestTarget,
                                              .dense_size = dense_size_,
                                          });
        using Clock = std::chrono::steady_clock;
        const auto seconds = [this](Clock::time_point from) {
            double s = std::chrono::duration<double>(Clock::now() - from).count();
            MPI_Allreduce(MPI_IN_PLACE, &s, 1, MPI_DOUBLE, MPI_MAX, comm_);
            return s;
        };
        auto clock = Clock::now();
        solver.set_problem(problem);
        const double setup_seconds = seconds(clock);
        clock = Clock::now();
        const declib::EigenResult& r = solver.solve();
        const double solve_seconds = seconds(clock);
        values_ = r.eigenvalues;
        imaginary_ = r.imaginary;
        if (growing_) { // found for f_x, reported for -f_x like the others
            for (Real& v : values_) v = -v;
            for (Real& v : imaginary_) v = -v;
        }

        // Modes, residuals and the exact eigenvalues.
        const auto& space = problem->space();
        declib::MultiForm re = space->zeros(), im = space->zeros();
        declib::MultiForm Are = space->zeros(), Aim = space->zeros(), Bre = space->zeros(), Bim = space->zeros();
        PetscInt ns, nx;
        VecGetSize(re.global_vec(), &ns);
        VecGetSize(state_->global_vec(), &nx);
        if (ns != nx) throw Error("eigen run: the eigenproblem does not have the state's layout");
        modes_.clear();
        residuals_.clear();
        // The residual lives on the values that the essential conditions leave free (the solver's rows). It is
        // relative to the spectrum's scale, |A v - l B v| / (max_j |l_j| |B v|), so a zero eigenvalue (the kernel
        // of a Neumann or periodic Laplacian) gets a meaningful residual too.
        Real spectrum_scale = 0;
        for (std::size_t i = 0; i < values_.size(); ++i)
            spectrum_scale = std::max(spectrum_scale, std::hypot(values_[i], imaginary_[i]));
        if (spectrum_scale == 0) spectrum_scale = 1;
        auto free_values = [&space](declib::MultiForm& y) {
            for (std::size_t c = 0; c < space->size(); ++c)
                for (const auto& cond : space->component(c)->essential_conditions()) {
                    IS is = space->component(c)->boundary_indices(cond.region);
                    VecISSet(y[c].global_vec(), is, 0);
                    ISDestroy(&is);
                }
        };
        // The exact eigenvalue of each computed one (NaN without one).
        exact_values_.clear();
        const std::vector<Real> exact_all = sym ? sym->exact_eigenvalues(values_.size(), target_) : std::vector<Real>{};
        if (!exact_all.empty())
            for (const int j : pair_eigenvalues(values_, exact_all, target_))
                exact_values_.push_back(j < 0 ? std::numeric_limits<Real>::quiet_NaN() : exact_all[static_cast<std::size_t>(j)]);
        const bool paired = std::any_of(exact_values_.begin(), exact_values_.end(), [](Real v) { return !std::isnan(v); });
        const auto error_of = [this](std::size_t i) {
            return std::abs(values_[i] - exact_values_[i]) / std::max<Real>(1, std::abs(exact_values_[i]));
        };
        std::vector<State> imaginary_modes;
        for (std::size_t i = 0; i < values_.size(); ++i) {
            const bool complex_pair = imaginary_[i] != 0;
            solver.eigenvector(i, re, complex_pair ? &im : nullptr);
            if (!complex_pair) im.fill(0);
            modes_.push_back(system_->variables().make_state());
            VecCopy(re.global_vec(), modes_.back().global_vec());
            if (sym) continue;
            imaginary_modes.push_back(system_->variables().make_state());
            VecCopy(im.global_vec(), imaginary_modes.back().global_vec());
        }
        // The model may choose the basis of a repeated eigenvalue, so the residuals come after it.
        description_.clear();
        if (sym) description_ = sym->describe_modes(values_, target_, modes_);
        im.fill(0);
        for (std::size_t i = 0; i < values_.size(); ++i) {
            const bool complex_pair = imaginary_[i] != 0;
            VecCopy(modes_[i].global_vec(), re.global_vec());
            if (!sym) VecCopy(imaginary_modes[i].global_vec(), im.global_vec());
            A->apply(re, Are);
            A->apply(im, Aim);
            free_values(Are);
            free_values(Aim);
            if (B) {
                B->apply(re, Bre);
                B->apply(im, Bim);
            } else {
                VecCopy(re.global_vec(), Bre.global_vec());
                VecCopy(im.global_vec(), Bim.global_vec());
            }
            // A (re + i im) - (l + i m) B (re + i im): real part A re - l B re + m B im, imaginary part
            // A im - l B im - m B re.
            const Real l = values_[i], m = imaginary_[i];
            free_values(Bre);
            free_values(Bim);
            const Real scale = spectrum_scale * std::sqrt(std::pow(Bre.norm2(), 2) + std::pow(Bim.norm2(), 2));
            Are.axpy(-l, Bre).axpy(m, Bim);
            Aim.axpy(-l, Bim).axpy(-m, Bre);
            const Real res = std::sqrt(std::pow(Are.norm2(), 2) + std::pow(Aim.norm2(), 2));
            residuals_.push_back(scale > 0 ? res / scale : res);
            if (!write_modes_) continue;
            for (std::size_t v = 0; v < system_->variables().size(); ++v) {
                const std::string name = system_->variables()[v].name + "_mode_" + std::to_string(i);
                fields.write_form(modes_[i][v], name);
                if (complex_pair) fields.write_form(imaginary_modes[i][v], name + "_imaginary");
            }
        }

        StatsRow row;
        row.add("time", t_);
        system_->statistics(t_, *state_, row);
        row.add("eigenpairs", static_cast<double>(values_.size()));
        row.add("converged", static_cast<double>(r.converged));
        row.add("iterations", static_cast<double>(r.iterations));
        row.add("size", static_cast<double>(r.size));
        if (paired) {
            Real worst = 0;
            for (std::size_t i = 0; i < values_.size(); ++i)
                if (!std::isnan(exact_values_[i])) worst = std::max(worst, error_of(i));
            row.add("max_eigenvalue_error", worst);
        }
        if (growing_) row.add("growth_rate", values_.empty() ? 0.0 : -values_.front());
        row.add("max_residual", residuals_.empty() ? 0.0 : *std::max_element(residuals_.begin(), residuals_.end()));
        if (cost_) {
            row.add("setup_seconds", setup_seconds);
            row.add("solve_seconds", solve_seconds);
            row.add("nonzeros", assembled_nonzeros(A) + (B ? assembled_nonzeros(B) : 0));
        }
        exact_now_ = true; // no error columns in this row: every statistic must be finite
        check_finite(row, "of the eigen run");
        stats.write(row);
        history_.push_back(std::move(row));

        StatisticsTable spectrum;
        std::vector<double> index;
        for (std::size_t i = 0; i < values_.size(); ++i) index.push_back(static_cast<double>(i));
        spectrum.emplace_back("index", index);
        spectrum.emplace_back("eigenvalue", std::vector<double>(values_.begin(), values_.end()));
        spectrum.emplace_back("imaginary", std::vector<double>(imaginary_.begin(), imaginary_.end()));
        spectrum.emplace_back("residual", std::vector<double>(residuals_.begin(), residuals_.end()));
        if (paired) {
            std::vector<double> exact, error;
            for (std::size_t i = 0; i < values_.size(); ++i) {
                exact.push_back(exact_values_[i]);
                error.push_back(error_of(i));
            }
            spectrum.emplace_back("exact", exact);
            spectrum.emplace_back("error", error);
        }
        spectrum.insert(spectrum.end(), description_.begin(), description_.end());
        stats.write_table("spectrum", spectrum);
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
    meta.wall_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    meta.final_time = t_;
    meta.finished_at = utc_now();
    write_run_files(comm_, directory_, config_, meta);
    std::ostringstream msg;
    msg << "gemina-run: " << values_.size() << " eigenpairs in " << meta.wall_seconds << " s";
    if (!values_.empty() && growing_) msg << ", fastest growth " << -values_.front();
    else if (!values_.empty()) msg << ", lowest " << values_.front();
    log(comm_, LogLevel::Info, msg.str());
}

} // namespace gemina
