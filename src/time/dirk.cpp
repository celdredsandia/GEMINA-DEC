#include "gemina/time/dirk.hpp"

#include <cmath>
#include <functional>
#include <map>
#include <sstream>

#include <petscksp.h>
#include <petscsnes.h>

#include "gemina/core/errors.hpp"
#include "gemina/time/tableaux.hpp"

namespace gemina {

namespace {

void check_petsc(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("diagonally implicit Runge-Kutta: PETSc error in ") + what);
}

ImplicitTableau make(std::string name, int order, std::vector<std::vector<Real>> A, std::vector<Real> b,
                     std::string description)
{
    ImplicitTableau t;
    t.name = std::move(name);
    t.stages = static_cast<int>(b.size());
    t.order = order;
    for (const auto& row : A) {
        Real c = 0;
        for (Real a : row) c += a;
        t.c.push_back(c);
    }
    t.A = std::move(A);
    t.b = std::move(b);
    t.description = std::move(description);
    return t;
}

const std::map<std::string, std::function<ImplicitTableau()>>& catalogue()
{
    static const std::map<std::string, std::function<ImplicitTableau()>> cat = {
        {"implicit-midpoint",
         [] {
             return make("implicit-midpoint", 2, {{0.5}}, {1.0},
                         "implicit midpoint rule: order 2, A-stable, symplectic; conserves quadratic invariants");
         }},
        {"crank-nicolson",
         [] {
             return make("crank-nicolson", 2, {{0.0, 0.0}, {0.5, 0.5}}, {0.5, 0.5},
                         "Crank-Nicolson (trapezoidal rule): order 2, A-stable, explicit first stage");
         }},
        {"sdirk2",
         [] {
             const Real g = 1 - 1 / std::sqrt(2.0);
             return make("sdirk2", 2, {{g, 0.0}, {1 - g, g}}, {1 - g, g},
                         "two-stage SDIRK, gamma = 1 - 1/sqrt(2): order 2, L-stable");
         }},
        {"sdirk3",
         [] {
             const Real g = 0.5 + std::sqrt(3.0) / 6;
             return make("sdirk3", 3, {{g, 0.0}, {1 - 2 * g, g}}, {0.5, 0.5},
                         "two-stage SDIRK of Crouzeix, gamma = 1/2 + sqrt(3)/6: order 3, A-stable");
         }},
    };
    return cat;
}

void assign(State& y, const State& x) { VecCopy(x.global_vec(), y.global_vec()); }

void axpy(State& y, Real a, const State& x) { VecAXPY(y.global_vec(), a, x.global_vec()); }

} // namespace

ImplicitTableau implicit_tableau(const std::string& name)
{
    const auto& cat = catalogue();
    auto it = cat.find(name);
    if (it == cat.end()) {
        std::string known;
        for (const auto& [k, f] : cat) known += (known.empty() ? "" : ", ") + k;
        throw ConfigError("timestepping.method", "unknown implicit method '" + name + "' (known: " + known + ")");
    }
    return it->second();
}

std::vector<std::string> implicit_tableau_names()
{
    std::vector<std::string> out;
    for (const auto& [k, f] : catalogue()) out.push_back(k);
    return out;
}

DiagonallyImplicitRK::DiagonallyImplicitRK(ImplicitTableau tableau, Options options)
    : tableau_(std::move(tableau)), powers_(stage_powers(tableau_.A, tableau_.order)), opt_(options)
{
}

DiagonallyImplicitRK::~DiagonallyImplicitRK() = default;

void DiagonallyImplicitRK::check(const System& system, const std::string& path) const
{
    if (!as_linearizable(system))
        throw ConfigError(path, "'" + tableau_.name + "' solves implicit stages and needs the linearization of the "
                                "model's tendency: " + linearization_obstacle(system));
}

void DiagonallyImplicitRK::statistics(StatsRow& row) const
{
    row.add("nonlinear_iterations", static_cast<double>(nonlinear_iterations_), Unit::one());
    row.add("linear_iterations", static_cast<double>(linear_iterations_), Unit::one());
}

void DiagonallyImplicitRK::setup(const System& system, const LinearizableSystem& lin, const State& x)
{
    if (system_ == &system && !k_.empty() && k_[0].space().same_type_as(x.space())) return;
    system_ = &system;
    lin_ = &lin;
    k_.clear();
    for (int i = 0; i < tableau_.stages; ++i) k_.push_back(x.space_ptr()->zeros());
    rhs_ = std::make_unique<State>(x.space_ptr()->zeros());
    y_ = std::make_unique<State>(x.space_ptr()->zeros());
    nonlinear_ = nullptr;
    newton_ = nullptr;
    krylov_ = nullptr;
    maxwell_ = MaxwellStage::create(system);
    if (maxwell_) return;
    have_linear_ = false;

    // Monolithic AIJ unless the options database names a type.
    PetscBool named = PETSC_FALSE;
    check_petsc(PetscOptionsHasName(nullptr, "time_", "-declib_mat_type", &named), "PetscOptionsHasName");
    mat_type_ = named ? "" : MATAIJ;
    const auto& W = x.space_ptr();
    const MPI_Comm comm = x.space().comm();

    if (lin.linear()) {
        krylov_ = std::make_unique<declib::LinearSolver>(comm, declib::LinearSolverOptions{
                                                                   .prefix = "time_",
                                                                   .rtol = 1e-12,
                                                                   .atol = 1e-14,
                                                                   .max_it = 1000,
                                                                   .throw_on_divergence = false,
                                                                   .initial_guess_nonzero = true,
                                                                   .essential_conditions = false,
                                                                   .mat_type = mat_type_,
                                                                   .pc_type = {},
                                                                   .ksp_type = KSPGMRES,
                                                                   .field_splits = {},
                                                               });
        return;
    }

    // F(t_i, .) by its action, with the model's linearization as its exact
    // Jacobian (Exact, Piecewise) or as the approximate one that
    // preconditions Jacobian-free Newton-Krylov (Approximate). A dense
    // linearization (the domain-mean WENO epsilon couples every cell) is
    // applied matrix-free, preconditioned by the sparse approximate one.
    const declib::NonlinearOperator::MultiFormJacobian linearization = [this](const declib::MultiForm& y) {
        assemblies_ += 1;
        return lin_->linearization(ti_, y);
    };
    const bool exact = lin.linearization_quality() != LinearizationQuality::Approximate;
    const bool dense = exact && lin.dense_linearization();
    const declib::NonlinearOperator::MultiFormJacobian approximate =
        !dense ? linearization : declib::NonlinearOperator::MultiFormJacobian([this](const declib::MultiForm& y) {
            assemblies_ += 1;
            return lin_->approximate_linearization(ti_, y);
        });
    const auto F = declib::NonlinearOperator::from_functions(
        W, W,
        [this](const declib::MultiForm& y, declib::MultiForm& f) {
            try {
                system_->rhs(ti_, y, f);
            } catch (const std::exception& e) {
                callback_error_ = e.what();
                throw;
            }
        },
        exact ? linearization : declib::NonlinearOperator::MultiFormJacobian{}, approximate,
        declib::Structure::Nonlinear, "model tendency");
    nonlinear_ = declib::NonlinearProblem::create(F, *rhs_);
    if (opt_.picard)
        nonlinear_->set_jacobian(declib::JacobianMode::Approximate);
    else if (dense)
        nonlinear_->set_jacobian(declib::JacobianMode::ExactMatrixFree);
    nonlinear_->set_coefficients(1, -1);
    newton_ = std::make_unique<declib::NonlinearSolver>(comm, declib::NonlinearSolverOptions{
                                                                  .prefix = "time_",
                                                                  .rtol = opt_.rtol,
                                                                  .atol = opt_.atol,
                                                                  .stol = 0,
                                                                  .max_it = opt_.max_iterations,
                                                                  .linear_rtol = 1e-12,
                                                                  .throw_on_divergence = false,
                                                                  .essential_conditions = false,
                                                                  .mat_type = mat_type_,
                                                                  .field_splits = {},
                                                              });
    // The first Jacobian is assembled at the current state: the Euler and
    // shallow-water linearizations are not defined at the zero state.
    newton_->set_problem(nonlinear_, x);
    // The Krylov solves stop at an absolute residual of 1e-14 too (the stage
    // residuals are small near convergence); -time_ksp_* options still win.
    check_petsc(KSPSetTolerances(newton_->ksp(), 1e-12, 1e-14, PETSC_CURRENT, 1000), "KSPSetTolerances");
    check_petsc(KSPSetFromOptions(newton_->ksp()), "KSPSetFromOptions");
}

void DiagonallyImplicitRK::diverged(Real ti, const char* what, int reason, int ksp_reason, Real residual) const
{
    std::ostringstream msg;
    msg << tableau_.name << ": the stage solve at t = " << ti << " did not converge (" << what;
    if (reason) msg << " " << (std::string(what) == "SNES" ? SNESConvergedReasons[reason] : KSPConvergedReasons[reason]);
    if (ksp_reason) msg << ", KSP " << KSPConvergedReasons[ksp_reason];
    msg << ", residual " << residual << "); reduce dt or adjust the time_ solver options";
    throw Error(msg.str());
}

void DiagonallyImplicitRK::solve_linear_stage(Real ti, Real h)
{
    // (I - h J) Y = R_i: the stage map Y - h F(t_i, Y) is linear, with
    // Jacobian I - h J; the problem stays while h (and t_i, unless the
    // system is autonomous) does.
    if (!have_linear_ || h != linear_h_ || (!lin_->autonomous() && ti != linear_t_)) {
        const auto& W = y_->space_ptr();
        const auto stage = declib::NonlinearOperator::from_functions(
            W, W,
            [this, h](const declib::MultiForm& y, declib::MultiForm& r) {
                system_->rhs(ti_, y, r);
                r.scale(-h);
                r.axpy(1, y);
            },
            [this, W, h](const declib::MultiForm& y) {
                return declib::identity(W) - h * lin_->linearization(ti_, y);
            },
            {}, declib::Structure::Linear, "stage map");
        krylov_->set_problem(declib::LinearProblem::create(stage, *rhs_));
        have_linear_ = true;
        linear_h_ = h;
        linear_t_ = ti;
        assemblies_ += 1;
    }
    check_petsc(VecCopy(rhs_->global_vec(), y_->global_vec()), "VecCopy");
    const declib::SolveResult r = krylov_->solve(*rhs_, *y_);
    nonlinear_iterations_ += 1;
    linear_iterations_ += r.iterations;
    if (!r.converged) diverged(ti, "KSP", r.reason, 0, r.residual_norm);
}

void DiagonallyImplicitRK::solve_nonlinear_stage(Real ti, Real h)
{
    nonlinear_->set_coefficients(1, -h);
    check_petsc(VecCopy(rhs_->global_vec(), nonlinear_->rhs().global_vec()), "VecCopy");
    check_petsc(VecCopy(rhs_->global_vec(), y_->global_vec()), "VecCopy");
    callback_error_.clear();
    declib::NonlinearSolveResult r;
    PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
    try {
        r = newton_->solve(*y_);
    } catch (const std::exception& e) {
        PetscPopErrorHandler();
        throw Error(tableau_.name + ": " + (callback_error_.empty() ? std::string(e.what()) : callback_error_));
    }
    PetscPopErrorHandler();
    nonlinear_iterations_ += r.iterations;
    linear_iterations_ += r.linear_iterations;
    if (!r.converged) {
        KSPConvergedReason kreason;
        check_petsc(KSPGetConvergedReason(newton_->ksp(), &kreason), "KSPGetConvergedReason");
        diverged(ti, "SNES", r.reason, static_cast<int>(kreason), r.residual_norm);
    }
}

void DiagonallyImplicitRK::solve_stage(Real ti, Real h)
{
    ti_ = ti;
    h_ = h;
    if (maxwell_) {
        const declib::SolveResult r = maxwell_->solve(ti, h, *rhs_, *y_);
        nonlinear_iterations_ += 1;
        linear_iterations_ += r.iterations;
        if (!r.converged) diverged(ti, "KSP", r.reason, 0, r.residual_norm);
    } else if (krylov_) solve_linear_stage(ti, h);
    else solve_nonlinear_stage(ti, h);
}

void DiagonallyImplicitRK::step(const System& system, State& x, Real t, Real dt)
{
    const auto* lin = as_linearizable(system);
    if (!lin) throw Error(tableau_.name + " needs the linearization of the model's tendency: " +
                          linearization_obstacle(system));
    setup(system, *lin, x);
    nonlinear_iterations_ = linear_iterations_ = 0;
    const int s = tableau_.stages;
    for (int i = 0; i < s; ++i) {
        assign(*rhs_, x);
        for (int j = 0; j < i; ++j)
            if (tableau_.A[i][j] != 0) axpy(*rhs_, dt * tableau_.A[i][j], k_[j]);
        const Real ti = t + tableau_.c[i] * dt;
        system.begin_stage(t, dt, powers_[i]);
        system.constrain(ti, *rhs_);
        const Real h = dt * tableau_.A[i][i];
        if (h == 0) {
            system.rhs(ti, *rhs_, k_[i]);
            continue;
        }
        solve_stage(ti, h);
        // K_i = (Y_i - R_i) / h, which satisfies K_i = F(t_i, Y_i) to the solver tolerance.
        check_petsc(VecWAXPY(k_[i].global_vec(), -1.0, rhs_->global_vec(), y_->global_vec()), "VecWAXPY");
        check_petsc(VecScale(k_[i].global_vec(), 1.0 / h), "VecScale");
    }
    system.end_stage();
    for (int i = 0; i < s; ++i)
        if (tableau_.b[i] != 0) axpy(x, dt * tableau_.b[i], k_[i]);
    system.constrain(t + dt, x);
}

void register_implicit_integrators()
{
    auto& reg = IntegratorRegistry::instance();
    for (const auto& name : implicit_tableau_names()) {
        const ImplicitTableau t = implicit_tableau(name);
        reg.add(
            name,
            [name](const Config& block) {
                block.expect_keys({"rtol", "atol", "max_iterations", "jacobian"});
                DiagonallyImplicitRK::Options o;
                o.rtol = block.get<Real>("rtol", o.rtol);
                o.atol = block.get<Real>("atol", o.atol);
                o.max_iterations = block.get<int>("max_iterations", o.max_iterations);
                const auto jac = block.get<std::string>("jacobian", "newton");
                if (jac != "newton" && jac != "picard")
                    throw ConfigError(block.path() + ".jacobian", "unknown '" + jac + "' (known: newton, picard)");
                o.picard = jac == "picard";
                if (!(o.rtol > 0)) throw ConfigError(block.path() + ".rtol", "must be positive");
                if (!(o.atol >= 0)) throw ConfigError(block.path() + ".atol", "must be 0 or more");
                if (o.max_iterations < 1) throw ConfigError(block.path() + ".max_iterations", "must be at least 1");
                return std::make_unique<DiagonallyImplicitRK>(implicit_tableau(name), o);
            },
            t.description + "; needs a model with a linearization; keys rtol, atol, max_iterations, jacobian (newton | picard; options prefix "
                            "time_)");
    }
}

} // namespace gemina
