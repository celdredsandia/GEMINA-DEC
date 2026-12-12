#include "gemina/time/dirk.hpp"

#include <cmath>
#include <functional>
#include <map>
#include <sstream>

#include <petscvec.h>

#include "gemina/core/errors.hpp"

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
    : tableau_(std::move(tableau)), opt_(options)
{
}

DiagonallyImplicitRK::~DiagonallyImplicitRK()
{
    if (snes_) SNESDestroy(&snes_);
    if (mf_) MatDestroy(&mf_);
    if (P_) MatDestroy(&P_);
    if (sol_) VecDestroy(&sol_);
    if (res_) VecDestroy(&res_);
}

void DiagonallyImplicitRK::check(const System& system, const std::string& path) const
{
    if (!as_linearizable(system))
        throw ConfigError(path, "'" + tableau_.name + "' solves implicit stages and needs a model that provides the "
                                "linearization of its tendency (prescribed-advection does); this model does not");
}

void DiagonallyImplicitRK::statistics(StatsRow& row) const
{
    row.add("nonlinear_iterations", static_cast<double>(nonlinear_iterations_));
    row.add("linear_iterations", static_cast<double>(linear_iterations_));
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
    f_ = std::make_unique<State>(x.space_ptr()->zeros());

    if (snes_) SNESDestroy(&snes_);
    if (mf_) MatDestroy(&mf_);
    if (P_) MatDestroy(&P_);
    if (sol_) VecDestroy(&sol_);
    if (res_) VecDestroy(&res_);
    check_petsc(VecDuplicate(x.global_vec(), &sol_), "VecDuplicate");
    check_petsc(VecDuplicate(x.global_vec(), &res_), "VecDuplicate");
    // A first matrix with the pattern of I - h J; the Jacobian callback refills it.
    assign(*y_, x);
    assemble_preconditioner(nullptr, nullptr);
    assembled_h_ = 0;

    MPI_Comm comm;
    check_petsc(PetscObjectGetComm(reinterpret_cast<PetscObject>(x.global_vec()), &comm), "PetscObjectGetComm");
    check_petsc(SNESCreate(comm, &snes_), "SNESCreate");
    check_petsc(SNESSetOptionsPrefix(snes_, "time_"), "SNESSetOptionsPrefix");
    check_petsc(SNESSetFunction(snes_, res_, &DiagonallyImplicitRK::residual, this), "SNESSetFunction");
    const bool linear = lin.linear();
    const bool matrix_free = !linear && lin.linearization_quality() == LinearizationQuality::Approximate;
    if (matrix_free) {
        check_petsc(MatCreateSNESMF(snes_, &mf_), "MatCreateSNESMF");
        check_petsc(SNESSetJacobian(snes_, mf_, P_, &DiagonallyImplicitRK::jacobian, this), "SNESSetJacobian");
    } else {
        check_petsc(SNESSetJacobian(snes_, P_, P_, &DiagonallyImplicitRK::jacobian, this), "SNESSetJacobian");
    }
    check_petsc(SNESSetType(snes_, linear ? SNESKSPONLY : SNESNEWTONLS), "SNESSetType");
    check_petsc(SNESSetTolerances(snes_, opt_.atol, opt_.rtol, 0.0, opt_.max_iterations, PETSC_UNLIMITED),
                "SNESSetTolerances");
    KSP ksp;
    check_petsc(SNESGetKSP(snes_, &ksp), "SNESGetKSP");
    check_petsc(KSPSetType(ksp, KSPGMRES), "KSPSetType");
    check_petsc(KSPSetTolerances(ksp, 1e-12, 1e-14, PETSC_CURRENT, 1000), "KSPSetTolerances");
    check_petsc(SNESSetFromOptions(snes_), "SNESSetFromOptions");
}

void DiagonallyImplicitRK::assemble_preconditioner(Vec y, Mat P)
{
    if (y) check_petsc(VecCopy(y, y_->global_vec()), "VecCopy");
    // The linearization holds y_ by reference; it is assembled before y_ changes.
    const auto J = lin_->linearization(ti_, *y_);
    const auto M = declib::identity(y_->space_ptr()) - (P ? h_ : 1.0) * J;
    Mat m = M->assemble(MATAIJ);
    if (P) check_petsc(MatHeaderReplace(P, &m), "MatHeaderReplace");
    else P_ = m;
}

PetscErrorCode DiagonallyImplicitRK::residual(SNES, Vec y, Vec r, void* ctx)
{
    auto* self = static_cast<DiagonallyImplicitRK*>(ctx);
    try {
        // r = y - h F(t_i, y) - R_i
        PetscCall(VecCopy(y, self->y_->global_vec()));
        self->system_->rhs(self->ti_, *self->y_, *self->f_);
        PetscCall(VecWAXPY(r, -self->h_, self->f_->global_vec(), y));
        PetscCall(VecAXPY(r, -1.0, self->rhs_->global_vec()));
    } catch (const std::exception& e) {
        self->callback_error_ = e.what();
        return PETSC_ERR_LIB;
    }
    return PETSC_SUCCESS;
}

PetscErrorCode DiagonallyImplicitRK::jacobian(SNES, Vec y, Mat A, Mat P, void* ctx)
{
    auto* self = static_cast<DiagonallyImplicitRK*>(ctx);
    try {
        if (A != P) { // the matrix-free operator takes the new base point
            PetscCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
            PetscCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
        }
        self->assemble_preconditioner(y, P);
        self->assemblies_ += 1;
    } catch (const std::exception& e) {
        self->callback_error_ = e.what();
        return PETSC_ERR_LIB;
    }
    return PETSC_SUCCESS;
}

void DiagonallyImplicitRK::solve_stage(Real ti, Real h)
{
    ti_ = ti;
    h_ = h;
    if (lin_->linear() && lin_->autonomous()) {
        // I - h J is constant while h is: assemble it (and set up the preconditioner) once.
        if (h != assembled_h_) {
            check_petsc(SNESSetLagJacobian(snes_, -2), "SNESSetLagJacobian");
            assembled_h_ = h;
        }
    }
    check_petsc(VecCopy(rhs_->global_vec(), sol_), "VecCopy");
    callback_error_.clear();
    PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
    const PetscErrorCode ierr = SNESSolve(snes_, nullptr, sol_);
    PetscPopErrorHandler();
    if (!callback_error_.empty()) throw Error(tableau_.name + ": " + callback_error_);
    check_petsc(ierr, "SNESSolve");
    SNESConvergedReason reason;
    check_petsc(SNESGetConvergedReason(snes_, &reason), "SNESGetConvergedReason");
    PetscInt its, lits;
    check_petsc(SNESGetIterationNumber(snes_, &its), "SNESGetIterationNumber");
    check_petsc(SNESGetLinearSolveIterations(snes_, &lits), "SNESGetLinearSolveIterations");
    nonlinear_iterations_ += its;
    linear_iterations_ += lits;
    if (reason < 0) {
        KSP ksp;
        KSPConvergedReason kreason;
        check_petsc(SNESGetKSP(snes_, &ksp), "SNESGetKSP");
        check_petsc(KSPGetConvergedReason(ksp, &kreason), "KSPGetConvergedReason");
        PetscReal fnorm;
        check_petsc(SNESGetFunctionNorm(snes_, &fnorm), "SNESGetFunctionNorm");
        std::ostringstream msg;
        msg << tableau_.name << ": the stage solve at t = " << ti << " did not converge (SNES "
            << SNESConvergedReasons[reason] << ", KSP " << KSPConvergedReasons[kreason] << ", residual " << fnorm
            << "); reduce dt or adjust the time_ solver options";
        throw Error(msg.str());
    }
    check_petsc(VecCopy(sol_, y_->global_vec()), "VecCopy");
}

void DiagonallyImplicitRK::step(const System& system, State& x, Real t, Real dt)
{
    const auto* lin = as_linearizable(system);
    if (!lin) throw Error(tableau_.name + " needs a model that provides its linearization");
    setup(system, *lin, x);
    nonlinear_iterations_ = linear_iterations_ = 0;
    const int s = tableau_.stages;
    for (int i = 0; i < s; ++i) {
        assign(*rhs_, x);
        for (int j = 0; j < i; ++j)
            if (tableau_.A[i][j] != 0) axpy(*rhs_, dt * tableau_.A[i][j], k_[j]);
        const Real ti = t + tableau_.c[i] * dt;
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
                block.expect_keys({"rtol", "atol", "max_iterations"});
                DiagonallyImplicitRK::Options o;
                o.rtol = block.get<Real>("rtol", o.rtol);
                o.atol = block.get<Real>("atol", o.atol);
                o.max_iterations = block.get<int>("max_iterations", o.max_iterations);
                if (!(o.rtol > 0)) throw ConfigError(block.path() + ".rtol", "must be positive");
                if (!(o.atol >= 0)) throw ConfigError(block.path() + ".atol", "must be 0 or more");
                if (o.max_iterations < 1) throw ConfigError(block.path() + ".max_iterations", "must be at least 1");
                return std::make_unique<DiagonallyImplicitRK>(implicit_tableau(name), o);
            },
            t.description + "; needs a model with a linearization; keys rtol, atol, max_iterations (options prefix "
                            "time_)");
    }
}

} // namespace gemina
