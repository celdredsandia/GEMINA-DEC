#include "gemina/time/energy_conserving.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <sstream>

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

std::vector<Real> collocation_nodes(const EnergyConserving::Options& o)
{
    if (o.nodes == "gauss") return gauss_legendre(o.stages).nodes;
    return gauss_lobatto(o.stages).nodes;
}

void check_petsc(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("energy-conserving: PETSc error in ") + what);
}

} // namespace

EnergyConserving::EnergyConserving(Options options) : opt_(std::move(options)), basis_(collocation_nodes(opt_))
{
    const std::size_t s = basis_.size();
    b_.resize(s);
    A_.assign(s, std::vector<Real>(s));
    for (std::size_t j = 0; j < s; ++j) {
        b_[j] = basis_.integral(j, 1.0);
        for (std::size_t i = 0; i < s; ++i) A_[i][j] = basis_.integral(j, basis_.nodes()[i]);
    }
}

EnergyConserving::~EnergyConserving()
{
    if (snes_) SNESDestroy(&snes_);
    if (jmf_) MatDestroy(&jmf_);
    if (kvec_) VecDestroy(&kvec_);
    if (rvec_) VecDestroy(&rvec_);
}

int EnergyConserving::order() const noexcept
{
    return opt_.nodes == "gauss" ? 2 * opt_.stages : 2 * opt_.stages - 2;
}

int EnergyConserving::quadrature_points(int degree) const
{
    if (opt_.quadrature_points > 0) return opt_.quadrature_points;
    return std::max(1, (degree * opt_.stages + 1) / 2);
}

void EnergyConserving::check(const System& system, const std::string& path) const
{
    const auto target = metriplectic_target(system);
    const auto* sys = target.system;
    if (!sys) throw ConfigError(path, "energy-conserving needs a metriplectic model (brackets and a Hamiltonian)");
    if (!target.brackets_only && !opt_.forcings)
        throw ConfigError(path, "energy-conserving advances only the brackets ('model'); the model has forcings, so "
                                "use a split integrator with the forcings in their own group, or set "
                                "energy-conserving.forcings: midpoint");
    if (const auto* sub = dynamic_cast<const TermSubsystem*>(&system); sub && !sub->terms().at(0))
        throw ConfigError(path, "energy-conserving needs the 'model' term in its group");
    if (opt_.solver == "sweeps" && !sys->has_local_energy())
        throw ConfigError(path, "energy-conserving.solver: sweeps takes the entropy of every cell from the cell's energy "
                                "balance, which the model's Hamiltonian does not provide (compressible-euler does)");
    if (opt_.quadrature_points == 0 && sys->functional_degree() < 0)
        throw ConfigError(path, "the Hamiltonian or entropy is not a polynomial, so quadrature_points cannot be "
                                "chosen automatically; give an integer");
}

void EnergyConserving::statistics(StatsRow& row) const
{
    row.add("solver_iterations", iterations_);
    row.add("solver_residual", residual_);
    if (opt_.solver == "sweeps") row.add("solver_unconverged", unconverged_);
    if (opt_.anderson > 0) row.add("solver_fallbacks", fallbacks_);
}

void EnergyConserving::setup(const MetriplecticSystem& sys, const State& x)
{
    const std::size_t s = basis_.size();
    if (sys_ == &sys && !K_.empty() && K_[0].space().same_type_as(x.space())) return;
    sys_ = &sys;
    quad_ = gauss_legendre(quadrature_points(sys.functional_degree()));
    const std::size_t nq = quad_.nodes.size();
    U_.assign(nq, std::vector<Real>(s));
    W_.assign(nq, std::vector<Real>(s));
    for (std::size_t q = 0; q < nq; ++q)
        for (std::size_t j = 0; j < s; ++j) {
            U_[q][j] = basis_.integral(j, quad_.nodes[q]);
            W_[q][j] = quad_.weights[q] * basis_.value(j, quad_.nodes[q]) / b_[j];
        }
    K_.clear();
    F_.clear();
    Kold_.clear();
    G_.clear();
    S_.clear();
    for (std::size_t i = 0; i < s; ++i) {
        K_.push_back(x.space_ptr()->zeros());
        F_.push_back(x.space_ptr()->zeros());
        Kold_.push_back(x.space_ptr()->zeros());
        G_.push_back(sys.variables().make_gradient());
        if (sys.has_metric()) S_.push_back(sys.variables().make_gradient());
    }
    u_ = std::make_unique<State>(x.space_ptr()->zeros());
    grad_ = std::make_unique<Gradient>(sys.variables().make_gradient());
    af_.clear();
    ag_.clear();
    aq_.clear();
    for (int j = 0; j < opt_.anderson; ++j) aq_.push_back(x.space_ptr()->zeros());
    for (int j = 0; j < opt_.anderson + 1 && opt_.anderson > 0; ++j) {
        af_.push_back(x.space_ptr()->zeros());
        ag_.push_back(x.space_ptr()->zeros());
    }
    if (opt_.anderson > 0) {
        weight_ = std::make_unique<State>(x.space_ptr()->zeros());
        work_ = std::make_unique<State>(x.space_ptr()->zeros());
    }
    have_old_ = false;

    if (opt_.solver == "newton") {
        if (snes_) SNESDestroy(&snes_);
        if (jmf_) MatDestroy(&jmf_);
        if (kvec_) VecDestroy(&kvec_);
        if (rvec_) VecDestroy(&rvec_);
        MPI_Comm comm;
        check_petsc(PetscObjectGetComm(reinterpret_cast<PetscObject>(x.global_vec()), &comm), "PetscObjectGetComm");
        PetscInt nloc;
        check_petsc(VecGetLocalSize(x.global_vec(), &nloc), "VecGetLocalSize");
        check_petsc(VecCreateMPI(comm, static_cast<PetscInt>(s) * nloc, PETSC_DETERMINE, &kvec_), "VecCreateMPI");
        check_petsc(VecDuplicate(kvec_, &rvec_), "VecDuplicate");
        check_petsc(SNESCreate(comm, &snes_), "SNESCreate");
        check_petsc(SNESSetOptionsPrefix(snes_, "ec_"), "SNESSetOptionsPrefix");
        check_petsc(SNESSetFunction(snes_, rvec_, &EnergyConserving::residual, this), "SNESSetFunction");
        check_petsc(MatCreateSNESMF(snes_, &jmf_), "MatCreateSNESMF");
        check_petsc(SNESSetJacobian(snes_, jmf_, jmf_, MatMFFDComputeJacobian, nullptr), "SNESSetJacobian");
        KSP ksp;
        PC pc;
        check_petsc(SNESGetKSP(snes_, &ksp), "SNESGetKSP");
        check_petsc(KSPSetType(ksp, KSPGMRES), "KSPSetType");
        check_petsc(KSPGetPC(ksp, &pc), "KSPGetPC");
        check_petsc(PCSetType(pc, PCNONE), "PCSetType");
        check_petsc(SNESSetTolerances(snes_, opt_.atol, opt_.rtol, 0.0, opt_.max_iterations, PETSC_UNLIMITED),
                    "SNESSetTolerances");
        check_petsc(SNESSetFromOptions(snes_), "SNESSetFromOptions");
    }
}

void EnergyConserving::pack(const std::vector<State>& stages, Vec v) const
{
    PetscScalar* out;
    check_petsc(VecGetArray(v, &out), "VecGetArray");
    PetscInt offset = 0;
    for (const auto& k : stages) {
        const PetscScalar* in;
        PetscInt n;
        check_petsc(VecGetLocalSize(k.global_vec(), &n), "VecGetLocalSize");
        check_petsc(VecGetArrayRead(k.global_vec(), &in), "VecGetArrayRead");
        std::memcpy(out + offset, in, sizeof(PetscScalar) * static_cast<std::size_t>(n));
        check_petsc(VecRestoreArrayRead(k.global_vec(), &in), "VecRestoreArrayRead");
        offset += n;
    }
    check_petsc(VecRestoreArray(v, &out), "VecRestoreArray");
}

void EnergyConserving::unpack(Vec v, std::vector<State>& stages) const
{
    const PetscScalar* in;
    check_petsc(VecGetArrayRead(v, &in), "VecGetArrayRead");
    PetscInt offset = 0;
    for (auto& k : stages) {
        PetscScalar* out;
        PetscInt n;
        check_petsc(VecGetLocalSize(k.global_vec(), &n), "VecGetLocalSize");
        check_petsc(VecGetArray(k.global_vec(), &out), "VecGetArray");
        std::memcpy(out, in + offset, sizeof(PetscScalar) * static_cast<std::size_t>(n));
        check_petsc(VecRestoreArray(k.global_vec(), &out), "VecRestoreArray");
        offset += n;
    }
    check_petsc(VecRestoreArrayRead(v, &in), "VecRestoreArrayRead");
}

void EnergyConserving::stage_tendencies()
{
    const std::size_t s = basis_.size();
    const bool metric = sys_->has_metric();
    for (std::size_t i = 0; i < s; ++i) {
        G_[i].fill(0);
        if (metric) S_[i].fill(0);
    }
    // Averaged gradients g_i = sum_q W_qi grad H(u(tau_q)).
    for (std::size_t q = 0; q < quad_.nodes.size(); ++q) {
        VecCopy(x_->global_vec(), u_->global_vec());
        for (std::size_t j = 0; j < s; ++j) u_->axpy(dt_ * U_[q][j], K_[j]);
        sys_->energy_gradient(*u_, *grad_);
        for (std::size_t i = 0; i < s; ++i) G_[i].axpy(W_[q][i], *grad_);
        if (metric) {
            sys_->entropy_gradient(*u_, *grad_);
            for (std::size_t i = 0; i < s; ++i) S_[i].axpy(W_[q][i], *grad_);
        }
    }
    // F_i = J(Y_i) g_i + M(Y_i; g_i) sigma_i, Y_i = u(c_i).
    for (std::size_t i = 0; i < s; ++i) {
        VecCopy(x_->global_vec(), u_->global_vec());
        for (std::size_t j = 0; j < s; ++j) u_->axpy(dt_ * A_[i][j], K_[j]);
        sys_->rhs_frozen(*u_, G_[i], metric ? &S_[i] : nullptr, F_[i]);
        if (!forcing_terms_.empty()) {
            sys_->rhs_terms(t_ + basis_.nodes()[i] * dt_, *u_, *grad_force_, forcing_terms_);
            F_[i].axpy(1, *grad_force_);
        }
    }
}

void EnergyConserving::solve_picard()
{
    const std::size_t s = basis_.size();
    for (int it = 1; it <= opt_.max_iterations; ++it) {
        stage_tendencies();
        Real diff2 = 0, norm2 = 0;
        for (std::size_t i = 0; i < s; ++i) {
            const Real n = F_[i].norm2();
            K_[i].axpy(-1, F_[i]);
            const Real d = K_[i].norm2();
            diff2 += d * d;
            norm2 += n * n;
            VecCopy(F_[i].global_vec(), K_[i].global_vec());
        }
        iterations_ = it;
        residual_ = std::sqrt(diff2);
        if (residual_ <= opt_.rtol * std::sqrt(norm2) + opt_.atol) return;
    }
    std::ostringstream msg;
    msg << "energy-conserving: the Picard iteration did not converge in " << opt_.max_iterations
        << " iterations (residual " << residual_ << "); reduce dt or use solver: newton";
    throw Error(msg.str());
}

void EnergyConserving::solve_sweeps()
{
    // x^{k+1} = x + dt F(Y^k; g^k), then the entropy of every cell from its energy balance with g^k. K_ holds
    // (x^k - x) / dt and starts from zero, so that the first sweep is evaluated at x with its own gradient.
    struct End {
        const MetriplecticSystem* sys;
        ~End() { sys->step_sweep(-1, 0); }
    } end{sys_};
    const int sweeps = opt_.sweeps > 0 ? opt_.sweeps : opt_.max_iterations;
    // Anderson acceleration: the pairs (residual, output) of the last sweeps, oldest first in `slots`.
    std::vector<std::size_t> slots;
    if (opt_.anderson > 0) sys_->state_weights(*x_, *weight_);
    K_[0].fill(0);
    for (int it = 0; it < sweeps; ++it) {
        sys_->step_sweep(it, dt_);
        stage_tendencies();
        VecCopy(x_->global_vec(), u_->global_vec());
        u_->axpy(dt_, F_[0]);
        const Real scale = sys_->restore_local_energy(*x_, G_[0], *u_);
        const Real norm = u_->norm2();
        u_->axpy(-1, *x_);
        u_->scale(1 / dt_);
        K_[0].axpy(-1, *u_); // input - output
        residual_ = dt_ * K_[0].norm2();
        iterations_ = it + 1;
        // The entropies come from energies: they are converged to the tolerance times their scale in the
        // energy balance (and to no less than round-off).
        const Real rtol = std::max(opt_.rtol, 50 * std::numeric_limits<Real>::epsilon());
        const bool done = opt_.sweeps == 0 && residual_ <= rtol * (norm + scale) + opt_.atol;
        // The step ends with the output of a sweep, never with an extrapolated input: only outputs carry
        // the conservation and the bounds of the limited sweep.
        if (done || it + 1 == sweeps || opt_.anderson == 0 || !anderson_mix(it, slots))
            VecCopy(u_->global_vec(), K_[0].global_vec());
        if (done) return;
    }
    if (opt_.sweeps == 0) unconverged_ += 1;
}

bool EnergyConserving::anderson_mix(int it, std::vector<std::size_t>& slots)
{
    // On entry K_[0] = input - output = -f and u_ = output g of sweep `it`, both as (state - x) / dt.
    // Keep the pair, and with at least two pairs replace the next input g by
    //   g - sum_j gamma_j (g_{j+1} - g_j),  gamma = argmin |f - sum_j gamma_j (f_{j+1} - f_j)|_w,
    // the type-II Anderson step over the last `anderson` differences in the weighted norm of
    // Hamiltonian::state_weights(). Returns false when the next input is the plain output.
    const std::size_t depth = static_cast<std::size_t>(opt_.anderson);
    std::size_t slot = slots.size();
    if (slots.size() == depth + 1) {
        slot = slots.front();
        slots.erase(slots.begin());
    }
    slots.push_back(slot);
    VecCopy(K_[0].global_vec(), af_[slot].global_vec());
    af_[slot].scale(-1);
    VecCopy(u_->global_vec(), ag_[slot].global_vec());
    // The first sweeps run plain: the limiter's factors are free to move until its fourth evaluation.
    if (slots.size() < 2 || it < 2) return false;

    const auto wdot = [this](const State& a, const State& b) {
        VecPointwiseMult(work_->global_vec(), weight_->global_vec(), a.global_vec());
        return PetscRealPart(work_->dot(b));
    };
    // Modified Gram-Schmidt on the differences of f, newest first, so that a nearly dependent column that
    // is dropped is an old one. col[k] is the index j of the k-th kept column.
    const std::size_t n = slots.size() - 1;
    std::vector<std::size_t> col;
    std::vector<std::vector<Real>> R(n, std::vector<Real>(n, 0));
    std::vector<Real> rhs;
    Real largest = 0;
    for (std::size_t jj = n; jj-- > 0;) {
        const std::size_t k = col.size();
        State& q = aq_[k];
        VecCopy(af_[slots[jj + 1]].global_vec(), q.global_vec());
        q.axpy(-1, af_[slots[jj]]);
        for (std::size_t i = 0; i < k; ++i) {
            R[i][k] = wdot(aq_[i], q);
            q.axpy(-R[i][k], aq_[i]);
        }
        const Real d = std::sqrt(std::max(wdot(q, q), Real(0)));
        if (!std::isfinite(d)) return false;
        largest = std::max(largest, d);
        if (!(d > 1e-10 * largest)) continue;
        q.scale(1 / d);
        R[k][k] = d;
        rhs.push_back(wdot(q, af_[slot]));
        col.push_back(jj);
    }
    if (col.empty()) return false;
    std::vector<Real> gamma(col.size());
    for (std::size_t k = col.size(); k-- > 0;) {
        Real v = rhs[k];
        for (std::size_t i = k + 1; i < col.size(); ++i) v -= R[k][i] * gamma[i];
        gamma[k] = v / R[k][k];
    }
    VecCopy(u_->global_vec(), K_[0].global_vec());
    for (std::size_t k = 0; k < col.size(); ++k) {
        K_[0].axpy(-gamma[k], ag_[slots[col[k] + 1]]);
        K_[0].axpy(gamma[k], ag_[slots[col[k]]]);
    }
    // An extrapolated state outside the model's domain is not evaluated: the plain output is.
    VecCopy(x_->global_vec(), work_->global_vec());
    work_->axpy(dt_, K_[0]);
    if (!sys_->admissible(*work_)) {
        fallbacks_ += 1;
        return false;
    }
    return true;
}

PetscErrorCode EnergyConserving::residual(SNES, Vec k, Vec r, void* ctx)
{
    auto* self = static_cast<EnergyConserving*>(ctx);
    try {
        self->unpack(k, self->K_);
        self->stage_tendencies();
        for (std::size_t i = 0; i < self->K_.size(); ++i) {
            self->F_[i].scale(-1);
            self->F_[i].axpy(1, self->K_[i]);
        }
        self->pack(self->F_, r);
    } catch (const std::exception& e) {
        self->callback_error_ = e.what();
        return PETSC_ERR_LIB;
    }
    return PETSC_SUCCESS;
}

void EnergyConserving::solve_newton()
{
    pack(K_, kvec_);
    callback_error_.clear();
    PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
    const PetscErrorCode ierr = SNESSolve(snes_, nullptr, kvec_);
    PetscPopErrorHandler();
    if (!callback_error_.empty()) throw Error("energy-conserving: " + callback_error_);
    check_petsc(ierr, "SNESSolve");
    SNESConvergedReason reason;
    check_petsc(SNESGetConvergedReason(snes_, &reason), "SNESGetConvergedReason");
    PetscInt its;
    check_petsc(SNESGetIterationNumber(snes_, &its), "SNESGetIterationNumber");
    PetscReal fnorm;
    check_petsc(SNESGetFunctionNorm(snes_, &fnorm), "SNESGetFunctionNorm");
    iterations_ = static_cast<int>(its);
    residual_ = fnorm;
    if (reason < 0) {
        std::ostringstream msg;
        msg << "energy-conserving: Newton did not converge (" << SNESConvergedReasons[reason] << ", residual " << fnorm
            << "); reduce dt or adjust the ec_ solver options";
        throw Error(msg.str());
    }
    unpack(kvec_, K_);
}

void EnergyConserving::step(const System& system, State& x, Real t, Real dt)
{
    const auto* sys = metriplectic_target(system).system;
    if (!sys) throw Error("energy-conserving needs a metriplectic model");
    setup(*sys, x);
    x_ = &x;
    dt_ = dt;
    t_ = t;
    // Forcing terms advanced with the stages: those of this (sub)system, without the brackets.
    forcing_terms_.clear();
    if (opt_.forcings && sys->has_forcings()) {
        const auto* sub = dynamic_cast<const TermSubsystem*>(&system);
        forcing_terms_ = sub ? sub->terms() : sys->all_terms();
        forcing_terms_[0] = false;
        if (std::none_of(forcing_terms_.begin(), forcing_terms_.end(), [](bool b) { return b; })) forcing_terms_.clear();
        if (!grad_force_) grad_force_ = std::make_unique<State>(x.space_ptr()->zeros());
    }
    const std::size_t s = basis_.size();
    if (opt_.solver == "sweeps") {
        solve_sweeps();
        x.axpy(dt, K_[0]);
        x_ = nullptr;
        return;
    }
    // Initial guess: the previous step's stage polynomial extrapolated, or rhs(x).
    if (have_old_ && key_.matches(system, x, t, dt)) {
        for (std::size_t i = 0; i < s; ++i) {
            K_[i].fill(0);
            for (std::size_t j = 0; j < s; ++j) K_[i].axpy(basis_.value(j, 1 + basis_.nodes()[i]), Kold_[j]);
        }
    } else {
        system.rhs(t, x, K_[0]);
        for (std::size_t i = 1; i < s; ++i) VecCopy(K_[0].global_vec(), K_[i].global_vec());
    }
    if (opt_.solver == "picard") solve_picard();
    else solve_newton();
    for (std::size_t j = 0; j < s; ++j) x.axpy(dt * b_[j], K_[j]);
    for (std::size_t j = 0; j < s; ++j) VecCopy(K_[j].global_vec(), Kold_[j].global_vec());
    have_old_ = true;
    x_ = nullptr;
    key_.record(system, x, t + dt, dt);
}

std::unique_ptr<Integrator> make_energy_conserving(const Config& block)
{
    block.expect_keys({"stages", "nodes", "quadrature_points", "solver", "sweeps", "anderson", "rtol", "atol", "max_iterations",
                       "forcings"});
    EnergyConserving::Options o;
    o.stages = block.get<int>("stages", 1);
    o.nodes = block.get<std::string>("nodes", "gauss");
    if (o.nodes != "gauss" && o.nodes != "lobatto") throw ConfigError(block.child("nodes").path(), "must be gauss or lobatto");
    if (o.nodes == "gauss" && (o.stages < 1 || o.stages > 8))
        throw ConfigError(block.child_or_empty("stages").path(), "must be 1 to 8 with Gauss nodes");
    if (o.nodes == "lobatto" && (o.stages < 2 || o.stages > 5))
        throw ConfigError(block.child_or_empty("stages").path(), "must be 2 to 5 with Lobatto nodes");
    if (block.has("quadrature_points") && !block.child("quadrature_points").is_null()) {
        const Config q = block.child("quadrature_points");
        if (q.as<std::string>() != "auto") {
            o.quadrature_points = q.as<int>();
            if (o.quadrature_points < 1) throw ConfigError(q.path(), "must be auto or a positive integer");
        }
    } else {
        block.note_default("quadrature_points", std::string("auto"));
    }
    o.solver = block.get<std::string>("solver", "newton");
    if (o.solver != "newton" && o.solver != "picard" && o.solver != "sweeps")
        throw ConfigError(block.child("solver").path(), "must be newton, picard or sweeps");
    if (o.solver == "sweeps") {
        if (o.stages != 1 || o.nodes != "gauss")
            throw ConfigError(block.child("solver").path(), "sweeps is the average vector field method: it needs stages: 1 "
                                                            "with Gauss nodes");
        // The tolerance is relative to the state.
        o.rtol = 1e-10;
        if (block.has("sweeps") && !block.child("sweeps").is_null()) {
            const Config q = block.child("sweeps");
            if (q.as<std::string>() != "converged") {
                o.sweeps = q.as<int>();
                if (o.sweeps < 1) throw ConfigError(q.path(), "must be converged or a positive integer");
            }
        } else {
            block.note_default("sweeps", std::string("converged"));
        }
        o.anderson = block.get<int>("anderson", 0);
        if (o.anderson < 0 || o.anderson > 10) throw ConfigError(block.child("anderson").path(), "must be 0 to 10");
    } else if (block.has("sweeps")) {
        throw ConfigError(block.child("sweeps").path(), "is a key of solver: sweeps");
    } else if (block.has("anderson")) {
        throw ConfigError(block.child("anderson").path(), "is a key of solver: sweeps");
    }
    o.rtol = block.get<Real>("rtol", o.rtol);
    o.atol = block.get<Real>("atol", o.atol);
    o.max_iterations = block.get<int>("max_iterations", o.max_iterations);
    if (!(o.rtol >= 0) || !(o.atol >= 0) || (o.rtol == 0 && o.atol == 0))
        throw ConfigError(block.path(), "rtol and atol must be non-negative and not both zero");
    if (o.max_iterations < 1) throw ConfigError(block.child("max_iterations").path(), "must be at least 1");
    const auto forcings = block.get<std::string>("forcings", "none");
    if (forcings == "midpoint") o.forcings = true;
    else if (forcings != "none") throw ConfigError(block.child("forcings").path(), "must be none or midpoint");
    return std::make_unique<EnergyConserving>(o);
}

void register_energy_conserving_integrators()
{
    IntegratorRegistry::instance().add(
        "energy-conserving",
        [](const Config& block) { return make_energy_conserving(block); },
        "Cohen-Hairer energy-conserving collocation (s = 1: average vector field); keys stages, nodes, "
        "quadrature_points, solver, sweeps, rtol, atol, max_iterations, forcings");
}

} // namespace gemina
