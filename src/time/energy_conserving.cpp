#include "gemina/time/energy_conserving.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <sstream>

#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/functionals/thermodynamics.hpp"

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

/// Inverse of a small dense matrix by Gauss-Jordan elimination with partial pivoting; false if singular.
bool invert(std::vector<std::vector<Real>> M, std::vector<std::vector<Real>>& inv)
{
    const std::size_t n = M.size();
    inv.assign(n, std::vector<Real>(n, 0));
    for (std::size_t i = 0; i < n; ++i) inv[i][i] = 1;
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r)
            if (std::abs(M[r][c]) > std::abs(M[p][c])) p = r;
        if (std::abs(M[p][c]) < 1e-300) return false;
        std::swap(M[p], M[c]);
        std::swap(inv[p], inv[c]);
        const Real d = M[c][c];
        for (std::size_t k = 0; k < n; ++k) {
            M[c][k] /= d;
            inv[c][k] /= d;
        }
        for (std::size_t r = 0; r < n; ++r) {
            if (r == c || M[r][c] == 0) continue;
            const Real f = M[r][c];
            for (std::size_t k = 0; k < n; ++k) {
                M[r][k] -= f * M[c][k];
                inv[r][k] -= f * inv[c][k];
            }
        }
    }
    return true;
}

/// Kraaijevanger's absolute monotonicity conditions at radius r for K = [[A, 0], [b^T, 0]]:
/// (I + r K)^{-1} exists, K (I + r K)^{-1} >= 0 and (I + r K)^{-1} e >= 0.
bool absolutely_monotonic(const std::vector<std::vector<Real>>& A, const std::vector<Real>& b, Real r)
{
    const std::size_t s = b.size(), n = s + 1;
    std::vector<std::vector<Real>> K(n, std::vector<Real>(n, 0)), M(n, std::vector<Real>(n, 0)), inv;
    for (std::size_t i = 0; i < s; ++i)
        for (std::size_t j = 0; j < s; ++j) K[i][j] = A[i][j];
    for (std::size_t j = 0; j < s; ++j) K[s][j] = b[j];
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) M[i][j] = (i == j ? 1 : 0) + r * K[i][j];
    if (!invert(M, inv)) return false;
    const Real tol = -1e-12;
    for (std::size_t i = 0; i < n; ++i) {
        Real row = 0;
        for (std::size_t j = 0; j < n; ++j) {
            row += inv[i][j];
            Real kij = 0;
            for (std::size_t k = 0; k < n; ++k) kij += K[i][k] * inv[k][j];
            if (kij < tol) return false;
        }
        if (row < tol) return false;
    }
    return true;
}

} // namespace

EnergyConserving::EnergyConserving(Options options) : opt_(std::move(options)), basis_(collocation_nodes(opt_))
{
    if (opt_.scheme == "sspirk3") {
        // Optimal two-stage third-order SSP SDIRK (Ketcheson, Macdonald and Gottlieb 2009), C = 1 + sqrt(3).
        const Real g = (3 - std::sqrt(Real(3))) / 6;
        A_ = {{g, 0}, {1 - 2 * g, g}};
        b_ = {0.5, 0.5};
        ssp_form();
        return;
    }
    const std::size_t s = basis_.size();
    b_.resize(s);
    A_.assign(s, std::vector<Real>(s));
    for (std::size_t j = 0; j < s; ++j) {
        b_[j] = basis_.integral(j, 1.0);
        for (std::size_t i = 0; i < s; ++i) A_[i][j] = basis_.integral(j, basis_.nodes()[i]);
    }
    ssp_form();
}

void EnergyConserving::ssp_form()
{
    // Shu-Osher form at r = C: with K = [[A, 0], [b^T, 0]], v = (I + r K)^{-1} e and P = r K (I + r K)^{-1}.
    ssp_r_ = ssp_coefficient();
    if (!(ssp_r_ > 0) || !std::isfinite(ssp_r_)) return;
    const std::size_t s = b_.size(), n = s + 1;
    std::vector<std::vector<Real>> M(n, std::vector<Real>(n, 0)), inv, K(n, std::vector<Real>(n, 0));
    for (std::size_t i = 0; i < s; ++i)
        for (std::size_t j = 0; j < s; ++j) K[i][j] = A_[i][j];
    for (std::size_t j = 0; j < s; ++j) K[s][j] = b_[j];
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) M[i][j] = (i == j ? 1 : 0) + ssp_r_ * K[i][j];
    invert(M, inv);
    ssp_v_.assign(n, 0);
    ssp_p_.assign(n, std::vector<Real>(s, 0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) ssp_v_[i] += inv[i][j];
        for (std::size_t j = 0; j < s; ++j) {
            Real p = 0;
            for (std::size_t k = 0; k < n; ++k) p += K[i][k] * inv[k][j];
            ssp_p_[i][j] = std::max<Real>(0, ssp_r_ * p); // clip round-off below zero
        }
        // Unit row sums to round-off, so that every combination conserves the energy exactly.
        Real sum = 0;
        for (const Real p : ssp_p_[i]) sum += p;
        if (sum > 1)
            for (Real& p : ssp_p_[i]) p /= sum;
        sum = 0;
        for (const Real p : ssp_p_[i]) sum += p;
        ssp_v_[i] = std::max<Real>(0, 1 - sum);
    }
}

Real EnergyConserving::ssp_coefficient() const
{
    if (!absolutely_monotonic(A_, b_, 1e-8)) return 0;
    Real lo = 1e-8, hi = 1;
    while (absolutely_monotonic(A_, b_, hi) && hi < 1e6) {
        lo = hi;
        hi *= 2;
    }
    if (hi >= 1e6) return std::numeric_limits<Real>::infinity();
    for (int it = 0; it < 60; ++it) {
        const Real mid = 0.5 * (lo + hi);
        (absolutely_monotonic(A_, b_, mid) ? lo : hi) = mid;
    }
    return lo;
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
    if (opt_.scheme == "sspirk3") return 3;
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
    if (!target.brackets_only)
        throw ConfigError(path, "energy-conserving advances only the brackets ('model'); the model has forcings, so "
                                "use a split integrator with the forcings in their own group");
    if (opt_.energy_coordinates) {
        if (!dynamic_cast<const EnergyCoordinates*>(&sys->hamiltonian()))
            throw ConfigError(path, "coordinates: energy needs a fluid Hamiltonian with energy coordinates (compressible-euler)");
        return;
    }
    if (opt_.quadrature_points == 0 && sys->functional_degree() < 0)
        throw ConfigError(path, "the Hamiltonian or entropy is not a polynomial, so quadrature_points cannot be "
                                "chosen automatically; give an integer");
}

void EnergyConserving::statistics(StatsRow& row) const
{
    row.add("solver_iterations", iterations_);
    row.add("solver_residual", residual_);
    if (opt_.energy_coordinates && opt_.floor != Options::Floor::None) {
        row.add("entropy_floor_cells", static_cast<Real>(floored_));
        row.add("stage_floor_cells", static_cast<Real>(stage_floored_));
        row.add("entropy_floor_energy", floor_energy_);
    }
}

void EnergyConserving::setup(const MetriplecticSystem& sys, const State& x)
{
    const std::size_t s = b_.size();
    if (sys_ == &sys && !K_.empty() && K_[0].space().same_type_as(x.space())) return;
    sys_ = &sys;
    // In energy coordinates the gradient of H is constant: no quadrature.
    quad_ = opt_.energy_coordinates ? QuadratureRule{} : gauss_legendre(quadrature_points(sys.functional_degree()));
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
    e0_ = std::make_unique<State>(x.space_ptr()->zeros());
    y_ = std::make_unique<State>(x.space_ptr()->zeros());
    Y_.clear();
    if (opt_.solver == "ssp")
        for (std::size_t i = 0; i < s; ++i) Y_.push_back(x.space_ptr()->zeros());
    grad_ = std::make_unique<Gradient>(sys.variables().make_gradient());
    have_old_ = false;
    check_petsc(PetscObjectGetComm(reinterpret_cast<PetscObject>(x.global_vec()), &comm_), "PetscObjectGetComm");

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

bool EnergyConserving::tendency_energy(const State& y, Real t, State& f, std::size_t& floored)
{
    VecCopy(y.global_vec(), u_->global_vec());
    // Recover s cell by cell; a state outside the domain is a domain error on every rank.
    int bad = 0;
    try {
        floored += coords_->from_energy(*u_, opt_.floor != Options::Floor::None ? &bound_ : nullptr).first;
    } catch (const Error&) {
        bad = 1;
    }
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, comm_);
    if (bad) return false;
    sys_->rhs(t, *u_, f);
    coords_->energy_rate(*u_, f);
    return true;
}

std::size_t EnergyConserving::global_count(std::size_t n) const
{
    unsigned long long g = n;
    MPI_Allreduce(MPI_IN_PLACE, &g, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, comm_);
    return static_cast<std::size_t>(g);
}

bool EnergyConserving::stage_tendencies_energy(std::size_t* floored)
{
    const std::size_t s = b_.size();
    std::size_t nfl = 0;
    for (std::size_t i = 0; i < s; ++i) {
        VecCopy(e0_->global_vec(), y_->global_vec());
        for (std::size_t j = 0; j < s; ++j)
            if (A_[i][j] != 0) y_->axpy(dt_ * A_[i][j], K_[j]);
        if (!tendency_energy(*y_, t_ + c_stage(i) * dt_, F_[i], nfl)) return false;
    }
    if (floored) *floored = global_count(nfl);
    return true;
}

void EnergyConserving::solve_ssp(State& x)
{
    // Y_i^{k+1} = v_i U0 + sum_j P_ij (Y_j^k + (dt / r) F(Y_j^k)) with r = C; the last row gives the new
    // state. v, P >= 0 with unit row sums, so every iterate is a convex combination of the old state and
    // forward Euler steps of size dt / C: it stays in any convex set those keep, and its energy is the
    // old energy exactly.
    const std::size_t s = b_.size();
    const Real h = dt_ / ssp_r_;
    for (std::size_t i = 0; i < s; ++i) VecCopy(e0_->global_vec(), Y_[i].global_vec());
    for (int it = 1; it <= opt_.max_iterations; ++it) {
        std::size_t nfl = 0;
        for (std::size_t j = 0; j < s; ++j) {
            if (!tendency_energy(Y_[j], t_ + c_stage(j) * dt_, F_[j], nfl)) {
                std::ostringstream msg;
                msg << "energy-conserving: an SSP iterate left the domain (nonpositive density or internal energy), "
                       "so forward Euler steps of dt / C = " << h
                    << " do not keep the scheme admissible here; reduce dt or use an entropy_floor";
                throw Error(msg.str());
            }
            VecCopy(F_[j].global_vec(), K_[j].global_vec()); // the stage derivatives, for Kold
            VecAYPX(F_[j].global_vec(), h, Y_[j].global_vec()); // F_j <- Y_j + h F(Y_j)
        }
        stage_floored_ = global_count(nfl);
        Real diff2 = 0, norm2 = 0;
        for (std::size_t i = 0; i < s; ++i) {
            State& yn = Kold_[i]; // scratch for Y_i^{k+1}
            VecCopy(e0_->global_vec(), yn.global_vec());
            VecScale(yn.global_vec(), ssp_v_[i]);
            for (std::size_t j = 0; j < s; ++j)
                if (ssp_p_[i][j] != 0) yn.axpy(ssp_p_[i][j], F_[j]);
            VecAXPY(Y_[i].global_vec(), -1, yn.global_vec());
            const Real d = Y_[i].norm2(), n = yn.norm2();
            diff2 += d * d;
            norm2 += n * n;
            VecCopy(yn.global_vec(), Y_[i].global_vec());
        }
        iterations_ = it;
        residual_ = std::sqrt(diff2);
        if (residual_ <= opt_.rtol * std::sqrt(norm2) + opt_.atol) {
            // The new state from the forward Euler steps of the last iterate Y^k.
            VecCopy(e0_->global_vec(), x.global_vec());
            VecScale(x.global_vec(), ssp_v_[s]);
            for (std::size_t j = 0; j < s; ++j)
                if (ssp_p_[s][j] != 0) x.axpy(ssp_p_[s][j], F_[j]);
            return;
        }
    }
    std::ostringstream msg;
    msg << "energy-conserving: the SSP iteration did not converge in " << opt_.max_iterations << " iterations (residual "
        << residual_ << "); reduce dt or raise max_iterations";
    throw Error(msg.str());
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
    }
}

void EnergyConserving::solve_picard()
{
    const std::size_t s = b_.size();
    for (int it = 1; it <= opt_.max_iterations; ++it) {
        if (opt_.energy_coordinates) {
            if (!stage_tendencies_energy())
                throw Error("energy-conserving: a Picard iterate left the domain (nonpositive density or internal "
                            "energy); reduce dt, use solver: newton or an entropy_floor");
        } else {
            stage_tendencies();
        }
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

PetscErrorCode EnergyConserving::residual(SNES, Vec k, Vec r, void* ctx)
{
    auto* self = static_cast<EnergyConserving*>(ctx);
    try {
        self->unpack(k, self->K_);
        if (self->opt_.energy_coordinates) {
            if (!self->stage_tendencies_energy()) {
                // Outside the domain: the line search backtracks.
                PetscCall(SNESSetFunctionDomainError(self->snes_));
                return PETSC_SUCCESS;
            }
        } else {
            self->stage_tendencies();
        }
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

void EnergyConserving::step_energy(const System& system, State& x, Real t, Real dt)
{
    const std::size_t s = b_.size();
    coords_ = dynamic_cast<const EnergyCoordinates*>(&sys_->hamiltonian());
    if (!coords_) throw Error("energy-conserving: energy coordinates need a fluid Hamiltonian (compressible-euler)");
    t_ = t;
    VecCopy(x.global_vec(), e0_->global_vec());
    coords_->to_energy(*e0_);
    if (opt_.floor != Options::Floor::None)
        coords_->specific_entropy_bound(x, opt_.floor == Options::Floor::Local, bound_);
    if (opt_.solver == "ssp") {
        solve_ssp(x);
        finish_energy(system, x, t, dt);
        return;
    }
    // Initial guess: the previous stage derivatives (constant extrapolation; they are energy rates), or
    // the energy rate at x.
    if (have_old_ && key_.matches(system, x, t, dt)) {
        for (std::size_t i = 0; i < s; ++i) VecCopy(Kold_[i].global_vec(), K_[i].global_vec());
    } else {
        system.rhs(t, x, K_[0]);
        coords_->energy_rate(x, K_[0]);
        for (std::size_t i = 1; i < s; ++i) VecCopy(K_[0].global_vec(), K_[i].global_vec());
    }
    // A guess whose stage states leave the domain (the explicit tangent of a strong heating) is replaced
    // by K = 0, whose stage states are the old state.
    if (!stage_tendencies_energy())
        for (std::size_t i = 0; i < s; ++i) K_[i].fill(0);
    if (opt_.solver == "picard") solve_picard();
    else solve_newton();
    // Take the stage derivatives from one more evaluation at the converged stages (Picard's last iterate
    // already is one): their energy rates sum to zero exactly, so the energy of the step is exact for any
    // solver tolerance, while a Newton iterate K is only a tendency to within the tolerance.
    if (opt_.solver == "newton" || opt_.floor != Options::Floor::None) {
        if (!stage_tendencies_energy(&stage_floored_))
            throw Error("energy-conserving: the converged stage states left the domain");
        for (std::size_t i = 0; i < s; ++i) VecCopy(F_[i].global_vec(), K_[i].global_vec());
    }
    VecCopy(e0_->global_vec(), x.global_vec());
    for (std::size_t j = 0; j < s; ++j) x.axpy(dt * b_[j], K_[j]);
    finish_energy(system, x, t, dt);
}

void EnergyConserving::finish_energy(const System& system, State& x, Real t, Real dt)
{
    const std::size_t s = b_.size();
    if (opt_.floor == Options::Floor::None) {
        coords_->from_energy(x, nullptr);
    } else {
        const auto [n, added] = coords_->from_energy(x, &bound_);
        Real loc[2] = {static_cast<Real>(n), added}, glob[2];
        MPI_Allreduce(loc, glob, 2, MPIU_REAL, MPI_SUM, comm_);
        floored_ = static_cast<std::size_t>(glob[0]);
        floor_energy_ += glob[1];
    }
    for (std::size_t j = 0; j < s; ++j) VecCopy(K_[j].global_vec(), Kold_[j].global_vec());
    have_old_ = true;
    x_ = nullptr;
    key_.record(system, x, t + dt, dt);
}

void EnergyConserving::step(const System& system, State& x, Real t, Real dt)
{
    const auto* sys = metriplectic_target(system).system;
    if (!sys) throw Error("energy-conserving needs a metriplectic model");
    setup(*sys, x);
    x_ = &x;
    dt_ = dt;
    if (opt_.energy_coordinates) {
        step_energy(system, x, t, dt);
        return;
    }
    const std::size_t s = basis_.size();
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
    block.expect_keys({"stages", "nodes", "quadrature_points", "solver", "rtol", "atol", "max_iterations", "coordinates",
                       "scheme", "entropy_floor"});
    EnergyConserving::Options o;
    const auto coords = block.get<std::string>("coordinates", "state");
    if (coords == "energy") o.energy_coordinates = true;
    else if (coords != "state")
        throw ConfigError(block.child("coordinates").path(), "unknown coordinates '" + coords + "' (known: state, energy)");
    o.scheme = block.get<std::string>("scheme", "collocation");
    if (o.scheme != "collocation" && o.scheme != "sspirk3")
        throw ConfigError(block.child("scheme").path(), "unknown scheme '" + o.scheme + "' (known: collocation, sspirk3)");
    if (o.scheme == "sspirk3" && !o.energy_coordinates)
        throw ConfigError(block.child("scheme").path(),
                          "sspirk3 conserves energy only in energy coordinates (coordinates: energy)");
    if (o.scheme == "sspirk3" && (block.has("stages") || block.has("nodes")))
        throw ConfigError(block.path(), "sspirk3 has a fixed tableau; stages and nodes do not apply");
    const auto floor = block.get<std::string>("entropy_floor", "none");
    if (floor == "local") o.floor = EnergyConserving::Options::Floor::Local;
    else if (floor == "global") o.floor = EnergyConserving::Options::Floor::Global;
    else if (floor != "none")
        throw ConfigError(block.child("entropy_floor").path(),
                          "unknown entropy floor '" + floor + "' (known: none, local, global)");
    if (o.floor != EnergyConserving::Options::Floor::None && !o.energy_coordinates)
        throw ConfigError(block.child("entropy_floor").path(), "needs coordinates: energy");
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
    if (o.solver != "newton" && o.solver != "picard" && o.solver != "ssp")
        throw ConfigError(block.child("solver").path(), "must be newton, picard or ssp");
    if (o.solver == "ssp" && !o.energy_coordinates)
        throw ConfigError(block.child("solver").path(), "ssp needs coordinates: energy");
    if (o.solver == "ssp" && !(EnergyConserving(o).ssp_coefficient() > 0))
        throw ConfigError(block.child("solver").path(),
                          "ssp needs a tableau with a positive SSP coefficient (Gauss s = 1, Lobatto s = 2 or sspirk3)");
    o.rtol = block.get<Real>("rtol", o.rtol);
    o.atol = block.get<Real>("atol", o.atol);
    o.max_iterations = block.get<int>("max_iterations", o.max_iterations);
    if (!(o.rtol >= 0) || !(o.atol >= 0) || (o.rtol == 0 && o.atol == 0))
        throw ConfigError(block.path(), "rtol and atol must be non-negative and not both zero");
    if (o.max_iterations < 1) throw ConfigError(block.child("max_iterations").path(), "must be at least 1");
    return std::make_unique<EnergyConserving>(o);
}

void register_energy_conserving_integrators()
{
    IntegratorRegistry::instance().add(
        "energy-conserving",
        [](const Config& block) { return make_energy_conserving(block); },
        "Cohen-Hairer energy-conserving collocation (s = 1: average vector field); keys stages, nodes, "
        "quadrature_points, solver, rtol, atol, max_iterations, coordinates, scheme, entropy_floor");
}

} // namespace gemina
