#include "gemina/time/energy_conserving.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

#include <petscsys.h>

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

EnergyConserving::~EnergyConserving() = default;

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
    if (const auto* sub = dynamic_cast<const TermSubsystem*>(&system);
        sub && !sub->terms().at(0) && sys->metric_brackets(target.terms).empty())
        throw ConfigError(path, "energy-conserving needs the 'model' term or a metric bracket in its group");
    local_energy_ = sys->has_local_energy(); // the columns of the statistics must not change after the first row
    if (opt_.solver == "sweeps" && !local_energy_) {
        if (!sys->can_close_energy())
            throw ConfigError(path, "energy-conserving.solver: sweeps keeps the energy by the entropy of every cell "
                                    "(compressible-euler) or by the velocity (the shallow water models), and the model's "
                                    "Hamiltonian provides neither");
        if (opt_.sweeps > 0 && opt_.sweeps < 3)
            throw ConfigError(path, "energy-conserving.sweeps must be converged or at least 3 for this model (fewer are "
                                    "unstable for waves)");
    }
    if (opt_.quadrature_points == 0 && sys->functional_degree(target.terms) < 0)
        throw ConfigError(path, "the Hamiltonian or entropy is not a polynomial, so quadrature_points cannot be "
                                "chosen automatically; give an integer");
}

void EnergyConserving::statistics(StatsRow& row) const
{
    row.add("solver_iterations", iterations_, Unit::one());
    row.add("solver_residual", residual_, Unit::one()); // of the solver's variables, scaled or not
    if (opt_.solver == "sweeps") row.add("solver_unconverged", unconverged_, Unit::one());
    if (opt_.solver == "sweeps" && !local_energy_ && opt_.close_energy) row.add("energy_closure", closure_, Unit::one());
    if (opt_.anderson > 0) row.add("solver_fallbacks", fallbacks_, Unit::one());
}

void EnergyConserving::setup(const MetriplecticSystem& sys, const State& x)
{
    const std::size_t s = basis_.size();
    if (sys_ == &sys && quad_terms_ == terms_ && !K_.empty() && K_[0].space().same_type_as(x.space())) return;
    sys_ = &sys;
    quad_terms_ = terms_;
    quad_ = gauss_legendre(quadrature_points(sys.functional_degree(terms_)));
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
    end_ = std::make_unique<State>(x.space_ptr()->zeros());
    grad_ = std::make_unique<Gradient>(sys.variables().make_gradient());
    work_ = std::make_unique<State>(x.space_ptr()->zeros());
    weight_ = std::make_shared<State>(x.space_ptr()->zeros());
    weight_->fill(1);
    have_old_ = false;
    local_energy_ = sys.has_local_energy();
    const int degree = sys.functional_degree(terms_);
    exact_quadrature_ = degree >= 0 && 2 * static_cast<int>(quad_.nodes.size()) >= degree * static_cast<int>(s);
    if (!local_energy_) change_ = std::make_unique<State>(x.space_ptr()->zeros());

    // The s stages as one multi-form: every component of the state once per stage (Newton, Picard).
    const auto& space = x.space();
    if (opt_.solver != "sweeps") {
        std::vector<declib::SpacePtr> components;
        std::vector<std::string> names;
        for (std::size_t i = 0; i < s; ++i)
            for (std::size_t c = 0; c < space.size(); ++c) {
                components.push_back(space.component(c));
                names.push_back(space.name(c) + "_" + std::to_string(i + 1));
            }
        stacked_ = declib::MultiFormSpace::create(std::move(components), std::move(names));
        kstack_ = std::make_unique<declib::MultiForm>(stacked_);
    }
    if (opt_.solver == "newton") {
        const auto& stacked = stacked_;
        // Phi(K): the stage tendencies at the stages K; the problem is K - Phi(K) = 0.
        const auto phi = declib::NonlinearOperator::from_functions(
            stacked, stacked,
            [this](const declib::MultiForm& k, declib::MultiForm& y) {
                try {
                    unpack(k, K_);
                    stage_tendencies();
                    pack(F_, y);
                } catch (const std::exception& e) {
                    callback_error_ = e.what();
                    throw;
                }
            },
            {}, {}, declib::Structure::Nonlinear, "energy-conserving stage tendencies");
        problem_ = declib::NonlinearProblem::create(phi, *kstack_);
        problem_->set_coefficients(1, -1);
        // No linearization: Jacobian-free Newton-Krylov with unpreconditioned GMRES.
        problem_->set_jacobian(declib::JacobianMode::FiniteDifference);
        solver_ = std::make_unique<declib::NonlinearSolver>(
            space.comm(), declib::NonlinearSolverOptions{.prefix = "ec_",
                                                         .rtol = opt_.rtol,
                                                         .atol = opt_.atol,
                                                         .stol = 0,
                                                         .max_it = opt_.max_iterations,
                                                         .throw_on_divergence = false,
                                                         .essential_conditions = false,
                                                         .mat_type = {},
                                                         .field_splits = {}});
        solver_->set_problem(problem_);
        // The options -ec_mat_mffd_* of the difference Jacobian; solve_newton() sets the size of its increment.
        Mat jacobian = nullptr;
        check_petsc(SNESGetJacobian(solver_->snes(), &jacobian, nullptr, nullptr, nullptr), "SNESGetJacobian");
        if (!jacobian) throw Error("energy-conserving: the solver has no difference Jacobian");
        check_petsc(MatMFFDSetOptionsPrefix(jacobian, "ec_"), "MatMFFDSetOptionsPrefix");
        check_petsc(MatSetFromOptions(jacobian), "MatSetFromOptions");
    } else {
        setup_fixed_point(opt_.solver == "sweeps" ? x.space_ptr() : stacked_);
    }
}

void EnergyConserving::setup_fixed_point(const declib::MultiSpacePtr& space)
{
    // K = g(K) as the problem K - g(K) = 0, solved by DecLib++'s fixed-point iteration: plain, or with
    // the safeguarded Anderson mixing of `anderson`. The map is one sweep (solver: sweeps) or the
    // stage tendencies (solver: picard); the iteration ends with the map's last output, tested by
    // fixed_point_converged().
    const bool sweeps = opt_.solver == "sweeps";
    const auto map = declib::NonlinearOperator::from_functions(
        space, space,
        [this, sweeps](const declib::MultiForm& k, declib::MultiForm& y) {
            try {
                if (sweeps) sweep(k, y);
                else {
                    unpack(k, K_);
                    stage_tendencies();
                    pack(F_, y);
                    out_norm_ = y.norm2();
                }
                evaluations_ += 1;
            } catch (const std::exception& e) {
                callback_error_ = e.what();
                throw;
            }
        },
        {}, {}, declib::Structure::Nonlinear, sweeps ? "energy-conserving sweep" : "energy-conserving stage tendencies");
    fp_x_ = std::make_unique<declib::MultiForm>(space);
    fp_problem_ = declib::NonlinearProblem::create(map, declib::MultiForm(space));
    fp_problem_->set_coefficients(1, -1);
    const int evaluations = sweeps && opt_.sweeps > 0 ? opt_.sweeps : opt_.max_iterations;
    declib::AndersonOptions anderson;
    // Depth 0 is PETSc's Newton: plain iterations are a depth that never mixes.
    anderson.depth = std::max(opt_.anderson, 1);
    // The first mix makes the fourth input: the limiter's factors are free to move until then.
    anderson.delay = opt_.anderson > 0 ? 2 : std::numeric_limits<int>::max();
    anderson.weights = weight_;
    // An extrapolated state outside the model's domain is not evaluated: the plain output is.
    anderson.admissible = [this](const declib::MultiForm& k) {
        VecCopy(x_->global_vec(), work_->global_vec());
        VecAXPY(work_->global_vec(), dt_, k.global_vec());
        return sys_->admissible(*work_, terms_);
    };
    fp_solver_ = std::make_unique<declib::NonlinearSolver>(
        space->comm(), declib::NonlinearSolverOptions{.prefix = "ec_",
                                                      .rtol = 0,
                                                      .atol = 0,
                                                      .stol = 0,
                                                      .max_it = evaluations - 1,
                                                      .throw_on_divergence = false,
                                                      .essential_conditions = false,
                                                      .mat_type = {},
                                                      .field_splits = {},
                                                      .anderson = anderson});
    fp_solver_->set_problem(fp_problem_);
    check_petsc(SNESSetConvergenceTest(fp_solver_->snes(), fixed_point_converged, this, nullptr),
                "SNESSetConvergenceTest");
}

PetscErrorCode EnergyConserving::fixed_point_converged(SNES, PetscInt, PetscReal, PetscReal, PetscReal fnorm,
                                                       SNESConvergedReason* reason, void* ctx)
{
    auto* self = static_cast<EnergyConserving*>(ctx);
    *reason = SNES_CONVERGED_ITERATING;
    self->iterations_ = self->evaluations_;
    if (self->opt_.solver == "sweeps") {
        // The entropies come from energies: they are converged to the tolerance times their scale in the
        // energy balance (and to no less than round-off).
        self->residual_ = self->dt_ * (self->local_energy_ ? fnorm : self->change_norm_);
        const Real rtol = std::max(self->opt_.rtol, 50 * std::numeric_limits<Real>::epsilon());
        if (self->opt_.sweeps == 0 && self->residual_ <= rtol * (self->out_norm_ + self->out_scale_) + self->opt_.atol)
            *reason = SNES_CONVERGED_FNORM_ABS;
    } else {
        self->residual_ = fnorm;
        if (fnorm <= self->opt_.rtol * self->out_norm_ + self->opt_.atol) *reason = SNES_CONVERGED_FNORM_ABS;
    }
    return PETSC_SUCCESS;
}

declib::NonlinearSolveResult EnergyConserving::solve_fixed_point()
{
    evaluations_ = 0;
    callback_error_.clear();
    declib::NonlinearSolveResult r;
    PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
    try {
        r = fp_solver_->solve(*fp_x_);
    } catch (const std::exception& e) {
        PetscPopErrorHandler();
        throw Error("energy-conserving: " + (callback_error_.empty() ? std::string(e.what()) : callback_error_));
    }
    PetscPopErrorHandler();
    fallbacks_ += static_cast<Real>(r.rejected_steps);
    return r;
}

void EnergyConserving::sweep(const declib::MultiForm& k, declib::MultiForm& y)
{
    // x^{k+1} = x + dt F(Y^k; g^k), then the entropy of every cell from its energy balance with g^k, as
    // (x^{k+1} - x) / dt into u_ and y.
    if (!tape_) assign(nullptr, K_[0], k);
    else if (evaluations_ == 0) clear(tape_, K_[0]);
    else // the solver gives a plain sweep the last output, up to round-off
        for (std::size_t i = 0; i < k.size(); ++i) tape_->copy(K_[0][i], F_[0][i], k[i]);
    assign(tape_, *end_, *x_);
    axpy(tape_, *end_, dt_, K_[0]);
    if (evaluations_ > 0 && !forcing_terms_.empty()) axpy(tape_, *end_, -dt_, *grad_force_); // that of the last sweep
    sys_->step_sweep(evaluations_, dt_, *x_, terms_, end_.get());
    stage_tendencies();
    VecCopy(x_->global_vec(), u_->global_vec());
    u_->axpy(dt_, F_[0]);
    if (!local_energy_) {
        // No energy balance per cell: the tendency is the output, and the state is measured in its own units.
        out_scale_ = 0;
        out_norm_ = weighted_norm(*u_);
        VecCopy(F_[0].global_vec(), y.global_vec());
        VecCopy(y.global_vec(), u_->global_vec());
        VecAXPY(u_->global_vec(), -1, k.global_vec());
        change_norm_ = weighted_norm(*u_);
        VecCopy(y.global_vec(), u_->global_vec());
        return;
    }
    out_scale_ = sys_->restore_local_energy(*x_, G_[0], *u_);
    out_norm_ = u_->norm2();
    u_->axpy(-1, *x_);
    u_->scale(1 / dt_);
    VecCopy(u_->global_vec(), y.global_vec());
}

Real EnergyConserving::weighted_norm(const declib::MultiForm& y)
{
    VecPointwiseMult(change_->global_vec(), weight_->global_vec(), y.global_vec());
    PetscScalar s = 0;
    VecDot(change_->global_vec(), y.global_vec(), &s);
    return std::sqrt(PetscRealPart(s));
}

void EnergyConserving::close_energy(State& x, Real start)
{
    // The work of the forcings in the last sweep is not part of the brackets' balance.
    Real work = forcing_terms_.empty() ? 0 : dt_ * sys_->pair(*grad_force_, G_[0]);
    // The brackets do no work, so with open boundaries that of the whole tendency is what the forcings and the flux through the faces do.
    if (sys_->variables().context().has_open_boundaries()) work = dt_ * sys_->pair(K_[0], G_[0]);
    if (tape_ && !forcing_terms_.empty()) sys_->record_work(dt_, *grad_force_, G_[0], *target_);
    closure_ = sys_->close_energy(start + work, x, target_.get());
}

void EnergyConserving::pack(const std::vector<State>& stages, declib::MultiForm& k) const
{
    const std::size_t m = stages.at(0).size();
    for (std::size_t i = 0; i < stages.size(); ++i)
        for (std::size_t c = 0; c < m; ++c)
            check_petsc(VecCopy(stages[i][c].global_vec(), k[i * m + c].global_vec()), "VecCopy");
}

void EnergyConserving::unpack(const declib::MultiForm& k, std::vector<State>& stages) const
{
    const std::size_t m = stages.at(0).size();
    for (std::size_t i = 0; i < stages.size(); ++i)
        for (std::size_t c = 0; c < m; ++c)
            check_petsc(VecCopy(k[i * m + c].global_vec(), stages[i][c].global_vec()), "VecCopy");
}

void EnergyConserving::stage_tendencies()
{
    const std::size_t s = basis_.size();
    const bool metric = !sys_->metric_brackets(terms_).empty();
    for (std::size_t i = 0; i < s; ++i) {
        clear(tape_, G_[i]);
        if (metric) clear(tape_, S_[i]);
    }
    // Averaged gradients g_i = sum_q W_qi grad H(u(tau_q)).
    for (std::size_t q = 0; q < quad_.nodes.size(); ++q) {
        assign(tape_, *u_, *x_);
        for (std::size_t j = 0; j < s; ++j) axpy(tape_, *u_, dt_ * U_[q][j], K_[j]);
        sys_->energy_gradient(*u_, *grad_);
        for (std::size_t i = 0; i < s; ++i) axpy(tape_, G_[i], W_[q][i], *grad_);
        if (metric) {
            sys_->entropy_gradient(*u_, *grad_);
            for (std::size_t i = 0; i < s; ++i) axpy(tape_, S_[i], W_[q][i], *grad_);
        }
    }
    // F_i = J(Y_i) g_i + M(Y_i; g_i) sigma_i, Y_i = u(c_i).
    for (std::size_t i = 0; i < s; ++i) {
        assign(tape_, *u_, *x_);
        for (std::size_t j = 0; j < s; ++j) axpy(tape_, *u_, dt_ * A_[i][j], K_[j]);
        sys_->update_inflow(t_ + basis_.nodes()[i] * dt_);
        sys_->rhs_frozen(*u_, G_[i], metric ? &S_[i] : nullptr, F_[i], terms_);
        if (!forcing_terms_.empty()) {
            sys_->rhs_terms(t_ + basis_.nodes()[i] * dt_, *u_, *grad_force_, forcing_terms_);
            axpy(tape_, F_[i], 1, *grad_force_);
        }
    }
}

void EnergyConserving::solve_picard()
{
    // K = Phi(K) from the initial guess in K_, ending with the last stage tendencies.
    pack(K_, *fp_x_);
    const auto r = solve_fixed_point();
    if (r.reason != SNES_CONVERGED_FNORM_ABS) {
        std::ostringstream msg;
        msg << "energy-conserving: the Picard iteration did not converge in " << opt_.max_iterations
            << " iterations (residual " << residual_ << "); reduce dt or use solver: newton";
        throw Error(msg.str());
    }
    for (std::size_t i = 0; i < K_.size(); ++i) VecCopy(F_[i].global_vec(), K_[i].global_vec());
}

void EnergyConserving::solve_sweeps()
{
    // K holds (x^k - x) / dt and starts from zero, so that the first sweep is evaluated at x with its own
    // gradient. The step ends with the output of a sweep, never with an extrapolated input: only outputs
    // carry the conservation and the bounds of the limited sweep.
    struct End {
        const MetriplecticSystem* sys;
        const State& x;
        const std::vector<bool>& terms;
        ~End() { sys->step_sweep(-1, 0, x, terms); }
    } end{sys_, *x_, terms_};
    if (opt_.anderson > 0 || !local_energy_) sys_->state_weights(*x_, *weight_);
    fp_x_->fill(0);
    const auto r = solve_fixed_point();
    assign(tape_, K_[0], tape_ ? F_[0] : *u_);
    if (opt_.sweeps == 0 && r.reason != SNES_CONVERGED_FNORM_ABS) unconverged_ += 1;
}

void EnergyConserving::scale_increment()
{
    // PETSc's increment along a is e sqrt(1 + |K|) / |a|, which round-off hides where K is large, as in SI units. This e makes
    // it a part 1e-8 of |K|, or of a hundredth of the state per step if K is smaller, near a state at rest. (PETSc's type ds,
    // relative to K . a, breaks down where that product is small and negative.)
    PetscBool given = PETSC_FALSE;
    check_petsc(PetscOptionsHasName(nullptr, "ec_", "-mat_mffd_err", &given), "PetscOptionsHasName");
    if (given) return;
    const Real k = kstack_->norm2(), size = std::max(k, 0.01 * x_->norm2() / std::abs(dt_));
    if (!(size > 0)) return;
    Mat jacobian = nullptr;
    check_petsc(SNESGetJacobian(solver_->snes(), &jacobian, nullptr, nullptr, nullptr), "SNESGetJacobian");
    check_petsc(MatMFFDSetFunctionError(jacobian, PETSC_SQRT_MACHINE_EPSILON * size / std::sqrt(1 + k)), "MatMFFDSetFunctionError");
}

void EnergyConserving::solve_newton()
{
    pack(K_, *kstack_);
    scale_increment();
    callback_error_.clear();
    declib::NonlinearSolveResult r;
    PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
    try {
        r = solver_->solve(*kstack_);
    } catch (const std::exception& e) {
        PetscPopErrorHandler();
        throw Error("energy-conserving: " + (callback_error_.empty() ? std::string(e.what()) : callback_error_));
    }
    PetscPopErrorHandler();
    iterations_ = static_cast<int>(r.iterations);
    residual_ = r.residual_norm;
    if (!r.converged) {
        std::ostringstream msg;
        msg << "energy-conserving: Newton did not converge (" << SNESConvergedReasons[r.reason] << ", residual "
            << r.residual_norm << "); reduce dt or adjust the ec_ solver options";
        throw Error(msg.str());
    }
    unpack(*kstack_, K_);
}

void EnergyConserving::step(const System& system, State& x, Real t, Real dt)
{
    const auto target = metriplectic_target(system);
    const auto* sys = target.system;
    if (!sys) throw Error("energy-conserving needs a metriplectic model");
    terms_ = target.terms;
    setup(*sys, x);
    x_ = &x;
    dt_ = dt;
    t_ = t;
    // Forcing terms advanced with the stages: those of this (sub)system, without the brackets.
    forcing_terms_.clear();
    if (opt_.forcings && sys->has_forcings()) {
        forcing_terms_ = sys->forcings_outside_stage(terms_); // the others are part of the sweep
        if (std::none_of(forcing_terms_.begin(), forcing_terms_.end(), [](bool b) { return b; })) forcing_terms_.clear();
        if (!grad_force_) grad_force_ = std::make_unique<State>(x.space_ptr()->zeros());
    }
    const std::size_t s = basis_.size();
    if (opt_.solver == "sweeps") {
        const bool close = !local_energy_ && opt_.close_energy;
        if (tape_ && local_energy_) throw Error("energy-conserving cannot record steps that restore the energy of every cell");
        const Recording recording(system, tape_);
        const Real start = close ? sys->energy(x) : 0;
        if (tape_ && close) {
            if (!target_) target_ = std::make_unique<declib::Form>(sys->make_number());
            sys->record_energy(x, *target_);
        }
        const Real unconverged = unconverged_;
        solve_sweeps();
        axpy(tape_, x, dt, K_[0]);
        closure_ = 0;
        if (close && (opt_.sweeps > 0 || !exact_quadrature_ || unconverged_ > unconverged)) close_energy(x, start);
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
    block.expect_keys({"stages", "nodes", "quadrature_points", "solver", "sweeps", "anderson", "close_energy", "rtol", "atol",
                       "max_iterations", "forcings"});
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
        if (block.has("close_energy")) {
            const auto close = block.get<std::string>("close_energy");
            if (close == "none") o.close_energy = false;
            else if (close != "velocity") throw ConfigError(block.child("close_energy").path(), "must be velocity or none");
        }
    } else if (block.has("sweeps")) {
        throw ConfigError(block.child("sweeps").path(), "is a key of solver: sweeps");
    } else if (block.has("anderson")) {
        throw ConfigError(block.child("anderson").path(), "is a key of solver: sweeps");
    } else if (block.has("close_energy")) {
        throw ConfigError(block.child("close_energy").path(), "is a key of solver: sweeps");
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
        "quadrature_points, solver, sweeps, anderson, close_energy, rtol, atol, max_iterations, forcings");
}

} // namespace gemina
