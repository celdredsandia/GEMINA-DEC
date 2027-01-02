#include "gemina/functionals/heat_step.hpp"

#include <cmath>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/auxiliary_space.hpp"
#include "gemina/functionals/heat_walls.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

/// The values of @p x as a form of @p space, which shares its layout.
declib::Form in_layout(const declib::Form& x, const declib::SpacePtr& space)
{
    declib::Form y = space->zeros();
    if (VecCopy(x.global_vec(), y.global_vec())) throw Error("heat step: PETSc error");
    return y;
}

Real smallest(const declib::Form& x)
{
    PetscReal v = 0;
    if (VecMin(x.global_vec(), nullptr, &v)) throw Error("heat step: PETSc error");
    return v;
}

} // namespace

HeatStep::HeatStep(const MaxwellHamiltonian& H, Law law, Real C, const declib::OpPtr& mass, const declib::OpPtr& low, declib::SpacePtr vertices,
                   const HeatWalls* walls)
    : H_(&H), law_(law), C_(C), space_(std::move(vertices)), capacity_(in_layout(H.heat_capacities(), space_)), walls_(walls)
{
    const declib::OpPtr d = declib::ExteriorDerivative::create(space_), dT = declib::transpose(d);
    A_ = dT * mass * d;
    low_ = dT * low * d;
    if (walls_ && walls_->fixed()) {
        free_ = declib::diagonal(walls_->free().copy());
        held_ = declib::identity(space_) - free_;
    }
}

declib::Form HeatStep::potential(const declib::Form& T) const
{
    if (law_ == Law::Linear) return 0.5 * C_ * vw::multiply(T, T);
    if (law_ == Law::InverseSquare) return vw::divide(-C_, T);
    return C_ * T;
}

declib::Form HeatStep::conductivity(const declib::Form& T) const
{
    if (law_ == Law::Linear) return C_ * T;
    if (law_ == Law::InverseSquare) return vw::divide(C_, vw::multiply(T, T));
    declib::Form k = T.copy();
    k.fill(C_);
    return k;
}

void HeatStep::stage(const declib::Form& R, Real tau, declib::Form& T)
{
    const Real size = R.norm2();
    // The heat to a wall, tau b T, joins that of the vertex; where a wall holds T there is no equation.
    const declib::Form capacity = walls_ ? capacity_ + tau * walls_->exchange() : capacity_.copy();
    const auto apart = [this](const declib::OpPtr& A, const declib::OpPtr& D) { return free_ ? free_ * A * free_ + held_ * D : A; };
    for (int i = 0; i < 30; ++i) {
        declib::Form F = R - vw::multiply(capacity, T);
        F.axpy(-tau, (*A_)(potential(T)));
        if (free_) F = (*free_)(F);
        if (F.norm2() <= 1e-13 * size) return;
        // ((c |V| + tau b) / phi' + tau A) y = F, symmetric, with y = phi' dT.
        const declib::Form k = conductivity(T);
        const declib::OpPtr D = declib::diagonal(vw::divide(capacity, k));
        for (bool fresh = false;;) {
            if (!near_ || tau != tau_) {
                near_ = auxiliary_space_inverse(apart(D + tau * low_, D), "heat_step_space_", D);
                tau_ = tau;
                usual_ = 0;
                fresh = true;
            }
            const auto problem = declib::LinearProblem::create(apart(D + tau * A_, D), space_->zeros());
            problem->set_approximate_inverse(near_);
            declib::LinearSolver krylov(PetscObjectComm(reinterpret_cast<PetscObject>(F.global_vec())), declib::LinearSolverOptions{
                                            .prefix = "heat_step_", .rtol = 1e-10, .atol = 1e-50, .max_it = 1000, .matrix_free = true,
                                            .throw_on_divergence = false, .initial_guess_nonzero = false, .essential_conditions = false,
                                            .mat_type = {}, .pc_type = {}, .ksp_type = KSPCG, .field_splits = {}});
            krylov.set_problem(problem);
            declib::Form y = space_->zeros();
            const declib::SolveResult r = krylov.solve(F, y);
            if (fresh && usual_ == 0) usual_ = r.iterations;
            if (!r.converged && !fresh) { // the temperatures have moved away from those of the preconditioner
                near_ = nullptr;
                continue;
            }
            if (!r.converged) throw Error("heat step: the linear solve did not converge (KSP " + std::string(KSPConvergedReasons[r.reason]) + ")");
            if (r.iterations > 2 * usual_ + 5) near_ = nullptr;
            const declib::Form step = vw::divide(y, k);
            // Keep T positive: phi is defined there.
            Real part = 1;
            if (law_ != Law::Fourier)
                while (!(smallest(T + part * step) > 0) && part > 1e-6) part /= 2;
            T.axpy(part, step);
            break;
        }
    }
    throw Error("heat step: Newton's method did not converge; use a smaller step");
}

declib::Form HeatStep::gain(const declib::Form& s, const declib::Form& q, Real h, declib::Form* through)
{
    const Real gamma = 1 - 1 / std::sqrt(2.0);
    declib::Form T = in_layout(H_->temperatures(s), space_);
    const declib::Form u = vw::multiply(capacity_, T);
    declib::Form heat = in_layout(q, space_);
    if (walls_) heat.axpy(h, walls_->load());
    // K = q - h A phi(T) and the heat through the walls, in each stage.
    const auto rate = [&](const declib::Form& Ti, Real weight) {
        declib::Form k = heat.copy();
        k.axpy(-h, (*A_)(potential(Ti)));
        if (!walls_) return k;
        declib::Form in = h * walls_->load();
        const declib::Form out = vw::multiply(walls_->exchange(), Ti);
        k.axpy(-h, out);
        in.axpy(-h, out);
        if (free_) {
            in.axpy(-1, (*held_)(k));
            k = (*free_)(k);
        }
        if (through) through->axpy(weight, in_layout(in, through->space_ptr()));
        return k;
    };
    if (through) through->fill(0);
    stage(u + gamma * heat, gamma * h, T);
    const declib::Form k1 = rate(T, 1 - gamma);
    stage(u + (1 - gamma) * k1 + gamma * heat, gamma * h, T);
    return in_layout((1 - gamma) * k1 + gamma * rate(T, gamma), s.space_ptr());
}

} // namespace gemina
