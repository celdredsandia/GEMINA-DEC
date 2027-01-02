#include "gemina/functionals/heat_step.hpp"

#include <cmath>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/auxiliary_space.hpp"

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

HeatStep::HeatStep(const MaxwellHamiltonian& H, Law law, Real C, const declib::OpPtr& mass, const declib::OpPtr& low, declib::SpacePtr vertices)
    : H_(&H), law_(law), C_(C), space_(std::move(vertices)), capacity_(in_layout(H.heat_capacities(), space_))
{
    const declib::OpPtr d = declib::ExteriorDerivative::create(space_), dT = declib::transpose(d);
    A_ = dT * mass * d;
    low_ = dT * low * d;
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
    for (int i = 0; i < 30; ++i) {
        declib::Form F = R - vw::multiply(capacity_, T);
        F.axpy(-tau, (*A_)(potential(T)));
        if (F.norm2() <= 1e-13 * size) return;
        // (c |V| / phi' + tau A) y = F, symmetric, with y = phi' dT.
        const declib::Form k = conductivity(T);
        const declib::OpPtr D = declib::diagonal(vw::divide(capacity_, k));
        for (bool fresh = false;;) {
            if (!near_ || tau != tau_) {
                near_ = auxiliary_space_inverse(D + tau * low_, "heat_step_space_", D);
                tau_ = tau;
                usual_ = 0;
                fresh = true;
            }
            const auto problem = declib::LinearProblem::create(D + tau * A_, space_->zeros());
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

declib::Form HeatStep::gain(const declib::Form& s, const declib::Form& q, Real h)
{
    const Real gamma = 1 - 1 / std::sqrt(2.0);
    declib::Form T = in_layout(H_->temperatures(s), space_);
    const declib::Form heat = in_layout(q, space_), u = vw::multiply(capacity_, T);
    // K = q - h A phi(T) in each stage.
    const auto rate = [&](const declib::Form& Ti) {
        declib::Form k = heat.copy();
        k.axpy(-h, (*A_)(potential(Ti)));
        return k;
    };
    stage(u + gamma * heat, gamma * h, T);
    const declib::Form k1 = rate(T);
    stage(u + (1 - gamma) * k1 + gamma * heat, gamma * h, T);
    return in_layout((1 - gamma) * k1 + gamma * rate(T), s.space_ptr());
}

} // namespace gemina
