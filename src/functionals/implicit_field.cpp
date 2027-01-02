#include "gemina/functionals/implicit_field.hpp"

#include <petscksp.h>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/auxiliary_space.hpp"

namespace gemina {

ImplicitField::Maps::Maps(const MaxwellHamiltonian& H) : flux(H.electric_star()->domain()), edges(H.electric_star()->range())
{
    declib::Form signs = flux->zeros();
    Vec s = declib::TopologicalPairing::signs(*flux);
    PetscCallAbort(PETSC_COMM_WORLD, VecCopy(s, signs.global_vec()));
    PetscCallAbort(PETSC_COMM_WORLD, VecDestroy(&s));
    const declib::OpPtr sign = declib::diagonal(std::move(signs)), same = declib::layout_identity(edges, flux);
    to_edges = declib::layout_identity(flux, edges) * sign;
    to_flux = sign * same;
    curl = declib::ExteriorDerivative::create(edges);
    if (H.flux_mask()) keep = declib::layout_identity(flux, edges) * H.flux_mask() * same;
}

declib::OpPtr ImplicitField::Maps::curl_curl(const declib::OpPtr& star) const
{
    return to_edges * declib::OpPtr(declib::ExteriorDerivative::create(star->range())) * star * curl;
}

ImplicitField::ImplicitField(const MaxwellHamiltonian& H, const MaxwellHamiltonian::EdgeMass& mass, const Part& rest, const std::string& prefix)
    : maps_(H)
{
    const auto& [flux, edges, to_edges, to_flux, curl, keep] = maps_;
    // The edges off and on the walls are kept apart.
    const auto apart = [&](const declib::OpPtr& A) {
        if (!keep) return A;
        const declib::OpPtr walls = declib::identity(edges) - keep;
        return keep * A * keep + walls * mass.low * walls;
    };
    const declib::OpPtr near = auxiliary_space_inverse(apart(rest.low ? mass.low + rest.low : mass.low), prefix + "space_", mass.low);
    const declib::OpPtr more = rest.skew ? rest.op ? rest.op + rest.skew : rest.skew : rest.op;
    if (rest.skew)
        transposed_ = [&H, mass, rest, prefix] { return std::make_unique<ImplicitField>(H, mass, Part{rest.op, rest.low, -1.0 * rest.skew}, prefix); };
    declib::LinearProblemPtr problem;
    if (mass.mass) {
        problem = declib::LinearProblem::create(apart(mass.mass + more), edges->zeros());
        problem->set_approximate_inverse(near);
    } else {
        inverse_ = keep ? keep * mass.inverse * H.flux_mask() : mass.inverse;
        const declib::OpPtr Q = to_flux * (keep ? keep * more : more);
        problem = declib::LinearProblem::create(declib::identity(flux) + Q * inverse_, flux->zeros());
        problem->set_approximate_inverse(to_flux * apart(mass.low) * near * to_edges);
    }
    const MPI_Comm comm = PetscObjectComm(reinterpret_cast<PetscObject>(edges->zeros().global_vec()));
    krylov_ = std::make_unique<declib::LinearSolver>(comm, declib::LinearSolverOptions{
                                                               .prefix = prefix,
                                                               .rtol = 1e-12,
                                                               .atol = 1e-50,
                                                               .max_it = 1000,
                                                               .matrix_free = true,
                                                               .throw_on_divergence = false,
                                                               .initial_guess_nonzero = false,
                                                               .essential_conditions = false,
                                                               .mat_type = {},
                                                               .pc_type = {},
                                                               .ksp_type = mass.mass && !rest.skew ? KSPCG : KSPGMRES,
                                                               .field_splits = {},
                                                           });
    krylov_->set_problem(problem);
    // The skew part takes some tens of iterations, which must not start anew.
    if (rest.skew) PetscCallAbort(comm, KSPGMRESSetRestart(krylov_->ksp(), 200));
}

declib::SolveResult ImplicitField::solve(const declib::Form& r, declib::Form& E) const
{
    declib::Form load = (*maps_.to_edges)(r);
    if (maps_.keep) load = (*maps_.keep)(load);
    if (!inverse_) return krylov_->solve(load, E);
    declib::Form D = maps_.flux->zeros();
    const declib::SolveResult result = krylov_->solve((*maps_.to_flux)(load), D);
    inverse_->apply(D, E);
    return result;
}

void ImplicitField::apply(const declib::Form& r, declib::Form& E) const
{
    const declib::SolveResult result = solve(r, E);
    if (!result.converged)
        throw Error("maxwell: the solve for E in an implicit step did not converge (KSP " + std::string(KSPConvergedReasons[result.reason]) + ")");
}

void ImplicitField::apply_transpose(const declib::Form& y, declib::Form& x) const
{
    // The operator is A^-1 T with T the map to the edges, orthogonal, and A symmetric but for the skew part.
    if (transposed_ && !mirror_) mirror_ = transposed_();
    declib::Form E = maps_.edges->zeros();
    (mirror_ ? *mirror_ : *this).apply((*maps_.to_flux)(y), E);
    maps_.to_edges->apply_transpose(E, x);
}

Mat ImplicitField::assemble(MatType) const { throw Error("implicit field: a solve has no sparse matrix"); }

} // namespace gemina
