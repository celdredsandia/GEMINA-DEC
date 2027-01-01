#include "gemina/discrete/form_values.hpp"

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

std::vector<Real> local_values(const declib::Form& f)
{
    PetscInt n = 0, N = 0;
    Vec v = nullptr;
    const auto check = [](PetscErrorCode e) {
        if (e != PETSC_SUCCESS) throw Error("local_values: PETSc error");
    };
    check(VecGetLocalSize(f.global_vec(), &n));
    check(VecGetSize(f.global_vec(), &N));
    std::vector<Scalar> values(static_cast<std::size_t>(n));
    check(VecCreateMPIWithArray(PetscObjectComm(reinterpret_cast<PetscObject>(f.global_vec())), 1, n, N, values.data(), &v));
    const PetscErrorCode copied = VecCopy(f.global_vec(), v);
    check(VecDestroy(&v));
    check(copied);
    std::vector<Real> out;
    out.reserve(values.size());
    for (const Scalar s : values) out.push_back(PetscRealPart(s));
    return out;
}

} // namespace gemina
