#include "gemina/discrete/form_values.hpp"

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

std::vector<Real> local_values(const declib::Form& f)
{
    PetscInt n = 0;
    const PetscScalar* a = nullptr;
    if (VecGetLocalSize(f.global_vec(), &n) || VecGetArrayRead(f.global_vec(), &a))
        throw Error("local_values: PETSc error");
    std::vector<Real> out(static_cast<std::size_t>(n));
    for (PetscInt i = 0; i < n; ++i) out[static_cast<std::size_t>(i)] = PetscRealPart(a[i]);
    VecRestoreArrayRead(f.global_vec(), &a);
    return out;
}

} // namespace gemina
