#include "solver_cost.hpp"

#include <string>

#include <declib/operators/multi_operator.hpp>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr, const char* what)
{
    if (ierr) throw Error(std::string("solver cost: PETSc error in ") + what);
}

} // namespace

double stored_nonzeros(Mat A)
{
    if (!A) return 0;
    PetscBool nest = PETSC_FALSE, info = PETSC_FALSE;
    check(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(A), MATNEST, &nest), "PetscObjectTypeCompare");
    if (nest) {
        PetscInt rows = 0, columns = 0;
        Mat** blocks = nullptr;
        check(MatNestGetSubMats(A, &rows, &columns, &blocks), "MatNestGetSubMats");
        double sum = 0;
        for (PetscInt i = 0; i < rows; ++i)
            for (PetscInt j = 0; j < columns; ++j) sum += stored_nonzeros(blocks[i][j]);
        return sum;
    }
    check(MatHasOperation(A, MATOP_GETINFO, &info), "MatHasOperation");
    if (!info) return 0;
    MatInfo i;
    check(MatGetInfo(A, MAT_GLOBAL_SUM, &i), "MatGetInfo");
    return i.nz_used;
}

double assembled_nonzeros(const declib::OpPtr& A)
{
    const bool nest = dynamic_cast<const declib::MultiOperator*>(A.get()) != nullptr;
    Mat m = A->assemble(nest ? MATNEST : MATAIJ);
    const double n = stored_nonzeros(m);
    check(MatDestroy(&m), "MatDestroy");
    return n;
}

std::vector<double> block_iterations(KSP ksp)
{
    PC pc = nullptr;
    PetscBool split = PETSC_FALSE;
    check(KSPGetPC(ksp, &pc), "KSPGetPC");
    check(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc), PCFIELDSPLIT, &split), "PetscObjectTypeCompare");
    if (!split) {
        // The blocks of set_auxiliary_space_preconditioner().
        std::vector<double> out;
        for (PetscObject block = nullptr;; block = nullptr) {
            check(PetscObjectQuery(reinterpret_cast<PetscObject>(pc), ("gemina_block_" + std::to_string(out.size())).c_str(), &block),
                  "PetscObjectQuery");
            if (!block) return out;
            PetscInt its = 0;
            check(KSPGetTotalIterations(reinterpret_cast<KSP>(block), &its), "KSPGetTotalIterations");
            out.push_back(static_cast<double>(its));
        }
    }
    PetscInt n = 0;
    KSP* blocks = nullptr;
    check(PCFieldSplitGetSubKSP(pc, &n, &blocks), "PCFieldSplitGetSubKSP");
    std::vector<double> out;
    for (PetscInt i = 0; i < n; ++i) {
        PetscInt its = 0;
        check(KSPGetTotalIterations(blocks[i], &its), "KSPGetTotalIterations");
        out.push_back(static_cast<double>(its));
    }
    check(PetscFree(blocks), "PetscFree");
    return out;
}

} // namespace gemina
