// GoogleTest main for MPI: PETSc is initialised once, only rank 0 prints, and the
// exit code is the logical OR over ranks so that a failure anywhere fails the test.
#include <gtest/gtest.h>
#include <mpi.h>
#include <petscsys.h>

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    PetscCall(PetscInitialize(&argc, &argv, nullptr, nullptr));

    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (rank != 0) {
        auto& listeners = ::testing::UnitTest::GetInstance()->listeners();
        delete listeners.Release(listeners.default_result_printer());
    }

    int local = RUN_ALL_TESTS();
    int global = 0;
    MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MAX, PETSC_COMM_WORLD);

    PetscCall(PetscFinalize());
    return global;
}
