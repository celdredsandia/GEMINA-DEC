// The face means of cell values as a stencil: the definition by DecLib++'s centered interior product, the
// transpose and the matrix, on rectilinear and mapped grids with and without walls, on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include <petscmat.h>
#include <petscvec.h>
#include <declib/declib.hpp>

#include "gemina/core/config.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/discrete/face_mean.hpp"

namespace {

using gemina::Config;
using gemina::Real;

// Values that vary with the global index.
declib::Form pattern(const declib::SpacePtr& space, Real shift)
{
    declib::Form f = space->zeros();
    PetscInt lo = 0, hi = 0;
    VecGetOwnershipRange(f.global_vec(), &lo, &hi);
    for (PetscInt i = lo; i < hi; ++i)
        VecSetValue(f.global_vec(), i, std::sin(0.7 * static_cast<Real>(i) + shift) + 1.3, INSERT_VALUES);
    VecAssemblyBegin(f.global_vec());
    VecAssemblyEnd(f.global_vec());
    return f;
}

Real difference(Vec a, Vec b)
{
    Vec d = nullptr;
    VecDuplicate(a, &d);
    VecWAXPY(d, -1, a, b);
    PetscReal n = 0;
    VecNorm(d, NORM_INFINITY, &n);
    VecDestroy(&d);
    return n;
}

// The twisted n-forms (one value per cell) and the range of the interior product on them (one per face).
struct Spaces {
    declib::SpacePtr C, F;
    std::shared_ptr<const declib::InteriorProduct> ip;

    explicit Spaces(const declib::DiscreteManifold& M)
        : C(M.space({M.dimension(), declib::Orientation::Twisted})),
          ip(declib::InteriorProduct::create(
              M.space({0, declib::Orientation::Straight, declib::Bundle::tangent(M.dimension())}), C,
              declib::ExtrusionScheme::centered()))
    {
        F = ip->range();
    }
};

const char* const kMeshes[] = {
    "dim: 1\ncells: [16]\nlengths: [2.0]\nperiodic: true\n",
    "dim: 1\ncells: [16]\nlengths: [2.0]\nperiodic: false\nboundaries: {default: slip-wall}\n",
    "dim: 2\ncells: [8, 7]\nlengths: [1.0, 3.0]\nperiodic: [true, false]\nboundaries: {default: slip-wall}\n",
    "dim: 3\ncells: [6, 6, 6]\nlengths: [1.0, 2.0, 1.5]\nperiodic: [false, true, true]\nboundaries: {default: slip-wall}\n",
    "dim: 2\ncells: [8, 9]\nperiodic: false\ngeometry: {type: annulus, radii: [0.5, 1.5], angles: [0, 90]}\n"
    "boundaries: {default: slip-wall}\n"};

} // namespace

TEST(FaceMean, IsTheCenteredFluxOverThatOfTheCellVolumes)
{
    // On the rectilinear reference grid the unit field crosses every face: i_(1, ..., 1) (|c| phi) is |f| times the
    // centered face value of phi. The mean reads values only, so the mapped grid has the same.
    for (const char* mesh : kMeshes) {
        SCOPED_TRACE(mesh);
        const auto ctx = gemina::DecContext::create(PETSC_COMM_WORLD, Config::load_string(mesh));
        const Spaces run(ctx->manifold()), ref(ctx->reference_manifold());
        const auto mean = gemina::face_mean_operator(run.C, run.F);
        const declib::Form phi = pattern(run.C, 0.4);
        const declib::Form y = (*mean)(phi);

        declib::Form one = ref.ip->left()->zeros(), volumes = ref.C->zeros(), density = ref.C->zeros();
        one.fill(1);
        volumes.fill(0.25);
        VecCopy(phi.global_vec(), density.global_vec());
        density.scale(0.25);
        const auto flux = ref.ip->fix_left(one);
        declib::Form expected = (*flux)(density);
        VecPointwiseDivide(expected.global_vec(), expected.global_vec(), (*flux)(volumes).global_vec());
        EXPECT_LT(difference(y.global_vec(), expected.global_vec()), 1e-13);

        EXPECT_LT(declib::check_adjoint(*mean, phi, pattern(run.F, 0.9)), 1e-13);
        Mat A = mean->assemble(MATAIJ);
        declib::Form z = run.F->zeros();
        MatMult(A, phi.global_vec(), z.global_vec());
        MatDestroy(&A);
        EXPECT_LT(difference(y.global_vec(), z.global_vec()), 1e-13);
    }
}

TEST(FaceMean, FusesWithTheOperatorsAroundIt)
{
    for (const char* mesh : kMeshes) {
        SCOPED_TRACE(mesh);
        const auto ctx = gemina::DecContext::create(PETSC_COMM_WORLD, Config::load_string(mesh));
        const Spaces run(ctx->manifold());
        const auto mean = gemina::face_mean_operator(run.C, run.F);
        const declib::Expr x = declib::Expr::argument(run.C, "x");
        const declib::Expr f = (*mean)(x);
        const auto G = declib::ComposedOperator::create((*declib::transpose(mean))(declib::valuewise::multiply(f, f)), {x});
        const declib::Form phi = pattern(run.C, 0.4);
        declib::Form squares = (*mean)(phi), expected = run.C->zeros();
        VecPointwiseMult(squares.global_vec(), squares.global_vec(), squares.global_vec());
        mean->apply_transpose(squares, expected);
        const declib::Form y = (*G)(phi);
        EXPECT_LT(difference(y.global_vec(), expected.global_vec()), 1e-12);
        EXPECT_EQ(G->explain().find("node by node ("), std::string::npos) << G->explain();
    }
}
