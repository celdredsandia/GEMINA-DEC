// Point nodes: per-entry kernels as graph nodes with exact first and second derivatives (forward
// differentiation with Dual and HyperDual numbers), on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <memory>
#include <string>
#include <vector>

#include <petscmat.h>
#include <petscvec.h>
#include <declib/declib.hpp>

#include "gemina/core/dual.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/discrete/form_values.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/point_nodes.hpp"

namespace {

using gemina::PointLayout;
using gemina::Real;

std::shared_ptr<const declib::DiscreteManifold> square(PetscInt N)
{
    const std::string n = std::to_string(N);
    auto ctx = gemina::DecContext::create(
        PETSC_COMM_WORLD,
        gemina::Config::load_string("dim: 2\ncells: [" + n + ", " + n + "]\nlengths: [1.0, 1.0]\nperiodic: true\n"));
    return ctx->manifold_ptr();
}

// Values in [lo, hi], from a seed per call and rank.
void fill(declib::Form& f, unsigned long seed, Real lo, Real hi)
{
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    PetscRandom r;
    PetscRandomCreate(PETSC_COMM_WORLD, &r);
    PetscRandomSetInterval(r, lo, hi);
    PetscRandomSetSeed(r, 977UL * seed + 104729UL * static_cast<unsigned long>(rank));
    PetscRandomSeed(r);
    VecSetRandom(f.global_vec(), r);
    PetscRandomDestroy(&r);
}

void fill(declib::MultiForm& x, unsigned long seed, Real lo, Real hi)
{
    for (std::size_t i = 0; i < x.size(); ++i) fill(x[i], seed + 13 * i, lo, hi);
}

// A 0-form a (one value per vertex) and a 1-form b (two edges per vertex) to a 0-form and a 1-form:
// nonlinear in every pair, with a branch on a value.
struct Kernel {
    template <class S>
    void operator()(const S* in, S* out) const
    {
        using std::exp, std::log, std::sqrt;
        using gemina::exp, gemina::log, gemina::sqrt;
        const S& a = in[0];
        const S& b0 = in[1];
        const S& b1 = in[2];
        out[0] = a * exp(b0 * b1) + a * a / (1.0 + b1 * b1);
        if (gemina::value(a) > 0)
            out[1] = log(2.0 + a * a) * b0;
        else
            out[1] = sqrt(1.0 + b0 * b0) * b1 - a;
        out[2] = sqrt(1.0 + b1 * b1) * a * b0;
    }
};

struct PointNodes : ::testing::Test {
    std::shared_ptr<const declib::DiscreteManifold> M = square(8);
    declib::SpacePtr V0 = M->space(0, declib::Orientation::Straight);
    declib::SpacePtr V1 = M->space(1, declib::Orientation::Straight);
    declib::Expr a = declib::Expr::argument(V0, "a"), b = declib::Expr::argument(V1, "b");

    std::vector<declib::Expr> nodes(gemina::PointJacobians j = gemina::PointJacobians::Cached) const
    {
        return gemina::point_nodes("test kernel", {a, b}, PointLayout{{1, 2}, {V0, V1}, {1, 2}, j}, Kernel{});
    }
};

TEST_F(PointNodes, ValuesAreTheKernelsAtEveryEntry)
{
    const auto G = declib::ComposedOperator::create(nodes(), {a, b}, "point");
    declib::MultiForm x(G->domains()), y(G->ranges());
    fill(x, 1, -1, 1);
    G->apply(x, y);
    const Real *pa, *pb, *py0, *py1;
    VecGetArrayRead(x[0].global_vec(), &pa);
    VecGetArrayRead(x[1].global_vec(), &pb);
    VecGetArrayRead(y[0].global_vec(), &py0);
    VecGetArrayRead(y[1].global_vec(), &py1);
    PetscInt n = 0;
    VecGetLocalSize(x[0].global_vec(), &n);
    Real err = 0;
    for (PetscInt i = 0; i < n; ++i) {
        const Real in[3] = {pa[i], pb[2 * i], pb[2 * i + 1]};
        Real out[3];
        Kernel{}(in, out);
        err = std::max({err, std::abs(out[0] - py0[i]), std::abs(out[1] - py1[2 * i]),
                        std::abs(out[2] - py1[2 * i + 1])});
    }
    VecRestoreArrayRead(x[0].global_vec(), &pa);
    VecRestoreArrayRead(x[1].global_vec(), &pb);
    VecRestoreArrayRead(y[0].global_vec(), &py0);
    VecRestoreArrayRead(y[1].global_vec(), &py1);
    EXPECT_EQ(err, 0.0);

    // A change of an input in place is seen on the next application.
    VecScale(x[1].global_vec(), 0.5);
    declib::MultiForm z(G->ranges());
    G->apply(x, z);
    z.axpy(-1, y);
    EXPECT_GT(z.norm2(), 1e-3);
}

TEST_F(PointNodes, DerivativesAreExact)
{
    for (auto mode : {gemina::PointJacobians::Cached, gemina::PointJacobians::OnTheFly}) {
        SCOPED_TRACE(mode == gemina::PointJacobians::Cached ? "cached" : "on the fly");
        const auto G = declib::ComposedOperator::create(nodes(mode), {a, b}, "point");
        EXPECT_EQ(G->derivative_quality(1), declib::DerivativeQuality::Exact);
        EXPECT_EQ(G->derivative_quality(2), declib::DerivativeQuality::Exact);
        declib::MultiForm x(G->domains()), v(G->domains()), u(G->domains()), w(G->ranges());
        fill(x, 2, -1, 1);
        fill(v, 3, -1, 1);
        fill(u, 4, -1, 1);
        fill(w, 5, -1, 1);
        // Keep a away from the branch at 0 along the Taylor steps.
        VecShift(x[0].global_vec(), 2.0);

        declib::MultiForm g0(G->ranges()), gh(G->ranges()), jv(G->ranges());
        G->apply(x, g0);
        G->apply_jacobian(x, v, jv);
        std::vector<Real> r;
        for (Real h = 1e-2; r.size() < 8; h /= 2) {
            declib::MultiForm xh = x.copy();
            xh.axpy(h, v);
            G->apply(xh, gh);
            gh.axpy(-1, g0);
            gh.axpy(-h, jv);
            r.push_back(gh.norm2());
        }
        for (std::size_t i = 1; i < r.size(); ++i) EXPECT_NEAR(r[i - 1] / r[i], 4.0, 0.3) << "halving " << i;
        EXPECT_LT(declib::check_adjoint(*G, x, v, w), 1e-13);
        const auto s = declib::check_second_derivative(*G, x, v, u, w, 1e-2, 8);
        for (std::size_t i = 1; i < s.remainders.size(); ++i)
            EXPECT_NEAR(s.remainders[i - 1] / s.remainders[i], 4.0, 0.3) << "second, halving " << i;
        EXPECT_LT(s.symmetry, 1e-12);

        // The other branch (a < 0) has its own exact derivatives.
        VecShift(x[0].global_vec(), -4.0);
        const auto t = declib::check_second_derivative(*G, x, v, u, w, 1e-2, 8);
        for (std::size_t i = 1; i < t.remainders.size(); ++i)
            EXPECT_NEAR(t.remainders[i - 1] / t.remainders[i], 4.0, 0.3) << "other branch, halving " << i;
        EXPECT_LT(t.symmetry, 1e-12);
    }
}

TEST_F(PointNodes, CachedAndOnTheFlyJacobiansAgree)
{
    // Both apply the same exact derivative; a Jacobian taken at one point keeps it after the inputs move.
    const auto C = declib::ComposedOperator::create(nodes(gemina::PointJacobians::Cached), {a, b}, "cached");
    const auto F = declib::ComposedOperator::create(nodes(gemina::PointJacobians::OnTheFly), {a, b}, "fly");
    declib::MultiForm x(C->domains()), v(C->domains()), w(C->ranges());
    fill(x, 6, -1, 1);
    fill(v, 7, -1, 1);
    fill(w, 8, -1, 1);
    declib::MultiForm yc(C->ranges()), yf(C->ranges()), zc(C->domains()), zf(C->domains());
    C->apply_jacobian(x, v, yc);
    F->apply_jacobian(x, v, yf);
    C->apply_jacobian_transpose(x, w, zc);
    F->apply_jacobian_transpose(x, w, zf);
    yf.axpy(-1, yc);
    zf.axpy(-1, zc);
    EXPECT_LT(yf.norm2(), 1e-14 * yc.norm2());
    EXPECT_LT(zf.norm2(), 1e-14 * zc.norm2());

    for (const auto& G : {C, F}) {
        const auto J = G->jacobian(x);
        declib::MultiForm y0(G->ranges()), y1(G->ranges());
        J->apply(v, y0);
        declib::MultiForm moved = x.copy();
        VecScale(moved[0].global_vec(), 0.5);
        declib::MultiForm out(G->ranges());
        G->apply(moved, out);
        J->apply(v, y1);
        y1.axpy(-1, y0);
        EXPECT_EQ(y1.norm2(), 0.0) << G->name();
    }
}

TEST_F(PointNodes, BranchingKernelsArePiecewise)
{
    // A kernel marked piecewise: the graph reports piecewise derivatives, refuses exact ones, and its
    // piecewise and approximate Jacobians are the derivative of the active branch.
    for (auto mode : {gemina::PointJacobians::Cached, gemina::PointJacobians::OnTheFly}) {
        SCOPED_TRACE(mode == gemina::PointJacobians::Cached ? "cached" : "on the fly");
        PointLayout layout{{1, 2}, {V0, V1}, {1, 2}, mode};
        layout.piecewise = true;
        const auto G =
            declib::ComposedOperator::create(gemina::point_nodes("branches", {a, b}, layout, Kernel{}), {a, b}, "pw");
        const auto E = declib::ComposedOperator::create(nodes(mode), {a, b}, "exact");
        EXPECT_EQ(G->derivative_quality(1), declib::DerivativeQuality::Piecewise);
        EXPECT_EQ(G->derivative_quality(2), declib::DerivativeQuality::Piecewise);
        declib::MultiForm x(G->domains()), v(G->domains());
        fill(x, 9, -1, 1);
        fill(v, 10, -1, 1);
        EXPECT_ANY_THROW((void)G->jacobian(x, declib::Linearization::Exact));
        declib::MultiForm ye(G->ranges()), yp(G->ranges()), ya(G->ranges());
        E->apply_jacobian(x, v, ye);
        G->apply_jacobian(x, v, yp, declib::Linearization::Piecewise);
        G->apply_jacobian(x, v, ya, declib::Linearization::Approximate);
        yp.axpy(-1, ye);
        ya.axpy(-1, ye);
        EXPECT_LT(yp.norm2(), 1e-14 * ye.norm2());
        EXPECT_LT(ya.norm2(), 1e-14 * ye.norm2());
    }
}

TEST_F(PointNodes, AssembledJacobiansApplyLikeTheMatrixFreeOnes)
{
    for (auto mode : {gemina::PointJacobians::Cached, gemina::PointJacobians::OnTheFly}) {
        SCOPED_TRACE(mode == gemina::PointJacobians::Cached ? "cached" : "on the fly");
        const auto G = declib::ComposedOperator::create(nodes(mode), {a, b}, "point");
        declib::MultiForm x(G->domains()), v(G->domains()), y(G->ranges());
        fill(x, 11, -1, 1);
        fill(v, 12, -1, 1);
        G->apply_jacobian(x, v, y);
        const auto J = G->jacobian(x);
        Mat A = J->assemble();
        Vec in = nullptr, out = nullptr;
        MatCreateVecs(A, &in, &out);
        VecCopy(v.global_vec(), in);
        MatMult(A, in, out);
        VecAXPY(out, -1, y.global_vec());
        PetscReal err = 0;
        VecNorm(out, NORM_2, &err);
        EXPECT_LT(err, 1e-14 * y.norm2());
        // And the transpose.
        declib::MultiForm w(G->ranges()), z(G->domains());
        fill(w, 13, -1, 1);
        G->apply_jacobian_transpose(x, w, z);
        Vec wt = nullptr, zt = nullptr;
        MatCreateVecs(A, &zt, &wt);
        VecCopy(w.global_vec(), wt);
        MatMultTranspose(A, wt, zt);
        VecAXPY(zt, -1, z.global_vec());
        VecNorm(zt, NORM_2, &err);
        EXPECT_LT(err, 1e-14 * z.norm2());
        for (Vec* q : {&in, &out, &wt, &zt}) VecDestroy(q);
        MatDestroy(&A);
    }
}

// A square root that throws below zero.
struct Root {
    template <class S>
    void operator()(const S* in, S* out) const
    {
        using std::sqrt;
        if (gemina::value(in[0]) < 0) throw gemina::Error("no root of a negative number");
        out[0] = sqrt(in[0]);
    }
};

TEST_F(PointNodes, AKernelWithoutAValueThrowsOnEveryRank)
{
    // One negative entry on one rank: the evaluation throws the kernel's message there and an error on the others,
    // and the next one, with values the kernel takes, works. FormNodes gives gemina's error.
    const gemina::FormNodes nodes;
    declib::MultiForm x(declib::MultiFormSpace::create({V0}, {"a"}));
    fill(x, 5, 0.5, 2);
    const auto build = [this](const std::vector<gemina::StateExprs>& v) {
        return gemina::point_nodes("root", {v.at(0).at(0)}, PointLayout{{1}, {V0}, {1}}, Root{});
    };
    const auto y0 = gemina::local_values(nodes({&x}, "root", build)[0]);
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    const PetscInt row = 0;
    PetscScalar keep = 0, bad = -1;
    if (rank == 0) {
        VecGetValues(x[0].global_vec(), 1, &row, &keep);
        VecSetValues(x[0].global_vec(), 1, &row, &bad, INSERT_VALUES);
    }
    VecAssemblyBegin(x[0].global_vec());
    VecAssemblyEnd(x[0].global_vec());
    try {
        (void)nodes({&x}, "root", build);
        ADD_FAILURE() << "no exception";
    } catch (const gemina::Error& e) {
        if (rank == 0) EXPECT_NE(std::string(e.what()).find("no root of a negative number"), std::string::npos) << e.what();
    }
    if (rank == 0) VecSetValues(x[0].global_vec(), 1, &row, &keep, INSERT_VALUES);
    VecAssemblyBegin(x[0].global_vec());
    VecAssemblyEnd(x[0].global_vec());
    const auto y = gemina::local_values(nodes({&x}, "root", build)[0]), r = gemina::local_values(x[0]);
    ASSERT_EQ(y.size(), r.size());
    for (std::size_t i = 0; i < y.size(); ++i) {
        EXPECT_EQ(y[i], y0[i]);
        EXPECT_NEAR(y[i] * y[i], r[i], 1e-14);
    }
}

TEST_F(PointNodes, LayoutsAreChecked)
{
    EXPECT_THROW((void)gemina::point_nodes("bad", {a, b}, PointLayout{{1}, {V0}, {1}}, Kernel{}), gemina::Error);
    EXPECT_THROW((void)gemina::point_nodes("bad", {}, PointLayout{{}, {V0}, {1}}, Kernel{}), gemina::Error);
    // Entry counts differ: two values per entry of a 0-form.
    EXPECT_THROW((void)gemina::point_nodes("bad", {a, b}, PointLayout{{2, 2}, {V0, V1}, {1, 2}}, Kernel{}),
                 gemina::Error);
}

} // namespace
