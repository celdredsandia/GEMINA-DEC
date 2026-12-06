#include <gtest/gtest.h>

#include <cmath>
#include <numbers>

#include "gemina/core/config.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/ic/scalar_field.hpp"

using namespace gemina;

namespace {
std::shared_ptr<const DecContext> unit_square(int n = 16)
{
    return DecContext::create(PETSC_COMM_WORLD,
                              Config::load_string("dim: 2\ncells: [" + std::to_string(n) + ", " + std::to_string(n) +
                                                  "]\nlengths: [1.0, 1.0]\nperiodic: true\n"));
}
Real at(const ScalarField& f, Real x, Real y)
{
    const Real p[2] = {x, y};
    return f(std::span<const Real>(p, 2));
}
} // namespace

TEST(ScalarFields, GaussianUsesPeriodicMinimumImage)
{
    auto ctx = unit_square();
    auto f = make_scalar_field(Config::load_string("shape: gaussian\ncenter: [0.05, 0.5]\nwidth: 0.1\n"), *ctx);
    EXPECT_NEAR(at(*f, 0.05, 0.5), 1.0, 1e-15);
    // 0.95 is 0.1 away from 0.05 across the periodic seam.
    EXPECT_NEAR(at(*f, 0.95, 0.5), at(*f, 0.15, 0.5), 1e-14);
}

TEST(ScalarFields, CosineBellHasCompactSupport)
{
    auto ctx = unit_square();
    auto f = make_scalar_field(Config::load_string("shape: cosine-bell\ncenter: [0.5, 0.5]\nradius: 0.2\n"), *ctx);
    EXPECT_NEAR(at(*f, 0.5, 0.5), 1.0, 1e-15);
    EXPECT_EQ(at(*f, 0.5, 0.75), 0.0);
}

TEST(ScalarFields, UnknownShapeAndKeysAreRejected)
{
    auto ctx = unit_square();
    EXPECT_THROW((void)make_scalar_field(Config::load_string("shape: square\n"), *ctx), ConfigError);
    EXPECT_THROW((void)make_scalar_field(Config::load_string("shape: constant\nvalue: 1\nradius: 2\n"), *ctx),
                 ConfigError);
}

TEST(ScalarFields, TwoFormDiscretizationIntegratesTheProfile)
{
    // The integral of 2 + sin(2 pi x) sin(2 pi y) over the unit square is 2.
    auto ctx = unit_square(32);
    auto f = make_scalar_field(
        Config::load_string("shape: sine\nwavenumbers: [1, 1]\nbackground: 2\namplitude: 1\n"), *ctx);
    declib::Form q = ctx->space(declib::FormType{2, declib::Orientation::Twisted, declib::Bundle::scalar()})->zeros();
    discretize_scalar(*f, q);
    PetscScalar sum = 0;
    PetscCallAbort(PETSC_COMM_WORLD, VecSum(q.global_vec(), &sum));
    EXPECT_NEAR(PetscRealPart(sum), 2.0, 1e-12);
}
