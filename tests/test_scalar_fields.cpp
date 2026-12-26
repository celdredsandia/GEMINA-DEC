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

TEST(ScalarFields, SlottedCylinderAndDisc)
{
    auto ctx = unit_square();
    auto f = make_scalar_field(
        Config::load_string("{shape: slotted-cylinder, center: [0.5, 0.75], outside: 0.1}"), *ctx);
    EXPECT_EQ(at(*f, 0.5, 0.63), 0.1);  // in the slot, 0.05 wide and up to y = 0.85
    EXPECT_EQ(at(*f, 0.52, 0.84), 0.1);
    EXPECT_EQ(at(*f, 0.53, 0.63), 1.0); // beside it
    EXPECT_EQ(at(*f, 0.5, 0.86), 1.0);  // above it
    EXPECT_EQ(at(*f, 0.5, 0.91), 0.1);
    auto d = make_scalar_field(Config::load_string("{shape: disc, center: [0.95, 0.5], radius: 0.1, inside: 2}"), *ctx);
    EXPECT_EQ(at(*d, 0.03, 0.5), 2.0); // across the seam
    EXPECT_EQ(at(*d, 0.07, 0.5), 0.0);
    EXPECT_THROW((void)make_scalar_field(Config::load_string("{shape: slotted-cylinder, slot_width: 0.4}"), *ctx), ConfigError);
}

TEST(ScalarFields, JiangShuProfile)
{
    auto ctx = unit_square();
    auto f = make_scalar_field(Config::load_string("{shape: jiang-shu, axis: y}"), *ctx);
    const auto g = [&](Real z) { return at(*f, 0.3, 0.5 * (z + 1)); }; // z in [-1, 1]
    EXPECT_NEAR(g(-0.7), (4 + 2 * std::exp2(-1.0 / 36)) / 6, 1e-12);
    EXPECT_EQ(g(-0.3), 1.0);
    EXPECT_NEAR(g(0.05), 0.5, 1e-12);
    EXPECT_NEAR(g(0.5), (4 + 2 * std::sqrt(1 - 0.0025)) / 6, 1e-12);
    EXPECT_EQ(g(0.8), 0.0);
    EXPECT_EQ(g(-0.5), 0.0);
}

TEST(ScalarFields, CriticalSine)
{
    auto ctx = unit_square();
    auto f = make_scalar_field(Config::load_string("{shape: critical-sine, wavenumbers: [1, 0], background: 0.5}"), *ctx);
    EXPECT_NEAR(at(*f, 0.0, 0.2), 0.5, 1e-14);
    EXPECT_NEAR(at(*f, 0.25, 0.2), 0.5 + std::sin(std::numbers::pi / 2 - 1 / std::numbers::pi), 1e-14);
    EXPECT_NEAR(at(*f, 0.25, 0.2), at(*f, 1.25, 0.7), 1e-14);
    EXPECT_THROW((void)make_scalar_field(Config::load_string("{shape: critical-sine, wavenumbers: [0.5, 0]}"), *ctx),
                 ConfigError);
}

TEST(ScalarFields, AnAnnulusHasPhysicalCoordinates)
{
    // The angle is periodic, y is not.
    auto ctx = DecContext::create(
        PETSC_COMM_WORLD,
        Config::load_string("{dim: 2, cells: [8, 32], lengths: [1.0, 1.0], periodic: [false, true], "
                            "geometry: {type: annulus, radii: [0.5, 1.5], angles: [0, 360]}}"));
    auto f = make_scalar_field(Config::load_string("{shape: gaussian, center: [0.0, 1.0], width: 0.25}"), *ctx);
    EXPECT_NEAR(at(*f, 0.0, 1.0), 1.0, 1e-15);
    EXPECT_LT(at(*f, 0.0, -1.0), 1e-20);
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
