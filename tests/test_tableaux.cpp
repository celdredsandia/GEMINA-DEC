#include <gtest/gtest.h>

#include <cmath>
#include <complex>

#include "gemina/core/errors.hpp"
#include "gemina/time/tableaux.hpp"

using gemina::Real;
using gemina::Tableau;

namespace {

using RVec = std::vector<Real>;

RVec mat_vec(const Tableau& t, const RVec& v)
{
    RVec w(t.stages, 0.0);
    for (int i = 0; i < t.stages; ++i)
        for (int j = 0; j < t.stages; ++j) w[i] += t.A[i][j] * v[j];
    return w;
}

Real dot(const RVec& a, const RVec& b)
{
    Real s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

RVec times(const RVec& a, const RVec& b)
{
    RVec w(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) w[i] = a[i] * b[i];
    return w;
}

/// Residuals of the Butcher order conditions of exactly order p (p = 1..4).
std::vector<Real> order_residuals(const Tableau& t, int p)
{
    const RVec& b = t.b;
    const RVec& c = t.c;
    const RVec one(t.stages, 1.0);
    switch (p) {
    case 1: return {dot(b, one) - 1.0};
    case 2: return {dot(b, c) - 1.0 / 2};
    case 3: return {dot(b, times(c, c)) - 1.0 / 3, dot(b, mat_vec(t, c)) - 1.0 / 6};
    case 4:
        return {dot(b, times(times(c, c), c)) - 1.0 / 4, dot(b, times(c, mat_vec(t, c))) - 1.0 / 8,
                dot(b, mat_vec(t, times(c, c))) - 1.0 / 12, dot(b, mat_vec(t, mat_vec(t, c))) - 1.0 / 24};
    default: return {};
    }
}

bool satisfies_order(const Tableau& t, int p, Real tol = 1e-13)
{
    for (Real r : order_residuals(t, p))
        if (std::abs(r) > tol) return false;
    return true;
}

Real abs_R_imag(const Tableau& t, Real y)
{
    const auto r = gemina::stability_polynomial(t);
    std::complex<Real> z(0, y), zk(1, 0), R(0, 0);
    for (Real rk : r) {
        R += rk * zk;
        zk *= z;
    }
    return std::abs(R);
}

class EveryTableau : public ::testing::TestWithParam<std::string> {};

} // namespace

TEST_P(EveryTableau, IsExplicitAndConsistent)
{
    const Tableau t = gemina::tableau(GetParam());
    ASSERT_EQ(static_cast<int>(t.A.size()), t.stages);
    ASSERT_EQ(static_cast<int>(t.b.size()), t.stages);
    ASSERT_EQ(static_cast<int>(t.c.size()), t.stages);
    for (int i = 0; i < t.stages; ++i) {
        Real row = 0;
        for (int j = 0; j < t.stages; ++j) {
            if (j >= i) EXPECT_EQ(t.A[i][j], 0.0) << "A must be strictly lower triangular";
            row += t.A[i][j];
        }
        EXPECT_NEAR(t.c[i], row, 1e-14) << "c must hold the row sums of A";
    }
    EXPECT_GE(t.linear_order, t.order);
    EXPECT_FALSE(t.description.empty());
}

TEST_P(EveryTableau, MeetsItsOrderConditions)
{
    const Tableau t = gemina::tableau(GetParam());
    for (int p = 1; p <= std::min(t.order, 4); ++p) EXPECT_TRUE(satisfies_order(t, p)) << "order " << p;
    if (t.order < 4) EXPECT_FALSE(satisfies_order(t, t.order + 1)) << "claims too low an order";
}

TEST_P(EveryTableau, StabilityPolynomialHasItsLinearOrder)
{
    const Tableau t = gemina::tableau(GetParam());
    const auto r = gemina::stability_polynomial(t);
    Real factorial = 1;
    for (int k = 0; k < static_cast<int>(r.size()); ++k) {
        if (k > 0) factorial *= k;
        if (k <= t.linear_order) EXPECT_NEAR(r[k], 1.0 / factorial, 1e-14) << "coefficient " << k;
        else if (k == t.linear_order + 1) EXPECT_GT(std::abs(r[k] - 1.0 / factorial), 1e-10) << "linear order too low";
    }
}

TEST_P(EveryTableau, ImaginaryAxisBoundHolds)
{
    const Tableau t = gemina::tableau(GetParam());
    if (t.imaginary_stability <= 0) GTEST_SKIP() << "no imaginary-axis stability";
    for (int k = 0; k <= 2000; ++k) {
        const Real y = t.imaginary_stability * k / 2000.0;
        EXPECT_LE(abs_R_imag(t, y), 1.0 + 1e-12) << "y = " << y;
    }
    // The bound is sharp: just beyond it the method is unstable.
    EXPECT_GT(abs_R_imag(t, 1.01 * t.imaginary_stability), 1.0);
}

INSTANTIATE_TEST_SUITE_P(Tableaux, EveryTableau, ::testing::ValuesIn(gemina::tableau_names()),
                         [](const auto& info) {
                             std::string s = info.param;
                             for (char& ch : s)
                                 if (ch == '-') ch = '_';
                             return s;
                         });

TEST(Tableaux, SSPRK104ShuOsherMatchesKetchesonsButcherForm)
{
    const Tableau t = gemina::tableau("ssprk104");
    ASSERT_EQ(t.stages, 10);
    ASSERT_TRUE(t.shu_osher.has_value());
    // Ketcheson (2008): A has 1/6 below the diagonal in the two blocks of five stages,
    // and 1/15 coupling the second block to the first; b = 1/10.
    for (int i = 0; i < 10; ++i) {
        EXPECT_NEAR(t.b[i], 0.1, 1e-15);
        for (int j = 0; j < i; ++j) {
            const Real expected = (i < 5 || j >= 5) ? 1.0 / 6 : 1.0 / 15;
            EXPECT_NEAR(t.A[i][j], expected, 1e-15) << "A[" << i << "][" << j << "]";
        }
    }
    EXPECT_DOUBLE_EQ(t.ssp_coefficient, 6.0);
}

TEST(Tableaux, ShuOsherFormsAreConsistentWithButcherForms)
{
    for (const auto& name : gemina::tableau_names()) {
        const Tableau t = gemina::tableau(name);
        if (!t.shu_osher) continue;
        RVec b;
        const auto A = gemina::shu_osher_to_butcher(*t.shu_osher, b);
        for (int i = 0; i < t.stages; ++i) {
            EXPECT_NEAR(b[i], t.b[i], 1e-15) << name;
            for (int j = 0; j < t.stages; ++j) EXPECT_NEAR(A[i][j], t.A[i][j], 1e-15) << name;
        }
        // alpha rows are convex combinations.
        for (const auto& row : t.shu_osher->alpha) {
            Real s = 0;
            for (Real a : row) {
                EXPECT_GE(a, 0.0) << name;
                s += a;
            }
            EXPECT_NEAR(s, 1.0, 1e-15) << name;
        }
    }
}

TEST(Tableaux, UnknownNameIsAConfigError)
{
    EXPECT_THROW((void)gemina::tableau("rk7"), gemina::ConfigError);
}
