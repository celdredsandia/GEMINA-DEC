// Velocity fields, their flow maps, form profiles and exact solutions by pullback. Ported from
// AdvectionModelDEC's test_fields. CTest runs this file on 1, 2 and 4 ranks (the tests are pointwise).
#include <gtest/gtest.h>

#include <cmath>
#include <numbers>

#include "gemina/core/config.hpp"
#include "gemina/ic/form_fields.hpp"
#include "gemina/models/velocity_fields.hpp"

using namespace gemina;

namespace {

constexpr Real pi = std::numbers::pi_v<Real>;

/// A periodic box [0, 1]^n (or with @p lengths) with 8 cells per axis (16 in
/// 1D), so 4 ranks get at least 4 cells per axis.
std::shared_ptr<const DecContext> box(int n, const std::string& lengths = "")
{
    std::string cells, L;
    const std::string N = n == 1 ? "16" : "8";
    for (int a = 0; a < n; ++a) {
        cells += a ? ", " + N : N;
        L += a ? ", 1.0" : "1.0";
    }
    return DecContext::create(PETSC_COMM_WORLD,
                              Config::load_string("{dim: " + std::to_string(n) + ", cells: [" + cells +
                                                  "], lengths: [" + (lengths.empty() ? L : lengths) +
                                                  "], periodic: true}"));
}

std::unique_ptr<VelocityField> velocity(const std::string& type, int n, const std::string& params = "")
{
    return make_velocity(Config::load_string("{type: " + type + (params.empty() ? "" : ", " + params) + "}"), *box(n));
}

/// The profile of `form-fields` for @p yaml.
FormProfile profile(const std::string& yaml, int n)
{
    const FormFields f(box(n), Config::load_string("{q: " + yaml + "}"));
    return *f.form("q");
}

declib::FormType form_type(int k, declib::Bundle bundle = declib::Bundle::scalar())
{
    return declib::FormType{k, declib::Orientation::Straight, bundle};
}

/// Divergence of X at x by centred differences.
Real divergence(const VelocityField& X, std::vector<Real> x, Real t)
{
    const int n = static_cast<int>(x.size());
    const Real h = 1e-5;
    Real div = 0;
    std::vector<Real> up(n), um(n);
    for (int a = 0; a < n; ++a) {
        auto xp = x, xm = x;
        xp[a] += h;
        xm[a] -= h;
        X.velocity(xp, t, up);
        X.velocity(xm, t, um);
        div += (up[a] - um[a]) / (2 * h);
    }
    return div;
}

declib::Bundle bundle_of(const std::string& name, int n)
{
    if (name == "trivial") return declib::Bundle::trivial(2);
    if (name == "tangent") return declib::Bundle::tangent(n);
    return declib::Bundle::cotangent(n, declib::Orientation::Straight);
}

/// Gaussians with a different centre and width per fiber component.
FormProfile bundle_profile(const std::string& bundle, int n)
{
    const int r = bundle == "trivial" ? 2 : n;
    std::string yaml = "{fiber: [";
    for (int i = 0; i < r; ++i) {
        std::string c;
        for (int a = 0; a < n; ++a) c += (a ? ", " : "") + std::to_string(a == 0 ? 0.45 + 0.05 * i : 0.45);
        yaml += (i ? ", " : "") + std::string("{shape: gaussian, center: [") + c + "], width: " +
                std::to_string(0.15 + 0.02 * i) + "}";
    }
    return profile(yaml + "]}", n);
}

} // namespace

TEST(AdvectionFields, IndexSetsAreLexicographic)
{
    EXPECT_EQ(index_sets(3, 0), (std::vector<std::vector<int>>{{}}));
    EXPECT_EQ(index_sets(3, 2), (std::vector<std::vector<int>>{{0, 1}, {0, 2}, {1, 2}}));
    EXPECT_EQ(index_sets(2, 1), (std::vector<std::vector<int>>{{0}, {1}}));
}

TEST(AdvectionFields, ExactSolutionStartsAtTheInitialCondition)
{
    for (int n = 1; n <= 3; ++n)
        for (const char* field : {"uniform", "solid-body", "vortex", "deformation", "compressible"}) {
            const std::string f = field;
            if (n == 1 && f != "uniform" && f != "compressible") continue;
            std::string params;
            if (f == "uniform") {
                params = "value: [1";
                for (int a = 1; a < n; ++a) params += ", 0.5";
                params += "]";
            }
            const auto X = velocity(f, n, params);
            const auto p = profile("{shape: gaussian}", n);
            for (int k = 0; k <= n; ++k) {
                const auto ex = pullback(p, form_type(k), n, *X, 0);
                ASSERT_TRUE(ex.has_value()) << f;
                std::vector<Real> x(n, 0.37);
                std::vector<Scalar> a(index_sets(n, k).size()), b(a.size());
                p.function(form_type(k), n)(x, a);
                (*ex)(x, b);
                for (std::size_t I = 0; I < a.size(); ++I) EXPECT_NEAR(a[I], b[I], 1e-14) << f << " k=" << k;
            }
        }
}

TEST(AdvectionFields, UniformVelocityTranslates)
{
    const auto X = velocity("uniform", 2, "value: [1.0, 0.5]");
    const auto p = profile("{shape: sine, components: [2.0, -1.0]}", 2);
    const auto ex = pullback(p, form_type(1), 2, *X, 0.3);
    ASSERT_TRUE(ex.has_value());
    const std::vector<Real> x{0.2, 0.7}, y{0.2 - 0.3, 0.7 - 0.15};
    std::vector<Scalar> a(2), b(2);
    (*ex)(x, a);
    p.function(form_type(1), 2)(y, b);
    EXPECT_NEAR(a[0], b[0], 1e-14);
    EXPECT_NEAR(a[1], b[1], 1e-14);
}

TEST(AdvectionFields, RotationPullsBackOneForms)
{
    // A quarter turn about the centre: y = c + R(-pi/2)(x - c), so y0 - c0 = x1 - c1, y1 - c1 = -(x0 - c0), and
    // dy^0 = dx^1, dy^1 = -dx^0.
    const auto X = velocity("solid-body", 2);
    const auto p = profile("{shape: gaussian, components: [1.0, 0.0]}", 2); // f dx^0
    const auto ex = pullback(p, form_type(1), 2, *X, 0.25);               // omega = 2 pi
    ASSERT_TRUE(ex.has_value());
    const std::vector<Real> x{0.6, 0.45};
    const std::vector<Real> y{0.5 + (0.45 - 0.5), 0.5 - (0.6 - 0.5)};
    std::vector<Scalar> a(2), f(2);
    (*ex)(x, a);
    p.function(form_type(1), 2)(y, f);
    EXPECT_NEAR(a[0], 0, 1e-14);
    EXPECT_NEAR(a[1], f[0], 1e-14);
}

TEST(AdvectionFields, TopFormsKeepTheirDensityUnderRotation)
{
    // The determinant of a rotation is 1, so the n-form is transported like a scalar.
    for (int n : {2, 3}) {
        const auto X = velocity("solid-body", n);
        const auto p = profile("{shape: cosine-bell, radius: 0.25}", n);
        const auto a = pullback(p, form_type(n), n, *X, 0.1), b = pullback(p, form_type(0), n, *X, 0.1);
        std::vector<Real> x(n, 0.41);
        std::vector<Scalar> va(1), vb(1);
        (*a)(x, va);
        (*b)(x, vb);
        EXPECT_NEAR(va[0], vb[0], 1e-14);
    }
}

TEST(AdvectionFields, PeriodicFlowsReturnToTheStart)
{
    const auto D = velocity("deformation", 2, "period: 2.0");
    const auto C = velocity("compressible", 1, "epsilon: 0.6");
    const auto p = profile("{shape: sine}", 2);
    EXPECT_TRUE(pullback(p, form_type(0), 2, *D, 2.0).has_value());
    EXPECT_TRUE(pullback(p, form_type(0), 2, *D, 4.0).has_value());
    EXPECT_FALSE(pullback(p, form_type(0), 2, *D, 1.0).has_value());
    EXPECT_FALSE(D->flow_known_at_all_times());
    const auto p1 = profile("{shape: sine}", 1);
    EXPECT_TRUE(pullback(p1, form_type(1), 1, *C, 1.0 / 0.8).has_value());
    EXPECT_FALSE(pullback(p1, form_type(1), 1, *C, 0.5).has_value());
}

TEST(AdvectionFields, DivergenceFreeFieldsAreDivergenceFree)
{
    for (int n : {2, 3})
        for (const char* field : {"solid-body", "vortex", "deformation"}) {
            const auto X = velocity(field, n);
            EXPECT_TRUE(X->divergence_free());
            for (Real s : {0.13, 0.42, 0.77})
                EXPECT_NEAR(divergence(*X, std::vector<Real>(n, s), 0.1), 0, 1e-8) << field;
        }
    const auto C = velocity("compressible", 2);
    EXPECT_FALSE(C->divergence_free());
    EXPECT_GT(std::abs(divergence(*C, {0.1, 0.3}, 0)), 1e-3);
}

TEST(AdvectionFields, MaxSpeedBoundsTheVelocity)
{
    // max_speed() bounds sum_a |X^a|, the speed of GEMINA-DEC's CFL condition.
    for (int n : {2, 3})
        for (const char* field : {"uniform", "solid-body", "vortex", "deformation", "compressible"}) {
            const auto X = velocity(field, n, std::string(field) == "uniform" ? (n == 2 ? "value: [1, -0.5]"
                                                                                         : "value: [1, -0.5, 0.25]")
                                                                                : "");
            std::vector<Real> u(n);
            for (Real s : {0.0, 0.1, 0.25, 0.6, 0.99}) {
                std::vector<Real> x(n, s);
                x[0] = 1 - s;
                X->velocity(x, 0.2, u);
                Real sum = 0;
                for (Real v : u) sum += std::abs(v);
                EXPECT_LE(sum, X->max_speed(0.2) * (1 + 1e-12)) << field;
            }
        }
}

TEST(AdvectionFields, ProfilesArePeriodic)
{
    // AdvectionModelDEC's sine, gaussian, cosine_bell and box are GEMINA-DEC's sine, gaussian, cosine-bell and step.
    for (const char* shape : {"sine", "gaussian", "cosine-bell", "step"}) {
        const FormFields f(box(2, "1.0, 2.0"), Config::load_string(std::string("{q: {shape: ") + shape + "}}"));
        const ScalarField* s = f.scalar("q");
        ASSERT_NE(s, nullptr) << shape;
        const std::vector<Real> x{0.3, 0.4}, xs{1.3, -1.6};
        EXPECT_NEAR((*s)(x), (*s)(xs), 1e-12) << shape;
    }
}

TEST(AdvectionFields, VortexIsRigidInsideAndPeriodic)
{
    for (int n : {2, 3}) {
        const auto V = velocity("vortex", n, "inner_radius: 0.2, outer_radius: 0.4");
        const auto S = velocity("solid-body", n);
        std::vector<Real> u(n), w(n);
        // Rigid inside the inner radius.
        std::vector<Real> x(n, 0.55);
        V->velocity(x, 0, u);
        S->velocity(x, 0, w);
        for (int a = 0; a < n; ++a) EXPECT_NEAR(u[a], w[a], 1e-14);
        // Zero outside the outer radius, and periodic.
        std::vector<Real> corner(n, 0.02);
        V->velocity(corner, 0, u);
        for (int a = 0; a < n; ++a) EXPECT_EQ(u[a], 0);
        std::vector<Real> p(n, 0.31), q = p;
        q[0] += 1;
        V->velocity(p, 0, u);
        V->velocity(q, 0, w);
        for (int a = 0; a < n; ++a) EXPECT_NEAR(u[a], w[a], 1e-14);
    }
}

TEST(AdvectionFields, VortexInverseFlowAndJacobian)
{
    // y(x) keeps the distance to the centre, J is its derivative, and d/dt y(x, t) at t = 0 is -X(x).
    for (int n : {2, 3}) {
        const auto V = velocity("vortex", n, n == 3 ? "axis: [1.0, 2.0, 2.0]" : "");
        const Real t = 0.3, h = 1e-6;
        for (Real s : {0.33, 0.41, 0.6}) {
            std::vector<Real> x(n, s), y(n), J(n * n), yp(n), ym(n), Jd(n * n);
            x[0] = 0.5 + 0.7 * (s - 0.5) + 0.12;
            ASSERT_TRUE(V->inverse_flow(x, t, y, J));
            Real r0 = 0, r1 = 0;
            for (int a = 0; a < n; ++a) r0 += (x[a] - 0.5) * (x[a] - 0.5), r1 += (y[a] - 0.5) * (y[a] - 0.5);
            EXPECT_NEAR(r0, r1, 1e-12);
            for (int b = 0; b < n; ++b) {
                auto xp = x, xm = x;
                xp[b] += h;
                xm[b] -= h;
                (void)V->inverse_flow(xp, t, yp, Jd);
                (void)V->inverse_flow(xm, t, ym, Jd);
                for (int a = 0; a < n; ++a) EXPECT_NEAR(J[a * n + b], (yp[a] - ym[a]) / (2 * h), 1e-7) << n << "D";
            }
            std::vector<Real> u(n);
            V->velocity(x, 0, u);
            (void)V->inverse_flow(x, h, yp, Jd);
            for (int a = 0; a < n; ++a) EXPECT_NEAR((yp[a] - x[a]) / h, -u[a], 1e-5);
        }
    }
}

TEST(AdvectionFields, BundleExactSolutionsSolveTheAdvectionEquation)
{
    // For 0-forms: d_t T^a + X . grad T^a - T^b d_b X^a = 0 (vectors) and d_t w_a + X . grad w_a + w_b d_a X^b = 0
    // (covectors); trivial bundles have no fiber term. Checked by finite differences of the exact solution in the
    // (non-affine) vortex.
    for (int n : {2, 3})
        for (const std::string bundle : {"trivial", "tangent", "cotangent"}) {
            const auto X = velocity("vortex", n, "inner_radius: 0.05, outer_radius: 0.45");
            const auto p = bundle_profile(bundle, n);
            const auto type = form_type(0, bundle_of(bundle, n));
            const int r = type.bundle.rank();
            const Real t = 0.2, h = 1e-5;
            std::vector<Real> x(n, 0.38);
            x[0] = 0.57;
            auto T = [&](std::vector<Real> y, Real s) {
                std::vector<Scalar> v(r);
                (*pullback(p, type, n, *X, s))(y, v);
                return v;
            };
            const auto Tp = T(x, t + h), Tm = T(x, t - h), T0 = T(x, t);
            std::vector<Real> u(n), G(n * n), up(n), um(n);
            X->velocity(x, t, u);
            std::vector<std::vector<Real>> dT(n);
            for (int b = 0; b < n; ++b) {
                auto xp = x, xm = x;
                xp[b] += h;
                xm[b] -= h;
                const auto a = T(xp, t), c = T(xm, t);
                dT[b].resize(r);
                for (int i = 0; i < r; ++i) dT[b][i] = (a[i] - c[i]) / (2 * h);
                X->velocity(xp, t, up);
                X->velocity(xm, t, um);
                for (int a2 = 0; a2 < n; ++a2) G[a2 * n + b] = (up[a2] - um[a2]) / (2 * h);
            }
            for (int a = 0; a < r; ++a) {
                Real res = (Tp[a] - Tm[a]) / (2 * h);
                for (int b = 0; b < n; ++b) res += u[b] * dT[b][a];
                for (int b = 0; b < n && bundle != "trivial"; ++b)
                    res += bundle == "tangent" ? -G[a * n + b] * T0[b] : G[b * n + a] * T0[b];
                EXPECT_NEAR(res, 0, 1e-5) << n << "D " << bundle << " component " << a;
            }
        }
}

TEST(AdvectionFields, BundleInitialConditionsStartAtTheirComponents)
{
    for (int n : {2, 3})
        for (const std::string bundle : {"trivial", "tangent", "cotangent"})
            for (int k = 0; k <= n; ++k) {
                const auto p = bundle_profile(bundle, n);
                const auto type = form_type(k, bundle_of(bundle, n));
                const auto X = velocity("vortex", n);
                const int r = type.bundle.rank();
                const std::size_t m = index_sets(n, k).size();
                std::vector<Real> x(n, 0.47);
                std::vector<Scalar> a(m * r), b(m * r);
                p.function(type, n)(x, a);
                (*pullback(p, type, n, *X, 0))(x, b);
                for (std::size_t i = 0; i < a.size(); ++i) EXPECT_NEAR(a[i], b[i], 1e-14);
                // Component c of basis form I sits at I r + c and differs between components.
                if (r > 1) EXPECT_NE(a[0], a[1]);
            }
}

TEST(AdvectionFields, ProfilesCheckTheirComponents)
{
    // A 1-form in 2D has two coefficients, a tangent-valued form one profile per fiber component.
    EXPECT_THROW((void)profile("{shape: gaussian, components: [1, 2, 3]}", 2).function(form_type(1), 2), ConfigError);
    EXPECT_THROW((void)profile("{shape: gaussian}", 2).function(form_type(0, declib::Bundle::tangent(2)), 2),
                 ConfigError);
    EXPECT_THROW(FormFields(box(2), Config::load_string("{q: {shape: gaussian, components: 1}}")), ConfigError);
    EXPECT_THROW(FormFields(box(2), Config::load_string("{q: {shape: gaussian, colour: red}}")), ConfigError);
    EXPECT_THROW((void)velocity("rotation", 2), ConfigError);
    EXPECT_THROW((void)velocity("vortex", 2, "outer_radius: 0.6"), ConfigError);
    EXPECT_THROW((void)velocity("compressible", 2, "epsilon: 1.0"), ConfigError);
}
