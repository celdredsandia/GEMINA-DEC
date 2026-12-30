// Material coefficients of hodge-laplacian: the coefficients block, physical names, weights, the weighted
// manufactured quantities, the weighted discrete operators, the convergence of weighted source problems, the
// weighted spectra and the coefficient fields in fields.h5 (ported from HodgeLaplacianDEC's test_coefficient and
// Output.CoefficientFields).
#include <cstdio>
#include <filesystem>

#include <declib/io/checkpoint.hpp>

#include "hodge_case.hpp"

using namespace gemina;
using namespace gemina::test::hodge;

namespace {

bool tensor_name(const std::string& name)
{
    return name == "conductivity" || name == "permittivity" || name == "permeability";
}

int straight_degree(const Case& c) { return c.orientation == "straight" ? c.k : c.n - c.k; }

// The physics with a proxy for the straight degree ks (diffusion where it has one).
HodgePhysics physics_for(int n, int ks)
{
    return (ks == 0 || ks == n || ks == n - 1) ? HodgePhysics::Diffusion : HodgePhysics::Electromagnetics;
}

std::string list(const std::vector<Real>& v)
{
    std::string s = "[";
    for (std::size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + std::to_string(v[i]);
    return s + "]";
}

// A smooth positive coefficient; @p seed varies the mean and the phases.
std::string sine(int seed, int n)
{
    const std::vector<Real> phases{0.3 + 0.4 * seed, 0.7 + 0.2 * seed, 1.1 + 0.3 * seed};
    return "{shape: sine, background: " + std::to_string(1.5 + 0.25 * seed) + ", amplitude: 0.5, wavenumbers: " +
           list(std::vector<Real>(static_cast<std::size_t>(n), 1.0)) + ", phase: " +
           list(std::vector<Real>(phases.begin(), phases.begin() + n)) + "}";
}

// Every name of the problem set to a different value: sine profiles (diagonal tensors where the slot takes one),
// or the constants 2, 3, 7 in the lower, mass and upper slots.
std::string coefficients(const Case& c, HodgePhysics physics, const std::string& kind, bool tensors = false)
{
    const HodgeSlotTable t = hodge_physical_slots(physics, c.n, straight_degree(c));
    std::string s = "{physics: " + to_string(physics);
    int seed = 0, slot = 0;
    const Real constants[3] = {2, 3, 7};
    for (const auto* sl : {&t.lower, &t.mass, &t.upper}) {
        ++slot;
        if (!*sl) continue;
        std::string v;
        if (kind == "constant") {
            v = std::to_string(constants[slot - 1]);
        } else if (kind == "one") {
            v = "1";
        } else if (kind == "layers") {
            v = "{shape: layers, axis: " + std::to_string(c.n - 1) + ", interfaces: [0.5], values: " +
                (seed++ % 2 ? "[1, 4]" : "[5, 1]") + "}";
        } else {
            const bool tensor = tensors && (*sl)->reading && tensor_name((*sl)->name);
            if (!tensor) v = sine(seed++, c.n);
            else {
                v = "[";
                for (int i = 0; i < c.n; ++i) v += (i ? ", " : "") + sine(seed++, c.n);
                v += "]";
            }
        }
        s += ", " + (*sl)->name + ": " + v;
    }
    return s + "}";
}

HodgeCoefficients read(const std::shared_ptr<const DecContext>& ctx, const std::string& block)
{
    return HodgeCoefficients::read(Config::load_string("c: " + block).child("c"), *ctx);
}

std::shared_ptr<const DecContext> unit_box(int n, const std::vector<Axis>& axes, int cells = 0)
{
    if (cells == 0) cells = n == 1 ? 16 : 8; // 4 cells per rank on 4 ranks
    return context(Case{n, 0, "straight", "straight-on-primal", axes, "primal", "declib", cells});
}

std::vector<Scalar> eval(const declib::FormFunction& f, int n, int k, const std::array<Real, 3>& x)
{
    std::vector<Scalar> v(static_cast<std::size_t>(binomial(n, k)));
    f(std::span<const Real>(x.data(), static_cast<std::size_t>(n)), v);
    return v;
}

declib::FormType type_of(int k, const std::string& o)
{
    return declib::FormType{k, o == "twisted" ? declib::Orientation::Twisted : declib::Orientation::Straight,
                            declib::Bundle::scalar()};
}

} // namespace

// Every way of giving a coefficient, and the errors of the block (each naming its key).
TEST(HodgeCoefficients, ReadsTheBlock)
{
    const auto ctx = unit_box(3, {P, P, P});
    const HodgeCoefficients a = read(ctx, "{physics: electromagnetics, average: harmonic, gauge: 2.5, "
                                          "permittivity: [{shape: layers, axis: y, interfaces: [0.25, 0.5], values: [1, 10, 1]}, "
                                          "{shape: step, low: [0.25, 0.25, 0], high: [0.75, 0.75, 1], inside: 100, outside: 1}, "
                                          "{shape: sine, background: 3, amplitude: 0.5, wavenumbers: [1, 2, 0], phase: [0.1, 0.2, 0]}], "
                                          "permeability: {checkpoint: coefficient.h5, dataset: mu}}");
    EXPECT_EQ(a.physics, HodgePhysics::Electromagnetics);
    EXPECT_EQ(a.average, declib::CoefficientAverage::Harmonic);
    ASSERT_EQ(a.by_name.size(), 3u);
    EXPECT_TRUE(a.by_name.at("gauge").constant());
    EXPECT_TRUE(a.by_name.at("gauge").smooth());
    EXPECT_EQ(a.by_name.at("permittivity").components(), 3);
    EXPECT_FALSE(a.by_name.at("permittivity").smooth());
    EXPECT_TRUE(a.by_name.at("permeability").checkpoint());
    EXPECT_FALSE(a.smooth());
    const auto& layers = *a.by_name.at("permittivity").fields[0];
    const std::vector<Real> x0{0, 0.1, 0}, x1{0, 0.3, 0}, x2{0, 0.9, 0};
    EXPECT_EQ(layers(x0), 1);
    EXPECT_EQ(layers(x1), 10);
    EXPECT_EQ(layers(x2), 1);
    EXPECT_TRUE(layers.piecewise_constant());
    const auto board = read(ctx, "{physics: diffusion, sampling: points, density: {shape: checkerboard, values: [3, 5]}}").by_name.at("density");
    EXPECT_FALSE(board.cells);
    EXPECT_TRUE(a.by_name.at("permittivity").cells);
    for (const Real x : {0.2, 0.8})
        for (const Real y : {0.2, 0.8}) EXPECT_EQ((*board.fields[0])(std::vector<Real>{x, y}), x == y ? 3 : 5);
    EXPECT_TRUE(read(ctx, "{physics: diffusion, density: 2, conductivity: {shape: sine, background: 2}}").smooth());
    EXPECT_TRUE(read(ctx, "{physics: diffusion}").empty());

    for (const char* bad : {
             "{physics: heat}",                                                       // unknown physics
             "{physics: diffusion, permittivity: 2}",                                 // not a diffusion name
             "{density: 2}",                                                          // no physics
             "{physics: diffusion, density: -1}",                                     // not positive
             "{physics: diffusion, density: [1, 2, 3]}",                              // a scalar name as a tensor
             "{physics: diffusion, conductivity: [1, 2]}",                            // a tensor needs n or n(n+1)/2 entries
             "{physics: diffusion, conductivity: [1, 0, 0, -1, 0, 1]}",               // a negative diagonal entry
             "{physics: diffusion, conductivity: [1, 2, 0, 1, 0, 1]}",                // not positive definite
             "{physics: diffusion, density: 2, colour: 1}",                           // unknown key
             "{physics: diffusion, average: median, density: 2}",                     // unknown average
             "{physics: diffusion, density: {shape: layers, axis: 0, interfaces: [0.5], values: [1]}}",
             "{physics: diffusion, density: {shape: layers, axis: 0, interfaces: [0.5, 0.25], values: [1, 2, 3]}}",
             "{physics: diffusion, sampling: edges, density: 2}",
             "{physics: diffusion, density: {shape: checkerboard, values: [1, 2, 3]}}",
             "{physics: diffusion, density: {shape: checkerboard, center: [0.3, 0.5], values: [1, 2]}}",
             "{physics: diffusion, density: {shape: layers, axis: 5, interfaces: [0.5], values: [1, 2]}}",
             "{physics: diffusion, density: {shape: step, low: [0, 0, 0], high: [1, 0, 1]}}",
             "{physics: diffusion, density: {checkpoint: onlyfile.h5}}",
             "{physics: diffusion, density: {shape: spline}}",
             // Interfaces must lie on grid planes (8 cells: multiples of 1/8) unless allowed.
             "{physics: diffusion, density: {shape: layers, axis: 0, interfaces: [0.3], values: [1, 2]}}",
         }) {
        SCOPED_TRACE(bad);
        EXPECT_THROW((void)read(ctx, bad), ConfigError);
    }
    EXPECT_NO_THROW((void)read(ctx, "{physics: diffusion, allow_misaligned: true, "
                                    "density: {shape: layers, axis: 0, interfaces: [0.3], values: [1, 2]}}"));
}

// The jet of a sine profile matches central differences of its values; products and reciprocals.
TEST(HodgeCoefficients, JetsMatchFiniteDifferences)
{
    const auto ctx = unit_box(3, {P, P, P});
    const HodgeCoefficients cs =
        read(ctx, "{physics: diffusion, density: {shape: sine, background: 3, amplitude: 0.5, wavenumbers: [1, 2, 3], "
                  "phase: [0.1, 0.2, 0.3]}}");
    const ScalarField& c = *cs.by_name.at("density").fields[0];
    const std::vector<Real> x{0.3, 0.6, 0.2};
    const Real e = 1e-5; // truncation ~ e^2 (6 pi)^3 stays below the tolerances
    const ScalarJet j = *c.jet(x);
    EXPECT_NEAR(j.v, c(x), 1e-15);
    for (int a = 0; a < 3; ++a) {
        std::vector<Real> xp = x, xm = x;
        xp[static_cast<std::size_t>(a)] += e;
        xm[static_cast<std::size_t>(a)] -= e;
        EXPECT_NEAR(j.g[static_cast<std::size_t>(a)], (c(xp) - c(xm)) / (2 * e), 1e-6);
        const ScalarJet jp = *c.jet(xp), jm = *c.jet(xm);
        for (std::size_t b = 0; b < 3; ++b) EXPECT_NEAR(j.H[static_cast<std::size_t>(a)][b], (jp.g[b] - jm.g[b]) / (2 * e), 1e-5);
    }
    const ScalarJet r = reciprocal(j);
    EXPECT_NEAR(r.v, 1 / j.v, 1e-15);
    const ScalarJet one = j * r;
    EXPECT_NEAR(one.v, 1, 1e-15);
    for (std::size_t a = 0; a < 3; ++a) {
        EXPECT_NEAR(one.g[a], 0, 1e-14);
        for (std::size_t b = 0; b < 3; ++b) EXPECT_NEAR(one.H[a][b], 0, 1e-12);
    }
}

TEST(HodgeCoefficients, PhysicalNames)
{
    // Diffusion of a straight 0-form and of its star conjugate, the twisted n-form, use the same names in the
    // same slots of the solved frame.
    for (int n = 1; n <= 3; ++n) {
        const auto ctx = unit_box(n, std::vector<Axis>(static_cast<std::size_t>(n), P));
        const HodgeCoefficients cs = read(ctx, "{physics: diffusion, density: 3, conductivity: 5}");
        const HodgeWeights a = HodgeWeights::build(cs, n, type_of(0, "straight"), type_of(0, "straight"));
        EXPECT_EQ(a.constant_value(0), 3);
        EXPECT_EQ(a.constant_value(1), 5);
        EXPECT_EQ(a.name(1), "conductivity");
        // Twisted 0-form: straight n-form names (1/conductivity, 1/density), reciprocal.
        const HodgeWeights b = HodgeWeights::build(cs, n, type_of(0, "twisted"), type_of(0, "twisted"));
        EXPECT_EQ(b.constant_value(0), 3);
        EXPECT_EQ(b.constant_value(1), 5);
        // Straight n-form.
        const HodgeWeights c = HodgeWeights::build(cs, n, type_of(n, "straight"), type_of(n, "straight"));
        EXPECT_DOUBLE_EQ(c.constant_value(n), 1.0 / 3);
        EXPECT_DOUBLE_EQ(c.constant_value(n - 1), 1.0 / 5);
        // The Hodge-dual route: a straight 0-form solved as the twisted n-form has the same weights there.
        const HodgeWeights d = HodgeWeights::build(cs, n, type_of(0, "straight"), type_of(n, "twisted"));
        EXPECT_DOUBLE_EQ(d.constant_value(n), 1.0 / 3);
        EXPECT_DOUBLE_EQ(d.constant_value(n - 1), 1.0 / 5);
    }
    // Names that do not enter, tensors where scalars are required, no proxy.
    const auto ctx = unit_box(3, {P, P, P});
    const auto t1 = type_of(1, "straight");
    auto weights = [&](const std::string& block) {
        return HodgeWeights::build(read(ctx, block), 3, t1, t1);
    };
    EXPECT_THROW((void)weights("{physics: electromagnetics, gauge: [1, 2, 3]}"), ConfigError);
    EXPECT_NO_THROW((void)weights("{physics: electromagnetics, permittivity: [1, 2, 3]}"));
    EXPECT_THROW((void)weights("{physics: diffusion, density: 1}"), ConfigError); // no diffusion proxy for 3D 1-forms
    EXPECT_THROW((void)read(ctx, "{physics: electromagnetics, conductivity: 1}"), ConfigError);
    // The model: a manufactured source needs smooth coefficients; eigen runs take any.
    Case c{2, 0, "straight", "straight-on-primal", {P, P}, "primal", "declib", 8};
    c.coefficients = "{physics: diffusion, conductivity: {shape: layers, axis: 0, interfaces: [0.5], values: [1, 10]}}";
    EXPECT_THROW((void)build(c), ConfigError);
    c.source = "none";
    EXPECT_NO_THROW((void)build(c));
}

// Constant weights scale the pieces of the manufactured quantities.
TEST(HodgeCoefficients, WeightedFormConstantWeights)
{
    std::mt19937 gen(7);
    std::uniform_real_distribution<Real> U(0, 1);
    for (int n = 1; n <= 3; ++n)
        for (int k = 0; k <= n; ++k)
            for (const char* o : {"straight", "twisted"}) {
                const Case c{n, k, o, "straight-on-primal", std::vector<Axis>(static_cast<std::size_t>(n), EE)};
                const auto ctx = context(c);
                const HodgeCoefficients cs = read(ctx, coefficients(c, physics_for(n, straight_degree(c)), "constant"));
                const auto W = std::make_shared<const HodgeWeights>(
                    HodgeWeights::build(cs, n, type_of(k, o), type_of(k, o)));
                SCOPED_TRACE(c.label());
                ASSERT_TRUE(W->active());
                const ManufacturedForm u = ManufacturedForm::for_box(BoxDomain::of(*ctx), k);
                const WeightedForm we(u, W);
                const Real wl = W->constant_value(k - 1), wm = W->constant_value(k), wu = W->constant_value(k + 1);
                for (int trial = 0; trial < 3; ++trial) {
                    const std::array<Real, 3> x{U(gen), U(gen), U(gen)};
                    auto check = [&](const declib::FormFunction& got, const std::vector<Scalar>& want, int deg) {
                        const auto g = eval(got, n, deg, x);
                        for (std::size_t i = 0; i < g.size(); ++i)
                            EXPECT_NEAR(PetscRealPart(g[i]), PetscRealPart(want[i]), 1e-11 * (1 + std::abs(want[i])));
                    };
                    auto scaled = [&](Real a, const ManufacturedForm& f, int deg) {
                        auto v = eval(f.function(), n, deg, x);
                        for (auto& y : v) y *= a;
                        return v;
                    };
                    if (k > 0) check(we.codifferential(), scaled(wm / wl, u.codifferential(), k - 1), k - 1);
                    check(we.star(), scaled(wm, u.star(), n - k), n - k);
                    if (k < n) check(we.star_d(), scaled(wu, u.d().star(), n - k - 1), n - k - 1);
                    std::vector<Scalar> lap(static_cast<std::size_t>(binomial(n, k)), 0);
                    if (k < n) {
                        const auto a = scaled(wu / wm, u.d().codifferential(), k);
                        for (std::size_t i = 0; i < lap.size(); ++i) lap[i] += a[i];
                    }
                    if (k > 0) {
                        const auto b = scaled(wm / wl, u.codifferential().d(), k);
                        for (std::size_t i = 0; i < lap.size(); ++i) lap[i] += b[i];
                    }
                    check(we.laplacian(), lap, k);
                }
            }
}

// Variable weights: L_w u of a 0-form is -w0^{-1} div(w1 grad u), checked by central differences of the flux.
TEST(HodgeCoefficients, WeightedLaplacianMatchesFiniteDifferences)
{
    for (int n = 1; n <= 3; ++n) {
        const Case c{n, 0, "straight", "straight-on-primal", std::vector<Axis>(static_cast<std::size_t>(n), P)};
        const auto ctx = context(c);
        const HodgeCoefficients cs = read(ctx, coefficients(c, HodgePhysics::Diffusion, "sine", true));
        const auto W = std::make_shared<const HodgeWeights>(
            HodgeWeights::build(cs, n, type_of(0, "straight"), type_of(0, "straight")));
        const ManufacturedForm u = ManufacturedForm::for_box(BoxDomain::of(*ctx), 0);
        const WeightedForm we(u, W);
        const std::array<Real, 3> x{0.31, 0.57, 0.23};
        const Real e = 1e-4;
        const ManufacturedForm du = u.d();
        Real div = 0;
        for (int a = 0; a < n; ++a) {
            auto flux = [&](Real xa) {
                std::array<Real, 3> y = x;
                y[static_cast<std::size_t>(a)] = xa;
                const auto g = eval(du.function(), n, 1, y);
                return W->factor(1, 1u << a, y.data()).v * PetscRealPart(g[static_cast<std::size_t>(a)]);
            };
            div += (flux(x[static_cast<std::size_t>(a)] + e) - flux(x[static_cast<std::size_t>(a)] - e)) / (2 * e);
        }
        const Real want = -div / W->factor(0, 0, x.data()).v;
        const auto got = eval(we.laplacian(), n, 0, x);
        EXPECT_NEAR(PetscRealPart(got[0]), want, 1e-6 * (1 + std::abs(want))) << "n=" << n;
    }
}

// Weights of 1 given explicitly reproduce the unweighted solve.
TEST(HodgeCoefficients, UnitWeightsMatchUnweighted)
{
    for (int n = 1; n <= 2; ++n)
        for (const auto& axes : boundary_sets(n))
            for (int k = 0; k <= n; ++k)
                for (const char* o : {"straight", "twisted"}) {
                    Case c{n, k, o, "straight-on-primal", axes};
                    const Errors a = steady(c);
                    c.coefficients = coefficients(c, physics_for(n, straight_degree(c)), "one");
                    SCOPED_TRACE(c.label());
                    const Errors b = steady(c);
                    EXPECT_NEAR(b.u, a.u, 1e-9 * a.u + 1e-13);
                    EXPECT_NEAR(b.max, a.max, 1e-9 * a.max + 1e-13);
                    EXPECT_EQ(a.harmonic, b.harmonic);
                }
}

// With variable weights the composed K = W D P W^-1 D^T W + D^T W D equals W_k times DecLib++'s weighted Hodge
// Laplacian, it is symmetric, and the weighted harmonic forms are W-orthonormal and in its kernel.
TEST(HodgeCoefficients, WeightedOperatorsAgree)
{
    for (int n = 1; n <= 3; ++n)
        for (const auto& axes : boundary_sets(n))
            for (int k = 0; k <= n; ++k)
                for (const char* o : {"straight", "twisted"}) {
                    Case c{n, k, o, "straight-on-primal", axes, "primal", "declib", n == 1 ? 16 : (n == 2 ? 8 : 6)};
                    c.coefficients = coefficients(c, physics_for(n, straight_degree(c)), "sine", true);
                    SCOPED_TRACE(c.label());
                    const auto Pb = discrete(c);
                    Mat A = Pb->primal_operator(HodgePrimalOperator::DecLib)->assemble(MATAIJ);
                    Mat B = Pb->primal_operator(HodgePrimalOperator::Composed)->assemble(MATAIJ);
                    Mat T;
                    MatTranspose(A, MAT_INITIAL_MATRIX, &T);
                    PetscReal a, d, s;
                    MatNorm(A, NORM_FROBENIUS, &a);
                    MatAXPY(B, -1, A, DIFFERENT_NONZERO_PATTERN);
                    MatNorm(B, NORM_FROBENIUS, &d);
                    MatAXPY(T, -1, A, DIFFERENT_NONZERO_PATTERN);
                    MatNorm(T, NORM_FROBENIUS, &s);
                    EXPECT_LT(d, 1e-13 * a);
                    EXPECT_LT(s, 1e-13 * a);
                    MatDestroy(&T);
                    MatDestroy(&B);
                    if (!Pb->harmonic().empty()) {
                        const declib::OpPtr K = Pb->primal_operator(HodgePrimalOperator::DecLib, Pb->homogeneous_space());
                        PetscReal knorm;
                        MatNorm(A, NORM_INFINITY, &knorm);
                        const auto& H = Pb->harmonic();
                        for (const auto& h : H) {
                            declib::Form y = (*K)(h);
                            EXPECT_LT(y.norm_max(), 1e-10 * knorm * h.norm_max());
                        }
                        for (std::size_t i = 0; i < H.size(); ++i)
                            for (std::size_t j = 0; j < H.size(); ++j)
                                EXPECT_NEAR(weighted_dot(Pb->weights(), H[i], H[j]), i == j ? 1 : 0, 1e-10);
                    }
                    MatDestroy(&A);
                }
}

// Order 2 for smooth weights over dimension, degree, orientation, boundary conditions and formulation (diagonal
// tensors where the slot takes one), with the boundary-cell classes of HodgeKForms.ConvergenceMatrix.
namespace {
// Every k-form type, both formulations and every physical slot of dimension n on the boundary sets @p sets.
void weighted_convergence(int n, const std::vector<std::vector<Axis>>& sets, const std::vector<const char*>& formulations,
                          const std::vector<const char*>& orientations = {"straight", "twisted"})
{
    for (const auto& axes : sets)
        for (int k = 0; k <= n; ++k)
            for (const char* o : orientations)
                for (const char* f : formulations) {
                    Case base{n, k, o, "straight-on-primal", axes, f, "declib", n == 3 ? 6 : 16};
                    if (std::string(f) == "mixed") {
                        Case p = base;
                        p.formulation = "primal";
                        if (build(p).model->plan().solve_type.degree == 0) continue; // no mixed form
                    }
                    std::vector<HodgePhysics> physics{physics_for(n, straight_degree(base))};
                    if (n == 2 && straight_degree(base) == 1) physics.push_back(HodgePhysics::Electromagnetics);
                    for (const HodgePhysics ph : physics) {
                        Case c = base;
                        c.coefficients = coefficients(c, ph, "sine", n >= 2);
                        // The half-cell class tends to L2 order 3/2; with weights its boundary data is larger and
                        // 16 -> 32 cells is still pre-asymptotic, so measure it from 64 cells in 1D and 2D.
                        if (n <= 2 && classify(build(c).model->plan()).half_cells) c.cells = 64;
                        expect_convergence(c);
                    }
                }
}
} // namespace

TEST(HodgeCoefficients, ConvergenceMatrix1D) { weighted_convergence(1, boundary_sets(1), {"primal", "mixed"}); }

// 2D: the periodic box and the per-face mix (essential and natural faces on one domain).
TEST(HodgeCoefficients, ConvergenceMatrix2D)
{
    const auto sets = boundary_sets(2);
    weighted_convergence(2, {sets.front(), sets.back()}, {"primal", "mixed"});
}

// 3D: the per-face mix with a periodic axis, straight forms (a twisted k-form is the star conjugate of a straight
// (n-k)-form with reciprocal weights, covered in 1D and 2D), primal (the mixed form is the same discrete problem).
TEST(HodgeCoefficients, ConvergenceMatrix3D)
{
    weighted_convergence(3, {boundary_sets(3).back()}, {"primal"}, {"straight"});
}

// ---------------------------------------------------------------- eigenproblems

// The split spectrum of constant weights: unit weights give the box spectrum, and every mode is an eigenform of L_w.
TEST(HodgeCoefficients, WeightedExactModes)
{
    std::mt19937 gen(3);
    std::uniform_real_distribution<Real> U(0, 1);
    for (int n = 1; n <= 3; ++n)
        for (const auto& axes : boundary_sets(n))
            for (int k = 0; k <= n; ++k) {
                const Case c{n, k, "straight", "straight-on-primal", axes};
                SCOPED_TRACE(c.label());
                const auto ctx = context(c);
                const BoxDomain box = BoxDomain::of(*ctx);
                const auto a = exact_modes(box, k, 8);
                const auto b = weighted_exact_modes(box, k, 8, 1, 1, 1);
                ASSERT_EQ(a.size(), b.size());
                for (std::size_t i = 0; i < a.size(); ++i) EXPECT_NEAR(a[i].lambda, b[i].lambda, 1e-10 * (1 + a[i].lambda));
                const HodgeCoefficients cs = read(ctx, coefficients(c, physics_for(n, k), "constant"));
                const auto W = std::make_shared<const HodgeWeights>(
                    HodgeWeights::build(cs, n, type_of(k, "straight"), type_of(k, "straight")));
                const auto m = weighted_exact_modes(box, k, 8, W->constant_value(k - 1), W->constant_value(k),
                                                    W->constant_value(k + 1));
                EXPECT_GE(m.size(), 8u);
                for (const auto& mode : m) {
                    const WeightedForm we(mode.form, W);
                    const std::array<Real, 3> x{U(gen), U(gen), U(gen)};
                    const auto lu = eval(we.laplacian(), n, k, x);
                    const auto u = eval(mode.form.function(), n, k, x);
                    for (std::size_t i = 0; i < u.size(); ++i)
                        EXPECT_NEAR(PetscRealPart(lu[i]), mode.lambda * PetscRealPart(u[i]), 1e-9 * (1 + mode.lambda));
                }
            }
}

// Constant weights against the split exact spectrum: the harmonic zero modes and order 2.
TEST(HodgeCoefficients, ConstantWeightsSpectra)
{
    for (int n = 1; n <= 3; ++n)
        for (const auto& axes : boundary_sets(n))
            for (int k = 0; k <= n; ++k)
                for (const char* o : {"straight", "twisted"})
                    for (const char* f : {"primal", "mixed"}) {
                        Case c{n, k, o, "straight-on-primal", axes, f, "declib", n == 3 ? 6 : 16};
                        // 3D: the periodic and the mixed set, straight forms (twisted ones are their star conjugates).
                        if (n == 3 && (axes[1].low != Per || std::string(o) == "twisted")) continue;
                        if (std::string(f) == "mixed") {
                            if (n == 3 || build(Case{n, k, o, c.mapping, axes}).model->plan().solve_type.degree == 0)
                                continue;
                        }
                        c.coefficients = coefficients(c, physics_for(n, straight_degree(c)), "constant");
                        SCOPED_TRACE(c.label());
                        const Spectrum coarse = spectrum(c, 6);
                        c.cells *= 2;
                        const Spectrum fine = spectrum(c, 6);
                        ASSERT_GE(fine.exact.size(), 6u);
                        ASSERT_GE(fine.computed.size(), 6u);
                        int zeros = 0;
                        Real worst_rate = 10, worst = 0;
                        for (std::size_t i = 0; i < 6; ++i) {
                            const Real l = fine.exact[i];
                            if (l == 0) {
                                ++zeros;
                                EXPECT_LT(std::abs(fine.computed[i]), 1e-8);
                                continue;
                            }
                            const Real ec = std::abs(coarse.computed[i] - l) / l, ef = std::abs(fine.computed[i] - l) / l;
                            worst = std::max(worst, ef);
                            if (ec > 1e-10) worst_rate = std::min(worst_rate, rate(ec, ef));
                        }
                        EXPECT_EQ(zeros, std::min(fine.harmonic, 6));
                        EXPECT_GT(worst_rate, 1.8);
                        EXPECT_LT(worst, 0.3);
                        EXPECT_LT(fine.residual, 1e-8);
                    }
}

// Variable weights, each level against the next (self-convergence), smooth and layered coefficients, the harmonic
// zero modes. Layers have an exact spectrum too, smooth coefficients none.
namespace {
void weighted_self_convergence(int n, const std::vector<std::vector<Axis>>& sets)
{
    for (const auto& axes : sets)
            for (int k = 0; k <= n; ++k)
                for (const char* o : {"straight", "twisted"})
                    for (const char* kind : {"sine", "layers"}) {
                        // Measured between 32/64/128 (2D) and 64/128/256 (1D) cells, where near-degenerate
                        // eigenvalues have separated.
                        Case c{n, k, o, "straight-on-primal", axes, "primal", "declib", n == 1 ? 64 : 32};
                        c.coefficients = coefficients(c, physics_for(n, straight_degree(c)), kind, n >= 2);
                        SCOPED_TRACE(c.label());
                        std::vector<Spectrum> s;
                        for (int level = 0; level < 3; ++level, c.cells *= 2) s.push_back(spectrum(c, 6));
                        const bool layered = std::string(kind) == "layers";
                        EXPECT_EQ(s.back().exact.empty(), !layered);
                        Real worst = 10;
                        for (std::size_t i = 0; layered && i < 6; ++i) {
                            const Real l = s[2].exact[i];
                            const Real e1 = std::abs(s[1].computed[i] - l), e2 = std::abs(s[2].computed[i] - l);
                            EXPECT_LT(e2, 5e-3 * l + 1e-8) << i;
                            if (e1 > 1e-9 * (1 + l)) worst = std::min(worst, rate(e1, e2));
                        }
                        for (std::size_t i = 0; i < 6; ++i) {
                            if (std::abs(s[2].computed[i]) < 1e-8) continue; // a harmonic zero mode
                            const Real d0 = std::abs(s[0].computed[i] - s[1].computed[i]);
                            const Real d1 = std::abs(s[1].computed[i] - s[2].computed[i]);
                            if (d0 > 1e-10 * std::abs(s[2].computed[i])) worst = std::min(worst, rate(d0, d1));
                        }
                        int zeros = 0;
                        for (std::size_t i = 0; i < 6; ++i) zeros += std::abs(s[2].computed[i]) < 1e-8;
                        EXPECT_EQ(zeros, std::min(s[2].harmonic, 6));
                        EXPECT_GT(worst, 1.8);
                    }
}
} // namespace

TEST(HodgeCoefficients, VariableWeightsSelfConverge1D) { weighted_self_convergence(1, boundary_sets(1)); }

// 2D: the periodic box and the per-face mix.
TEST(HodgeCoefficients, VariableWeightsSelfConverge2D)
{
    const auto sets = boundary_sets(2);
    weighted_self_convergence(2, {sets.front(), sets.back()});
}

// An eigen run writes the physical coefficients (not inverted) at the primal cell centres to fields.h5, and a
// checkpoint coefficient reads them back.
TEST(HodgeCoefficients, CoefficientFields)
{
    if (!declib::CheckpointFile::available()) GTEST_SKIP() << "DecLib++ built without HDF5";
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "gemina-hodge-coefficient-fields";
    PetscMPIInt rank;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (rank == 0) fs::remove_all(dir);
    PetscBarrier(nullptr);
    Case c{2, 1, "straight", "straight-on-primal", {EE, P}, "primal", "declib", 8};
    c.source = "none";
    c.coefficients = "{physics: electromagnetics, permittivity: [{shape: layers, axis: 0, interfaces: [0.5], "
                     "values: [1, 4]}, 2], permeability: 3}";
    std::string text = config(c, "eigen: {count: 4, target: -1}", "homogeneous");
    text += "output: {directory: " + dir.string() + "}\n";
    declib::FormType eps_type, mu_type;
    {
        EigenRun run(PETSC_COMM_WORLD, Config::load_string(text));
        run.run();
        EXPECT_EQ(run.exact_eigenvalues().size(), 4u); // layers along one axis
        const auto fields = run.system().static_fields();
        ASSERT_EQ(fields.size(), 2u);
        for (const auto& [name, f] : fields) {
            if (name == "coefficient_permittivity") eps_type = f.type();
            else {
                EXPECT_EQ(name, "coefficient_permeability");
                mu_type = f.type();
            }
        }
        EXPECT_EQ(eps_type.degree, 0);
        EXPECT_EQ(eps_type.bundle.rank(), 2);
    }
    auto in = declib::CheckpointFile::open(PETSC_COMM_WORLD, (dir / "fields.h5").string(), declib::FileMode::Read);
    const auto M = in->load_manifold("mesh");
    const auto Vt = M->space(eps_type);
    const declib::Form eps = in->load(Vt, "coefficient_permittivity");
    const declib::Form want = Vt->from_function([](std::span<const Real> x, std::span<Scalar> v) {
        v[0] = x[0] < 0.5 ? 1 : 4;
        v[1] = 2;
    });
    EXPECT_LT(diff_max(eps, want), 1e-14);
    const auto Vs = M->space(mu_type);
    EXPECT_NEAR(in->load(Vs, "coefficient_permeability").norm_max(), 3, 1e-14);
    in->close();
    // The saved permittivity read back as a checkpoint coefficient gives the same spectrum.
    Case d = c;
    d.coefficients = "{physics: electromagnetics, permittivity: {checkpoint: " + (dir / "fields.h5").string() +
                     ", dataset: coefficient_permittivity}, permeability: 3}";
    const Spectrum a = spectrum(c, 4), b = spectrum(d, 4);
    ASSERT_EQ(a.computed.size(), b.computed.size());
    for (std::size_t i = 0; i < a.computed.size(); ++i) EXPECT_NEAR(a.computed[i], b.computed[i], 1e-10 * (1 + a.computed[i]));
    PetscBarrier(nullptr);
    if (rank == 0) fs::remove_all(dir);
}
