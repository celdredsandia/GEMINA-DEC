// Full tensor coefficients of hodge-laplacian and the exact spectra of layered and anisotropic boxes: the 1D problem of
// the layers, the separation in 2D and 3D, plane waves, the tensor's place in each degree and orientation, and the
// equivalence of a map with the tensor that it pulls back.
#include <cmath>
#include <filesystem>
#include <numbers>

#include <declib/geometry/material.hpp>
#include <declib/io/checkpoint.hpp>

#include "gemina/ic/layered_spectrum.hpp"
#include "gemina/system/components.hpp"
#include "hodge_case.hpp"

using namespace gemina;
using namespace gemina::test::hodge;

namespace {

constexpr Real pi = std::numbers::pi_v<Real>;

AxisBoundary ends(const Axis& a) { return {a.low, a.high}; }

BoxDomain box_of(const std::vector<Axis>& axes, const std::vector<Real>& lengths)
{
    BoxDomain b;
    b.dim = static_cast<int>(axes.size());
    b.lengths = lengths;
    b.origin.assign(axes.size(), 0);
    for (const Axis& a : axes) b.boundary.push_back(ends(a));
    return b;
}

void expect_equal(const std::vector<Real>& a, const std::vector<Real>& b, Real tolerance = 1e-11)
{
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) EXPECT_NEAR(a[i], b[i], tolerance * std::max<Real>(1, b[i])) << i;
}

std::string mesh(int n, int cells, const std::string& extra = "", const std::string& host = "straight")
{
    std::string c = std::to_string(cells);
    for (int a = 1; a < n; ++a) c += ", " + std::to_string(cells);
    return "mesh: {dim: " + std::to_string(n) + ", cells: [" + c + "], stencil_width: 4, periodic: true, grid_mapping: " + host + "-on-primal" + extra + "}\n";
}

std::string model(int k, const std::string& orientation, const std::string& star, const std::string& coefficients, const std::string& source)
{
    // The complex that hosts the form is the primal one.
    return "model: {type: hodge-laplacian, source: " + source + (k > 0 ? ", formulation: mixed" : "") + ", hodge_star: " + star +
           ", variables: {u: {degree: " + std::to_string(k) + ", orientation: " + orientation + "}}" +
           (coefficients.empty() ? "" : ", coefficients: " + coefficients) + "}\n" +
           "initial-conditions: {name: hodge-manufactured, params: {family: trig}}\n";
}

struct Values {
    std::vector<Real> computed, exact;
};

Values eigenvalues(const std::string& text, int count = 8)
{
    EigenRun run(PETSC_COMM_WORLD, Config::load_string(text + "eigen: {count: " + std::to_string(count) + ", target: -1}\n"));
    run.run();
    return {run.eigenvalues(), run.exact_eigenvalues()};
}

Real largest_error(const std::vector<Real>& a, const std::vector<Real>& b)
{
    EXPECT_EQ(a.size(), b.size());
    Real e = 0;
    for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) e = std::max(e, std::abs(a[i] - b[i]) / std::max<Real>(1, b[i]));
    return e;
}

const std::string whitney = "{scheme: galerkin}", mgd4 = "{scheme: galerkin, order: 4}", averaged = "{scheme: metric-averaged}",
                  geometric = "{scheme: discrete-geometric}", collocation4 = "{scheme: collocation, order: 4}";

class HodgeTensors : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

// One material cut into layers of any thickness has the eigenvalues of a string, double ones included.
TEST_F(HodgeTensors, LayersOfOneMaterial)
{
    const Real L = 1.7, p = 3, r = 0.5, q = 2;
    std::vector<Layer1D> layers;
    for (const Real h : {0.3, 0.05, 0.85, 0.5}) layers.push_back({h, p, q, r});
    const Real cutoff = 4000;
    for (const Axis& b : {P, EE, NN, EN, NE}) {
        std::vector<Real> want;
        for (const Real w : box_frequencies(ends(b), L, 100))
            if (const Real l = (p * w * w + q) / r; l <= cutoff) want.push_back(l);
        expect_equal(layered_eigenvalues(layers, ends(b), cutoff), want, 1e-12);
    }
}

// Two materials between walls: the closed condition tan(w1 h1) / (p1 w1) + tan(w2 h2) / (p2 w2) = 0, as many as it
// has roots, and a barrier that waves tunnel through, whose nearly double eigenvalues are both there.
TEST_F(HodgeTensors, TwoLayersAndABarrier)
{
    const std::vector<Layer1D> two{{0.4, 1, 0, 1}, {0.6, 5, 0, 2}};
    const auto v = layered_eigenvalues(two, ends(EE), 2000);
    ASSERT_GT(v.size(), 8u);
    const auto condition = [](Real l) {
        const Real w1 = std::sqrt(l), w2 = std::sqrt(l * 2 / 5);
        return std::sin(w1 * 0.4) * std::cos(w2 * 0.6) * 5 * w2 / w1 + std::sin(w2 * 0.6) * std::cos(w1 * 0.4);
    };
    for (const Real l : v) EXPECT_NEAR(condition(l), 0, 1e-11);
    // As many as the condition has changes of sign.
    std::size_t changes = 0;
    for (int i = 1; i < 20000; ++i) changes += condition(0.1 * i) * condition(0.1 * (i + 1)) < 0;
    EXPECT_EQ(v.size(), changes);

    const std::vector<Layer1D> barrier{{1, 1, 0, 1}, {0.5, 1, 900, 1}, {1, 1, 0, 1}};
    const auto w = layered_eigenvalues(barrier, ends(EE), 100);
    ASSERT_EQ(w.size(), 6u); // three pairs
    for (std::size_t i = 0; i < w.size(); i += 2) EXPECT_LT(w[i + 1] - w[i], 1e-4 * w[i]);
    for (std::size_t i = 2; i < w.size(); i += 2) EXPECT_GT(w[i] - w[i - 1], 1);
    // A wall that is thousands of decay lengths thick does not overflow.
    const auto thick = layered_eigenvalues({{1, 1, 0, 1}, {1, 1, 1e8, 1}, {1, 1, 0, 1}}, ends(P), 50);
    ASSERT_EQ(thick.size(), 4u); // the box of length 2 between its sides
    for (std::size_t i = 0; i < 4; ++i) EXPECT_NEAR(std::sqrt(thick[i]), static_cast<Real>(i + 1) * pi / 2, 1e-3 * static_cast<Real>(i + 1));
}

// Scalar constants, given as layers: the box modes split and scaled, for every degree and set of walls.
TEST_F(HodgeTensors, LayeredSpectrumOfConstants)
{
    const std::array<Real, 4> w{2, 3, 7, 0.5};
    for (int n = 1; n <= 3; ++n)
        for (const auto& axes : boundary_sets(n)) {
            const BoxDomain box = box_of(axes, {1, 1.3, 0.8});
            BoxDomain b = box;
            b.lengths.resize(static_cast<std::size_t>(n));
            for (int k = 0; k <= n; ++k)
                for (int axis = 0; axis < n; ++axis) {
                    SCOPED_TRACE("n=" + std::to_string(n) + " k=" + std::to_string(k) + " axis " + std::to_string(axis));
                    const auto at = [&](int j) { return j < 0 || j > n ? Real(1) : w[static_cast<std::size_t>(j)]; };
                    std::vector<Real> want;
                    for (const auto& m : weighted_exact_modes(b, k, 20, at(k - 1), at(k), at(k + 1))) want.push_back(m.lambda);
                    want.resize(20);
                    const Real L = b.lengths[static_cast<std::size_t>(axis)];
                    expect_equal(layered_spectrum(b, k, 20, axis, {0.25 * L, 0.75 * L}, [&](int j, unsigned, std::size_t) { return at(j); }), want);
                }
        }
}

// Plane waves with constant weights: the same split on a periodic box, and tensors that act differently on every
// axis against the layered solver, which separates them.
TEST_F(HodgeTensors, PlaneWaves)
{
    const std::array<Real, 4> w{2, 3, 7, 0.5};
    const auto identity = [](std::size_t m, const std::function<Real(std::size_t)>& d) {
        std::vector<Real> a(m * m, 0);
        for (std::size_t i = 0; i < m; ++i) a[i * m + i] = d(i);
        return a;
    };
    for (int n = 1; n <= 3; ++n) {
        BoxDomain b = box_of(std::vector<Axis>(static_cast<std::size_t>(n), P), {1, 1.3, 0.8});
        b.lengths.resize(static_cast<std::size_t>(n));
        for (int k = 0; k <= n; ++k) {
            SCOPED_TRACE("n=" + std::to_string(n) + " k=" + std::to_string(k));
            const auto at = [&](int j) { return j < 0 || j > n ? Real(1) : w[static_cast<std::size_t>(j)]; };
            std::vector<Real> want;
            for (const auto& m : weighted_exact_modes(b, k, 30, at(k - 1), at(k), at(k + 1))) want.push_back(m.lambda);
            want.resize(30);
            const auto size = [n](int j) { return static_cast<std::size_t>(binomial(n, j)); };
            expect_equal(plane_wave_spectrum(b, k, 30, [&](int j) { return identity(size(j), [&](std::size_t) { return at(j); }); }), want);
            // Weights that are alike along x and y only.
            const auto uniaxial = [&](int j, unsigned mask) { return at(j) * ((mask >> (n - 1)) & 1u ? 4 : 1); };
            expect_equal(plane_wave_spectrum(b, k, 30,
                                             [&](int j) {
                                                 const auto masks = basis_masks(n, j);
                                                 return identity(size(j), [&](std::size_t i) { return uniaxial(j, masks[i]); });
                                             }),
                         layered_spectrum(b, k, 30, n - 1, {b.lengths.back()}, [&](int j, unsigned mask, std::size_t) { return uniaxial(j, mask); }));
        }
    }
}

// A shear is a constant tensor of determinant 1: the lattice of the sheared mesh.
TEST_F(HodgeTensors, ShearIsATensor)
{
    const Real s = 0.3;
    const auto ctx = DecContext::create(PETSC_COMM_WORLD, Config::load_string(mesh(2, 16, ", geometry: {type: sheared, shear: 0.3}")).child("mesh"));
    const std::vector<Real> K{1 + s * s, -s, -s, 1};
    const BoxDomain b = box_of({P, P}, {1, 1});
    for (int k = 0; k <= 2; ++k)
        expect_equal(plane_wave_spectrum(b, k, 30, [&](int j) { return j == 1 ? K : std::vector<Real>{1}; }), exact_spectrum(*ctx, k, 30));
}

// The matrix of a full tensor with zeros off the diagonal is the diagonal tensor's, and a reciprocal the inverse, with
// derivatives.
TEST_F(HodgeTensors, MatrixOfTheWeights)
{
    for (int n = 2; n <= 3; ++n) {
        const auto ctx = DecContext::create(PETSC_COMM_WORLD, Config::load_string(mesh(n, 16)).child("mesh"));
        const auto read = [&](const std::string& t) {
            return HodgeCoefficients::read(Config::load_string("c: {physics: diffusion, density: 2, conductivity: " + t + "}").child("c"), *ctx);
        };
        const auto sine = [&](Real mean, Real amplitude, Real phase) {
            return "{shape: sine, background: " + std::to_string(mean) + ", amplitude: " + std::to_string(amplitude) + ", wavenumbers: " +
                   (n == 2 ? "[1, 1]" : "[1, 1, 2]") + ", phase: " + std::to_string(phase) + "}";
        };
        const std::string a = sine(2, 0.4, 0.3), b = sine(3, 0.5, 0.9), c = sine(1.5, 0.3, 1.7), o = sine(0.2, 0.3, 0.5);
        const auto diagonal = read(n == 2 ? "[" + a + ", " + b + "]" : "[" + a + ", " + b + ", " + c + "]");
        const auto same = read(n == 2 ? "[" + a + ", 0, " + b + "]" : "[" + a + ", 0, 0, " + b + ", 0, " + c + "]");
        const auto full = read(n == 2 ? "[" + a + ", " + o + ", " + b + "]" : "[" + a + ", " + o + ", -0.3, " + b + ", " + o + ", " + c + "]");
        EXPECT_FALSE(same.by_name.at("conductivity").couples_axes(n));
        EXPECT_TRUE(full.by_name.at("conductivity").couples_axes(n));
        const std::array<Real, 3> x{0.31, 0.57, 0.23};
        const auto m = static_cast<std::size_t>(n);
        for (const auto orientation : {declib::Orientation::Straight, declib::Orientation::Twisted})
            for (const int k : {0, n - 1, n}) {
                const declib::FormType type{k, orientation, declib::Bundle::scalar()};
                if (orientation == declib::Orientation::Twisted && k == n - 1 && n == 3) continue; // no proxy
                const int j = k == 0 ? 1 : n - 1; // where the conductivity sits
                if (k == n - 1 && orientation == declib::Orientation::Twisted) continue;
                SCOPED_TRACE("n=" + std::to_string(n) + " k=" + std::to_string(k));
                const HodgeWeights D = HodgeWeights::build(diagonal, n, type, type), S = HodgeWeights::build(same, n, type, type),
                                   F = HodgeWeights::build(full, n, type, type);
                ASSERT_TRUE(F.full_tensor(j));
                const auto d = S.matrix(j, x.data());
                const auto masks = basis_masks(n, j);
                for (std::size_t i = 0; i < m; ++i) {
                    const ScalarJet want = D.factor(j, masks[i], x.data());
                    EXPECT_NEAR(d[i * m + i].v, want.v, 1e-14);
                    for (std::size_t e = 0; e < m; ++e)
                        for (std::size_t g = 0; g < m; ++g) EXPECT_NEAR(d[i * m + i].H[e][g], want.H[e][g], 1e-11);
                }
                // First and second derivatives against differences.
                const auto f = F.matrix(j, x.data());
                const Real h = 1e-5;
                for (std::size_t e = 0; e < m; ++e) {
                    auto lo = x, hi = x;
                    lo[e] -= h, hi[e] += h;
                    const auto fl = F.matrix(j, lo.data()), fh = F.matrix(j, hi.data());
                    for (std::size_t i = 0; i < m * m; ++i) {
                        EXPECT_NEAR(f[i].g[e], (fh[i].v - fl[i].v) / (2 * h), 1e-6);
                        for (std::size_t g = 0; g < m; ++g) EXPECT_NEAR(f[i].H[e][g], (fh[i].g[g] - fl[i].g[g]) / (2 * h), 1e-4);
                    }
                }
            }
    }
}

// Constant tensors at an angle to the grid, for every degree, orientation and physics and the stars that couple the
// axes: the plane waves of the box. A tensor read on the wrong proxy or not inverted converges to other numbers.
TEST_F(HodgeTensors, SpectraOfConstantTensors)
{
    const std::string K = "[2, 0.7, 1]";
    struct Kind {
        int k;
        std::string orientation, coefficients;
    };
    const std::vector<Kind> kinds{{0, "straight", "{physics: diffusion, density: 2, conductivity: " + K + "}"},
                                  {0, "twisted", "{physics: diffusion, density: 2, conductivity: " + K + "}"},
                                  {1, "straight", "{physics: diffusion, gauge: 0.5, density: 2, conductivity: " + K + "}"},
                                  {1, "twisted", "{physics: diffusion, gauge: 0.5, density: 2, conductivity: " + K + "}"},
                                  {1, "straight", "{physics: electromagnetics, gauge: 0.5, permeability: 2, permittivity: " + K + "}"},
                                  {1, "twisted", "{physics: electromagnetics, gauge: 0.5, permeability: 2, permittivity: " + K + "}"},
                                  {2, "straight", "{physics: diffusion, density: 2, conductivity: " + K + "}"},
                                  {2, "twisted", "{physics: electromagnetics, permittivity: " + K + "}"}};
    for (const Kind& c : kinds)
        for (const std::string& star : {whitney, mgd4, averaged, geometric, collocation4}) {
            SCOPED_TRACE(star + " k=" + std::to_string(c.k) + " " + c.orientation + " " + c.coefficients);
            const auto at = [&](int cells) {
                const Values v = eigenvalues(mesh(2, cells, "", c.orientation) + model(c.k, c.orientation, star, c.coefficients, "none"));
                return largest_error(v.computed, v.exact);
            };
            const Real coarse = at(16), fine = at(24);
            PetscPrintf(PETSC_COMM_WORLD, "  k=%d %-8s %-34s %.2e %.2e order %.2f\n", c.k, c.orientation.c_str(), star.c_str(), coarse, fine,
                        std::log(coarse / fine) / std::log(1.5));
            EXPECT_LT(fine, 0.06);
            EXPECT_GT(std::log(coarse / fine) / std::log(1.5), 1.7);
        }
}

// 3D: tensors with all six entries.
TEST_F(HodgeTensors, SpectraOfConstantTensors3D)
{
    const std::string K = "[2, 0.4, 0.3, 1, -0.2, 1.5]";
    for (const auto& [k, coefficients] : std::vector<std::pair<int, std::string>>{
             {0, "{physics: diffusion, density: 2, conductivity: " + K + "}"},
             {1, "{physics: electromagnetics, permittivity: " + K + ", permeability: [1, 0.2, 0, 2, 0.1, 1]}"}}) {
        const auto v = eigenvalues(mesh(3, 8) + model(k, "straight", mgd4, coefficients, "none"), 6);
        const Real e = largest_error(v.computed, v.exact);
        PetscPrintf(PETSC_COMM_WORLD, "  3D k=%d %.2e\n", k, e);
        EXPECT_LT(e, 0.01);
    }
}

// 3D layers of a uniaxial tensor: 1- and 2-forms separate into the two polarizations of a layered medium, whose
// fluxes and intensities jump in different ways at the interface.
TEST_F(HodgeTensors, LayersIn3D)
{
    const auto layers = [](const std::string& a, const std::string& b) { return "{shape: layers, axis: z, interfaces: [0.5], values: [" + a + ", " + b + "]}"; };
    const std::string t = layers("1", "4"), z = layers("2", "1");
    for (const int k : {1, 2})
        for (const auto& axes : {std::vector<Axis>{P, P, P}, std::vector<Axis>{EN, P, NE}}) {
            Case c{3, k, "straight", "straight-on-primal", axes, "primal", "declib", 8};
            c.coefficients = "{physics: electromagnetics, gauge: 2, permittivity: [" + t + ", " + t + ", " + z + "], permeability: " + layers("3", "1") + "}";
            if (k == 2) c.coefficients = "{physics: electromagnetics, gauge: 2, permeability: [" + t + ", " + t + ", " + z + "]}";
            SCOPED_TRACE(c.label());
            const auto coarse = gemina::test::hodge::spectrum(c, 8);
            c.cells = 16;
            const auto fine = gemina::test::hodge::spectrum(c, 8);
            const Real a = largest_error(coarse.computed, coarse.exact), b = largest_error(fine.computed, fine.exact);
            PetscPrintf(PETSC_COMM_WORLD, "  3D layers k=%d %.2e %.2e order %.2f\n", k, a, b, std::log2(a / b));
            EXPECT_GT(std::log2(a / b), 1.8);
            EXPECT_LT(b, 0.03);
        }
    // Tensors that differ along x and y do not separate.
    const std::array<std::vector<Real>, 2> w{std::vector<Real>{1, 2, 3}, std::vector<Real>{1, 1, 1}};
    const auto weight = [&](int j, unsigned mask, std::size_t) { return j == 1 ? w[0][static_cast<std::size_t>(component_index(3, mask))] : Real(1); };
    const BoxDomain b = box_of({P, P, P}, {1, 1, 1});
    EXPECT_TRUE(layered_spectrum(b, 1, 4, 2, {1}, weight).empty());
    EXPECT_EQ(layered_spectrum(b, 0, 4, 2, {1}, weight).size(), 4u);
}

// A tensor that varies: source problems with the exact weighted Laplacian.
TEST_F(HodgeTensors, SourceProblemsConverge)
{
    const std::string w = ", wavenumbers: [1, 1], phase: [0.3, 0.7]}";
    const std::string K = "[{shape: sine, background: 2, amplitude: 0.4" + w + ", {shape: sine, background: 0.3, amplitude: 0.3" + w +
                          ", {shape: sine, background: 1.5, amplitude: -0.3" + w + "]";
    for (const std::string orientation : {"straight", "twisted"})
        for (const auto& [k, coefficients] : std::vector<std::pair<int, std::string>>{
                 {0, "{physics: diffusion, density: 2, conductivity: " + K + "}"},
                 {1, "{physics: diffusion, gauge: 0.5, density: 2, conductivity: " + K + "}"},
                 {1, "{physics: electromagnetics, gauge: 0.5, permeability: 2, permittivity: " + K + "}"},
                 {2, orientation == "straight" ? "{physics: diffusion, density: 2, conductivity: " + K + "}"
                                               : "{physics: electromagnetics, permittivity: " + K + "}"}})
            for (const auto& [star, order] : {std::pair{whitney, 1.8}, std::pair{mgd4, 3.4}}) {
                SCOPED_TRACE(star + " k=" + std::to_string(k) + " " + orientation + " " + coefficients);
                const auto at = [&](int cells) {
                    SteadyRun run(PETSC_COMM_WORLD, Config::load_string(mesh(2, cells, "", orientation) +
                                                                        model(k, orientation, star, coefficients, "manufactured") + "steady: {rtol: 1e-11}\n"));
                    run.run();
                    const StatsRow& r = run.history().back();
                    return r.get(r.contains("error_weighted_u") ? "error_weighted_u" : "error_weighted_star_u");
                };
                const Real coarse = at(16), fine = at(32);
                PetscPrintf(PETSC_COMM_WORLD, "  k=%d %-8s %-34s %.2e %.2e order %.2f\n", k, orientation.c_str(), star.c_str(), coarse, fine,
                            std::log2(coarse / fine));
                EXPECT_GT(std::log2(coarse / fine), order);
                EXPECT_LT(fine, 0.02);
            }
}

// The defaults of the block solver reach the blocks of the diagonal star too: one factorization solves the exact Schur
// complement, for any ratio of the tensor and with harmonic forms.
TEST_F(HodgeTensors, DiagonalStarSolvesAnisotropicProblemsDirectly)
{
#if !defined(PETSC_HAVE_MUMPS)
    GTEST_SKIP() << "PETSc built without MUMPS";
#endif
    const std::string K = "[1000, 1]", walls = "mesh: {dim: 2, cells: [32, 32], stencil_width: 4, periodic: false, grid_mapping: straight-on-primal, "
                                               "boundaries: {default: essential}}\n";
    for (const auto& [k, coefficients] : {std::pair{1, "{physics: electromagnetics, permittivity: " + K + "}"}, std::pair{2, "{physics: diffusion, conductivity: " + K + "}"}})
        for (const bool periodic : {true, false}) {
            SCOPED_TRACE("k=" + std::to_string(k) + (periodic ? " periodic" : " walls"));
            SteadyRun run(PETSC_COMM_WORLD, Config::load_string((periodic ? mesh(2, 32) : walls) + model(k, "straight", "{scheme: diagonal}", coefficients, "manufactured") +
                                                                "steady: {rtol: 1e-11, cost: true}\n"));
            run.run();
            const StatsRow& r = run.history().back();
            EXPECT_LE(r.get("linear_iterations"), 4);
            EXPECT_LE(r.get("block_1_iterations"), 20);
            EXPECT_LT(r.get("error_weighted_u"), 0.3);
        }
}

// A map is a change of coefficients: the wavy grid with unit weights and the uniform grid with weights det J on
// functions, det J J^-1 J^-T on 1-forms and 1 / det J on 2-forms both have the spectrum of the box. The tensor comes
// from a checkpoint, which also covers reading one back.
TEST_F(HodgeTensors, PulledBackTensorOfAMap)
{
    if (!declib::CheckpointFile::available()) GTEST_SKIP() << "DecLib++ built without HDF5";
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / "gemina-hodge-pulled-back";
    PetscMPIInt rank;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (rank == 0) fs::create_directories(dir);
    PetscBarrier(nullptr);
    const Real a = 0.05;
    const auto jacobian = [a](std::span<const Real> x) {
        const Real sx = 2 * pi * a * std::cos(2 * pi * x[0]) * std::sin(2 * pi * x[1]);
        const Real sy = 2 * pi * a * std::sin(2 * pi * x[0]) * std::cos(2 * pi * x[1]);
        return std::array<Real, 4>{1 + sx, sy, sx, 1 + sy};
    };
    const std::vector<Real> exact = [] {
        std::vector<Real> v;
        for (const auto& m : exact_modes(box_of({P, P}, {1, 1}), 1, 10)) v.push_back(m.lambda);
        v.resize(10);
        return v;
    }();
    std::array<std::array<Real, 2>, 2> e{};
    for (std::size_t level = 0; level < 2; ++level) {
        const int cells = level == 0 ? 16 : 32;
        const std::string file = (dir / ("map" + std::to_string(cells) + ".h5")).string();
        {
            const auto ctx = DecContext::create(PETSC_COMM_WORLD, Config::load_string(mesh(2, cells)).child("mesh"));
            const auto& G = ctx->manifold().geometry_ptr();
            const auto det = declib::Material::from_function(G, [&](std::span<const Real> x, std::span<Real> v) {
                const auto J = jacobian(x);
                v[0] = J[0] * J[3] - J[1] * J[2];
            });
            const auto tensor = declib::Material::from_function(G, [&](std::span<const Real> x, std::span<Real> v) {
                // det J J^-1 J^-T = adj(J) adj(J)^T / det J
                const auto J = jacobian(x);
                const Real d = J[0] * J[3] - J[1] * J[2];
                v[0] = (J[3] * J[3] + J[1] * J[1]) / d;
                v[1] = -(J[3] * J[2] + J[1] * J[0]) / d;
                v[2] = (J[2] * J[2] + J[0] * J[0]) / d;
            }, 3);
            auto out = declib::CheckpointFile::open(PETSC_COMM_WORLD, file, declib::FileMode::Write);
            out->save(ctx->manifold(), "mesh");
            out->save(det->cell_values(ctx->manifold()), "det");
            out->save(tensor->cell_values(ctx->manifold()), "tensor");
            out->close();
        }
        const auto field = [&](const std::string& name) { return "{checkpoint: " + file + ", dataset: " + name + "}"; };
        const Values wavy = eigenvalues(mesh(2, cells, ", geometry: {type: wavy, amplitude: 0.05}") + model(1, "straight", whitney, "", "none"), 10);
        const Values pulled = eigenvalues(mesh(2, cells) + model(1, "straight", whitney,
                                                                 "{physics: electromagnetics, gauge: " + field("det") + ", permittivity: " +
                                                                     field("tensor") + ", permeability: " + field("det") + "}", "none"), 10);
        EXPECT_TRUE(pulled.exact.empty());
        e[level] = {largest_error(wavy.computed, exact), largest_error(pulled.computed, exact)};
    }
    PetscPrintf(PETSC_COMM_WORLD, "  map %.2e %.2e  tensor %.2e %.2e\n", e[0][0], e[1][0], e[0][1], e[1][1]);
    for (std::size_t i = 0; i < 2; ++i) {
        EXPECT_LT(e[1][i], 0.02);
        EXPECT_GT(std::log2(e[0][i] / e[1][i]), 1.8);
    }
    PetscBarrier(nullptr);
    if (rank == 0) fs::remove_all(dir);
}

// Coefficients that jump. The checkerboard: Dauge's Maxwell eigenvalues on the square of side 2 (four times larger here),
// of which the second belongs to a singular field. The small gauge moves the gradients out of the way. Whitney's
// forms may jump at cell faces and keep second order.
TEST_F(HodgeTensors, CheckerboardMatchesDauge)
{
    const std::array<Real, 3> dauge{3.317548763415, 3.366324157260, 6.186389562488};
    const auto errors = [&](int cells, const std::string& star) {
        std::string m = mesh(2, cells);
        m.replace(m.find("periodic: true"), 14, "periodic: false, boundaries: {default: essential}");
        const auto v = eigenvalues(m + model(1, "straight", star, "{physics: electromagnetics, gauge: 0.02, permittivity: {shape: checkerboard, values: [0.5, 1]}}", "none"), 4);
        EXPECT_TRUE(v.exact.empty());
        std::array<Real, 3> e{};
        for (std::size_t i = 0; i < 3; ++i) e[i] = std::abs(v.computed.at(i) / 4 - dauge[i]) / dauge[i];
        return e;
    };
    for (const std::string& star : {std::string("{scheme: diagonal}"), whitney}) {
        const auto a = errors(16, star), b = errors(32, star);
        for (const std::size_t i : {0, 2}) EXPECT_NEAR(std::log2(a[i] / b[i]), 2, 0.1) << star << " " << i;
        for (const Real e : b) EXPECT_LT(e, 3e-3) << star;
    }
}

// An interface between grid planes: one value per cell moves it to a plane, the profile at every point does not.
TEST_F(HodgeTensors, SamplingOfAnInterface)
{
    const auto error = [&](const std::string& sampling) {
        const auto v = eigenvalues(mesh(2, 16) + model(1, "straight", "{scheme: diagonal}", "{physics: electromagnetics, allow_misaligned: true" + sampling +
                                                       ", permittivity: {shape: layers, axis: x, interfaces: [0.2871, 0.6437], values: [1, 10, 1]}}", "none"));
        return largest_error(v.computed, v.exact);
    };
    const Real cells = error(", sampling: cells"), points = error(", sampling: points");
    EXPECT_NEAR(cells, error(""), 1e-9); // the default; equal up to the parallel factorization
    PetscPrintf(PETSC_COMM_WORLD, "  cells %.2e points %.2e\n", cells, points);
    EXPECT_GT(cells, 2 * points);
    EXPECT_LT(points, 0.06);
}

// Stars that do not couple the axes refuse, naming the coefficient. Zeros off the diagonal are fine for all.
TEST_F(HodgeTensors, Refusals)
{
    const auto build = [](const std::string& star, const std::string& K) {
        SteadyRun run(PETSC_COMM_WORLD, Config::load_string(mesh(2, 16) + model(0, "straight", star, "{physics: diffusion, conductivity: " + K + "}", "manufactured") +
                                                            "steady: {}\n"));
    };
    for (const std::string star : {"{scheme: diagonal}", "{scheme: high-order, order: 4}"})
        try {
            build(star, "[2, 0.5, 1]");
            ADD_FAILURE() << star;
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find("coefficients.conductivity"), std::string::npos) << e.what();
        }
    EXPECT_NO_THROW(build("{scheme: diagonal}", "[2, 0, 1]"));
    EXPECT_NO_THROW(build(whitney, "[2, 0.5, 1]"));
}
