// The `hodge_star` block of `hodge-laplacian`: spectra of every star against the numbers of the stand-alone program
// of reports/hodge-laplacian, source problems, harmonic forms, and what is refused.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

#include <declib/operators/exterior_derivative.hpp>
#include <declib/solvers/eigen_solver.hpp>
#include <petscvec.h>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/hodge_options.hpp"
#include "gemina/models/hodge_laplacian.hpp"
#include "gemina/models/hodge_preconditioner.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/eigen_run.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/system/steady_run.hpp"

using namespace gemina;

namespace {

/// The `hodge_star` block of a star named as in the study.
std::string block(const std::string& star)
{
    if (star == "whitney") return "{scheme: galerkin}";
    const auto dash = star.rfind('-');
    const std::string family = star.substr(0, dash), order = star.substr(dash + 1);
    if (order != "4" && order != "6") return "{scheme: " + star + "}";
    if (family == "mgd") return "{scheme: galerkin, order: " + order + "}";
    if (family == "collocation") return "{scheme: collocation, order: " + order + "}";
    if (family == "split") return "{scheme: collocation, order: " + order + ", metric_stencil: split}";
    return "{scheme: high-order, order: " + order + ", variant: " + family + "}";
}

/// The `mesh` section of a grid of the study: @p n cells per axis of the unit box.
std::string mesh(int dim, int n, const std::string& grid, const std::string& boundary)
{
    std::string cells = "[";
    for (int a = 0; a < dim; ++a) cells += (a ? ", " : "") + std::to_string(n);
    std::string m = "mesh: {dim: " + std::to_string(dim) + ", cells: " + cells + "], stencil_width: " + (dim == 3 ? "4" : "7") + ", grid_mapping: straight-on-primal, periodic: " +
                    (boundary == "periodic" ? "true"
                     : boundary == "mixed"  ? "false, boundaries: {default: natural, x-low: essential}"
                                            : "false, boundaries: {default: " + boundary + "}");
    if (grid == "stretched") m += ", geometry: {type: stretched, amplitude: 0.1}";
    if (grid == "wavy") m += ", geometry: {type: wavy, amplitude: 0.06}";
    if (grid == "uniform-dual") m += ", layout: uniform-dual";
    return m + "}\n";
}

std::string model(int k, const std::string& star, const std::string& extra = "", const std::string& orientation = "straight")
{
    return "model: {type: hodge-laplacian, " + std::string(k > 0 ? "formulation: mixed, " : "") +
           (star.empty() ? "" : "hodge_star: " + star + ", ") + "variables: {u: {degree: " + std::to_string(k) + ", orientation: " + orientation + "}}" + extra +
           "}\n";
}

const char* const nothing = "initial-conditions: {name: form-fields, params: {default: {shape: constant, value: 0}}}\n";

class HodgeStarChoice : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

/// The spectra of the stars of one grid of tests/data/hodge-star-eigenvalues.yaml.
void check_spectra(const std::string& grid)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    const Config cases = Config::load_file(GEMINA_SOURCE_DIR "/tests/data/hodge-star-eigenvalues.yaml").child("cases");
    int seen = 0;
    for (std::size_t i = 0; i < cases.size(); ++i) {
        const Config c = cases.at(i);
        if (c.get<std::string>("grid") != grid) continue;
        const auto star = c.get<std::string>("star"), boundary = c.get<std::string>("boundary");
        SCOPED_TRACE(grid + " " + boundary + " " + star);
        EigenRun run(PETSC_COMM_WORLD, Config::load_string(mesh(2, c.get<int>("cells"), grid, boundary) + model(1, block(star)) +
                                                          nothing + "eigen: {count: 8}\n"));
        run.run();
        const auto& got = run.eigenvalues();
        const Config want = c.child("values");
        ASSERT_GE(got.size(), want.size());
        for (std::size_t j = 0; j < want.size(); ++j) EXPECT_NEAR(got[j], want.at(j).as<Real>(), 1e-7) << j;
        EXPECT_LT(run.history().back().get("max_residual"), 1e-9);
        ++seen;
    }
    EXPECT_GT(seen, 0);
}

struct Solved {
    Real u = 0, max = 0, du = 0, delta = 0;
    int iterations = 0;
};

Solved solve(int dim, int k, int n, const std::string& star, const std::string& boundary, const std::string& extra = "",
             const std::string& orientation = "straight", const std::string& grid = "uniform")
{
    SteadyRun run(PETSC_COMM_WORLD,
                  Config::load_string(mesh(dim, n, grid, boundary) + model(k, star, ", source: manufactured" + extra, orientation) +
                                      "initial-conditions: {name: hodge-manufactured, params: {family: trig, boundary_data: inhomogeneous}}\nsteady: {rtol: 1e-11}\n"));
    run.run();
    const StatsRow& r = run.history().back();
    EXPECT_EQ(r.get("converged"), 1.0);
    // The tendency holds the same wall data as the solved system. (With constants in the kernel, periodic or natural on
    // all faces, the residual is what the source and the data have there, a discretization error.)
    if (boundary == "essential" || boundary == "mixed" || (boundary == "natural" && k > 0)) EXPECT_LT(r.get("residual"), 1e-4);
    Solved s;
    const std::string name = r.contains("error_max_u") ? "u" : "star_u";
    s.u = r.get("error_weighted_" + name);
    s.max = r.get("error_max_" + name);
    if (r.contains("error_du")) s.du = r.get("error_du");
    if (r.contains("error_delta_u")) s.delta = r.get("error_delta_u");
    s.iterations = static_cast<int>(r.get("linear_iterations"));
    PetscPrintf(PETSC_COMM_WORLD, "  %dD k=%d n=%d %-60s %-10s u %.2e max %.2e du %.2e delta %.2e its %d res %.1e\n", dim, k, n,
                star.c_str(), boundary.c_str(), s.u, s.max, s.du, s.delta, s.iterations, r.get("residual"));
    return s;
}

} // namespace

TEST_F(HodgeStarChoice, SpectraOnUniformGrids) { check_spectra("uniform"); }
TEST_F(HodgeStarChoice, SpectraOnUniformDualGrids) { check_spectra("uniform-dual"); }
TEST_F(HodgeStarChoice, SpectraOnStretchedGrids) { check_spectra("stretched"); }
TEST_F(HodgeStarChoice, SpectraOnWavyGrids) { check_spectra("wavy"); }

TEST_F(HodgeStarChoice, SourceProblemsConverge)
{
    for (int k = 0; k <= 2; ++k)
        for (const std::string boundary : {"periodic", "essential", "natural"})
            for (const std::string star : {"whitney", "collocation-4", "mgd-4"}) {
                SCOPED_TRACE(star + " " + boundary + " k=" + std::to_string(k));
                const Solved c = solve(2, k, 16, block(star), boundary), f = solve(2, k, 32, block(star), boundary);
                const Real order = star == "whitney" ? 1.8 : boundary == "periodic" ? 3.7 : 2.4;
                EXPECT_GT(std::log2(c.u / f.u), order);
                // k = 0 counts CG iterations, k > 0 the outer iterations around an inner solve, which stay at a few.
                EXPECT_LE(f.iterations, std::max(2 * c.iterations, 4));
            }
}

TEST_F(HodgeStarChoice, SourceProblemsConvergeWithCoefficients)
{
    const auto sine = [](const std::string& phase) {
        return "{shape: sine, background: 1.5, amplitude: 0.5, wavenumbers: [1, 1], phase: [" + phase + "]}";
    };
    for (int k = 0; k <= 1; ++k)
        for (const std::string star : {"whitney", "mgd-4"}) {
            SCOPED_TRACE(star + " k=" + std::to_string(k));
            const std::string c = k == 0 ? ", coefficients: {physics: diffusion, density: " + sine("0.3, 0.7") + ", conductivity: " + sine("0.7, 0.9") + "}"
                                         : ", coefficients: {physics: electromagnetics, permittivity: " + sine("0.3, 0.7") + ", permeability: " +
                                               sine("0.7, 0.9") + "}";
            for (const std::string boundary : {"periodic", "mixed"}) {
                const Solved a = solve(2, k, 16, block(star), boundary, c), b = solve(2, k, 32, block(star), boundary, c);
                EXPECT_GT(std::log2(a.u / b.u), star == "whitney" ? 1.8 : boundary == "periodic" ? 3.5 : 2.9) << boundary;
            }
        }
}

TEST_F(HodgeStarChoice, NaturalDataKeepTheOrder)
{
    // The largest error too: data that do not fit the star leave it at 20 to 56 % in the cells at the walls.
    struct Star {
        std::string name;
        int coarse;
        Real order, largest;
    };
    const std::vector<Star> stars{{"diagonal", 16, 1.8, 1.7},           {"metric-averaged", 16, 1.8, 1.7},
                                  {"discrete-geometric", 16, 1.8, 1.6}, {"whitney", 16, 1.8, 1.7},
                                  {"collocation-4", 16, 2.4, 1.7},      {"mgd-4", 16, 2.9, 2.4},
                                  {"collocation-6", 24, 3.0, 2.4},      {"mgd-6", 24, 4.5, 3.6},
                                  {"sbp-4", 16, 1.8, 1.7}};
    for (int dim = 1; dim <= 2; ++dim)
        for (int k = 0; k <= dim; ++k)
            for (const std::string boundary : {"natural", "mixed"})
                for (const Star& s : stars) {
                    SCOPED_TRACE(s.name + " " + boundary + " " + std::to_string(dim) + "D k=" + std::to_string(k));
                    // Four processes split the 1D grid into four parts and the 2D grid into two per axis.
                    const int coarse = dim == 1 ? 2 * s.coarse : s.coarse;
                    const Solved c = solve(dim, k, coarse, block(s.name), boundary);
                    const Solved f = solve(dim, k, 3 * coarse / 2, block(s.name), boundary);
                    EXPECT_GT(std::log(c.u / f.u) / std::log(1.5), s.order);
                    // The discrete geometric star is first order on the wall edges of 1-forms that end in a corner.
                    const bool corner = s.name == "discrete-geometric" && dim == 2 && k == 1;
                    EXPECT_GT(std::log(c.max / f.max) / std::log(1.5), corner ? 0.8 : s.largest);
                }
}

TEST_F(HodgeStarChoice, SourceProblemsConverge3D)
{
    for (int k = 0; k <= 3; ++k)
        for (const std::string boundary : {"essential", "mixed"}) {
            SCOPED_TRACE(boundary + " k=" + std::to_string(k));
            const Solved c = solve(3, k, 8, block("whitney"), boundary), f = solve(3, k, 12, block("whitney"), boundary);
            EXPECT_GT(std::log(c.u / f.u) / std::log(1.5), 1.7);
        }
}

// Twisted forms live on the dual complex of these grids. The star has its metric there, the walls their values in the loads.
TEST_F(HodgeStarChoice, DualHostedFormsKeepTheOrder)
{
    struct Star {
        std::string name;
        int coarse;
        Real order, periodic;
    };
    const std::vector<Star> stars{{"metric-averaged", 16, 1.35, 1.8}, {"whitney", 16, 1.35, 1.8}, {"collocation-4", 16, 2.0, 3.3},
                                  {"mgd-4", 16, 2.9, 3.5},            {"mgd-6", 24, 4.5, 5.0}};
    for (const std::string grid : {"uniform", "wavy"})
        for (int k = 0; k <= 2; ++k)
            for (const std::string boundary : {"periodic", "essential"})
                for (const Star& s : stars) {
                    if (grid == "wavy" && k != 1) continue;
                    SCOPED_TRACE(s.name + " " + grid + " " + boundary + " k=" + std::to_string(k));
                    const Solved c = solve(2, k, s.coarse, block(s.name), boundary, "", "twisted", grid);
                    const Solved f = solve(2, k, 3 * s.coarse / 2, block(s.name), boundary, "", "twisted", grid);
                    EXPECT_GT(std::log(c.u / f.u) / std::log(1.5), boundary == "periodic" ? s.periodic : s.order);
                }
}

TEST_F(HodgeStarChoice, DualHostedFormsWithCoefficientsAndOptions)
{
    const auto sine = [](const std::string& phase) {
        return "{shape: sine, background: 1.5, amplitude: 0.5, wavenumbers: [1, 1], phase: [" + phase + "]}";
    };
    const std::string scalar = ", coefficients: {physics: diffusion, density: " + sine("0.3, 0.7") + ", conductivity: " + sine("0.7, 0.9") + "}",
                      vector = ", coefficients: {physics: electromagnetics, permittivity: " + sine("0.3, 0.7") + ", permeability: " + sine("0.7, 0.9") + "}";
    for (int k = 0; k <= 1; ++k) {
        SCOPED_TRACE(k);
        const std::string c = k == 0 ? scalar : vector;
        const Solved a = solve(2, k, 16, block("mgd-4"), "essential", c, "twisted"), b = solve(2, k, 32, block("mgd-4"), "essential", c, "twisted");
        EXPECT_GT(std::log2(a.u / b.u), 2.9);
        // Another matrix in the preconditioner: the same solution.
        const Solved p = solve(2, k, 32, block("mgd-4"), "essential", c + ", preconditioner_star: {scheme: metric-averaged}", "twisted");
        EXPECT_NEAR(p.u, b.u, 1e-5 * b.u);
    }
    // The error in the common norm is that in the star's own norm when both are the same star.
    SteadyRun run(PETSC_COMM_WORLD,
                  Config::load_string(mesh(2, 24, "wavy", "essential") +
                                      model(1, block("mgd-4"), ", source: manufactured, measures: {common_norm: " + block("mgd-4") + "}", "twisted") +
                                      "initial-conditions: {name: hodge-manufactured, params: {family: trig, boundary_data: inhomogeneous}}\nsteady: {rtol: 1e-11}\n"));
    run.run();
    const StatsRow& r = run.history().back();
    for (const auto& [own, common] : {std::pair{"error_weighted_u", "error_common_u"}, {"error_du", "error_common_du"}, {"error_delta_u", "error_common_delta_u"}})
        EXPECT_NEAR(r.get(own), r.get(common), 1e-9 * r.get(own)) << own;
}

// A constant source with zero wall values: -Laplacian u = 1, u(1/2, 1/2) = 0.0736713532.
TEST_F(HodgeStarChoice, DualHostedConstantSource)
{
    SteadyRun run(PETSC_COMM_WORLD, Config::load_string(mesh(2, 33, "uniform", "essential") + model(0, block("mgd-4"), ", source: 1.0", "twisted") +
                                                        nothing + "steady: {rtol: 1e-11}\n"));
    run.run();
    EXPECT_NEAR(run.history().back().get("u_max"), 0.0736713532, 1e-6); // a dual vertex is in the middle
}

// With a natural face the model solves for *u on the primal complex, with any star.
TEST_F(HodgeStarChoice, DualHostedFormsWithNaturalFaces)
{
    for (const std::string boundary : {"natural", "mixed"})
        for (const std::string star : {"collocation-4", "mgd-4"}) {
            SCOPED_TRACE(star + " " + boundary);
            const Solved c = solve(2, 1, 16, block(star), boundary, "", "twisted"), f = solve(2, 1, 32, block(star), boundary, "", "twisted");
            EXPECT_GT(std::log2(c.u / f.u), star == "mgd-4" ? 2.9 : 2.2);
        }
}

TEST_F(HodgeStarChoice, DualHostedSpectra)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    const std::vector<Real> exact{1, 1, 2, 2, 4, 4, 5, 5}; // times pi^2
    for (const std::string star : {"whitney", "collocation-4", "mgd-4"}) {
        SCOPED_TRACE(star);
        EigenRun run(PETSC_COMM_WORLD, Config::load_string(mesh(2, 24, "uniform", "essential") + model(1, block(star), "", "twisted") + nothing +
                                                          "eigen: {count: 8}\n"));
        run.run();
        const Real tolerance = star == "whitney" ? 2e-2 : star == "mgd-4" ? 2e-6 : 1e-3;
        ASSERT_GE(run.eigenvalues().size(), exact.size());
        for (std::size_t j = 0; j < exact.size(); ++j)
            EXPECT_NEAR(run.eigenvalues()[j] / (std::numbers::pi * std::numbers::pi * exact[j]), 1, tolerance) << j;
    }
}

TEST_F(HodgeStarChoice, DiagonalSchemeIsTheDefault)
{
    for (int k = 0; k <= 2; ++k) {
        const Solved a = solve(2, k, 16, "", "essential"), b = solve(2, k, 16, "{scheme: diagonal}", "essential"),
                     c = solve(2, k, 16, "{scheme: metric-averaged}", "essential");
        EXPECT_NEAR(a.u, b.u, 1e-12 * a.u); // equal up to the order of the parallel sums
        EXPECT_NEAR(a.max, b.max, 1e-12 * a.max);
        // The same matrices on a rectilinear grid, through the operators and the other solver.
        EXPECT_NEAR(a.u, c.u, 1e-9 * a.u + 1e-10);
        EXPECT_NEAR(a.max, c.max, 1e-8 * a.max + 1e-9);
    }
}

TEST_F(HodgeStarChoice, HarmonicFormsAreInTheKernel)
{
    for (int k = 0; k <= 2; ++k)
        for (const std::string boundary : {"periodic", "essential", "natural"}) {
            const auto ctx = DecContext::create(PETSC_COMM_WORLD, Config::load_string(mesh(2, 14, "uniform", boundary)).child("mesh"));
            for (const std::string star : {"collocation-4", "mgd-4"})
                for (const auto side : {declib::Orientation::Straight, declib::Orientation::Twisted}) {
                    if (side == declib::Orientation::Twisted && boundary == "natural") continue; // solved as *u on the primal complex
                    const HodgeProblem P(ctx, {k, side, declib::Bundle::scalar()}, std::nullopt, {},
                                         read_hodge_options(Config::load_string(block(star))));
                    const std::size_t betti = boundary == "periodic" ? (k == 1 ? 2 : 1) : (boundary == "natural" ? k == 0 : k == 2);
                    ASSERT_EQ(P.harmonic().size(), betti) << star << " " << boundary << k;
                    for (const auto& h : P.harmonic()) {
                        EXPECT_NEAR(P.norm2(k, h), 1, 1e-12);
                        if (k < 2) {
                            EXPECT_LT((*declib::ExteriorDerivative::create(P.plain_space()))(h).norm_max(), 1e-11);
                        }
                        if (k == 0) continue;
                        // P D^T M h = 0 on the values of sigma that the walls leave free.
                        const auto X = P.mixed_space(true);
                        declib::MultiForm x = X->zeros();
                        VecCopy(h.global_vec(), x[1].global_vec());
                        declib::MultiForm y = X->zeros();
                        P.mixed_operator(true)->apply(x, y);
                        for (const auto& c : X->component(0)->essential_conditions()) {
                            IS is = X->component(0)->boundary_indices(c.region);
                            VecISSet(y[0].global_vec(), is, 0);
                            ISDestroy(&is);
                        }
                        EXPECT_LT(y[0].norm_max(), 1e-8) << star << " " << boundary << k;
                    }
                }
        }
}

// `preconditioner_star` changes the way to the solution, not the solution; the iterations do not grow with the grid.
TEST_F(HodgeStarChoice, PreconditionerFromAnotherStar)
{
    const auto run = [](int k, int n, const std::string& grid, const std::string& extra) {
        SteadyRun r(PETSC_COMM_WORLD,
                    Config::load_string(mesh(2, n, grid, "essential") + model(k, block("mgd-4"), ", source: manufactured" + extra) +
                                        "initial-conditions: {name: hodge-manufactured, params: {family: trig, boundary_data: inhomogeneous}}\n"
                                        "steady: {rtol: 1e-11, cost: true}\n"));
        r.run();
        const StatsRow& s = r.history().back();
        EXPECT_EQ(s.get("converged"), 1.0);
        return std::pair{s.get("error_weighted_u"), k > 0 ? s.get("block_1_iterations") : s.get("linear_iterations")};
    };
    const std::string low = ", preconditioner_star: {scheme: metric-averaged}";
    for (const std::string grid : {"uniform", "wavy"})
        for (const int k : {0, 1, 2}) {
            SCOPED_TRACE(grid + " " + std::to_string(k));
            const auto own = run(k, 16, grid, ""), other = run(k, 16, grid, low);
            EXPECT_NEAR(own.first, other.first, 1e-6 * own.first);
            const auto fine = run(k, 32, grid, low);
            if (k > 0) EXPECT_LT(fine.second, 1.5 * other.second + 5); // factored: independent of the grid
            EXPECT_LT(fine.second, 150);
        }
}

// `preconditioner: auxiliary-space` (the default in 3D): the same solution, in iterations that depend neither on the
// contrast nor on a tensor at an angle, where `preconditioner_star` alone needs thousands.
TEST_F(HodgeStarChoice, AuxiliarySpacePreconditioner)
{
    if (!auxiliary_space_available()) GTEST_SKIP() << "PETSc without hypre";
    const auto run = [](int dim, int k, int n, const std::string& boundary, const std::string& extra, const std::string& orientation = "straight") {
        SteadyRun r(PETSC_COMM_WORLD,
                    Config::load_string(mesh(dim, n, "uniform", boundary) + model(k, block("mgd-4"), ", source: manufactured" + extra, orientation) +
                                        "initial-conditions: {name: hodge-manufactured, params: {family: trig, boundary_data: homogeneous}}\n"
                                        "steady: {rtol: 1e-12, cost: true}\n"));
        r.run();
        const StatsRow& s = r.history().back();
        EXPECT_EQ(s.get("converged"), 1.0);
        if (extra.find("schur-complement") == std::string::npos) {
            EXPECT_LT(s.get("linear_iterations"), 45);
            EXPECT_LT(s.get("block_0_iterations"), 600);
            EXPECT_LT(s.get("block_1_iterations"), 600);
        }
        return s.get("error_weighted_u");
    };
    const std::string on = ", preconditioner: auxiliary-space", off = ", preconditioner: schur-complement";
    const auto bump = [](const char* physics, const char* name, int contrast, int dim) {
        return ", coefficients: {physics: " + std::string(physics) + ", " + name + ": {shape: sine, background: " + std::to_string(0.5 * (contrast + 1)) +
               ", amplitude: " + std::to_string(0.5 * (contrast - 1)) + (dim == 3 ? ", wavenumbers: [1, 1, 1], phase: [0.3, 0.1, 0.2]}}" : ", wavenumbers: [1, 1], phase: [0.3, 0.1]}}");
    };
    struct Case {
        int k;
        std::string boundary, coefficients;
    };
    for (const Case& c : {Case{1, "natural", ""}, Case{1, "periodic", ""}, Case{1, "essential", bump("electromagnetics", "permittivity", 1000, 2)},
                          Case{1, "natural", ", coefficients: {physics: electromagnetics, permittivity: [50.5, 49.5, 50.5]}"},
                          Case{2, "natural", bump("diffusion", "conductivity", 1000, 2)}}) {
        SCOPED_TRACE(c.boundary + " " + std::to_string(c.k) + c.coefficients);
        const Real a = run(2, c.k, 16, c.boundary, c.coefficients + off);
        EXPECT_NEAR(a, run(2, c.k, 16, c.boundary, c.coefficients + on), 1e-5 * a);
    }
    // 3D: AMS for the 1-forms, ADS for the 2-forms.
    for (const Case& c : {Case{1, "natural", bump("electromagnetics", "permittivity", 1000, 3)}, Case{2, "natural", bump("diffusion", "conductivity", 1000, 3)},
                          Case{3, "periodic", ""}}) {
        SCOPED_TRACE("3D " + c.boundary + " " + std::to_string(c.k) + c.coefficients);
        (void)run(3, c.k, 8, c.boundary, c.coefficients);
    }
}

TEST_F(HodgeStarChoice, ConfigurationErrors)
{
    const auto fails = [](const std::string& yaml, const std::string& where) {
        try {
            SteadyRun run(PETSC_COMM_WORLD, Config::load_string(yaml + "steady: {}\n"));
            FAIL() << "accepted: " << yaml;
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(where), std::string::npos) << e.what();
        }
    };
    const std::string box = mesh(2, 16, "uniform", "essential");
    for (const std::string star : {"{order: 4}", "{scheme: bogus}", "{scheme: diagonal, order: 4}", "{scheme: collocation, order: 2}",
                                   "{scheme: galerkin, order: 5}", "{scheme: galerkin, variant: sbp}",
                                   "{scheme: high-order, metric_stencil: split}", "{scheme: high-order, variant: bogus}", "galerkin"})
        fails(box + model(1, star) + nothing, "model.hodge_star");
    fails(box + model(1, "{scheme: diagonal}", ", preconditioner_star: {scheme: galerkin}") + nothing, "model.preconditioner_star");
    fails(box + model(1, "{scheme: diagonal}", ", preconditioner: auxiliary-space") + nothing, "model.preconditioner");
    fails(box + model(0, block("mgd-4"), ", preconditioner: auxiliary-space") + nothing, "model.preconditioner");
    fails(box + model(1, block("mgd-4"), ", preconditioner: bogus") + nothing, "model.preconditioner");
    fails(box + model(1, block("mgd-4"), ", preconditioner_star: {scheme: bogus}") + nothing, "model.preconditioner_star");
    // What DecLib++ refuses: too few cells, a curved grid.
    PetscMPIInt ranks;
    MPI_Comm_size(PETSC_COMM_WORLD, &ranks);
    if (ranks == 1) // more ranks leave fewer cells per rank than the ghost layer
        fails(mesh(2, 8, "uniform", "essential") + model(1, block("collocation-6")) + nothing, "model.hodge_star");
    fails(mesh(2, 16, "wavy", "essential") + model(1, block("pam-4")) + nothing, "model.hodge_star");
    // `pam` and `full` have no boundary star: natural data only if they are zero.
    const std::string natural = mesh(2, 16, "uniform", "natural"), trig = ", source: manufactured",
                      data = "initial-conditions: {name: hodge-manufactured, params: {family: trig, boundary_data: ";
    for (const char* star : {"pam-4", "full-4"}) {
        fails(natural + model(1, block(star), trig) + data + "inhomogeneous}}\n", "take no natural data");
        const std::string zero = natural + model(1, block(star), trig) + data + "homogeneous}}\nsteady: {}\n";
        EXPECT_NO_THROW(SteadyRun(PETSC_COMM_WORLD, Config::load_string(zero)).run()) << star;
    }
    // The formulation, the host and time stepping.
    fails(box + "model: {type: hodge-laplacian, hodge_star: {scheme: galerkin}, variables: {u: {degree: 1}}}\n" + nothing, "mixed");
    fails(box + model(1, block("sbp-4"), "", "twisted") + nothing, "model.hodge_star");
    fails(box + model(1, block("mgd-4"), ", preconditioner_star: " + block("pam-4"), "twisted") + nothing, "model.preconditioner_star");
    fails(box + model(1, block("mgd-4"), ", measures: {common_norm: " + block("sbp-4") + "}", "twisted") + nothing, "model.measures.common_norm");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, Config::load_string(box + model(0, block("mgd-4")) + nothing +
                                                                  "timestepping: {method: implicit-midpoint, dt: 0.1, num_steps: 1}\n")),
                 ConfigError);
}
