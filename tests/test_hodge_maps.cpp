// The hodge-laplacian model on mapped meshes: source problems with data on bent walls, exact spectra of annuli and
// sheared boxes, harmonic forms that are not constant, material coefficients and refusals.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include <declib/solvers/eigen_solver.hpp>
#include <petscvec.h>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/manufactured_form.hpp"
#include "gemina/models/hodge_laplacian.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/eigen_run.hpp"
#include "gemina/system/steady_run.hpp"

using namespace gemina;

namespace {

struct Map {
    std::string name, geometry;
    std::string periodic = "false"; ///< The axes of the first two dimensions.
    int stretch = 1;                ///< Cells along the angle per cell along the radius.
};

const Map wavy{"wavy", "{type: wavy, amplitude: 0.05}"};
const Map bent{"transverse", "{type: wavy, shape: transverse, amplitude: 0.05}"};
const Map stretched{"stretched", "{type: stretched, amplitude: 0.1}"};
const Map quarter{"quarter annulus", "{type: annulus, radii: [1, 2], angles: [0, 90]}"};
const Map annulus{"annulus", "{type: annulus, radii: [1, 2], angles: [0, 360]}", "[false, true]", 3};
const Map sheared{"sheared", "{type: sheared, shear: 0.3}", "true"};
const Map rough{"rough", "{type: rough, amplitude: 0.2, seed: 3}"};

struct Problem {
    Map map;
    int k = 1, n = 16;
    std::string star = "", boundary = "natural", extra = "", formulation = "mixed", mapping = "straight-on-primal";
    int dim = 2;
};

std::string mesh(const Problem& s)
{
    std::string cells = std::to_string(s.n) + ", " + std::to_string(s.map.stretch * s.n), periodic = s.map.periodic;
    if (s.dim == 3) {
        cells += ", " + std::to_string(s.n);
        if (periodic.front() == '[') periodic.insert(periodic.size() - 1, ", false");
    }
    return "mesh: {dim: " + std::to_string(s.dim) + ", cells: [" + cells + "], stencil_width: 4, grid_mapping: " + s.mapping +
           ", geometry: " + s.map.geometry + ", periodic: " + periodic +
           (periodic == "true" ? "" : ", boundaries: {default: " + s.boundary + "}") + "}\n";
}

std::string model(const Problem& s, const std::string& source)
{
    return "model: {type: hodge-laplacian, " + (s.k > 0 ? "formulation: " + s.formulation + ", " : std::string()) +
           (s.star.empty() ? "" : "hodge_star: " + s.star + ", ") + "variables: {u: {degree: " + std::to_string(s.k) + "}}" + source +
           s.extra + "}\n";
}

const std::string whitney = "{scheme: galerkin}", averaged = "{scheme: metric-averaged}", mgd4 = "{scheme: galerkin, order: 4}",
                  collocation4 = "{scheme: collocation, order: 4}", geometric = "{scheme: discrete-geometric}";

struct Errors {
    Real u, max;
};

Errors solve(const Problem& s)
{
    SteadyRun run(PETSC_COMM_WORLD, Config::load_string(mesh(s) + model(s, ", source: manufactured") +
                                                        "initial-conditions: {name: hodge-manufactured, params: {family: trig}}\n"
                                                        "steady: {rtol: 1e-11}\n"));
    run.run();
    const StatsRow& r = run.history().back();
    EXPECT_EQ(r.get("converged"), 1.0);
    const std::string u = r.contains("error_max_u") ? "u" : "star_u"; // solved for its star
    return {r.get("error_weighted_" + u), r.get("error_max_" + u)};
}

// The orders of the error in the norm of the star and of the largest error between n and ratio n cells.
void expect_orders(Problem s, Real order, Real largest, Real ratio = 2)
{
    SCOPED_TRACE(s.map.name + " " + s.star + " " + s.boundary + " k=" + std::to_string(s.k) + " " + std::to_string(s.dim) + "D " + s.mapping);
    const Errors c = solve(s);
    s.n = static_cast<int>(std::lround(ratio * s.n));
    const Errors f = solve(s);
    const Real p = std::log(c.u / f.u) / std::log(ratio), q = std::log(c.max / f.max) / std::log(ratio);
    PetscPrintf(PETSC_COMM_WORLD, "  %-16s %-34s %-9s %dD k=%d  u %.2e %.2e order %.2f  max %.2e %.2e order %.2f\n", s.map.name.c_str(),
                s.star.c_str(), s.boundary.c_str(), s.dim, s.k, c.u, f.u, p, c.max, f.max, q);
    EXPECT_GT(p, order);
    EXPECT_GT(q, largest);
    EXPECT_LT(f.u, 0.1);
}

struct Spectrum {
    std::vector<Real> values, exact;
};

Spectrum spectrum(const Problem& s, int count = 8)
{
    EigenRun run(PETSC_COMM_WORLD, Config::load_string(mesh(s) + model(s, "") +
                                                       "initial-conditions: {name: hodge-manufactured, params: {family: trig}}\n"
                                                       "eigen: {count: " + std::to_string(count) + "}\n"));
    run.run();
    Spectrum out;
    for (const auto& v : run.eigenvalues()) out.values.push_back(v);
    out.exact = run.exact_eigenvalues();
    return out;
}

Real largest_error(const Spectrum& s)
{
    Real e = 0;
    EXPECT_EQ(s.exact.size(), s.values.size());
    for (std::size_t i = 0; i < std::min(s.exact.size(), s.values.size()); ++i)
        e = std::max(e, std::abs(s.values[i] - s.exact[i]) / std::max<Real>(s.exact[i], 1));
    return e;
}

class HodgeMaps : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

// Every degree with nonzero data on every wall, bent or not. On the annulus the 1-form d theta (natural walls) or dr / r
// (essential walls) is in the kernel, and on the sheared box the constants.
TEST_F(HodgeMaps, SourceProblemsConverge)
{
    for (const Map& map : {wavy, bent, stretched, quarter, annulus, sheared})
        for (const std::string boundary : {"essential", "natural"}) {
            if (map.periodic == "true" && boundary == "natural") continue;
            for (int k = 0; k <= 2; ++k) {
                expect_orders({.map = map, .k = k, .star = whitney, .boundary = boundary}, 1.7, 1.2);
                expect_orders({.map = map, .k = k, .star = mgd4, .boundary = boundary}, 2.6, 2.0);
                if (k == 1) expect_orders({.map = map, .k = k, .star = averaged, .boundary = boundary}, 1.7, 1.2);
            }
        }
}

// The other stars on the grids that the study uses them on, and the diagonal star on orthogonal maps: primal and mixed,
// hosted on either complex.
TEST_F(HodgeMaps, OtherStarsAndHosts)
{
    for (const Map& map : {wavy, quarter})
        for (const std::string boundary : {"essential", "natural"}) {
            expect_orders({.map = map, .k = 1, .star = collocation4, .boundary = boundary}, 1.9, 1.2);
            expect_orders({.map = map, .k = 1, .star = geometric, .boundary = boundary}, 1.7, 0.8);
        }
    for (const Map& map : {stretched, quarter, annulus})
        for (const std::string boundary : {"essential", "natural"})
            for (int k = 0; k <= 2; ++k)
                for (const std::string mapping : {"straight-on-primal", "twisted-on-primal"})
                    for (const std::string formulation : {"primal", "mixed"}) {
                        // Natural faces on the dual complex: solved for *u, a (2-k)-form, which must not be a 0-form if mixed.
                        if (mapping == "twisted-on-primal" && boundary == "natural" && k == 2 && formulation == "mixed") continue;
                        // Data on the half cells of a dual-hosted form cost half an order, as on the box.
                        const bool half = mapping == "twisted-on-primal" && boundary == "essential";
                        expect_orders({.map = map, .k = k, .star = "", .boundary = boundary, .formulation = formulation, .mapping = mapping},
                                      half ? 1.4 : 1.7, half ? 0.8 : 1.2);
                    }
}

// Cells with vertices moved at random do not tend to parallelograms under refinement. Whitney 1- and 2-forms and the
// metric-averaged star stop converging there (docs/user-guide/models.md); the discrete geometric star is of first order.
TEST_F(HodgeMaps, RoughGrids)
{
    for (const std::string boundary : {"essential", "natural"})
        for (int k = 0; k <= 2; ++k) {
            expect_orders({.map = rough, .k = k, .star = geometric, .boundary = boundary}, k == 0 ? 1.7 : 0.9, k == 0 ? 1.5 : 0.7);
            if (k == 0) expect_orders({.map = rough, .k = k, .star = whitney, .boundary = boundary}, 1.7, 1.5);
        }
}

TEST_F(HodgeMaps, ThreeDimensions)
{
    for (const Map& map : {wavy, quarter})
        for (int k = 0; k <= 3; ++k)
            expect_orders({.map = map, .k = k, .n = 8, .star = whitney, .boundary = k % 2 ? "natural" : "essential", .dim = 3}, 1.5, 0.8, 1.5);
}

TEST_F(HodgeMaps, Coefficients)
{
    const std::string sine = "{shape: sine, background: 1.5, amplitude: 0.5, wavenumbers: [1, 1], phase: [0.3, 0.7]}";
    for (const Map& map : {wavy, quarter})
        for (const std::string& star : {whitney, mgd4}) {
            const Real order = star == mgd4 ? 2.6 : 1.7;
            expect_orders({.map = map, .k = 0, .star = star, .extra = ", coefficients: {physics: diffusion, conductivity: " + sine + "}"}, order, 1.2);
            expect_orders({.map = map, .k = 1, .star = star,
                           .extra = ", coefficients: {physics: electromagnetics, permittivity: " + sine + "}"}, order, 1.2);
        }
}

// The eigenvalues of the report (1-forms, quarter annulus, essential walls, 16 x 16 cells), and those of Bessel's cross
// products, found with SciPy as in reports/hodge-laplacian/code/analyze.py.
TEST_F(HodgeMaps, SpectrumOfTheQuarterAnnulus)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    const std::vector<std::pair<std::string, std::vector<Real>>> report{
        {"{scheme: diagonal}", {1.7913170389, 6.6163003914, 10.1841740204, 11.5717174507, 12.4268961071, 13.5653002853, 16.9611505163, 19.3550205912}},
        {whitney, {1.8031299625, 6.7788133352, 10.2508832849, 11.6451903931, 12.5090373209, 14.2944117335, 17.2100201495, 19.6753175151}},
        {collocation4, {1.7970822051, 6.6899139009, 10.2174526184, 11.6066698296, 12.4693835287, 13.8712336218, 17.0779369748, 19.511224461}},
        {mgd4, {1.7972143748, 6.6958131224, 10.2181154612, 11.607115069, 12.4700178355, 13.9225854737, 17.0847904898, 19.5207843254}}};
    const std::vector<Real> bessel{1.7972141067128, 6.6957455391504, 10.218113344666, 11.607113606805, 12.470014770833, 13.920949938644, 17.084708022727, 19.520671122412};
    for (const auto& [star, want] : report) {
        const Spectrum s = spectrum({.map = quarter, .k = 1, .star = star, .boundary = "essential"});
        ASSERT_GE(s.values.size(), want.size());
        ASSERT_GE(s.exact.size(), want.size());
        for (std::size_t i = 0; i < want.size(); ++i) {
            EXPECT_NEAR(s.values[i], want[i], 1e-6) << star << " " << i;
            EXPECT_NEAR(s.exact[i], bessel[i], 1e-10 * bessel[i]) << i;
        }
    }
}

TEST_F(HodgeMaps, SpectraConverge)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    for (const Map& map : {wavy, stretched, quarter, annulus, sheared})
        for (const std::string boundary : {"essential", "natural"}) {
            if (map.periodic == "true" && boundary == "natural") continue;
            for (int k = 0; k <= 2; ++k) {
                Problem s{.map = map, .k = k, .n = 12, .star = whitney, .boundary = boundary};
                SCOPED_TRACE(map.name + " " + boundary + " k=" + std::to_string(k));
                const Real c = largest_error(spectrum(s));
                s.n = 24;
                const Real f = largest_error(spectrum(s));
                PetscPrintf(PETSC_COMM_WORLD, "  %-16s %-9s k=%d eigenvalues %.2e %.2e order %.2f\n", map.name.c_str(), boundary.c_str(), k, c, f,
                            std::log2(c / f));
                EXPECT_GT(std::log2(c / f), 1.7);
            }
        }
    // 3D: the annulus times an interval.
    for (int k = 0; k <= 3; ++k) {
        SCOPED_TRACE("cylinder k=" + std::to_string(k));
        Map ring = annulus;
        ring.stretch = 2;
        EXPECT_LT(largest_error(spectrum({.map = ring, .k = k, .n = 8, .star = whitney, .boundary = "natural", .dim = 3}, 4)), 0.08);
    }
}

TEST_F(HodgeMaps, Refusals)
{
    const auto fails = [](const Problem& s, const std::string& params, const std::string& where) {
        try {
            SteadyRun run(PETSC_COMM_WORLD, Config::load_string(mesh(s) + model(s, ", source: manufactured") +
                                                                "initial-conditions: {name: hodge-manufactured, params: " + params + "}\nsteady: {}\n"));
            run.run();
            FAIL() << "accepted: " << s.map.name << " " << params;
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(where), std::string::npos) << e.what();
        }
    };
    for (const Map& map : {wavy, sheared, rough}) fails({.map = map, .star = ""}, "{family: trig}", "orthogonal mesh");
    fails({.map = quarter, .star = whitney}, "{family: mode}", "modes are known");
    fails({.map = bent, .star = whitney}, "{family: trig, boundary_data: homogeneous}", "homogeneous needs walls");
    fails({.map = sheared, .k = 0, .star = whitney}, "{family: product}", "not periodic");
    // Nothing is known about the spectrum between bent walls.
    if (declib::EigenSolver::available()) EXPECT_TRUE(spectrum({.map = bent, .k = 0, .star = whitney}).exact.empty());
}
