// The maps of `mesh.geometry` (stretched, wavy, sheared, rough) and the axis layouts of `mesh.layout`: volumes,
// widths, walls, the same grid on any number of ranks, and the models on them.
#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

#include <declib/operators/exterior_derivative.hpp>
#include <petscdmstag.h>
#include <petscvec.h>

#include "advection_case.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/discrete/form_values.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/system/steady_run.hpp"

using namespace gemina;

namespace {

constexpr Real pi = std::numbers::pi_v<Real>;

std::shared_ptr<const DecContext> context(const std::string& mesh, MPI_Comm comm = PETSC_COMM_WORLD)
{
    return DecContext::create(comm, Config::load_string("{" + mesh + "}"));
}

/// A box [1, 3] x [0, 1] x [-1, 0.5] in @p n dimensions with the extra keys @p extra.
std::string box(int n, const std::string& periodic, const std::string& extra)
{
    const char* cells[] = {"[16]", "[12, 10]", "[8, 8, 8]"};
    const char* lengths[] = {"[2.0]", "[2.0, 1.0]", "[2.0, 1.0, 1.5]"};
    const char* origin[] = {"[1.0]", "[1.0, 0.0]", "[1.0, 0.0, -1.0]"};
    return "dim: " + std::to_string(n) + ", cells: " + cells[n - 1] + ", lengths: " + lengths[n - 1] + ", origin: " +
           origin[n - 1] + ", periodic: " + periodic + ", " + extra;
}

Real volume(int n) { return n == 1 ? 2 : n == 2 ? 2 : 3; }

Real sum(const declib::Form& f)
{
    PetscScalar s;
    VecSum(f.global_vec(), &s);
    return PetscRealPart(s);
}

Real smallest(const declib::Form& f)
{
    PetscReal s;
    VecMin(f.global_vec(), nullptr, &s);
    return s;
}

Real largest(const declib::Form& f)
{
    PetscReal s;
    VecMax(f.global_vec(), nullptr, &s);
    return s;
}

/// The image of the reference point @p xi.
template <int Dim>
std::array<Real, Dim> image(const DecContext& ctx, std::array<Real, Dim> xi)
{
    std::array<Real, Dim> x{};
    ctx.image(xi, x);
    return x;
}

class MeshMaps : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(MeshMaps, MapsOfTheBoxKeepItsVolume)
{
    for (int n = 1; n <= 3; ++n)
        for (const std::string periodic : {"true", "false"}) {
            std::vector<std::string> maps{"geometry: {type: stretched, amplitude: 0.1}", "geometry: {type: rough, amplitude: 0.15}"};
            if (n > 1) maps.push_back("geometry: {type: wavy, amplitude: 0.05}");
            if (n > 1 && periodic == "true") {
                maps.push_back("geometry: {type: wavy, amplitude: 0.05, shape: transverse}");
                maps.push_back("geometry: {type: sheared, shear: 1}");
            }
            for (const auto& m : maps) {
                const auto ctx = context(box(n, periodic, m));
                EXPECT_TRUE(ctx->mapped() && ctx->keeps_box()) << m;
                // Curved cells are measured by quadrature; opposite errors cancel in the stretched ones.
                const bool curved = m.find("wavy") != std::string::npos;
                EXPECT_NEAR(sum(ctx->cell_volumes()), volume(n), curved ? 1e-5 : 1e-12) << n << " " << periodic << " " << m;
                EXPECT_GT(smallest(ctx->cell_volumes()), 0) << m;
                EXPECT_GT(ctx->min_spacing(), 0) << m;
                EXPECT_DOUBLE_EQ(ctx->min_spacing(), smallest(ctx->cell_widths())) << m;
                EXPECT_LT(ctx->min_spacing(), 1.5 * ctx->spacing(0)) << m;
            }
        }
}

TEST_F(MeshMaps, MapsFollowTheirFormulas)
{
    const std::array<Real, 2> xi{1.5, 0.3}; // s = (0.25, 0.3)
    const Real sx = std::sin(2 * pi * 0.25), sy = std::sin(2 * pi * 0.3);
    const auto at = [&](const std::string& g, Real x, Real y, const std::string& periodic = "true") {
        const auto p = image<2>(*context(box(2, periodic, "geometry: " + g)), xi);
        EXPECT_NEAR(p[0], x, 1e-14) << g;
        EXPECT_NEAR(p[1], y, 1e-14) << g;
    };
    at("{type: stretched, amplitude: [0.1, -0.05]}", 1.5 + 0.2 * sx, 0.3 - 0.05 * sy);
    at("{type: wavy, amplitude: 0.05}", 1.5 + 0.1 * sx * sy, 0.3 + 0.05 * sx * sy, "false");
    at("{type: wavy, amplitude: 0.05, shape: transverse}", 1.5 + 0.1 * sy, 0.3 + 0.05 * sx, "false");
    at("{type: sheared, shear: 0.5}", 1.5 + 2 * 0.5 * 0.3, 0.3);
    const auto p = image<3>(*context(box(3, "true", "geometry: {type: wavy, amplitude: 0.05, shape: transverse}")), {1.5, 0.3, -0.7});
    EXPECT_NEAR(p[0], 1.5 + 0.1 * sy, 1e-14);
    EXPECT_NEAR(p[1], 0.3 + 0.05 * std::sin(2 * pi * 0.2), 1e-14);
    EXPECT_NEAR(p[2], -0.7 + 0.075 * sx, 1e-14);

}

TEST_F(MeshMaps, JacobiansAreTheDerivativesOfTheMaps)
{
    // The integral of df over every edge, which uses the Jacobian, against the difference of f at its ends.
    const auto f = [](std::span<const Real> x, std::span<Scalar> v) {
        v[0] = std::sin(pi * x[0]) + std::cos(2 * pi * x[1]) + std::sin(4 * pi / 3 * x[2]);
    };
    const auto df = [](std::span<const Real> x, std::span<Scalar> v) {
        v[0] = pi * std::cos(pi * x[0]);
        v[1] = -2 * pi * std::sin(2 * pi * x[1]);
        v[2] = 4 * pi / 3 * std::cos(4 * pi / 3 * x[2]);
    };
    for (const std::string g : {"{type: stretched, amplitude: 0.1}", "{type: wavy, amplitude: 0.06}",
                                "{type: wavy, amplitude: 0.06, shape: transverse}", "{type: sheared, shear: 1}",
                                "{type: rough, amplitude: 0.15}"}) {
        const auto ctx = context(box(3, "true", "geometry: " + g));
        const auto V = ctx->space({0, declib::Orientation::Straight, declib::Bundle::scalar()});
        const auto d = declib::ExteriorDerivative::create(V);
        declib::Form jump = d->range()->zeros();
        d->apply(V->from_function(f), jump);
        jump.axpy(-1, d->range()->from_function(df, declib::FieldKind::OneForm, declib::Quadrature{16}));
        EXPECT_LT(jump.norm_max(), 1e-9) << g;
    }
}

TEST_F(MeshMaps, KeepsBoxOnlyWhereItsWallsAndPeriodsStay)
{
    EXPECT_TRUE(context(box(2, "false", "stencil_width: 3"))->keeps_box());
    EXPECT_FALSE(context(box(2, "false", "geometry: {type: wavy, amplitude: 0.05, shape: transverse}"))->keeps_box());
    EXPECT_FALSE(context(box(2, "true", "geometry: {type: sheared, shear: 0.5}"))->keeps_box());
    EXPECT_FALSE(context("dim: 2, cells: [8, 8], periodic: false, geometry: {type: annulus, radii: [1, 2], angles: [0, 90]}")
                     ->keeps_box());
    // Flat walls: no volume is lost behind them, and the vertices of a rough grid stay on them.
    const auto rough = context(box(2, "false", "geometry: {type: rough, amplitude: 0.25}"));
    for (Real s : {0.1, 0.5, 0.7}) {
        EXPECT_NEAR(image<2>(*rough, {1.0, s})[0], 1.0, 1e-15);
        EXPECT_NEAR(image<2>(*rough, {3.0, s})[0], 3.0, 1e-15);
        EXPECT_NEAR(image<2>(*rough, {1 + 2 * s, 1.0})[1], 1.0, 1e-15);
    }
}

TEST_F(MeshMaps, RoughGridDependsOnItsSeedOnly)
{
    for (int n = 1; n <= 3; ++n) {
        const std::string mesh = box(n, n == 2 ? "[true, false]" : "true", "geometry: {type: rough, amplitude: 0.12, seed: 7}");
        const auto shared = context(mesh), alone = context(mesh, PETSC_COMM_SELF);
        // The same cells on one rank and on all of them, bit for bit.
        for (const bool widths : {false, true}) {
            const auto& a = widths ? shared->cell_widths() : shared->cell_volumes();
            const auto& b = widths ? alone->cell_widths() : alone->cell_volumes();
            std::vector<Real> mine, all;
            const PetscScalar* v;
            PetscInt len;
            VecGetLocalSize(a.global_vec(), &len);
            VecGetArrayRead(a.global_vec(), &v);
            mine.assign(v, v + len);
            VecRestoreArrayRead(a.global_vec(), &v);
            VecGetLocalSize(b.global_vec(), &len);
            VecGetArrayRead(b.global_vec(), &v);
            all.assign(v, v + len);
            VecRestoreArrayRead(b.global_vec(), &v);
            std::sort(all.begin(), all.end());
            for (Real x : mine) EXPECT_TRUE(std::binary_search(all.begin(), all.end(), x)) << n << " " << x;
        }
        const auto other = context(box(n, n == 2 ? "[true, false]" : "true", "geometry: {type: rough, amplitude: 0.12, seed: 8}"));
        EXPECT_GT(std::abs(smallest(shared->cell_volumes()) - smallest(other->cell_volumes())), 1e-6);
        // Shifts fill the allowed range and do not exceed it.
        const Real h = shared->spacing(0);
        if (n == 1) {
            EXPECT_GE(smallest(shared->cell_volumes()), (1 - 0.24) * h);
            EXPECT_LE(largest(shared->cell_volumes()), (1 + 0.24) * h);
            EXPECT_LT(smallest(shared->cell_volumes()), 0.95 * h);
        }
    }
}

TEST_F(MeshMaps, WidthsOfShearedCellsAreTheirHeights)
{
    // The parallelogram with sides (hx, 0) and (sx, hy): its area over the longer side.
    const auto ctx = context("dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: true, geometry: {type: sheared, shear: 2}");
    const Real h = 1.0 / 16;
    EXPECT_NEAR(ctx->min_spacing(), h / std::sqrt(5.0), 1e-14);
    EXPECT_NEAR(largest(ctx->cell_widths()), h / std::sqrt(5.0), 1e-14);
}

TEST_F(MeshMaps, WidthsAreVolumesOverTheLargestFaces)
{
    for (int n = 2; n <= 3; ++n)
        for (const std::string periodic : {"true", "false"})
            for (const std::string g : {"wavy, amplitude: 0.05", "rough, amplitude: 0.15", "stretched, amplitude: 0.1"}) {
                const auto ctx = context(box(n, periodic, "geometry: {type: " + g + "}"));
                const declib::Form& w = ctx->cell_widths();
                PetscInt lo[3] = {0, 0, 0}, count[3] = {1, 1, 1}, extra[3];
                DMStagGetCorners(w.space().dm(), &lo[0], &lo[1], &lo[2], &count[0], &count[1], &count[2], &extra[0], &extra[1],
                                 &extra[2]);
                for (int a = n; a < 3; ++a) lo[a] = 0, count[a] = 1;
                using Point = std::array<Real, 3>;
                auto vertex = [&](std::array<PetscInt, 3> i) {
                    Point xi{}, x{};
                    for (int a = 0; a < n; ++a) xi[a] = ctx->origin()[a] + static_cast<Real>(i[a]) * ctx->spacing(a);
                    ctx->image(std::span<const Real>(xi.data(), n), std::span<Real>(x.data(), n));
                    return x;
                };
                // The face normal to `axis` with the lowest vertex i, between its vertices.
                auto area = [&](std::array<PetscInt, 3> i, int axis) {
                    std::array<Point, 4> p;
                    for (int c = 0; c < 4; ++c) {
                        auto j = i;
                        j[(axis + 1) % n] += c & 1;
                        if (n == 3) j[(axis + 2) % n] += c >> 1;
                        p[c] = vertex(j);
                    }
                    if (n == 2) return std::hypot(p[1][0] - p[0][0], p[1][1] - p[0][1]);
                    Point d, e;
                    for (int k = 0; k < 3; ++k) d[k] = p[3][k] - p[0][k], e[k] = p[2][k] - p[1][k];
                    return std::hypot(d[1] * e[2] - d[2] * e[1], d[2] * e[0] - d[0] * e[2], d[0] * e[1] - d[1] * e[0]) / 2;
                };
                const auto V = local_values(ctx->cell_volumes()), width = local_values(w);
                ASSERT_EQ(static_cast<PetscInt>(width.size()), count[0] * count[1] * count[2]);
                std::size_t at = 0;
                for (PetscInt k = lo[2]; k < lo[2] + count[2]; ++k)
                    for (PetscInt j = lo[1]; j < lo[1] + count[1]; ++j)
                        for (PetscInt i = lo[0]; i < lo[0] + count[0]; ++i, ++at) {
                            Real largest = 0;
                            for (int a = 0; a < n; ++a)
                                for (int side = 0; side < 2; ++side) {
                                    std::array<PetscInt, 3> v{i, j, k};
                                    v[a] += side;
                                    largest = std::max(largest, area(v, a));
                                }
                            ASSERT_NEAR(width[at], std::abs(V[at]) / largest, 1e-13) << g << " " << i << " " << j << " " << k;
                        }
            }
}

TEST_F(MeshMaps, WidthsOfDualCellsAreThoseOfTheCellsAround)
{
    for (int n = 1; n <= 3; ++n)
        for (const std::string periodic : {"true", "false"}) {
            const std::string mesh = box(n, periodic, "geometry: {type: rough, amplitude: 0.15}");
            const auto primal = context(mesh), dual = context(mesh + ", grid_mapping: straight-on-primal");
            EXPECT_EQ(dual->cell_volumes().space().cells().complex, declib::Complex::Dual);
            EXPECT_DOUBLE_EQ(smallest(dual->cell_widths()), smallest(primal->cell_widths())) << n << " " << periodic;
            EXPECT_LE(largest(dual->cell_widths()), largest(primal->cell_widths())) << n << " " << periodic;
            EXPECT_DOUBLE_EQ(dual->min_spacing(), primal->min_spacing()) << n << " " << periodic;
        }
}

TEST_F(MeshMaps, WidthsAlongAnAxis)
{
    for (int n = 1; n <= 3; ++n) {
        const auto ctx = context(box(n, "false", "geometry: {type: stretched, amplitude: 0.1}"));
        declib::Form product = declib::valuewise::constant(ctx->cell_volumes().space_ptr(), 1);
        for (int a = 0; a < n; ++a) {
            const declib::Form w = ctx->axis_widths(a);
            EXPECT_LT(smallest(w), 0.99 * ctx->spacing(a)) << n << " " << a;
            product = declib::valuewise::multiply(product, w);
        }
        // The cells are boxes, their volumes integrals by quadrature.
        product.axpy(-1, ctx->cell_volumes());
        EXPECT_LT(product.norm_max(), 1e-6 * largest(ctx->cell_volumes())) << n;
    }
}

TEST_F(MeshMaps, Layouts)
{
    for (int n = 1; n <= 3; ++n)
        for (const std::string layout : {"uniform-dual", "shifted-dual", "shifted-both"}) {
            const auto ctx = context(box(n, "false", "layout: " + layout));
            EXPECT_FALSE(ctx->mapped());
            EXPECT_FALSE(ctx->uniform_cells());
            EXPECT_TRUE(ctx->keeps_box());
            EXPECT_NEAR(sum(ctx->cell_volumes()), volume(n), 1e-12) << layout;
        }
    // Uniform dual cells: N - 2 cells of width h between two of 3 h / 2.
    const auto ctx = context("dim: 1, cells: [17], periodic: false, layout: uniform-dual");
    EXPECT_NEAR(smallest(ctx->cell_volumes()), 1.0 / 18, 1e-14);
    EXPECT_NEAR(largest(ctx->cell_volumes()), 1.5 / 18, 1e-14);
    EXPECT_NEAR(ctx->min_spacing(), 1.0 / 18, 1e-14);
    const auto planes = ctx->vertex_planes(0);
    ASSERT_EQ(planes.size(), 18u);
    EXPECT_NEAR(planes[1], 1.5 / 18, 1e-14);
    // Periodic axes stay uniform, and a layout goes with a map.
    EXPECT_TRUE(context(box(2, "true", "layout: shifted-both"))->uniform_cells());
    const auto both = context(box(2, "[true, false]", "layout: [uniform-primal, uniform-dual], geometry: {type: stretched, amplitude: 0.1}"));
    EXPECT_FALSE(both->uniform_cells());
    EXPECT_NEAR(sum(both->cell_volumes()), 2, 1e-6);
    const auto y = both->vertex_planes(1);
    EXPECT_NEAR(y[1], 1.5 / 11 + 0.1 * std::sin(2 * pi * 1.5 / 11), 1e-14);
}

TEST_F(MeshMaps, AdvectionConvergesOnEveryMap)
{
    using advection_test::Case;
    for (const std::string g : {"{type: stretched, amplitude: 0.05}", "{type: wavy, amplitude: 0.05}",
                                "{type: wavy, amplitude: 0.05, shape: transverse}", "{type: sheared, shear: 1}"}) {
        Case c;
        c.dim = 2;
        c.cells = 16;
        c.degree = 2;
        c.orientation = "twisted";
        c.reconstruction = "weno3";
        c.mesh_extra = ", geometry: " + g;
        const auto error = [&](int n) {
            std::unique_ptr<Simulation> sim;
            const StatsRow& last = advection_test::run(c, n, sim);
            EXPECT_NEAR(last.get("mass_q"), sim->history().front().get("mass_q"), 1e-13) << g;
            return last.get("error_q");
        };
        const Real coarse = error(16), fine = error(32);
        EXPECT_GT(std::log2(coarse / fine), 1.3) << g << " " << coarse << " " << fine;
    }
    // The cells of a rough grid do not get smoother with refinement: the mass is exact, the flow runs.
    Case c;
    c.dim = 2;
    c.degree = 2;
    c.orientation = "twisted";
    c.mesh_extra = ", geometry: {type: rough, amplitude: 0.1}";
    std::unique_ptr<Simulation> sim;
    const StatsRow& last = advection_test::run(c, 16, sim);
    EXPECT_NEAR(last.get("mass_q"), sim->history().front().get("mass_q"), 1e-13);
}

TEST_F(MeshMaps, PoissonConvergesOnEveryLayout)
{
    for (const std::string layout : {"uniform-primal", "uniform-dual", "shifted-dual", "shifted-both"}) {
        const auto error = [&](int n) {
            const std::string N = std::to_string(n);
            SteadyRun run(PETSC_COMM_WORLD,
                          Config::load_string("mesh: {dim: 2, cells: [" + N + ", " + N + "], periodic: false, layout: " + layout +
                                              ", grid_mapping: straight-on-primal, boundaries: {default: essential}}\n"
                                              "model: {type: hodge-laplacian, source: manufactured}\n"
                                              "initial-conditions: {name: hodge-manufactured}\n"
                                              "steady: {rtol: 1e-12}\n"));
            run.run();
            return run.history().back().get("error_u");
        };
        const Real coarse = error(16), fine = error(32);
        EXPECT_GT(std::log2(coarse / fine), 1.4) << layout << " " << coarse << " " << fine;
        EXPECT_LT(fine, 0.02) << layout;
    }
}

TEST_F(MeshMaps, EulerConservesMassAndEnergyOnEveryMap)
{
    const std::string viscous = "viscous-regularization", dissipation = "entropy-dissipation, reconstruction: jump";
    for (const auto& [g, metric] : std::vector<std::pair<std::string, std::string>>{
             {"{type: stretched, amplitude: 0.1}", dissipation},
             {"{type: wavy, amplitude: 0.05, shape: transverse}", viscous},
             {"{type: wavy, amplitude: 0.05, shape: transverse}", dissipation},
             {"{type: rough, amplitude: 0.15}", viscous}}) {
        Simulation sim(PETSC_COMM_WORLD,
                       Config::load_string("mesh: {dim: 2, cells: [8, 8], periodic: [true, false], geometry: " + g +
                                           "}\n"
                                           "model:\n"
                                           "  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]\n"
                                           "  metric_brackets: [{type: " + metric + "}]\n"
                                           "  hamiltonian: {type: compressible-euler}\n"
                                           "  entropy: {type: total-entropy}\n"
                                           "initial-conditions: {name: uniform, params: {rho: 1.2, u: 0.6, v: -0.3, p: 0.9}}\n"
                                           "timestepping: {method: energy-conserving, energy-conserving: "
                                           "{quadrature_points: 4}, cfl: 0.2, num_steps: 1}\n"));
        sim.run();
        const auto &first = sim.history().front(), &last = sim.history().back();
        EXPECT_NEAR(last.get("mass_rho"), first.get("mass_rho"), 1e-13) << g << metric;
        EXPECT_NEAR(last.get("energy"), first.get("energy"), 1e-9) << g << metric;
        EXPECT_GE(last.get("entropy"), first.get("entropy") - 1e-12) << g << metric;
    }
}

TEST_F(MeshMaps, PreimagesInvertTheMapsAlsoBeyondTheWalls)
{
    const std::string periodic = "[true, true]";
    for (const std::string g : {"{type: stretched, amplitude: 0.1}", "{type: wavy, amplitude: 0.05}",
                                "{type: wavy, amplitude: 0.1, shape: transverse}", "{type: sheared, shear: 0.5}",
                                "{type: annulus, radii: [0.5, 1.5], center: [0.3, -0.2], angles: [20, 110]}"}) {
        const bool annulus = g.find("annulus") != std::string::npos;
        const auto ctx = context(box(2, annulus ? "false" : periodic, "geometry: " + g));
        for (Real u : {-0.1, 0.0, 0.33, 0.8, 1.05})
            for (Real v : {-0.05, 0.4, 1.0, 1.1}) {
                const std::array<Real, 2> xi{1 + 2 * u, v};
                const auto x = image<2>(*ctx, xi);
                std::array<Real, 2> back{};
                ctx->preimage(x, back);
                for (int a = 0; a < 2; ++a) EXPECT_NEAR(back[a], xi[a], 1e-12) << g << " " << u << " " << v;
            }
    }
}

TEST_F(MeshMaps, ConfigurationErrors)
{
    const auto fails = [](int n, const std::string& periodic, const std::string& extra) {
        EXPECT_THROW((void)context(box(n, periodic, extra)), ConfigError) << extra;
    };
    fails(2, "true", "geometry: stretched");
    fails(2, "true", "geometry: {type: stretched}");
    fails(2, "true", "geometry: {type: stretched, amplitude: 0.16}"); // folds
    fails(2, "true", "geometry: {type: stretched, amplitude: [0.1]}");
    fails(1, "true", "geometry: {type: wavy, amplitude: 0.05}");
    fails(2, "true", "geometry: {type: wavy, amplitude: 0.16}");
    fails(3, "true", "geometry: {type: wavy, amplitude: 0.14}"); // the bound is lower in 3D
    (void)context(box(3, "true", "geometry: {type: wavy, amplitude: 0.137}"));
    (void)context(box(3, "true", "geometry: {type: wavy, amplitude: 0.15, shape: transverse}"));
    fails(2, "true", "geometry: {type: wavy, amplitude: 0.05, shape: round}");
    fails(2, "false", "geometry: {type: sheared, shear: 0.5}");
    fails(2, "true", "geometry: {type: sheared}");
    fails(2, "true", "geometry: {type: rough, amplitude: 0.26}");
    fails(3, "true", "geometry: {type: rough, amplitude: 0.2}");
    fails(2, "true", "geometry: {type: rough, amplitude: 0.1, seed: -1}");
    fails(2, "true", "geometry: {type: rough, amplitude: 0.1, bogus: 1}");
    fails(2, "false", "layout: bogus");
    fails(2, "false", "layout: [uniform-dual]");
    fails(2, "false", "geometry: {type: perturbed-line, amplitude: 0.1}, layout: uniform-dual");
    EXPECT_THROW((void)context("dim: 1, cells: [5], periodic: false, layout: shifted-dual"), ConfigError);
    // Models that count on equal cells refuse the other layouts.
    const std::string euler = "\nmodel:\n  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]\n"
                              "  hamiltonian: {type: compressible-euler}\n"
                              "initial-conditions: {name: uniform, params: {rho: 1.0, u: 0.0, v: 0.0, p: 1.0}}\n"
                              "timestepping: {method: ssprk3, cfl: 0.3, num_steps: 1}\n";
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, Config::load_string("mesh: {dim: 2, cells: [16, 16], periodic: false, layout: "
                                                                  "uniform-dual}" + euler)),
                 ConfigError);
    // Their exterior states are taken one cell beyond the face, which these grids do not give.
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD,
                            Config::load_string("mesh: {dim: 2, cells: [16, 16], periodic: false, geometry: {type: wavy, amplitude: "
                                                "0.05}, boundaries: {default: inflow}}" + euler)),
                 ConfigError);
}
