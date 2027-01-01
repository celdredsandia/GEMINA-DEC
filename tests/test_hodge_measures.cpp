// The `measures` block of the hodge-laplacian model (a norm that does not depend on the star, the wall layer, labels of
// the eigenvalues, angles between eigenspaces), whole spectra and the cost of steady and eigen runs.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include <declib/solvers/eigen_solver.hpp>
#include <petscvec.h>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/discrete/hodge_measures.hpp"
#include "gemina/ic/manufactured_form.hpp"
#include "gemina/models/hodge_laplacian.hpp"
#include "gemina/system/eigen_run.hpp"
#include "gemina/system/steady_run.hpp"

using namespace gemina;

namespace {

const std::string whitney = "{scheme: galerkin}", mgd4 = "{scheme: galerkin, order: 4}", mgd6 = "{scheme: galerkin, order: 6}",
                  collocation6 = "{scheme: collocation, order: 6}";

std::string box(int dim, int n, const std::string& boundary, const std::string& mapping = "straight-on-primal")
{
    std::string cells = std::to_string(n);
    for (int a = 1; a < dim; ++a) cells += ", " + std::to_string(n);
    return "mesh: {dim: " + std::to_string(dim) + ", cells: [" + cells + "], stencil_width: 5, grid_mapping: " + mapping +
           (boundary == "periodic" ? ", periodic: true}\n" : ", periodic: false, boundaries: {default: " + boundary + "}}\n");
}

std::string hodge(int k, const std::string& star, const std::string& extra, bool mixed = true)
{
    return "model: {type: hodge-laplacian" + std::string(mixed && k > 0 ? ", formulation: mixed" : "") +
           (star.empty() ? "" : ", hodge_star: " + star) + ", variables: {u: {degree: " + std::to_string(k) + "}}" + extra + "}\n" +
           "initial-conditions: {name: hodge-manufactured, params: {family: trig}}\n";
}

StatsRow solve(const std::string& config, const std::string& steady = "{rtol: 1e-11}")
{
    SteadyRun run(PETSC_COMM_WORLD, Config::load_string(config + "steady: " + steady + "\n"));
    run.run();
    return run.history().back();
}

struct Spectrum {
    std::vector<Real> values, residuals, exact;
    std::map<std::string, std::vector<double>> columns;
    StatsRow row;

    [[nodiscard]] long count(double kind) const
    {
        const auto& k = columns.at("kind");
        return std::count(k.begin(), k.end(), kind);
    }
};

Spectrum spectrum(const std::string& config, const std::string& eigen)
{
    EigenRun run(PETSC_COMM_WORLD, Config::load_string(config + "eigen: " + eigen + "\n"));
    run.run();
    Spectrum s{run.eigenvalues(), run.residuals(), run.exact_eigenvalues(), {}, run.history().back()};
    for (const auto& [name, column] : run.description()) s.columns[name] = column;
    return s;
}

declib::Form form_of(const declib::SpacePtr& space, const declib::FormFunction& f, int k, int n)
{
    return space->from_function(f, form_field_kind(n, k));
}

declib::SpacePtr forms(const DecContext& ctx, int k) { return ctx.space({k, declib::Orientation::Straight, declib::Bundle::scalar()}); }

// Forms move but do not copy, so they have no initializer lists.
std::vector<declib::Form> pair_of(declib::Form a, declib::Form b)
{
    std::vector<declib::Form> out;
    out.push_back(std::move(a));
    out.push_back(std::move(b));
    return out;
}

} // namespace

// The norm of a polynomial form is that of the continuous one.
TEST(HodgeMeasures, NormOfPolynomials)
{
    const auto context = DecContext::create(PETSC_COMM_WORLD, Config::load_string("{dim: 2, cells: [12, 14], stencil_width: 5, "
                                                               "grid_mapping: straight-on-primal, periodic: false, "
                                                               "boundaries: {default: natural}}"));
    const DecContext& ctx = *context;
    declib::HodgeOptions star(declib::HodgeScheme::Galerkin);
    star.order = 6;
    star.sparse_from.fill(declib::Complex::Primal);
    // x^2 + y^3; (x^2 y, y^3); x y^2.
    const auto u0 = form_of(forms(ctx, 0), [](std::span<const Real> x, std::span<Scalar> v) { v[0] = x[0] * x[0] + std::pow(x[1], 3); }, 0, 2);
    const auto u1 = form_of(forms(ctx, 1), [](std::span<const Real> x, std::span<Scalar> v) {
        v[0] = x[0] * x[0] * x[1];
        v[1] = std::pow(x[1], 3);
    }, 1, 2);
    const auto u2 = form_of(forms(ctx, 2), [](std::span<const Real> x, std::span<Scalar> v) { v[0] = x[0] * x[1] * x[1]; }, 2, 2);
    EXPECT_NEAR(CommonNorm(forms(ctx, 0), star)(u0), std::sqrt(1.0 / 5 + 2.0 / 12 + 1.0 / 7), 1e-11);
    EXPECT_NEAR(CommonNorm(forms(ctx, 1), star)(u1), std::sqrt(1.0 / 15 + 1.0 / 7), 1e-11);
    EXPECT_NEAR(CommonNorm(forms(ctx, 2), star)(u2), std::sqrt(1.0 / 15), 1e-11);
}

TEST(HodgeMeasures, AngleOfARotatedSpace)
{
    const auto context = DecContext::create(PETSC_COMM_WORLD, Config::load_string("{dim: 2, cells: [12, 12], stencil_width: 5, "
                                                               "grid_mapping: straight-on-primal, periodic: true}"));
    const DecContext& ctx = *context;
    const auto space = forms(ctx, 1);
    const declib::OpPtr M = CommonNorm(space, read_hodge_options(Config::load_string(mgd4))).mass();
    const auto wave = [&](int c, int q) {
        declib::Form f = form_of(space, [c, q](std::span<const Real> x, std::span<Scalar> v) {
            v[0] = v[1] = 0;
            v[static_cast<std::size_t>(c)] = std::sqrt(2.0) * std::sin(2 * M_PI * q * x[1 - c]);
        }, 1, 2);
        PetscScalar norm2;
        VecDot(f.global_vec(), (*M)(f).global_vec(), &norm2);
        f.scale(1 / std::sqrt(PetscRealPart(norm2)));
        return f;
    };
    const std::vector<declib::Form> u = pair_of(wave(0, 1), wave(1, 1));
    const declib::Form w = wave(0, 2);
    for (const Real angle : {0.0, 1e-9, 1e-4, 0.3, 1.2}) {
        // The first vector of the plane turned out of it, and both scaled and mixed.
        declib::Form a = u[0].copy(), b = u[1].copy();
        a.scale(std::cos(angle));
        a.axpy(std::sin(angle), w);
        b.scale(3);
        b.axpy(-2, a);
        const std::vector<declib::Form> e = pair_of(std::move(a), std::move(b));
        EXPECT_NEAR(largest_angle(e, u, M), angle, 1e-14 + 1e-12 * angle) << angle;
    }
    const std::vector<declib::Form> dependent = pair_of(u[0].copy(), u[0].copy());
    EXPECT_TRUE(std::isnan(largest_angle(dependent, u, M)));
}

TEST(HodgeMeasures, SmallSymmetricEigenproblem)
{
    const auto [values, vectors] = symmetric_eigen(3, {2, -1, 0, -1, 2, -1, 0, -1, 2});
    for (int j = 0; j < 3; ++j) {
        const auto u = static_cast<std::size_t>(j);
        EXPECT_NEAR(values[u], 2 - 2 * std::cos((j + 1) * M_PI / 4), 1e-14);
        const auto& v = vectors[u];
        EXPECT_NEAR(2 * v[0] - v[1], values[u] * v[0], 1e-14);
        EXPECT_NEAR(v[0] * v[0] + v[1] * v[1] + v[2] * v[2], 1, 1e-14);
    }
}

// With the common star itself the common error is the weighted one; other stars are measured by the same matrix.
TEST(HodgeMeasures, ErrorsInTheCommonNorm)
{
    const std::string measures = ", source: manufactured, measures: {wall_layer: 0.2}";
    for (int k = 0; k <= 2; ++k) {
        SCOPED_TRACE(k);
        const StatsRow own = solve(box(2, 16, "essential") + hodge(k, mgd6, measures));
        EXPECT_NEAR(own.get("error_common_u") / own.get("error_weighted_u"), 1, 1e-9);
        if (k < 2) EXPECT_NEAR(own.get("error_common_du") / own.get("error_du"), 1, 1e-9);
        if (k > 0) EXPECT_NEAR(own.get("error_common_delta_u") / own.get("error_delta_u"), 1, 1e-9);
        for (const std::string& star : {whitney, collocation6, std::string()}) {
            const StatsRow r = solve(box(2, 16, "essential") + hodge(k, star, measures));
            const Real all = r.get("error_common_u"), wall = r.get("error_wall_u"), interior = r.get("error_interior_u");
            EXPECT_NEAR(all / r.get("error_weighted_u"), 1, 0.2) << star;
            EXPECT_LT(own.get("error_common_u"), all) << star;
            // The two parts are the whole up to the entries of M between them.
            EXPECT_LE(all, wall + interior + 1e-15) << star;
            EXPECT_NEAR(std::hypot(wall, interior) / all, 1, 0.1) << star;
            EXPECT_GT(wall, 0) << star;
        }
    }
}

// Without walls everything is interior; without the block nothing is added.
TEST(HodgeMeasures, NoWallsAndNoBlock)
{
    const StatsRow r = solve(box(2, 16, "periodic") + hodge(1, whitney, ", source: manufactured, measures: {common_norm: " + mgd4 + ", wall_layer: 0.2}"));
    EXPECT_EQ(r.get("error_wall_u"), 0);
    EXPECT_DOUBLE_EQ(r.get("error_interior_u"), r.get("error_common_u"));
    EXPECT_FALSE(solve(box(2, 16, "periodic") + hodge(1, whitney, ", source: manufactured, measures: {}")).contains("error_wall_u"));
    const StatsRow without = solve(box(2, 16, "periodic") + hodge(1, whitney, ", source: manufactured"));
    for (const char* name : {"error_common_u", "nonzeros", "setup_seconds"}) EXPECT_FALSE(without.contains(name)) << name;
}

// The whole spectrum of 1-forms on a box: as many exact modes as the gradients of 0-forms, as many coexact ones as the
// rest, and nothing between the two, though most eigenvalues of a square belong to both.
TEST(HodgeMeasures, WholeSpectrumOfTheBox)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    struct Case {
        int dim, n;
        std::string boundary, star;
        bool mixed;
        long harmonic, exact, coexact;
    };
    // Vertices, edges and faces: 2D n = 8 natural 81, 144, 64; without the walls' 49, 112, 64; periodic 64, 128, 64.
    // 3D n = 4 natural 125, 300, 240, 64.
    for (const Case& c : {Case{2, 8, "natural", "", true, 0, 80, 64}, Case{2, 8, "natural", "", false, 0, 80, 64},
                          Case{2, 8, "natural", whitney, true, 0, 80, 64}, Case{2, 8, "essential", mgd4, true, 0, 49, 63},
                          Case{2, 8, "periodic", whitney, true, 2, 63, 63}, Case{3, 4, "natural", "", true, 0, 124, 176}}) {
        SCOPED_TRACE(std::to_string(c.dim) + "D " + c.boundary + " " + c.star + (c.mixed ? " mixed" : " primal"));
        std::string mesh = box(c.dim, c.n, c.boundary);
        mesh.replace(mesh.find("stencil_width: 5"), 16, c.dim == 3 ? "stencil_width: 2" : "stencil_width: 4");
        const Spectrum s = spectrum(mesh + hodge(1, c.star, ", measures: {}", c.mixed), "{count: all, cost: true}");
        EXPECT_EQ(s.count(0), c.harmonic);
        EXPECT_EQ(s.count(1), c.exact);
        EXPECT_EQ(s.count(2), c.coexact);
        // The order of the sums (ranks, threads) moves the periodic case between 4e-10 and 1.1e-9.
        EXPECT_LT(s.row.get("max_residual"), 1e-8);
        EXPECT_GT(s.row.get("nonzeros"), static_cast<double>(s.values.size()));
        for (std::size_t i = 0; i < s.values.size(); ++i) {
            const double share = s.columns.at("coexact_share")[i];
            EXPECT_LT(std::min(std::abs(share), std::abs(share - 1)), 1e-6) << i;
        }
    }
}

// The lowest eigenvalues with their labels and angles: pi^2 (a^2 + b^2) on the unit square.
TEST(HodgeMeasures, LabelsAndAngles)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    // Essential 1-forms: gradients of sin(a x) sin(b y), a, b >= 1, and rotated gradients of cos(a x) cos(b y).
    const std::vector<double> kinds{2, 2, 1, 2, 2, 2, 1, 1, 2, 2, 1, 2};
    std::vector<double> angles;
    for (const std::string& star : {whitney, mgd4, mgd6}) {
        const Spectrum s = spectrum(box(2, 12, "essential") + hodge(1, star, ", measures: {}"), "{count: 12}");
        ASSERT_EQ(s.values.size(), 12u);
        EXPECT_EQ(s.columns.at("kind"), kinds) << star;
        // Sines at the vertices are eigenvectors of the tridiagonal matrices of Whitney forms; the closure of the
        // splines at the walls costs the higher orders this, and less so for the higher one.
        angles.push_back(s.columns.at("angle")[2]);
    }
    EXPECT_LT(angles[0], 1e-10);
    EXPECT_GT(angles[1], 1e-6);
    EXPECT_LT(angles[1], 1e-3);
    EXPECT_LT(angles[2], 0.2 * angles[1]);
    // Constant coefficients split the copies: 1/permeability = 4 multiplies the coexact ones.
    const Spectrum w = spectrum(box(2, 12, "essential") +
                                    hodge(1, mgd4, ", measures: {}, coefficients: {physics: electromagnetics, permittivity: 1, permeability: 0.25}"),
                                "{count: 6, complete_eigenspaces: false}");
    for (std::size_t i = 0; i < 4; ++i) {
        const Real base = w.values[i] / (M_PI * M_PI);
        EXPECT_NEAR(std::round(base) / base, 1, 0.01) << i;
        EXPECT_LT(w.columns.at("angle")[i], 0.05) << i;
    }
    // An eigenspace that `count` cuts has no angle.
    const Spectrum cut = spectrum(box(2, 12, "essential") + hodge(1, whitney, ", measures: {}"),
                                  "{count: 3, complete_eigenspaces: false, check_multiplicity: false}");
    EXPECT_FALSE(std::isnan(cut.columns.at("angle")[1]));
    EXPECT_TRUE(std::isnan(cut.columns.at("angle")[2]));
}

TEST(HodgeMeasures, PairsCountOutwardsFromTheTarget)
{
    const std::vector<Real> exact{0, 0, 10, 20, 20, 50};
    EXPECT_EQ(pair_eigenvalues({1e-13, -1e-13, 9.8}, exact, -1), (std::vector<int>{1, 0, 2}));
    EXPECT_EQ(pair_eigenvalues({1e-13, -1e-13, 9.8}, exact, 0), (std::vector<int>{1, 0, 2}));
    // Nearest first, from both sides of 15; the error moves the eigenvalue 20 past the distance of 10.
    EXPECT_EQ(pair_eigenvalues({10.2, 19.9, 19.8}, exact, 15), (std::vector<int>{2, 4, 3}));
    EXPECT_EQ(pair_eigenvalues({49, 19.8, 19.9, 10}, exact, 35), (std::vector<int>{5, 3, 4, 2}));
    // More below the target than there are: no partner.
    EXPECT_EQ(pair_eigenvalues({4, 3, 2, 1}, {1, 3, 9}, 5), (std::vector<int>{1, 0, -1, -1}));
}

// A target between the eigenvalues of the box: the same errors, labels and angles as from below the spectrum.
TEST(HodgeMeasures, TargetsInsideTheSpectrum)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    const std::string constant = ", coefficients: {physics: electromagnetics, permittivity: 1, permeability: 0.25}";
    struct Case {
        std::string boundary, star, extra;
        Real target; ///< Over pi^2.
    };
    // Eigenvalues over pi^2: 1, 1, 2, 2, 4, 4, 5 x 4, 8, 8, 9, 9 (essential), 0, 0, 4 x 8, 8 x 8 (periodic); with the
    // coefficients the coexact ones are four times larger.
    for (const Case& c : {Case{"essential", mgd4, "", 3}, Case{"essential", whitney, "", 4.5}, Case{"periodic", whitney, "", 6},
                          Case{"periodic", whitney, "", 0}, Case{"natural", "", "", 6.4}, Case{"essential", mgd4, constant, 6}}) {
        SCOPED_TRACE(c.boundary + " " + c.star + c.extra + " " + std::to_string(c.target));
        const std::string config = box(2, 16, c.boundary) + hodge(1, c.star, ", measures: {}" + c.extra);
        const Spectrum low = spectrum(config, "{count: 24}");
        const Spectrum in = spectrum(config, "{count: 6, target: " + std::to_string(c.target * M_PI * M_PI) + "}");
        EXPECT_TRUE(in.row.contains("max_eigenvalue_error"));
        EXPECT_LE(in.row.get("max_eigenvalue_error"), low.row.get("max_eigenvalue_error") + 1e-9);
        ASSERT_GE(in.values.size(), 6u);
        for (std::size_t i = 0; i < in.values.size(); ++i) {
            // The same eigenvalue in the run from below, with the same exact partner; the angle of its space.
            std::size_t j = 0;
            while (j < low.values.size() && std::abs(low.values[j] - in.values[i]) > 1e-7 * (1 + in.values[i])) ++j;
            ASSERT_LT(j, low.values.size()) << in.values[i];
            EXPECT_NEAR(in.exact[i], low.exact[j], 1e-7 * (1 + low.exact[j]));
            const double angle = in.columns.at("angle")[i];
            if (!std::isnan(angle)) EXPECT_NEAR(angle, low.columns.at("angle")[j], 1e-6);
        }
        // Every eigenspace that the run found whole has its labels and an angle.
        for (const auto& [first, last] : eigenspaces(in.exact)) {
            if (first > 0 || last == static_cast<int>(in.exact.size())) continue;
            EXPECT_FALSE(std::isnan(in.columns.at("angle")[0]));
        }
    }
}

// Forms solved for their star, and mapped meshes.
TEST(HodgeMeasures, OtherProblems)
{
    const StatsRow star = solve(box(2, 16, "natural", "twisted-on-primal") + hodge(1, "", ", source: manufactured, measures: {wall_layer: 0.1}"));
    EXPECT_NEAR(star.get("error_common_star_u") / star.get("error_weighted_star_u"), 1, 0.2);
    std::string wavy = box(2, 16, "essential");
    wavy.replace(0, 7, "mesh: {geometry: {type: wavy, amplitude: 0.05}, ");
    const StatsRow r = solve(wavy + hodge(1, mgd6, ", source: manufactured, measures: {}"));
    EXPECT_NEAR(r.get("error_common_u") / r.get("error_weighted_u"), 1, 1e-9);
}

TEST(HodgeMeasures, CostOfASteadyRun)
{
    const std::string config = box(2, 16, "essential") + hodge(1, whitney, ", source: manufactured");
    const StatsRow r = solve(config, "{rtol: 1e-11, cost: true}");
    EXPECT_GT(r.get("setup_seconds"), 0);
    EXPECT_GT(r.get("solve_seconds"), 0);
    EXPECT_GT(r.get("nonzeros"), 3000);
    EXPECT_GE(r.get("block_1_iterations"), r.get("linear_iterations"));
    // The same solution as without it.
    EXPECT_NEAR(r.get("error_weighted_u") / solve(config).get("error_weighted_u"), 1, 1e-8);
}

TEST(HodgeMeasures, ConfigurationErrors)
{
    const auto refused = [](const std::string& config) {
        const Config c = Config::load_string(config);
        try {
            if (c.has("eigen")) EigenRun(PETSC_COMM_WORLD, c).run();
            else SteadyRun(PETSC_COMM_WORLD, c).run();
        } catch (const ConfigError& e) {
            return std::string(e.what());
        }
        return std::string();
    };
    const std::string source = ", source: manufactured", steady = "steady: {}\n";
    const auto expect = [&](const std::string& config, const std::string& text) {
        EXPECT_NE(refused(config).find(text), std::string::npos) << refused(config) << "\n" << config;
    };
    expect(box(2, 16, "essential") + hodge(1, whitney, source + ", measures: {norm: 2}") + steady, "norm");
    expect(box(2, 16, "essential") + hodge(1, whitney, source + ", measures: {wall_layer: 0.5}") + steady, "wall_layer");
    expect(box(2, 16, "essential") + hodge(1, whitney, source + ", measures: {common_norm: {scheme: best}}") + steady, "common_norm");
    // Too few cells for splines of degree 5.
    std::string small = box(2, 5, "essential");
    small.replace(small.find("stencil_width: 5"), 16, "stencil_width: 2");
    expect(small + hodge(1, whitney, source + ", measures: {}") + steady, "measures.common_norm");
    // The high-order variants have no mass matrix for a form on the dual complex. The default norm has.
    expect(box(2, 16, "essential", "twisted-on-primal") + hodge(1, "", source + ", measures: {common_norm: {scheme: high-order}}", false) + steady, "common_norm");
    EXPECT_EQ(refused(box(2, 16, "essential", "twisted-on-primal") + hodge(1, "", source + ", measures: {}", false) + steady), "");
    if (!declib::EigenSolver::available()) return;
    expect(box(2, 48, "essential") + hodge(1, whitney, "") + "eigen: {count: all}\n", "5000");
    expect(box(2, 16, "essential") + hodge(1, whitney, "") + "eigen: {count: all, check_multiplicity: true}\n", "check_multiplicity");
}
