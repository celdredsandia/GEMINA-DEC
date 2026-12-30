// The Hodge stars of the shallow water energy (`hamiltonian.hodge_star`) on meshes of every kind: conservation, derivatives, a lake
// at rest, second order, and the configurations that are refused. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

#include "curl_form_case.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

class ShallowWaterStars : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

const std::string kCurl = "type: curl-form, coriolis: 5.0", kLie = "type: lie-poisson, coriolis: 5.0, transport: {reconstruction: centered}";
const std::string kWavy = "geometry: {type: wavy, amplitude: 0.05}, ", kLine = "geometry: {type: perturbed-line, amplitude: 0.03}, ";

/// A configuration on the unit square with @p stars as the block `hodge_star`, or without one where it is empty.
Config configured(const std::string& bracket, const std::string& mesh, const std::string& stars, int cells = 16)
{
    // Walls take a star that is not diagonal with the velocity on the primal edges only.
    const bool primal = bracket.starts_with(kCurl) && mesh.find("periodic: false") != std::string::npos;
    Config c = Config::load_string(kUnitBox);
    c.set("mesh", "{dim: 2, cells: [" + std::to_string(cells) + ", " + std::to_string(cells) + "], lengths: [1.0, 1.0], " + mesh +
                      ", stencil_width: 4, grid_mapping: " + (primal ? "straight-on-primal" : "twisted-on-primal") + "}");
    c.set("model.poisson_brackets", "[{" + bracket + "}]");
    if (!stars.empty()) c.set("model.hamiltonian.hodge_star", stars);
    c.set("initial-conditions", "{name: thermal-vortex, params: {U0: 0.2, f: 5.0, H0: 1.0, s0: 5.0, radius: 0.4, power: 4.0}}");
    return c;
}

struct Case {
    std::string bracket, mesh, stars;
    [[nodiscard]] std::string what() const { return bracket + " | " + mesh + " | " + stars; }
};

/// Every star in every place it can take, on uniform and bent meshes with and without walls.
std::vector<Case> cases()
{
    std::vector<Case> all;
    for (const std::string geometry : {std::string(), kWavy, kLine})
        for (const std::string periodic : {"periodic: true", "periodic: false"}) {
            const std::string mesh = geometry + periodic;
            for (const std::string velocity : {"{scheme: galerkin}", "{scheme: collocation}", "{scheme: metric-averaged}", "{scheme: discrete-geometric}"})
                all.push_back({kCurl, mesh, "{velocity: " + velocity + "}"});
            for (const std::string density : {"{scheme: galerkin}", "{scheme: collocation}"}) {
                all.push_back({kCurl, mesh, "{velocity: {scheme: galerkin}, density: " + density + "}"});
                all.push_back({kLie, mesh, "{density: " + density + "}"});
            }
            all.push_back({kLie, mesh, ""});
            for (const std::string edge : {"weno5", "apvm"})
                all.push_back({kCurl + ", vorticity: {edge: " + edge + "}, transport: {buoyancy: ratio-weno5}", mesh, "{velocity: {scheme: collocation}}"});
            if (periodic == "periodic: false") continue; // the transport of lie-poisson needs whole cells next to walls
            all.push_back({kCurl + ", vorticity: {scheme: interior-product, reconstruction: weno3}, transport: {scheme: lie, reconstruction: weno5}", mesh,
                           "{velocity: {scheme: collocation}}"});
        }
    all.push_back({kLie, "periodic: true", "{density: {scheme: high-order, variant: full}}"});
    return all;
}

} // namespace

TEST_F(ShallowWaterStars, EveryStarKeepsEnergyAndMassesAndHasDerivatives)
{
    for (const Case& k : cases()) {
        Simulation sim(PETSC_COMM_WORLD, configured(k.bracket, k.mesh, k.stars));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State& x = sim.state();
        State xdot = vars.make_state(), d = vars.make_state();
        Gradient g = vars.make_gradient(), a = vars.make_gradient(), b = vars.make_gradient();
        sys.rhs(0, x, xdot);
        sys.energy_gradient(x, g);
        EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * xdot.norm2() * g.norm2()) << k.what();
        for (const char* q : {"h", "S"}) EXPECT_LT(std::abs(total(xdot[vars.index(q)])), 1e-13 * l1(x[vars.index(q)])) << k.what() << " " << q;
        randomize(a, 1);
        randomize(b, 2);
        const Real ab = sys.poisson_bilinear(x, a, b), ba = sys.poisson_bilinear(x, b, a);
        EXPECT_LT(std::abs(ab + ba), 1e-12 * (std::abs(ab) + a.norm2() * b.norm2() * 1e-2)) << k.what();
        // dH against differences of H. The densities of a cell of width 1/16 are 1/256 of their point values.
        randomize(d, 3);
        for (std::size_t i = 0; i < vars.size(); ++i) d[i].scale(1.0 / 256);
        const Real e = 1e-2;
        State xp = x.copy(), xm = x.copy();
        xp.axpy(e, d);
        xm.axpy(-e, d);
        const Real slope = (sys.hamiltonian().value(xp) - sys.hamiltonian().value(xm)) / (2 * e), exact = sys.pair(d, g);
        EXPECT_NEAR(slope, exact, 1e-4 * d.norm2() * g.norm2()) << k.what();
        EXPECT_LT(declib::check_adjoint(sys.tendency_graph(sys.all_terms()), x, d, xdot, declib::Linearization::Piecewise), 1e-12) << k.what();
    }
}

TEST_F(ShallowWaterStars, ALakeOfUniformBuoyancyStaysAtRestOverAMountain)
{
    const std::string hill = "{shape: gaussian, amplitude: 0.2, width: 0.15, center: [0.4, 0.55]}";
    for (const Case& k : cases()) {
        // A star of the densities that is not diagonal gives a uniform depth no uniform value on a bent mesh.
        const bool bent = k.mesh.find("geometry") != std::string::npos;
        if (bent && k.stars.find("density") != std::string::npos) continue;
        Config c = configured(k.bracket, k.mesh, k.stars, 12);
        c.set("initial-conditions", "{name: lake-at-rest, params: {h0: 1.0, s0: 10.0, topography: " + hill + "}}");
        c.set("model.hamiltonian.topography", hill);
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        // On a bent mesh the depth and the topography are balanced up to the quadrature of the cells.
        EXPECT_LT(sim.history().back().get("kinetic_energy"), bent ? 1e-15 : 1e-22) << k.what();
    }
}

TEST_F(ShallowWaterStars, FlowsOnBentMeshesConvergeAtSecondOrder)
{
    const auto error = [](const std::string& bracket, const std::string& mesh, const std::string& stars, int cells) {
        Config c = configured(bracket, mesh, stars, cells);
        c.set("timestepping", "{method: ssprk3, dt: " + std::to_string(0.16 / cells) + ", num_steps: " + std::to_string(cells / 2) + "}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        return sim.history().back().get(bracket == kCurl ? "error_v" : "error_m");
    };
    for (const std::string& mesh : {kWavy + "periodic: true", kWavy + "periodic: false"}) {
        for (const std::string scheme : {"galerkin", "collocation", "metric-averaged"}) {
            const std::string stars = "{velocity: {scheme: " + scheme + "}}";
            EXPECT_GT(std::log2(error(kCurl, mesh, stars, 16) / error(kCurl, mesh, stars, 32)), 1.75) << mesh << " " << scheme;
        }
        EXPECT_GT(std::log2(error(kLie, mesh, "", 16) / error(kLie, mesh, "", 32)), 1.75) << mesh;
    }
    // On a uniform grid a collocation star of the velocity makes the error smaller, but not of higher order.
    const std::string box = "periodic: true", stars = "{velocity: {scheme: collocation}}";
    const Real coarse = error(kCurl, box, stars, 16), fine = error(kCurl, box, stars, 32);
    EXPECT_LT(fine, 0.8 * error(kCurl, box, "", 32));
    EXPECT_NEAR(std::log2(coarse / fine), 2, 0.3);
}

TEST_F(ShallowWaterStars, BadConfigurationsNameTheKey)
{
    const auto fails_at = [](Config c, const std::string& path) {
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
            ADD_FAILURE() << path << " was accepted";
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(path), std::string::npos) << e.what();
        }
    };
    const std::string star = "model.hamiltonian.hodge_star", galerkin = "{velocity: {scheme: galerkin}}";
    fails_at(configured(kCurl, kWavy + "periodic: true", ""), star + ".velocity");
    fails_at(configured(kLie, "periodic: true", galerkin), star + ".velocity");
    fails_at(configured(kCurl, "periodic: true", "{edges: {scheme: galerkin}}"), star);
    fails_at(configured(kCurl, "periodic: true", "{velocity: {scheme: spectral}}"), star + ".velocity.scheme");
    fails_at(configured(kLie, kWavy + "periodic: true", "{density: {scheme: high-order, variant: full}}"), star + ".density");
    Config cross = configured(kCurl, "periodic: true", galerkin);
    cross.set("model.hamiltonian.kinetic_energy", "{scheme: hollingsworth}");
    fails_at(cross, "model.hamiltonian.kinetic_energy");
    fails_at(configured(kCurl, "periodic: false, boundaries: {default: transmissive}", "{velocity: {scheme: collocation}}"), star + ".velocity");
    Config walls = configured(kCurl, "periodic: false", galerkin);
    walls.set("mesh.grid_mapping", "twisted-on-primal");
    fails_at(walls, star + ".velocity");
    Config moist = configured(kLie, "periodic: true", "{density: {scheme: galerkin}}");
    moist.set("model.hamiltonian.type", "moist-thermal-shallow-water");
    fails_at(moist, star + ".density");
    Config viscous = configured(kCurl, kWavy + "periodic: true", galerkin);
    viscous.set("model.entropy", "{type: thermal-shallow-water}");
    viscous.set("model.metric_brackets", "[{type: shallow-water-viscosity, nu: 1.0e-3}]");
    fails_at(viscous, "mesh.geometry");
}
