// The curl form on orthogonal mapped meshes (stretched and annulus): skew brackets, masses, the balance of the wall
// circulations, a steady vortex in a ring, open faces, limited steps, and the meshes that the diagonal star refuses.
#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "curl_form_case.hpp"
#include "gemina/system/components.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

class CurlFormMapped : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

struct Mesh {
    std::string name, keys;
    std::vector<std::string> loops; // the suffixes of the wall loops' statistics
    [[nodiscard]] bool walls() const { return !loops.empty(); }
};

const std::string kStretched = "geometry: {type: stretched, amplitude: 0.1}, lengths: [1.0, 1.5]";
const std::vector<Mesh> kMeshes{
    {"stretched", kStretched + ", periodic: true", {}},
    {"stretched channel", kStretched + ", periodic: [true, false]", {"_y_low", "_y_high"}},
    {"stretched box", kStretched + ", periodic: false", {""}},
    {"ring", "geometry: {type: annulus, radii: [1.0, 2.0], angles: [0, 360], center: [0.7, -3.0]}, periodic: [false, true]",
     {"_x_low", "_x_high"}},
    {"sector", "geometry: {type: annulus, radii: [1.0, 2.0], angles: [30, 160]}, periodic: false", {""}}};

const std::string kTrisk = "vorticity: {}, transport: {}";
const std::vector<std::string> kOptions{
    kTrisk,
    "vorticity: {edge: weno5, coriolis_edge: centered4}, transport: {depth: weno5, buoyancy: weno5}",
    "vorticity: {edge: apvm}, transport: {buoyancy: mean-of-ratios}",
    "vorticity: {scheme: interior-product, reconstruction: weno3}, transport: {scheme: lie, reconstruction: weno5}, "
    "mixing_ratios: {S: {carrier: h}}"};

Config configured(const Mesh& mesh, const std::string& mapping, const std::string& options, const std::string& cells = "[12, 16]")
{
    Config c = Config::load_string(kUnitBox);
    c.set("mesh", "{dim: 2, cells: " + cells + ", " + mesh.keys + ", grid_mapping: " + mapping + "}");
    c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 5.0, " + options + "}]");
    c.set("initial-conditions", "{name: shallow-water-gaussian}");
    return c;
}

/// Random velocities and densities whose values per area are in [1, 3].
State random_flow(const MetriplecticSystem& sys, unsigned seed)
{
    State x = random_state(sys, seed);
    for (const char* q : {"h", "S"}) {
        declib::Form& f = x[sys.variables().index(q)];
        VecPointwiseMult(f.global_vec(), f.global_vec(), declib::trisk_cell_measures(f.space_ptr()).global_vec());
    }
    return x;
}

} // namespace

TEST_F(CurlFormMapped, EveryMeshKeepsEnergyMassesAndTheCirculationBalance)
{
    for (const auto& mesh : kMeshes)
        for (const auto& mapping : kMappings)
            for (const auto& options : kOptions) {
                if (mesh.walls() && mapping == "straight-on-primal" && options.find("lie") != std::string::npos) continue;
                const std::string what = mesh.name + " " + mapping + " " + options;
                Simulation sim(PETSC_COMM_WORLD, configured(mesh, mapping, options));
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = random_flow(sys, 3);
                const_cast<PoissonBracket&>(*sys.poisson_brackets().at(0)).initialized(x);
                Gradient g = vars.make_gradient();
                State xdot = vars.make_state();
                sys.rhs(0, x, xdot);
                sys.energy_gradient(x, g);
                EXPECT_GT(vmax(xdot[vars.index("v")]), 1e-3) << what;
                EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * xdot.norm2() * g.norm2()) << what;
                for (const char* q : {"h", "S"}) {
                    const auto& t = xdot[vars.index(q)];
                    EXPECT_GT(l1(t), 0) << what << " " << q;
                    EXPECT_LT(std::abs(total(t)), 1e-13 * l1(t)) << what << " " << q;
                }
                const StatsRow row = bracket_statistics(sys, x);
                State y = x.copy();
                for (std::size_t i = 0; i < vars.size(); ++i)
                    if (vars[i].name[0] == 'v') y[i].fill(0).axpy(1, xdot[i]);
                const StatsRow rate = bracket_statistics(sys, y);
                Real sum = 0;
                for (const auto& s : mesh.loops) {
                    // The rule for the vorticity at the walls keeps every loop's circulation but for the baroclinic source.
                    if (options.find("interior-product") == std::string::npos)
                        EXPECT_NEAR(rate.get("wall_circulation" + s), row.get("baroclinic_wall_source" + s),
                                    1e-12 * l1(xdot[vars.index("v")]))
                            << what << s;
                    sum += row.get("wall_circulation" + s);
                }
                const Real area = total(declib::trisk_cell_measures(vars.space("h"))), f = 5.0 * area;
                EXPECT_NEAR(row.get("total_vorticity") - f, sum, 1e-6 * f) << what;
            }
}

TEST_F(CurlFormMapped, VortexInARingIsSteadyToSecondOrder)
{
    // Solid rotation with angular velocity w in a ring on an f-plane: with h = 2 + 0.1 r^2 the pressure p = s h^2 / 2
    // has p' = h (w^2 + f w) r.
    const Real w = 0.3, f = 1.0;
    const auto depth = [](Real r) { return 2 + 0.1 * r * r; };
    const auto buoyancy = [=](Real r) {
        const Real p = 6 + (w * w + f * w) * (r * r + 0.025 * std::pow(r, 4));
        return 2 * p / (depth(r) * depth(r));
    };
    // The flow has no radial velocity: with the sharp switch round-off chooses the upwind sides across it, and changes of
    // 1e-15 in the state move the order of the velocity along the walls between 0.7 and 1.6. The smooth one does not ask for a side.
    std::vector<std::string> variants = kOptions;
    const std::string smooth = ", upwind_switch: tanh, switch_width: 0.2}";
    variants.back() = "vorticity: {scheme: interior-product, reconstruction: weno3" + smooth +
                      ", transport: {scheme: lie, reconstruction: weno5" + smooth + ", mixing_ratios: {S: {carrier: h}}";
    for (const auto& mapping : kMappings)
        for (const std::string& options : variants) {
            if (mapping == "straight-on-primal" && options.find("lie") != std::string::npos) continue;
            const std::string what = mapping + " " + options;
            std::map<std::string, std::vector<Real>> error;
            for (const int n : {8, 16}) {
                Config c = Config::load_string(kUnitBox);
                c.set("mesh", "{dim: 2, cells: [" + std::to_string(n) + ", " + std::to_string(4 * n) +
                                  "], geometry: {type: annulus, radii: [1.0, 2.0], angles: [0, 360]}, periodic: [false, true], "
                                  "grid_mapping: " + mapping + "}");
                c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 1.0, " + options + "}]");
                c.set("initial-conditions", "{name: shallow-water-gaussian}");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                State x = vars.make_state();
                const auto velocity = [w](std::span<const Real> p, std::span<Scalar> u) {
                    u[0] = -w * p[1];
                    u[1] = w * p[0];
                };
                const auto r = [](std::span<const Real> p) { return std::hypot(p[0], p[1]); };
                x[vars.index("v")] = vars.space("v")->from_function(velocity, declib::FieldKind::OneForm);
                if (vars.contains("v_wall"))
                    x[vars.index("v_wall")] = vars.space("v_wall")->from_function(velocity, declib::FieldKind::OneForm);
                x[vars.index("h")] = vars.space("h")->from_function([&](auto p, auto v) { v[0] = depth(r(p)); });
                x[vars.index("S")] = vars.space("S")->from_function([&](auto p, auto v) { v[0] = depth(r(p)) * buoyancy(r(p)); });
                const_cast<PoissonBracket&>(*sys.poisson_brackets().at(0)).initialized(x);
                // Four steps of a fourth-order method.
                const State start = x.copy();
                const int steps = 4 * n;
                const Real dt = 1.0 / steps;
                for (int step = 0; step < steps; ++step) {
                    const State x0 = x.copy();
                    State k = vars.make_state(), y = x.copy();
                    for (const auto& [a, b] : {std::pair{0.0, 1.0 / 6}, {0.5, 1.0 / 3}, {0.5, 1.0 / 3}, {1.0, 1.0 / 6}}) {
                        if (a > 0) {
                            y = x0.copy();
                            y.axpy(a * dt, k);
                        }
                        sys.rhs(0, y, k);
                        x.axpy(b * dt, k);
                    }
                }
                x.axpy(-1, start);
                for (std::size_t i = 0; i < vars.size(); ++i) {
                    error[vars[i].name].push_back(x[i].norm2() / start[i].norm2());
                    error[vars[i].name + " max"].push_back(vmax(x[i]) / vmax(start[i]));
                }
            }
            // The velocity along the walls changes by less than 1e-6 with most options. The half cells of
            // straight-on-primal hold the largest errors.
            for (const auto& [name, e] : error) {
                if (name.find("max") != std::string::npos || e[1] < 1e-6) continue;
                // With the vorticity in an interior product the velocity along the walls converges at order 1.3 here (S25
                // in TODO.md).
                const bool wall = name == "v_wall" && options.find("interior-product") != std::string::npos;
                const bool twisted = mapping == "twisted-on-primal";
                EXPECT_GT(std::log2(e[0] / e[1]), wall ? 1.1 : twisted ? 1.8 : 1.6) << what << " " << name;
                EXPECT_LT(e[1], wall ? 1e-5 : twisted ? 1e-4 : 1e-3) << what << " " << name;
            }
        }
}

namespace {

/// Meshes with open faces on every side but for the walls named by the test.
const std::vector<Mesh> kOpenMeshes{
    {"stretched", "lengths: [1.0, 1.5], geometry: {type: stretched, amplitude: [0.05, -0.05]}, periodic: false", {}},
    {"sector", "lengths: [1.0, 2.5], geometry: {type: annulus, radii: [1.0, 2.0], angles: [30, 100], center: [0.7, 0.2]}, periodic: false", {}}};

} // namespace

TEST_F(CurlFormMapped, OpenFacesCarryTheChangeOfEnergyAndMasses)
{
    for (const auto& mesh : kOpenMeshes)
        for (const auto& mapping : kMappings)
            for (const std::string boundaries : {"{default: transmissive}", "{default: inflow}",
                                                 "{default: slip-wall, x-low: inflow, x-high: transmissive}"}) {
                SCOPED_TRACE(mesh.name + " " + mapping + " " + boundaries);
                Config c = configured(mesh, mapping, kTrisk);
                c.set("mesh.boundaries", boundaries);
                c.set("initial-conditions", "{name: density-wave}");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                State x = sim.state().copy(), xdot = vars.make_state();
                State noise = vars.make_state();
                randomize(noise, 3);
                for (std::size_t i = 0; i < vars.size(); ++i)
                    x[i].axpy(0.05 * (vars[i].name == "h" || vars[i].name == "S" ? vmax(x[i]) : 1.0), noise[i]);
                Gradient g = vars.make_gradient();
                sys.rhs(0, x, xdot);
                sys.energy_gradient(x, g);
                StatsRow row;
                sys.statistics(0, x, row);
                const Real rate = row.get("boundary_energy_rate");
                EXPECT_GT(std::abs(rate), 1e-6);
                EXPECT_LT(std::abs(sys.pair(xdot, g) - rate), 1e-12 * xdot.norm2() * g.norm2());
                for (const char* q : {"h", "S"}) {
                    const auto& t = xdot[vars.index(q)];
                    EXPECT_LT(std::abs(total(t) - row.get(std::string("boundary_mass_rate_") + q)), 1e-12 * l1(t)) << q;
                }
            }
}

TEST_F(CurlFormMapped, UniformGeostrophicFlowPassesThroughOpenFacesWithSmallErrors)
{
    // The same velocity everywhere, balanced by the slope of the depth: it crosses the faces at every angle.
    for (const auto& mesh : kOpenMeshes)
        for (const auto& mapping : kMappings) {
            SCOPED_TRACE(mesh.name + " " + mapping);
            std::map<std::string, std::vector<Real>> error;
            for (const int n : {12, 24}) {
                Config c = configured(mesh, mapping, kTrisk, "[" + std::to_string(n) + ", " + std::to_string(n) + "]");
                c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 1.0}]");
                c.set("mesh.boundaries", "{default: inflow}");
                c.set("initial-conditions", "{name: zonal-flow, params: {profile: uniform, U0: 0.3, f0: 1.0, g: 1.0, H0: 3.0, diagonal: false}}");
                c.set("timestepping", "{method: rk4, cfl: 0.5, final_time: 0.5}");
                Simulation sim(PETSC_COMM_WORLD, c);
                sim.run();
                for (const char* q : {"error_h", "error_v"}) error[q].push_back(sim.history().back().get(q));
            }
            // Through the rays of the sector the velocity across the face changes along the flow. The half edges of
            // twisted-on-primal then differ from it at first order, and the half cells of straight-on-primal hold its energy
            // half a cell inside: small errors of a lower order.
            const bool rays = mesh.name == "sector", twisted = mapping == "twisted-on-primal";
            for (const auto& [name, e] : error) {
                EXPECT_GT(std::log2(e[0] / e[1]), !rays ? 1.8 : twisted ? 1.3 : 0.7) << name << " " << e[0] << " " << e[1];
                EXPECT_LT(e[1], name == "error_h" ? 2e-4 : 3e-3) << name;
            }
        }
}

TEST_F(CurlFormMapped, LimitedStepsInARingKeepTheBoundsAndTheEnergy)
{
    Config c = configured(kMeshes.at(3), "twisted-on-primal", "vorticity: {edge: weno5}, transport: {depth: weno5, buoyancy: weno5}, "
                                                              "step_limiter: {default: {bounds: positive}, per_variable: {S: {bounds: local}}}");
    c.set("model.variables", "{tracers: [{name: q}]}");
    c.set("initial-conditions", "{name: shallow-water-gaussian, params: {tracers: {q: {shape: gaussian}}}}");
    c.set("timestepping", "{method: energy-conserving, cfl: 0.5, num_steps: 10, energy-conserving: {solver: sweeps, sweeps: 3, quadrature_points: 3}}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& vars = metriplectic(sim).variables();
    const auto buoyancy = [&vars](const State& x) {
        declib::Form s = x[vars.index("S")].copy();
        VecPointwiseDivide(s.global_vec(), s.global_vec(), x[vars.index("h")].global_vec());
        PetscReal low = 0, high = 0;
        VecMin(s.global_vec(), nullptr, &low);
        VecMax(s.global_vec(), nullptr, &high);
        return std::pair{low, high};
    };
    const auto before = buoyancy(sim.state());
    const Real energy = metriplectic(sim).hamiltonian().value(sim.state());
    sim.run();
    const auto after = buoyancy(sim.state());
    PetscReal q = 0;
    VecMin(sim.state()[vars.index("q")].global_vec(), nullptr, &q);
    EXPECT_GE(q, 0);
    EXPECT_GE(after.first, before.first * (1 - 1e-12));
    EXPECT_LE(after.second, before.second * (1 + 1e-12));
    EXPECT_NEAR(metriplectic(sim).hamiltonian().value(sim.state()), energy, 1e-12 * energy);
}

TEST_F(CurlFormMapped, OtherMeshesNeedAStarThatIsNotDiagonal)
{
    for (const std::string geometry : {"{type: wavy, amplitude: 0.05}", "{type: rough, amplitude: 0.1}", "{type: sheared, shear: 0.2}"}) {
        Mesh mesh{"", "lengths: [1.0, 1.5], periodic: [false, true], geometry: " + geometry, {}};
        try {
            Simulation sim(PETSC_COMM_WORLD, configured(mesh, "twisted-on-primal", kTrisk));
            FAIL() << geometry;
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find("mesh.geometry"), std::string::npos) << e.what();
        }
    }
}
