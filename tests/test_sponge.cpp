// The sponge: relaxation towards an exterior state beside open sides.
#include <gtest/gtest.h>

#include <cmath>
#include <string>

#include <petscsys.h>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

const char* const kBase = R"(
mesh:
  dim: 2
  cells: [16, 16]
  lengths: [2.0, 2.0]
  stencil_width: 4
  periodic: false
  grid_mapping: twisted-on-primal
  boundaries: {default: transmissive}
model:
  poisson_brackets: [{type: curl-form}]
  hamiltonian: {type: thermal-shallow-water}
  forcings:
    - {type: sponge, width: 0.5, rate: 8.0, state: {name: buoyancy-patch, params: {velocity: [0.0, 0.0], s0: 1.0, H0: 1.0, jump: 0.0}}}
initial-conditions:
  name: buoyancy-patch
  params: {velocity: [0.3, 0.2], s0: 1.0, H0: 1.0, jump: 0.3, radius: 0.3, width: 0.12}
timestepping: {method: rk4, cfl: 0.5, final_time: 1.0}
)";

Config make(const std::string& bracket, const std::string& mapping = "twisted-on-primal")
{
    Config c = Config::load_string(kBase);
    c.set("model.poisson_brackets", "[{type: " + bracket + "}]");
    c.set("mesh.grid_mapping", mapping);
    return c;
}

const MetriplecticSystem& system_of(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

Real vmax(const declib::Form& f) { return f.norm_max(); }

Real difference(const declib::Form& a, const declib::Form& b)
{
    declib::Form d = a.copy();
    d.axpy(-1, b);
    return vmax(d);
}

class SpongeTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(SpongeTest, RelaxesEveryVariableInTheStripAlone)
{
    // The term of the sponge against the formula in the cells.
    for (const std::string bracket : {"curl-form", "lie-poisson"}) {
        SCOPED_TRACE(bracket);
        Simulation a(PETSC_COMM_WORLD, make(bracket));
        const auto& sa = system_of(a);
        const auto& vars = sa.variables();
        State fa = vars.make_state();
        sa.rhs_terms(0, a.state(), fa, {false, true});
        const Real rate = 8.0, cell = 4.0 / 256;
        // S = s h of the patch at uniform pressure; the mean of (1 - d / w)^2 over a cell comes from its midpoint up to (dx / w)^2 / 12.
        for (const char* name : {"h", "S"}) {
            const declib::Form& x = a.state()[vars.index(name)];
            const declib::Form strength = x.space().from_function([](std::span<const Real> p, std::span<Scalar> v) {
                const Real d = std::min({p[0], 2 - p[0], p[1], 2 - p[1], 0.5});
                v[0] = (1 - 2 * d) * (1 - 2 * d);
            });
            declib::Form expected = x.copy();
            expected.fill(cell).axpy(-1, x);
            PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(expected.global_vec(), expected.global_vec(), strength.global_vec()));
            expected.scale(rate / cell);
            EXPECT_GT(vmax(expected), 0) << name;
            EXPECT_LT(difference(fa[vars.index(name)], expected), 1e-12) << name;
        }
        // The energy changes by what the statistic says.
        Gradient g = vars.make_gradient();
        sa.energy_gradient(a.state(), g);
        StatsRow row;
        sa.statistics(0, a.state(), row);
        EXPECT_NEAR(sa.pair(fa, g), row.get("sponge_energy_rate"), 1e-12);
        EXPECT_LT(row.get("sponge_energy_rate"), -1e-3);
    }
}

TEST_F(SpongeTest, KeepsTheStateItRelaxesTo)
{
    // On an annulus as well, where a side is a circle or a ray; without `state` the run's own start.
    for (const std::string geometry : {"rectilinear", "{type: annulus, radii: [1.0, 2.0], angles: [30, 250]}"}) {
        SCOPED_TRACE(geometry);
        Config c = make("curl-form");
        c.set("mesh.geometry", geometry);
        c.set("model.forcings", "[{type: sponge, width: 0.5, rate: 8.0}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = system_of(sim);
        State f = sys.variables().make_state();
        sys.rhs_terms(0, sim.state(), f, {false, true});
        for (std::size_t i = 0; i < f.size(); ++i) EXPECT_LT(vmax(f[i]), 1e-13) << sys.variables()[i].name;
    }
}

TEST_F(SpongeTest, TakesUpWhatOpenSidesReflect)
{
    // A round hump leaves through the sides, which reflect the part that meets them at an angle.
    for (const std::string bracket : {"curl-form", "lie-poisson"}) {
        const auto left = [&](bool sponge) {
            Config c = make(bracket);
            c.set("initial-conditions.params", "{velocity: [0.0, 0.0], s0: 1.0, H0: 1.0, jump: 0.0}");
            c.set("mesh.cells", "[32, 32]");
            if (!sponge) c.set("model.forcings", "[]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = system_of(sim);
            const auto& vars = sys.variables();
            const State rest = sim.state().copy();
            const declib::Form bump = rest[vars.index("h")].space().from_function([](std::span<const Real> p, std::span<Scalar> o) {
                o[0] = 0.01 * std::exp(-((p[0] - 1) * (p[0] - 1) + (p[1] - 1) * (p[1] - 1)) / 0.04);
            });
            State x = rest.copy(), k = vars.make_state();
            for (const char* name : {"h", "S"}) x[vars.index(name)].axpy(1, bump);
            const Real dt = 0.02;
            for (int n = 0; n < 125; ++n) { // to t = 2.5, 2.5 times what a wave needs from the middle to a side
                const State x0 = x.copy();
                State y = x.copy();
                for (const auto& [a, b] : {std::pair{0.0, 1.0 / 6}, {0.5, 1.0 / 3}, {0.5, 1.0 / 3}, {1.0, 1.0 / 6}}) {
                    if (a > 0) y = x0.copy(), y.axpy(a * dt, k);
                    sys.rhs(0, y, k);
                    x.axpy(b * dt, k);
                }
            }
            declib::Form d = x[vars.index("h")].copy();
            d.axpy(-1, rest[vars.index("h")]);
            return d.norm2() / bump.norm2();
        };
        const Real with = left(true), without = left(false);
        EXPECT_LT(with, 0.4 * without) << bracket;
        EXPECT_LT(with, 0.02) << bracket << " " << without;
    }
}

TEST_F(SpongeTest, ConfigurationErrorsNameTheKey)
{
    const auto message = [](const std::string& forcing, const std::string& boundaries = "{default: transmissive}") {
        Config c = make("curl-form");
        c.set("model.forcings", "[" + forcing + "]");
        c.set("mesh.boundaries", boundaries);
        if (boundaries.find("transmissive") == std::string::npos) c.set("initial-conditions", "{name: density-wave}");
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
        } catch (const Error& e) {
            return std::string(e.what());
        }
        return std::string();
    };
    EXPECT_NE(message("{type: sponge, rate: 1.0}").find("width"), std::string::npos);
    EXPECT_NE(message("{type: sponge, width: 0.5}").find("rate"), std::string::npos);
    EXPECT_NE(message("{type: sponge, width: -0.5, rate: 1.0}").find("width"), std::string::npos);
    EXPECT_NE(message("{type: sponge, width: 0.5, rate: 1.0, sides: [left]}").find("sides"), std::string::npos);
    EXPECT_NE(message("{type: sponge, width: 0.5, rate: 1.0, state: {params: {}}}").find("state.name"), std::string::npos);
    EXPECT_NE(message("{type: sponge, width: 0.5, rate: 1.0}", "{default: slip-wall}").find("open boundaries"), std::string::npos);
    EXPECT_EQ(message("{type: sponge, width: 0.5, rate: 1.0, sides: [x-high]}", "{default: slip-wall}"), "");
}
