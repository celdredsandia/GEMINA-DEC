// Compressible Euler on the Lie-Poisson bracket, the viscous regularization
// (metric bracket) and open boundaries. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/brackets/viscous_regularization.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

const char* kSod = R"(
mesh: {dim: 1, cells: [64], lengths: [1.0], periodic: false, boundaries: {default: transmissive}}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: viscous-regularization}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann
  params: {left: {rho: 1.0, u: 0.0, p: 1.0}, right: {rho: 0.125, u: 0.0, p: 0.1}}
timestepping: {method: ssprk3, cfl: 0.3, final_time: 0.05}
)";

const char* kBox2D = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: true}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: upwind}}]
  metric_brackets: [{type: viscous-regularization}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann-2d
  params:
    ne: {rho: 1.5, u: 0.0, v: 0.0, p: 1.5}
    nw: {rho: 0.5323, u: 1.206, v: 0.0, p: 0.3}
    sw: {rho: 0.138, u: 1.206, v: 1.206, p: 0.029}
    se: {rho: 0.5323, u: 0.0, v: 1.206, p: 0.3}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 2}
)";

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

class CompressibleEuler : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

void randomize(declib::MultiForm& f, unsigned seed, Real lo = -1, Real hi = 1)
{
    PetscRandom r;
    PetscRandomCreate(PETSC_COMM_WORLD, &r);
    PetscRandomSetSeed(r, seed);
    PetscRandomSeed(r);
    PetscRandomSetInterval(r, lo, hi);
    VecSetRandom(f.global_vec(), r);
    PetscRandomDestroy(&r);
}

/// A random fluid state: rho in [1, 2] and s in [-0.5, 0.5] per unit volume, |u| below 1.
State random_state(const MetriplecticSystem& sys, unsigned seed, Real volume)
{
    const auto& vars = sys.variables();
    State x = vars.make_state();
    randomize(x, seed);
    const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
    VecShift(x[ir].global_vec(), 3.0);
    VecScale(x[ir].global_vec(), 0.5 * volume); // [1, 2] volume
    VecScale(x[is].global_vec(), 0.5 * volume);
    VecScale(x[im].global_vec(), 0.5 * volume);
    return x;
}

Real cell_volume(const Config& c)
{
    const Config m = c.child("mesh");
    const auto n = m.get<int>("dim");
    Real v = 1;
    for (int a = 0; a < n; ++a) v *= m.child("lengths").at(a).as<Real>() / m.child("cells").at(a).as<Real>();
    return v;
}

/// (A, G) of the metric bracket at x: the pairing of M(x; dH) G with A.
Real metric_bilinear(const MetriplecticSystem& sys, const State& x, const Gradient& a, const Gradient& b)
{
    const auto& vars = sys.variables();
    Gradient dH = vars.make_gradient();
    sys.energy_gradient(x, dH);
    State zero = vars.make_state(), mb = vars.make_state();
    zero.fill(0);
    mb.fill(0);
    for (const auto& br : sys.metric_brackets()) {
        br->prepare(x, dH, zero);
        br->apply(x, dH, b, mb);
    }
    return sys.pair(mb, a);
}

std::vector<std::string> metric_variants()
{
    return {"[{type: viscous-regularization}]",
            "[{type: viscous-regularization, coefficient: {type: constant, value: 0.01}}]",
            "[{type: viscous-regularization, coefficient: {type: entropy-viscosity}}]",
            "[{type: viscous-regularization, mass: 2.0, momentum: 0.5, entropy: 0.0}]",
            "[{type: viscous-regularization, stress: symmetric-gradient}]",
            "[{type: viscous-regularization, coefficient: {limiter: minbee}}]",
            "[{type: viscous-regularization, coefficient: {type: entropy-viscosity, limiter: minbee, limiter_variable: density}}]"};
}

} // namespace

TEST_F(CompressibleEuler, HamiltonianAndEntropyPassTaylorTests)
{
    for (const char* cfg : {kSod, kBox2D}) {
        Config c = Config::load_string(cfg);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = random_state(sys, 3, cell_volume(c));
        State d = vars.make_state();
        randomize(d, 4);
        d.scale(0.1 * cell_volume(c));
        Gradient g = vars.make_gradient(), gs = vars.make_gradient();
        sys.energy_gradient(x, g);
        sys.entropy_gradient(x, gs);
        const Real H0 = sys.energy(x), dH = sys.pair(d, g);
        std::vector<Real> r;
        for (Real e = 1e-1; e > 1e-5; e /= 2) {
            State xe = x.copy();
            xe.axpy(e, d);
            r.push_back(std::abs(sys.energy(xe) - H0 - e * dH));
            EXPECT_NEAR(sys.entropy(xe) - sys.entropy(x), e * sys.pair(d, gs), 1e-12 * std::abs(sys.entropy(x)) + 1e-14);
        }
        for (std::size_t i = 1; i < r.size(); ++i) EXPECT_NEAR(r[i - 1] / r[i], 4.0, 0.2) << "halving " << i;
    }
}

TEST_F(CompressibleEuler, MetricBracketIsSymmetricPositiveAndDegenerate)
{
    for (const char* cfg : {kSod, kBox2D})
        for (bool walls : {false, true})
            for (const auto& metric : metric_variants()) {
                Config c = Config::load_string(cfg);
                if (walls) {
                    c.set("mesh.periodic", "false");
                    c.set("mesh.boundaries", "{default: slip-wall}");
                }
                c.set("model.metric_brackets", metric);
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = random_state(sys, 5, cell_volume(c));
                Gradient a = vars.make_gradient(), b = vars.make_gradient(), dH = vars.make_gradient();
                randomize(a, 6);
                randomize(b, 7);
                sys.energy_gradient(x, dH);
                const Real ab = metric_bilinear(sys, x, a, b), ba = metric_bilinear(sys, x, b, a);
                const Real aa = metric_bilinear(sys, x, a, a), bb = metric_bilinear(sys, x, b, b);
                const std::string what = std::string(cfg == kSod ? "1D" : "2D") + (walls ? " walls " : " ") + metric;
                EXPECT_LT(std::abs(ab - ba), 1e-12 * (std::abs(aa) + std::abs(bb))) << what;
                EXPECT_GE(aa, 0) << what;
                EXPECT_GT(aa, 0) << what;
                EXPECT_LE(ab * ab, aa * bb * (1 + 1e-12)) << what;
                // Degeneracy: M(x; dH) dH = 0, so (A, H) = 0 for every A.
                const Real ah = metric_bilinear(sys, x, a, dH), hh = metric_bilinear(sys, x, dH, dH);
                EXPECT_LT(std::abs(ah), 1e-13 * std::sqrt(aa * metric_bilinear(sys, x, dH, dH) + aa * aa) + 1e-300) << what;
                EXPECT_LT(std::abs(hh), 1e-13 * aa) << what;
            }
}

TEST_F(CompressibleEuler, VelocityJumpStressDampsOddEvenModes)
{
    // A uniform gas with an odd-even velocity u = +-0.1: the compact velocity-jump stress
    // dissipates it, the centered symmetric gradient does not see it.
    Real production[2];
    int i = 0;
    for (const char* stress : {"velocity-jump", "symmetric-gradient"}) {
        Config c = Config::load_string(kSod);
        c.set("mesh.periodic", "true");
        c.set("model.metric_brackets", std::string("[{type: viscous-regularization, mass: 0, entropy: 0, stress: ") +
                                           stress + ", coefficient: {type: constant, value: 0.01}}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const Real vol = cell_volume(c);
        State x = vars.make_state();
        x[vars.index("rho")].fill(vol);
        x[vars.index("s")].fill(0.5 * vol);
        Vec m = x[vars.index("m")].global_vec();
        PetscInt lo, hi;
        VecGetOwnershipRange(m, &lo, &hi);
        PetscScalar* a;
        VecGetArray(m, &a);
        for (PetscInt k = lo; k < hi; ++k) a[k - lo] = (k % 2 ? 0.1 : -0.1) * vol;
        VecRestoreArray(m, &a);
        Gradient gs = vars.make_gradient();
        sys.entropy_gradient(x, gs);
        production[i++] = metric_bilinear(sys, x, gs, gs);
    }
    EXPECT_GT(production[0], 1.0);
    EXPECT_LT(std::abs(production[1]), 1e-12 * production[0]);
}

TEST_F(CompressibleEuler, MinbeeLimiterSparesSmoothDataAndKeepsSteps)
{
    // 1D, 64 cells: entropy production (S, S) of the wavespeed viscosity with and without the
    // minbee limiter, for a smooth periodic state and for a step.
    for (bool smooth : {true, false}) {
        Real production[2];
        std::vector<Real> phi;
        for (int limited = 0; limited < 2; ++limited) {
            Config c = Config::load_string(kSod);
            if (smooth) c.set("mesh.periodic", "true");
            c.set("model.metric_brackets", limited ? "[{type: viscous-regularization, coefficient: {limiter: minbee}}]"
                                                   : "[{type: viscous-regularization}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const Real vol = cell_volume(c);
            State x = vars.make_state();
            Vec r = x[vars.index("rho")].global_vec(), s = x[vars.index("s")].global_vec(),
                m = x[vars.index("m")].global_vec();
            PetscInt lo, hi;
            VecGetOwnershipRange(r, &lo, &hi);
            PetscScalar *ra, *sa, *ma;
            VecGetArray(r, &ra);
            VecGetArray(s, &sa);
            VecGetArray(m, &ma);
            for (PetscInt k = lo; k < hi; ++k) {
                const Real xc = (k + 0.5) / 64.0;
                const Real rho = smooth ? 1 + 0.2 * std::sin(2 * M_PI * xc) : (xc < 0.5 ? 1.0 : 0.125);
                ra[k - lo] = rho * vol;
                sa[k - lo] = 0.2 * rho * vol;
                ma[k - lo] = 0.1 * rho * vol;
            }
            VecRestoreArray(r, &ra);
            VecRestoreArray(s, &sa);
            VecRestoreArray(m, &ma);
            Gradient gs = vars.make_gradient();
            sys.entropy_gradient(x, gs);
            production[limited] = metric_bilinear(sys, x, gs, gs);
            if (limited)
                phi = dynamic_cast<const ViscousRegularization&>(*sys.metric_brackets().front()).limiter();
        }
        ASSERT_GT(production[0], 0);
        if (smooth) {
            // 1 - phi ~ h |q'' / q'|: the limited production is O(h) of the full one (0.07 at 64 cells).
            EXPECT_LT(production[1], 0.1 * production[0]);
            // Away from the extrema at x = 1/4, 3/4 the data is monotone and phi is close to 1.
            Real big = 0;
            for (Real p : phi) big = std::max(big, p);
            MPI_Allreduce(MPI_IN_PLACE, &big, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
            EXPECT_GT(big, 0.95);
        } else {
            // Only the step face has a jump, and its neighbours have none: full viscosity.
            EXPECT_NEAR(production[1], production[0], 1e-12 * production[0]);
            for (Real p : phi) EXPECT_EQ(p, 0);
        }
    }
}

TEST_F(CompressibleEuler, RightHandSideConservesEnergyAndProducesEntropy)
{
    // Periodic and walled domains: dH/dt = 0 exactly and dS/dt >= 0, mass conserved.
    for (const char* cfg : {kSod, kBox2D})
        for (bool walls : {false, true}) {
            Config c = Config::load_string(cfg);
            c.set("mesh.periodic", walls ? "false" : "true");
            if (walls) c.set("mesh.boundaries", "{default: slip-wall}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = random_state(sys, 9, cell_volume(c));
            State xdot = vars.make_state();
            Gradient g = vars.make_gradient(), gs = vars.make_gradient();
            sys.rhs(0, x, xdot);
            sys.energy_gradient(x, g);
            sys.entropy_gradient(x, gs);
            const Real scale = xdot.norm2() * g.norm2();
            EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * scale) << cfg << " walls " << walls;
            EXPECT_GT(sys.pair(xdot, gs), 0) << walls;
            PetscScalar mass_rate;
            VecSum(xdot[vars.index("rho")].global_vec(), &mass_rate);
            EXPECT_LT(std::abs(PetscRealPart(mass_rate)), 1e-13 * xdot.norm2()) << walls;
        }
}

TEST_F(CompressibleEuler, OpenBoundariesAccountForTheBoundaryFluxes)
{
    // With transmissive and inflow faces the energy and mass budgets close on the boundary term.
    for (const char* bc : {"{default: transmissive}", "{x-low: inflow, x-high: transmissive}"}) {
        Config c = Config::load_string(kSod);
        c.set("mesh.boundaries", bc);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = random_state(sys, 13, cell_volume(c));
        State xdot = vars.make_state(), beta = vars.make_state();
        Gradient g = vars.make_gradient();
        sys.rhs(0, x, xdot);
        ASSERT_TRUE(sys.boundary_term(x, beta));
        sys.energy_gradient(x, g);
        const Real scale = xdot.norm2() * g.norm2();
        EXPECT_LT(std::abs(sys.pair(xdot, g) - sys.pair(beta, g)), 1e-13 * scale) << bc;
        EXPECT_GT(std::abs(sys.pair(beta, g)), 1e-6 * scale) << bc;
        for (const char* name : {"rho", "s"}) {
            PetscScalar r, b;
            VecSum(xdot[vars.index(name)].global_vec(), &r);
            VecSum(beta[vars.index(name)].global_vec(), &b);
            if (std::string(name) == "rho") EXPECT_NEAR(PetscRealPart(r), PetscRealPart(b), 1e-13 * xdot.norm2()) << bc;
        }
    }
}

TEST_F(CompressibleEuler, UniformFlowIsSteadyWithOpenBoundaries)
{
    // A uniform flow through transmissive and inflow faces stays exactly uniform.
    for (const char* bc : {"{default: transmissive}", "{x-low: inflow, x-high: transmissive}",
                           "{x-low: transmissive, x-high: inflow}"})
        for (const char* u : {"0.5", "-0.7"}) {
            Config c = Config::load_string(kSod);
            c.set("mesh.boundaries", bc);
            c.set("initial-conditions.params",
                  std::string("{left: {rho: 1.3, u: ") + u + ", p: 0.8}, right: {rho: 1.3, u: " + u + ", p: 0.8}}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State xdot = vars.make_state();
            sys.rhs(0, sim.state(), xdot);
            EXPECT_LT(xdot.norm2(), 1e-12 * sim.state().norm2()) << bc << " u " << u;
        }
}

TEST_F(CompressibleEuler, WallsReflectAndEntropyNeverDecreases)
{
    // Sod in a closed tube: mass is conserved to round-off and the entropy grows at every step.
    Config c = Config::load_string(kSod);
    c.set("mesh.boundaries", "{default: slip-wall}");
    c.set("timestepping.final_time", "0.4");
    c.set("output.stats_every", "1");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    PetscScalar m0;
    VecSum(sim.state()[vars.index("rho")].global_vec(), &m0);
    sim.run();
    const auto& h = sim.history();
    ASSERT_GT(h.size(), 10u);
    for (std::size_t i = 1; i < h.size(); ++i)
        EXPECT_GE(h[i].get("entropy"), h[i - 1].get("entropy") - 1e-14 * std::abs(h[i - 1].get("entropy"))) << "row " << i;
    EXPECT_GT(h.back().get("entropy"), h.front().get("entropy"));
    PetscScalar m1;
    VecSum(sim.state()[vars.index("rho")].global_vec(), &m1);
    EXPECT_NEAR(PetscRealPart(m1), PetscRealPart(m0), 1e-13);
}

TEST_F(CompressibleEuler, EnergyConservingIntegratorConservesEnergyAndProducesEntropy)
{
    Config c = Config::load_string(kSod);
    c.set("mesh.boundaries", "{default: slip-wall}");
    c.set("mesh.cells", "[32]");
    c.set("timestepping", "{method: energy-conserving, energy-conserving: {quadrature_points: 6, rtol: 1.0e-14, atol: 1.0e-14}, "
                          "dt: 0.002, num_steps: 10}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const Real H0 = sys.energy(sim.state()), S0 = sys.entropy(sim.state());
    sim.run();
    EXPECT_LT(std::abs(sys.energy(sim.state()) - H0), 1e-10 * H0);
    EXPECT_GT(sys.entropy(sim.state()), S0);
}

TEST_F(CompressibleEuler, ConfigurationErrors)
{
    auto fails = [](const std::string& key, const std::string& value) {
        Config c = Config::load_string(kSod);
        c.set(key, value);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << key << " = " << value;
    };
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: bogus}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: constant}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, mass: -1}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, stress: bogus}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {limiter: bogus}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {limiter: minbee, limiter_variable: bogus}}]");
    fails("model.metric_brackets",
          "[{type: viscous-regularization, stress: symmetric-gradient, coefficient: {limiter: minbee}}]");
    fails("model.hamiltonian", "{type: compressible-euler, gamma: 1.0}");
    fails("mesh.boundaries", "{x-low: outflow}");
    fails("mesh.boundaries", "{y-low: inflow}");
    fails("initial-conditions.params.left", "{rho: -1, u: 0, p: 1}");
    Config c = Config::load_string(kSod);
    c.set("mesh.periodic", "true");
    c.set("mesh.boundaries", "{x-low: transmissive}");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError); // boundaries on a periodic axis
}
