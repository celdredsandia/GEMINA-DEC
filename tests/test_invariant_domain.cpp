// Invariant-domain tools for compressible Euler: the graph-viscosity metric bracket, Runge-Kutta
// in energy coordinates and the entropy floor (docs/theory/invariant-domains.md). CTest runs this
// file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

const char* kTube = R"(
mesh: {dim: 1, cells: [64], lengths: [1.0], periodic: true}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: graph-viscosity}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann
  params: {left: {rho: 1.0, u: 0.75, p: 1.0}, right: {rho: 0.125, u: 0.0, p: 0.1}}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 20}
)";

const char* kBox2D = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: true}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: graph-viscosity}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann-2d
  params:
    ne: {rho: 1.5, u: 0.0, v: 0.0, p: 1.5}
    nw: {rho: 0.5323, u: 1.206, v: 0.0, p: 0.3}
    sw: {rho: 0.138, u: 1.206, v: 1.206, p: 0.029}
    se: {rho: 0.5323, u: 0.0, v: 1.206, p: 0.3}
timestepping: {method: ssprk3, cfl: 0.15, num_steps: 2}
)";

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

class InvariantDomain : public ::testing::Test {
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

Real cell_volume(const Config& c)
{
    const Config m = c.child("mesh");
    const auto n = m.get<int>("dim");
    Real v = 1;
    for (int a = 0; a < n; ++a) v *= m.child("lengths").at(a).as<Real>() / m.child("cells").at(a).as<Real>();
    return v;
}

/// A rough random fluid state: rho in [0.5, 2], specific entropy in [-1, 1], |u| below 1 (per unit volume).
State random_state(const MetriplecticSystem& sys, unsigned seed, Real volume)
{
    const auto& vars = sys.variables();
    State x = vars.make_state();
    randomize(x, seed);
    const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
    VecShift(x[ir].global_vec(), 5.0 / 3.0);
    VecScale(x[ir].global_vec(), 0.75 * volume); // [0.5, 2] volume
    VecPointwiseMult(x[is].global_vec(), x[is].global_vec(), x[ir].global_vec()); // s = sigma rho
    VecPointwiseMult(x[im].global_vec(), x[im].global_vec(), x[im].global_vec());
    VecScale(x[im].global_vec(), 0.5 * volume);
    return x;
}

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

/// The metric tendency M(x; dH) dS alone.
State metric_tendency(const MetriplecticSystem& sys, const State& x)
{
    const auto& vars = sys.variables();
    Gradient dS = vars.make_gradient();
    sys.entropy_gradient(x, dS);
    State zero = vars.make_state(), out = vars.make_state();
    zero.fill(0);
    out.fill(0);
    Gradient dH = vars.make_gradient();
    sys.energy_gradient(x, dH);
    for (const auto& br : sys.metric_brackets()) {
        br->prepare(x, dH, zero);
        br->apply(x, dH, dS, out);
    }
    return out;
}

std::vector<Real> owned(const declib::Form& f)
{
    PetscInt n;
    VecGetLocalSize(f.global_vec(), &n);
    const PetscScalar* a;
    VecGetArrayRead(f.global_vec(), &a);
    std::vector<Real> v(static_cast<std::size_t>(n));
    for (PetscInt i = 0; i < n; ++i) v[i] = PetscRealPart(a[i]);
    VecRestoreArrayRead(f.global_vec(), &a);
    return v;
}

const EnergyCoordinates& coordinates(const MetriplecticSystem& sys)
{
    return dynamic_cast<const EnergyCoordinates&>(sys.hamiltonian());
}

} // namespace

TEST_F(InvariantDomain, GraphViscosityIsSymmetricPositiveAndDegenerate)
{
    for (const char* cfg : {kTube, kBox2D})
        for (bool walls : {false, true}) {
            Config c = Config::load_string(cfg);
            if (walls) {
                c.set("mesh.periodic", "false");
                c.set("mesh.boundaries", "{default: slip-wall}");
            }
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
            const std::string what = std::string(cfg == kTube ? "1D" : "2D") + (walls ? " walls" : "");
            EXPECT_LT(std::abs(ab - ba), 1e-12 * (std::abs(aa) + std::abs(bb))) << what;
            EXPECT_GT(aa, 0) << what;
            EXPECT_LE(ab * ab, aa * bb * (1 + 1e-12)) << what;
            const Real ah = metric_bilinear(sys, x, a, dH), hh = metric_bilinear(sys, x, dH, dH);
            EXPECT_LT(std::abs(ah), 1e-12 * aa) << what;
            EXPECT_LT(std::abs(hh), 1e-12 * aa) << what;
            // The entropy gradient reproduces the identity viscosity: (S, S) > 0 and dH/dt = 0.
            Gradient dS = vars.make_gradient();
            sys.entropy_gradient(x, dS);
            EXPECT_GT(metric_bilinear(sys, x, dS, dS), 0) << what;
        }
}

TEST_F(InvariantDomain, GraphViscosityNeverLowersAUniformSpecificEntropy)
{
    // With s = sigma rho for one sigma, the identity viscosity of s is sigma times that of rho, and
    // concavity of s(U) makes the bracket's entropy rate at least that: d(s - sigma rho)/dt >= 0.
    for (const char* cfg : {kTube, kBox2D}) {
        Config c = Config::load_string(cfg);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        State x = random_state(sys, 11, cell_volume(c));
        const Real sigma = -0.3;
        VecCopy(x[vars.index("rho")].global_vec(), x[vars.index("s")].global_vec());
        VecScale(x[vars.index("s")].global_vec(), sigma);
        const State k = metric_tendency(sys, x);
        const auto kr = owned(k[vars.index("rho")]), ks = owned(k[vars.index("s")]);
        Real scale = 0;
        for (const Real v : ks) scale = std::max(scale, std::abs(v));
        Real worst = std::numeric_limits<Real>::max(), best = 0;
        for (std::size_t i = 0; i < kr.size(); ++i) {
            worst = std::min(worst, ks[i] - sigma * kr[i]);
            best = std::max(best, ks[i] - sigma * kr[i]);
        }
        EXPECT_GE(worst, -1e-12 * scale) << cfg;
        EXPECT_GT(best, 1e-6 * scale) << cfg; // strictly positive somewhere: the inequality is not an identity
    }
}

TEST_F(InvariantDomain, ForwardEulerKeepsDensityAndTheLocalMinimumEntropy)
{
    // One explicit Euler step in (rho, m, s) of centered Lie-Poisson transport with graph viscosity
    // from a rough state: rho stays positive and s / rho stays above the smallest value over each
    // cell and its neighbours (the theorem in docs/theory/invariant-domains.md).
    for (const char* cfg : {kTube, kBox2D})
        for (const char* recon : {"centered", "upwind"}) {
            Config c = Config::load_string(cfg);
            c.set("model.poisson_brackets", std::string("[{type: lie-poisson, transport: {reconstruction: ") + recon + "}}]");
            c.set("timestepping", "{method: euler, cfl: 0.25, num_steps: 1}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x = random_state(sys, 17, cell_volume(c));
            std::vector<Real> bound;
            coordinates(sys).specific_entropy_bound(x, true, bound);
            const Real dt = 0.25 * std::pow(cell_volume(c), 1.0 / c.child("mesh").get<int>("dim")) /
                            sys.max_wavespeed(0, x);
            State k = vars.make_state();
            sys.rhs(0, x, k);
            x.axpy(dt, k);
            const auto r = owned(x[vars.index("rho")]), s = owned(x[vars.index("s")]);
            for (std::size_t i = 0; i < r.size(); ++i) {
                ASSERT_GT(r[i], 0) << cfg << " " << recon << " cell " << i;
                EXPECT_GE(s[i] / r[i], bound[i] - 1e-12) << cfg << " " << recon << " cell " << i;
            }
        }
}

TEST_F(InvariantDomain, NeighbourBoundIsTheMinimumOverTheStencil)
{
    // A specific entropy that is a known function of the cell center: compare with the neighbours' minimum.
    Config c = Config::load_string(kBox2D);
    for (bool walls : {false, true}) {
        if (walls) {
            c.set("mesh.periodic", "false");
            c.set("mesh.boundaries", "{default: transmissive}");
        }
        c.set("initial-conditions", "{name: riemann-2d, params: {ne: {rho: 1.0, u: 0.0, v: 0.0, p: 1.0}, "
                                    "nw: {rho: 1.0, u: 0.0, v: 0.0, p: 2.0}, sw: {rho: 1.0, u: 0.0, v: 0.0, p: 4.0}, "
                                    "se: {rho: 1.0, u: 0.0, v: 0.0, p: 8.0}}}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State& x = sim.state();
        std::vector<Real> local, global;
        coordinates(sys).specific_entropy_bound(x, true, local);
        coordinates(sys).specific_entropy_bound(x, false, global);
        const auto r = owned(x[vars.index("rho")]), s = owned(x[vars.index("s")]);
        // Quadrant values sigma = c_v ln p: the cells next to a quadrant edge see the smaller neighbour.
        Real lo = std::numeric_limits<Real>::max();
        for (std::size_t i = 0; i < r.size(); ++i) lo = std::min(lo, s[i] / r[i]);
        MPI_Allreduce(MPI_IN_PLACE, &lo, 1, MPIU_REAL, MPI_MIN, PETSC_COMM_WORLD);
        int below = 0, equal = 0;
        for (std::size_t i = 0; i < r.size(); ++i) {
            EXPECT_NEAR(global[i], lo, 1e-14);
            EXPECT_LE(local[i], s[i] / r[i] + 1e-14);
            EXPECT_GE(local[i], lo - 1e-14);
            // Every bound is one of the four quadrant values.
            const Real p = std::exp(local[i] / 2.5);
            EXPECT_NEAR(p, std::round(p), 1e-10) << i;
            (local[i] < s[i] / r[i] - 1e-12 ? below : equal)++;
        }
        int counts[2] = {below, equal};
        MPI_Allreduce(MPI_IN_PLACE, counts, 2, MPI_INT, MPI_SUM, PETSC_COMM_WORLD);
        // Only the cells beside an edge to a smaller quadrant value see a lower bound.
        EXPECT_GT(counts[0], 8) << walls;
        EXPECT_LT(counts[0], 128) << walls;
        EXPECT_EQ(counts[0] + counts[1], 256);
    }
}

TEST_F(InvariantDomain, EnergyCoordinatesConserveEnergyToRoundOff)
{
    for (const char* method : {"ssprk3", "rk4", "ssprk104"})
        for (const char* metric : {"[{type: graph-viscosity}]", "[{type: viscous-regularization}]"}) {
            Config c = Config::load_string(kTube);
            c.set("model.metric_brackets", metric);
            c.set("timestepping", std::string("{method: ") + method + ", " + method +
                                      ": {coordinates: energy}, cfl: 0.3, num_steps: 20}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const Real H0 = sys.energy(sim.state()), S0 = sys.entropy(sim.state());
            sim.run();
            EXPECT_LT(std::abs(sys.energy(sim.state()) - H0), 1e-13 * H0) << method << " " << metric;
            EXPECT_GT(sys.entropy(sim.state()), S0) << method << " " << metric;
            // The same run in state coordinates drifts.
            c.set("timestepping", std::string("{method: ") + method + ", cfl: 0.3, num_steps: 20}");
            Simulation ref(PETSC_COMM_WORLD, c);
            ref.run();
            EXPECT_GT(std::abs(sys.energy(ref.state()) - H0), 1e-9 * H0) << method << " " << metric;
        }
}

TEST_F(InvariantDomain, EnergyCoordinatesKeepTheOrderOfTheMethod)
{
    // Smooth periodic flow with RK4: the two coordinate choices differ by O(dt^4).
    const char* cfg = R"(
mesh: {dim: 1, cells: [32], lengths: [1.0], periodic: true}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  hamiltonian: {type: compressible-euler}
initial-conditions:
  name: acoustic-wave
  params: {amplitude: 0.1}
timestepping: {method: rk4, dt: 0.004, num_steps: 25}
)";
    std::vector<Real> diff;
    for (int refine : {1, 2, 4}) {
        Config c = Config::load_string(cfg);
        c.set("timestepping", "{method: rk4, dt: " + std::to_string(0.004 / refine) +
                                  ", num_steps: " + std::to_string(25 * refine) + "}");
        Simulation a(PETSC_COMM_WORLD, c);
        a.run();
        c.set("timestepping", "{method: rk4, rk4: {coordinates: energy}, dt: " + std::to_string(0.004 / refine) +
                                  ", num_steps: " + std::to_string(25 * refine) + "}");
        Simulation b(PETSC_COMM_WORLD, c);
        b.run();
        State d = a.state().copy();
        VecAXPY(d.global_vec(), -1, b.state().global_vec());
        diff.push_back(d.norm2());
    }
    EXPECT_GT(diff[0] / diff[1], 12) << diff[0] << " " << diff[1];
    EXPECT_GT(diff[1] / diff[2], 12) << diff[1] << " " << diff[2];
}

TEST_F(InvariantDomain, EntropyFloorRunsTheBlastWaveAndAccountsForItsEnergy)
{
    // Toro's test 3 (pressure ratio 1e5) in a closed tube: state coordinates overflow in the first
    // steps; energy coordinates with the local floor run, keep the minimum entropy principle, and
    // the energy changes by exactly what the floor added.
    Config c = Config::load_string(kTube);
    c.set("mesh", "{dim: 1, cells: [64], lengths: [1.0], periodic: false, boundaries: {default: slip-wall}}");
    c.set("initial-conditions.params", "{left: {rho: 1.0, u: 0.0, p: 1000.0}, right: {rho: 1.0, u: 0.0, p: 0.01}}");
    c.set("timestepping", "{method: ssprk3, cfl: 0.3, final_time: 0.012}");
    int size = 1;
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    if (size == 1) { // the overflow is detected on the ranks that own the cold cells only
        Simulation sim(PETSC_COMM_WORLD, c);
        EXPECT_THROW(sim.run(), Error);
    }
    c.set("timestepping", "{method: ssprk3, ssprk3: {coordinates: energy, entropy_floor: local}, cfl: 0.3, final_time: 0.012}");
    c.set("output.stats_every", "1");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    std::vector<Real> b0;
    coordinates(sys).specific_entropy_bound(sim.state(), false, b0);
    const Real H0 = sys.energy(sim.state());
    sim.run();
    const auto& h = sim.history();
    const Real added = h.back().get("entropy_floor_energy");
    EXPECT_NEAR(sys.energy(sim.state()), H0 + added, 1e-12 * H0);
    EXPECT_LT(added, 1e-2 * H0);
    const auto r = owned(sim.state()[vars.index("rho")]), s = owned(sim.state()[vars.index("s")]);
    for (std::size_t i = 0; i < r.size(); ++i) {
        ASSERT_GT(r[i], 0);
        EXPECT_GE(s[i] / r[i], b0.front() - 1e-12);
    }
}

TEST_F(InvariantDomain, ConfigurationErrors)
{
    auto fails = [](const std::string& key, const std::string& value) {
        Config c = Config::load_string(kTube);
        c.set(key, value);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << key << " = " << value;
    };
    fails("model.metric_brackets", "[{type: graph-viscosity, c_max: -1}]");
    fails("model.metric_brackets", "[{type: graph-viscosity, bogus: 1}]");
    fails("timestepping", "{method: ssprk3, ssprk3: {coordinates: bogus}, num_steps: 1}");
    fails("timestepping", "{method: ssprk3, ssprk3: {entropy_floor: local}, num_steps: 1}");
    fails("timestepping", "{method: ssprk3, ssprk3: {coordinates: energy, entropy_floor: bogus}, num_steps: 1}");
    // Energy coordinates need a fluid Hamiltonian.
    Config t = Config::load_string(R"(
mesh: {dim: 2, cells: [8, 8], lengths: [1.0, 1.0], periodic: true}
model: {type: prescribed-advection}
initial-conditions: {name: tracer, params: {}}
timestepping: {method: ssprk3, ssprk3: {coordinates: energy}, num_steps: 1}
)");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, t), ConfigError);
}
