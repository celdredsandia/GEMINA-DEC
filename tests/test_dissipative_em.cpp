// Dissipative electrodynamics: the `dissipative-em` metric bracket with the
// Maxwell Hamiltonian and an internal energy. CTest runs this file on 1, 2
// and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <petscvec.h>

#include <declib/declib.hpp>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/hodge_options.hpp"
#include "gemina/functionals/implicit_field.hpp"
#include "gemina/ic/maxwell_fields.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

// Every process on, including the thermoelectric cross effect.
const char* kPeriodic = R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: true, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  metric_brackets:
    - {type: dissipative-em, heat_conduction: 0.3, thermoelectric: 0.2, conductivity: 0.5,
       magnetization_relaxation: 0.01, polarization_relaxation: 0.02}
  hamiltonian: {type: maxwell, epsilon: 1.0, mu: 1.0, internal_energy: {heat_capacity: 2.0, reference_temperature: 1.0}}
  entropy: {type: total-entropy}
initial-conditions:
  name: plane-wave
  params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1], conductivity: 0.5, magnetization_relaxation: 0.01,
           polarization_relaxation: 0.02, temperature: {shape: gaussian, amplitude: 0.5, background: 1.0, width: 0.2}}
timestepping: {method: rk4, dt: 0.005, num_steps: 4}
)";

const char* kWalls = R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: false, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  metric_brackets:
    - {type: dissipative-em, heat_conduction: 0.3, thermoelectric: 0.2, conductivity: 0.5,
       magnetization_relaxation: 0.01, polarization_relaxation: 0.02}
  hamiltonian: {type: maxwell, internal_energy: {heat_capacity: 2.0}}
  entropy: {type: total-entropy}
initial-conditions:
  name: cavity-mode
  params: {modes: [1, 1, 1], polarization: [1, -2, 1]}
timestepping: {method: rk4, dt: 0.005, num_steps: 4}
)";

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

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

/// <a, M(x; dH) g> of the metric brackets' graphs, with the Hamiltonian's wall constraint on both sides.
Real metric_bilinear(const MetriplecticSystem& sys, const State& x, const Gradient& a, const Gradient& g)
{
    return sys.metric_bilinear(x, a, g);
}

/// A random state with a moderate entropy density (T within a factor of e of T0).
State random_state(const MetriplecticSystem& sys, unsigned seed)
{
    State x = sys.variables().make_state();
    randomize(x, seed);
    const std::size_t is = sys.variables().index("s");
    // s is an integral over the dual cells: scale by their volume, 1/512 here.
    x[is].scale(1.0 / 512);
    return x;
}

Real relative_difference(const State& x, const State& y, std::size_t i);

class DissipativeEMTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

// ---------------------------------------------------------------- structure

TEST_F(DissipativeEMTest, BracketIsSymmetricDegenerateAndPositive)
{
    for (const char* base : {kPeriodic, kWalls}) {
        for (const char* form : {"hat", "ottinger"}) {
            Config c = Config::load_string(base);
            c.set("model.metric_brackets", std::string("[{type: dissipative-em, coefficients: ") + form +
                                               ", heat_conduction: 0.3, thermoelectric: 0.2, conductivity: 0.5,"
                                               " magnetization_relaxation: 0.01, polarization_relaxation: 0.02}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = random_state(sys, 7);
            Gradient a = vars.make_gradient(), g = vars.make_gradient(), dH = vars.make_gradient(),
                     dS = vars.make_gradient();
            randomize(a, 1);
            randomize(g, 2);
            sys.energy_gradient(x, dH);
            sys.entropy_gradient(x, dS);

            const Real ag = metric_bilinear(sys, x, a, g), ga = metric_bilinear(sys, x, g, a);
            const Real scale = std::abs(ag) + std::abs(ga) + 1e-300;
            EXPECT_LT(std::abs(ag - ga), 1e-12 * scale) << base << form;
            // Positive for any gradient, and (S, S) > 0 for this state.
            EXPECT_GE(metric_bilinear(sys, x, a, a), 0.0) << form;
            const Real SS = metric_bilinear(sys, x, dS, dS);
            EXPECT_GT(SS, 0.0) << form;
            // Degenerate on H: <a, M dH> = 0 and (H, H) = 0, to round-off relative to (A, A).
            const Real aa = metric_bilinear(sys, x, a, a);
            EXPECT_LT(std::abs(metric_bilinear(sys, x, a, dH)), 1e-12 * aa) << base << form;
            EXPECT_LT(std::abs(metric_bilinear(sys, x, dH, dH)), 1e-12 * aa) << base << form;

            // The full tendency conserves H, and S grows at the reported rate.
            State xdot = vars.make_state();
            sys.rhs(0, x, xdot);
            EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-11 * (xdot.norm2() * dH.norm2())) << base << form;
            StatsRow row;
            sys.statistics(0, x, row);
            EXPECT_NEAR(sys.pair(xdot, dS), SS, 1e-10 * SS) << form;
            EXPECT_NEAR(row.get("entropy_production"), SS, 1e-10 * SS) << form;
        }
    }
}

namespace {

/// The unit box with n^3 cells, every process on, and @p star in the energy (and in the bracket unless @p bracket names
/// another): the damped plane wave, or the damped (1, 1, 1) mode with walls.
Config star_config(const std::string& star, const std::string& grid, bool walls, int n, const std::string& bracket = "",
                   const std::string& form = "hat", const std::string& temperature = "edges", bool potential = false)
{
    const std::string N = std::to_string(n), damping = "conductivity: 2.0, magnetization_relaxation: 0.01, polarization_relaxation: 0.01";
    const std::string geometry = grid == "wavy" ? ", geometry: {type: wavy, amplitude: 0.04}" : "";
    // The large heat capacity keeps T uniform, so that the fields follow the exact mode with every star.
    return Config::load_string(
        "mesh: {dim: 3, cells: [" + N + ", " + N + ", " + N + "], stencil_width: 4, grid_mapping: straight-on-primal, periodic: " +
        (walls ? "false" : "true") + geometry + "}\n" +
        "model:\n  poisson_brackets: [{type: born-infeld}]\n  metric_brackets: [{type: dissipative-em, temperature: " + temperature + ", coefficients: " + form +
        ", heat_conduction: 0.3, " + (potential ? "heat_form: potential, " : form == "hat" ? "" : "thermoelectric: 0.2, ") + damping +
        (bracket.empty() ? "" : ", hodge_star: " + bracket) + "}]\n  hamiltonian: {type: maxwell, internal_energy: {heat_capacity: 1e8}, hodge_star: " +
        star + "}\n  entropy: {type: total-entropy}\n" + "initial-conditions: " +
        (walls ? "{name: cavity-mode, params: {modes: [1, 1, 1], polarization: [1, -2, 1], "
               : "{name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [1, -1, 1], ") +
        damping + "}}\ntimestepping: {method: rk4, dt: 0.01, num_steps: 10}\noutput: {stats_every: 1000}\n");
}

const char* const kAveraged = "{scheme: metric-averaged}";
const char* const kWhitney = "{scheme: galerkin}";
const char* const kCollocation = "{scheme: collocation, order: 4}";

} // namespace

TEST_F(DissipativeEMTest, EveryStarKeepsSymmetryEnergyAndPositiveProduction)
{
    struct Case {
        const char *star, *grid;
        bool walls;
        const char *bracket, *form;
        const char* temperature = "edges";
        bool potential = false;
    };
    for (const auto& [star, grid, walls, bracket, form, temperature, potential] :
         {Case{kAveraged, "wavy", true, "", "hat"}, Case{kAveraged, "wavy", false, "", "ottinger"},
          Case{kWhitney, "wavy", true, "", "ottinger"}, Case{kWhitney, "box", false, "{scheme: diagonal}", "hat"},
          Case{kCollocation, "box", true, "", "hat"}, Case{kCollocation, "wavy", false, kWhitney, "ottinger"},
          Case{"{electric: {scheme: high-order, variant: full}}", "box", false, "", "ottinger"},
          Case{"{scheme: diagonal}", "box", true, "", "hat", "vertices"}, Case{"{scheme: diagonal}", "box", false, "", "ottinger", "vertices"},
          Case{kAveraged, "wavy", true, "", "ottinger", "vertices"}, Case{kWhitney, "wavy", true, "", "hat", "vertices"},
          Case{kWhitney, "wavy", false, "", "ottinger", "vertices"}, Case{kCollocation, "wavy", true, "", "hat", "vertices"},
          Case{kCollocation, "box", false, "", "ottinger", "vertices"}, Case{"{scheme: diagonal}", "box", true, "", "hat", "edges", true},
          Case{kCollocation, "box", false, "", "ottinger", "vertices", true}, Case{kWhitney, "wavy", true, "", "ottinger", "edges", true}}) {
        const std::string what = std::string(star) + " " + grid + (walls ? " walls " : " ") + form + " " + bracket + " " + temperature + (potential ? " potential" : "");
        Config c = star_config(star, grid, walls, walls && star == kCollocation ? 10 : 8, bracket, form, temperature, potential);
        // A heat capacity of one, so that the random entropies are strong temperature contrasts.
        c.set("model.hamiltonian.internal_energy", "{heat_capacity: 1.0}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = random_state(sys, 7);
        Gradient a = vars.make_gradient(), g = vars.make_gradient(), dH = vars.make_gradient(), dS = vars.make_gradient();
        randomize(a, 1);
        randomize(g, 2);
        sys.energy_gradient(x, dH);
        sys.entropy_gradient(x, dS);
        const Real ag = metric_bilinear(sys, x, a, g), ga = metric_bilinear(sys, x, g, a), aa = metric_bilinear(sys, x, a, a);
        EXPECT_LT(std::abs(ag - ga), 1e-10 * aa) << what;
        EXPECT_GT(aa, 0) << what;
        EXPECT_LT(std::abs(metric_bilinear(sys, x, a, dH)), 1e-10 * aa) << what;
        const Real SS = metric_bilinear(sys, x, dS, dS);
        EXPECT_GT(SS, 0) << what;
        State xdot = vars.make_state();
        sys.rhs(0, x, xdot);
        EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-10 * xdot.norm2() * dH.norm2()) << what;
        EXPECT_NEAR(sys.pair(xdot, dS), SS, 1e-9 * SS) << what;
    }
}

TEST_F(DissipativeEMTest, DampedModesConvergeAtTheOrderOfTheStar)
{
    // error_fields measures E and B, whatever D holds. A star that ignored the metric, or the signs between the
    // directions of a non-orthogonal grid, would stall the error on the wavy grids.
    struct Case {
        const char *star, *grid;
        bool walls;
        int coarse;
        Real order, error;
        const char* bracket;
    };
    for (const auto& [star, grid, walls, coarse, order, error, bracket] :
         {Case{kAveraged, "wavy", false, 8, 1.7, 1.0e-2, ""}, Case{kWhitney, "wavy", true, 8, 1.7, 1.0e-2, ""},
          Case{kCollocation, "wavy", false, 8, 3.0, 1.2e-3, ""}, Case{kCollocation, "box", false, 8, 3.8, 2.0e-4, ""},
          // The diagonal star in the bracket alone limits the order to two.
          Case{kCollocation, "box", false, 8, 1.8, 3.0e-3, "{scheme: diagonal}"}}) {
        Real e[2];
        for (int r = 0; r < 2; ++r) {
            Config c = star_config(star, grid, walls, coarse << r, bracket);
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            e[r] = sim.history().back().get("error_fields");
        }
        const std::string what = std::string(star) + " " + grid + " " + bracket;
        EXPECT_GT(std::log2(e[0] / e[1]), order) << what << ": " << e[0] << " " << e[1];
        EXPECT_LT(e[1], error) << what;
    }
}

TEST_F(DissipativeEMTest, TemperatureAtTheVerticesDoesNotReachTheFields)
{
    // The tendencies of D and B from the losses of the fields at two temperature fields: the same to
    // round-off with `temperature: vertices`, for every star; with `edges` only for the diagonal one.
    for (const char* star : {"{scheme: diagonal}", kAveraged, kWhitney, kCollocation})
        for (const char* place : {"vertices", "edges"}) {
            const bool diagonal = std::string(star).find("diagonal") != std::string::npos;
            Config c = star_config(star, diagonal ? "box" : "wavy", true, star == kCollocation ? 10 : 8, "", "hat", place);
            c.set("model.metric_brackets", std::string("[{type: dissipative-em, conductivity: 0.5, magnetization_relaxation: 0.01, polarization_relaxation: 0.01, "
                                                       "temperature: ") + place + "}]");
            c.set("model.hamiltonian.internal_energy", "{heat_capacity: 1.0}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t iD = vars.index("D"), iB = vars.index("B"), is = vars.index("s");
            State x = random_state(sys, 7);
            State a = vars.make_state(), b = vars.make_state();
            sys.rhs(0, x, a);
            x[is].scale(0);
            sys.rhs(0, x, b);
            for (const std::size_t v : {iD, iB}) {
                const Real size = a[v].norm2();
                a[v].axpy(-1, b[v]);
                if (diagonal || std::string(place) == "vertices") EXPECT_LT(a[v].norm2(), 1e-12 * size) << star << " " << place << " " << v;
                else EXPECT_GT(a[v].norm2(), 1e-6 * size) << star << " " << place << " " << v;
            }
        }
}

TEST_F(DissipativeEMTest, HighOrderFieldsInAMediumWithAHotSpot)
{
    // The damped plane wave where T varies between 1 and 5: the exact fields do not know T. Collocation 4 keeps its
    // order with the temperature at the vertices and falls to second order with one per edge.
    Real rate[2], fine[2];
    for (int p = 0; p < 2; ++p) {
        Real e[2];
        for (int r = 0; r < 2; ++r) {
            Config c = star_config(kCollocation, "box", false, 8 << r, "", "hat", p == 0 ? "vertices" : "edges");
            c.set("model.metric_brackets", std::string("[{type: dissipative-em, conductivity: 2.0, magnetization_relaxation: 0.01, polarization_relaxation: 0.01, "
                                                       "temperature: ") + (p == 0 ? "vertices" : "edges") + "}]");
            c.set("initial-conditions", "{name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [1, -1, 1], conductivity: 2.0, "
                                        "magnetization_relaxation: 0.01, polarization_relaxation: 0.01, temperature: {shape: gaussian, amplitude: 4.0, background: 1.0, "
                                        "width: 0.2}}}");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            e[r] = sim.history().back().get("error_fields");
        }
        rate[p] = std::log2(e[0] / e[1]);
        fine[p] = e[1];
    }
    PetscPrintf(PETSC_COMM_WORLD, "  vertices: %.2e order %.2f, edges: %.2e order %.2f\n", static_cast<double>(fine[0]),
                static_cast<double>(rate[0]), static_cast<double>(fine[1]), static_cast<double>(rate[1]));
    EXPECT_GT(rate[0], 3.7) << fine[0];
    EXPECT_LT(rate[1], 3.0) << fine[1];
    EXPECT_LT(3 * fine[0], fine[1]);
}

TEST_F(DissipativeEMTest, FouriersLawIsTheDiscreteHeatEquation)
{
    // U_i = c V_i T_i, so U' = T s' = -kappa d^T star d T for any contrast.
    for (const char* form : {"hat", "ottinger"})
        for (const char* star : {"", ", hodge_star: {scheme: galerkin}"}) {
            const std::string bracket = std::string("[{type: dissipative-em, heat_law: fourier, heat_conduction: 0.3, coefficients: ") + form + star + "}]";
            Config c = Config::load_string(kPeriodic);
            c.set("model.metric_brackets", bracket);
            c.set("initial-conditions.params.temperature", "{shape: sine, wavenumbers: [1, 0, 0], amplitude: 0.9, background: 1.0}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const std::size_t is = sys.variables().index("s");
            State xdot = sys.variables().make_state();
            Gradient dH = sys.variables().make_gradient();
            sys.rhs(0, sim.state(), xdot);
            sys.energy_gradient(sim.state(), dH);
            const declib::Form& T = dH[is];
            PetscReal top = 0, low = 0;
            VecMax(T.global_vec(), nullptr, &top);
            VecMin(T.global_vec(), nullptr, &low);
            EXPECT_GT(top / low, 5);
            declib::Form rate = T.copy();
            VecPointwiseMult(rate.global_vec(), T.global_vec(), xdot[is].global_vec());
            const auto d = declib::ExteriorDerivative::create(T.space_ptr());
            const auto M = mass_matrix(d->range(), *star ? declib::HodgeOptions(declib::HodgeScheme::Galerkin) : declib::HodgeOptions());
            declib::Form heat = T.copy();
            d->apply_transpose((*M)((*d)(T)), heat);
            const Real scale = 0.3 * heat.norm_max();
            rate.axpy(0.3, heat);
            // Only approximately with a mass matrix, which couples edges with different temperatures.
            EXPECT_LT(rate.norm_max(), (*star ? 0.1 : 1e-12) * scale) << form << star;
            EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-13) << form << star;
        }
}

TEST_F(DissipativeEMTest, HeatConductionInAPotentialIsFourthOrder)
{
    // T s' = div(phi'(T) grad T) at the vertices, for T = 1 + 0.5 sin(2 pi x).
    const Real pi = std::acos(-1.0), C = 0.3;
    for (const char* law : {"fourier", "hat", "ottinger"})
        for (const char* form : {"potential", "weighted"}) {
            Real e[2];
            for (int r = 0; r < 2; ++r) {
                const std::string n = std::to_string(12 << r);
                Config c = Config::load_string(kPeriodic);
                c.set("mesh.cells", "[" + n + ", 8, 8]");
                c.set("mesh.stencil_width", "4");
                c.set("model.hamiltonian.hodge_star", kCollocation);
                const bool fourier = std::string(law) == "fourier";
                c.set("model.metric_brackets", std::string("[{type: dissipative-em, heat_conduction: 0.3, heat_form: ") + form + ", " +
                                                   (fourier ? "heat_law: fourier" : std::string("coefficients: ") + law) + "}]");
                c.set("initial-conditions.params.temperature", "{shape: sine, wavenumbers: [1, 0, 0], amplitude: 0.5, background: 1.0}");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const std::size_t is = sys.variables().index("s");
                State xdot = sys.variables().make_state();
                Gradient dH = sys.variables().make_gradient();
                sys.rhs(0, sim.state(), xdot);
                sys.energy_gradient(sim.state(), dH);
                const declib::Form T = dH[is].copy();
                // |grad T|^2 = k^2 (1/4 - (T - 1)^2) and the Laplacian is -k^2 (T - 1), whatever the phase.
                declib::Form rate = T.copy(), exact = T.copy();
                VecPointwiseMult(rate.global_vec(), T.global_vec(), xdot[is].global_vec());
                const Real k2 = 4 * pi * pi, volume = 1.0 / (64 * (12 << r));
                const PetscScalar* t = nullptr;
                PetscScalar* y = nullptr;
                PetscInt m = 0;
                VecGetLocalSize(T.global_vec(), &m);
                VecGetArrayRead(T.global_vec(), &t);
                VecGetArray(exact.global_vec(), &y);
                for (PetscInt i = 0; i < m; ++i) {
                    const Real g = k2 * (0.25 - (t[i] - 1) * (t[i] - 1)), lap = -k2 * (t[i] - 1);
                    const Real q = fourier ? lap : std::string(law) == "hat" ? t[i] * lap + g : lap / (t[i] * t[i]) - 2 * g / (t[i] * t[i] * t[i]);
                    y[i] = C * volume * q;
                }
                VecRestoreArrayRead(T.global_vec(), &t);
                VecRestoreArray(exact.global_vec(), &y);
                const Real size = exact.norm2();
                rate.axpy(-1, exact);
                e[r] = rate.norm2() / size;
            }
            const Real order = std::log2(e[0] / e[1]);
            PetscPrintf(PETSC_COMM_WORLD, "  %s %s: %.2e order %.2f\n", law, form, static_cast<double>(e[1]), static_cast<double>(order));
            if (std::string(form) == "potential") EXPECT_GT(order, 3.5) << law;
            else EXPECT_LT(order, 2.5) << law;
        }
}

TEST_F(DissipativeEMTest, InternalEnergyGradientMatchesFiniteDifferences)
{
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kPeriodic));
    const auto& sys = metriplectic(sim);
    State x = random_state(sys, 3);
    x[sys.variables().index("D")].fill(0); // only U: keeps the energy O(1), so the difference is not round-off
    x[sys.variables().index("B")].fill(0);
    // Perturb s only: the Maxwell part is quadratic and checked in test_maxwell.
    State v = sys.variables().make_state();
    v.fill(0);
    State r = sys.variables().make_state();
    randomize(r, 4);
    const std::size_t is = sys.variables().index("s");
    v[is].axpy(1.0 / 512, r[is]);
    Gradient g = sys.variables().make_gradient();
    sys.energy_gradient(x, g);
    const Real e = 1e-5;
    State xp = x.copy(), xm = x.copy();
    xp.axpy(e, v);
    xm.axpy(-e, v);
    const Real fd = (sys.energy(xp) - sys.energy(xm)) / (2 * e);
    EXPECT_NEAR(fd, sys.pair(v, g), 1e-7 * std::abs(fd));
}

TEST_F(DissipativeEMTest, InitialTemperatureAndWithoutDissipation)
{
    // T0 everywhere unless the initial condition gives T; the fields alone stay exact Maxwell.
    Config c = Config::load_string(kWalls);
    c.set("model.metric_brackets", "[{type: dissipative-em}]");
    Simulation sim(PETSC_COMM_WORLD, c);
    StatsRow row;
    sim.system().statistics(0, sim.state(), row);
    EXPECT_NEAR(row.get("min_T"), 1.0, 1e-14);
    EXPECT_NEAR(row.get("max_T"), 1.0, 1e-14);
    EXPECT_EQ(row.get("entropy_production"), 0.0);
    State xdot = sim.system().variables().make_state();
    sim.system().rhs(0, sim.state(), xdot);
    EXPECT_EQ(xdot[sim.system().variables().index("s")].norm_max(), 0.0);
}

// ---------------------------------------------------------------- time stepping

TEST_F(DissipativeEMTest, EnergyConservingStepKeepsEnergyAndProducesEntropy)
{
    for (const char* base : {kPeriodic, kWalls}) {
        Config c = Config::load_string(base);
        c.set("timestepping.method", "energy-conserving");
        c.set("timestepping.energy-conserving", "{stages: 1, quadrature_points: 4}");
        c.set("timestepping.num_steps", "5");
        c.set("timestepping.dt", "0.02");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto& h = sim.history();
        ASSERT_GE(h.size(), 2u);
        for (std::size_t i = 1; i < h.size(); ++i) {
            EXPECT_LT(std::abs(h[i].get("energy_change")), 1e-9) << base;
            EXPECT_GT(h[i].get("entropy"), h[i - 1].get("entropy")) << base;
        }
        // Energy moves from the fields into the medium.
        EXPECT_GT(h.back().get("internal_energy"), h.front().get("internal_energy"));
        EXPECT_LT(h.back().get("max_divB"), 1e-12);
    }
}

TEST_F(DissipativeEMTest, DampedPlaneWaveConverges)
{
    // With constant hatted coefficients the fields decouple from T and follow the exact
    // decaying mode; the error falls at second order in space (dt is small).
    Real err[2], errD[2];
    const int cells[2] = {8, 16};
    for (int r = 0; r < 2; ++r) {
        Config c = Config::load_string(kPeriodic);
        const std::string n = std::to_string(cells[r]);
        c.set("mesh.cells", "[" + n + ", " + n + ", 4]");
        // Strong enough damping (|E| falls by 10 percent) that a wrong decay rate would stall the error.
        c.set("model.metric_brackets", "[{type: dissipative-em, heat_conduction: 0.3, conductivity: 2.0,"
                                       " magnetization_relaxation: 0.01, polarization_relaxation: 0.02}]");
        c.set("initial-conditions.params.conductivity", "2.0");
        c.set("timestepping.dt", "0.002");
        c.set("timestepping.num_steps", "50");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        err[r] = sim.history().back().get("error_B");
        errD[r] = sim.history().back().get("error_D");
        EXPECT_FALSE(sim.history().back().contains("error_s"));
    }
    const Real rate = std::log2(err[0] / err[1]);
    EXPECT_GT(rate, 1.8) << err[0] << " " << err[1];
    EXPECT_LT(err[1], 0.02);
    // D carries the Ohmic and magnetization damping directly (without it error_D is about 0.2 here),
    // B the polarization damping.
    EXPECT_GT(std::log2(errD[0] / errD[1]), 1.8) << errD[0] << " " << errD[1];
    EXPECT_LT(errD[1], 0.01);
}

TEST_F(DissipativeEMTest, DampedModeRate)
{
    // The exact rate solves (eps l + a)(mu l + b) + k^2 = 0, and reduces to -i w undamped.
    auto ctx = DecContext::create(PETSC_COMM_WORLD, Config::load_string(kPeriodic).child("mesh"));
    PlaneWave undamped(ctx, Config::load_string("{wavenumbers: [1, 0, 0]}"));
    EXPECT_NEAR(undamped.rate().real(), 0.0, 1e-14);
    EXPECT_NEAR(undamped.rate().imag(), -undamped.frequency(), 1e-14);
    PlaneWave damped(ctx, Config::load_string("{wavenumbers: [1, 0, 0], conductivity: 0.5, epsilon: 2.0}"));
    const std::complex<Real> l = damped.rate();
    const Real kk = 4 * M_PI * M_PI;
    EXPECT_LT(std::abs((2.0 * l + 0.5) * l + kk), 1e-12 * kk);
    EXPECT_NEAR(l.real(), -0.5 / (2 * 2.0), 1e-14);
    PlaneWave all(ctx, Config::load_string("{wavenumbers: [1, 0, 0], conductivity: 0.5, magnetization_relaxation: 0.01,"
                                           " polarization_relaxation: 0.02, mu: 1.5}"));
    const std::complex<Real> m = all.rate();
    EXPECT_LT(std::abs((m + 0.5 + 0.01 * kk) * (1.5 * m + 0.02 * kk) + kk), 1e-12 * kk);
    EXPECT_LT(m.imag(), 0.0);
}

// ---------------------------------------------------------------- configuration

TEST_F(DissipativeEMTest, ConfigurationErrorsNameTheKey)
{
    {
        Config c = Config::load_string(kPeriodic);
        c.set("model.metric_brackets", "[{type: dissipative-em, heat_conduction: 1, conductivity: 1, thermoelectric: 2}]");
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
            FAIL() << "accepted an indefinite coefficient matrix";
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find("thermoelectric"), std::string::npos) << e.what();
        }
    }
    {
        Config c = Config::load_string(kPeriodic);
        c.set("model.metric_brackets", "[{type: dissipative-em, heat_law: fourier, heat_conduction: 1, conductivity: 1, thermoelectric: 0.5}]");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
        c.set("model.metric_brackets", "[{type: dissipative-em, heat_law: newton}]");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
        c.set("model.metric_brackets", "[{type: dissipative-em, temperature: cells}]");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
        // No mass matrix with weights at the vertices.
        c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 1, temperature: vertices, hodge_star: {scheme: high-order}}]");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
    }
    {
        Config c = Config::load_string(kPeriodic);
        c.set("model.hamiltonian", "{type: maxwell}");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
    }
    {
        Config c = Config::load_string(kPeriodic);
        c.set("model.metric_brackets", "[{type: dissipative-em, coefficients: linear}]");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
        for (const char* k : {"{tensor: [1, 2]}", "{tensor: [1, -1, 1]}", "{tensor: [1, 2, 0, 1, 0, 1]}", "{parallel: 1, perpendicular: 0, direction: [1, 1, 0]}",
                              "{parallel: 1, perpendicular: 1, direction: [0, 0, 0]}", "-1"}) {
            c.set("model.metric_brackets", std::string("[{type: dissipative-em, conductivity: ") + k + "}]");
            EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << k;
        }
        // The diagonal star takes the directions of the grid only.
        c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: {parallel: 2, perpendicular: 1, direction: [1, 1, 0]}}]");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
    }
    {
        // The diagonal star does not know non-orthogonal grids, also when only the bracket asks for it.
        const Config c = star_config(kAveraged, "wavy", false, 8, "{scheme: diagonal}");
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
            FAIL() << "accepted the diagonal star on a wavy grid";
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find("metric_brackets[0].hodge_star"), std::string::npos) << e.what();
        }
    }
}

// ---------------------------------------------------------------- external current

namespace {

const char* kDriven = R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: true, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian: {type: maxwell}
  forcings:
    - type: current
      amplitude: 20.0
      direction: [0, 0, 1]
      profile: {shape: gaussian, amplitude: 1.0, background: 0.0, width: 0.15}
      time: {shape: sine, frequency: 3.0, phase: 0.4}
initial-conditions:
  name: plane-wave
  params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1]}
timestepping: {method: rk4, dt: 0.005, num_steps: 4}
)";

} // namespace

TEST_F(DissipativeEMTest, CurrentPowerIsTheEnergyRate)
{
    // The brackets conserve H, so dH/dt = <rhs, dH> is the current's power -<J, E>.
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kDriven));
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    State x = vars.make_state();
    randomize(x, 11);
    State xdot = vars.make_state();
    Gradient dH = vars.make_gradient();
    sys.energy_gradient(x, dH);
    for (Real t : {0.0, 0.07, 0.3}) {
        sys.rhs(t, x, xdot);
        StatsRow row;
        sys.statistics(t, x, row);
        const Real rate = sys.pair(xdot, dH);
        EXPECT_NEAR(row.get("current_power"), rate, 1e-11 * (std::abs(rate) + 1)) << t;
    }
}

TEST_F(DissipativeEMTest, CurrentConfigurationErrors)
{
    for (const char* bad : {"{type: current, direction: [0, 0, 0]}", "{type: current, time: {shape: square}}",
                            "{type: current, time: {shape: gaussian-pulse, width: 0}}", "{type: current, bogus: 1}"}) {
        Config c = Config::load_string(kDriven);
        c.set("model.forcings", std::string("[") + bad + "]");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << bad;
    }
}

TEST_F(DissipativeEMTest, CurrentBudgetsCloseWithAccumulators)
{
    // Q_J and W_J ride with the state: d(D + Q_J) is constant to round-off and H + sum W_J
    // to the integrator's accuracy, also with dissipation and walls. (Ohmic conduction moves
    // charge too, so it is off here.)
    const char* walls = R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: false, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  metric_brackets: [{type: dissipative-em, magnetization_relaxation: 0.01, heat_conduction: 0.2}]
  hamiltonian: {type: maxwell, internal_energy: {}}
  entropy: {type: total-entropy}
  forcings:
    - {type: current, amplitude: 20.0, direction: [1, 1, 0], time: {shape: gaussian-pulse, center: 0.05, width: 0.03},
       profile: {shape: gaussian, amplitude: 1.0, background: 0.0, width: 0.15}}
initial-conditions:
  name: cavity-mode
  params: {modes: [1, 1, 1], polarization: [1, -2, 1]}
timestepping: {method: rk4, dt: 0.0025, num_steps: 40}
output: {stats_every: 10}
)";
    for (const char* base : {kDriven, walls}) {
        Simulation sim(PETSC_COMM_WORLD, Config::load_string(base));
        sim.run();
        const auto& h = sim.history();
        const auto& last = h.back();
        EXPECT_LT(last.get("charge_balance"), 1e-12) << base;
        EXPECT_GT(last.get("current_charge"), 1e-3) << base; // the current did move charge
        EXPECT_GT(std::abs(last.get("current_work")), 1e-4) << base;
        EXPECT_LT(std::abs(last.get("energy_balance")), 1e-8) << base;
        EXPECT_GT(std::abs(last.get("energy_change")), 1e-4) << base; // H alone is not conserved
        EXPECT_FALSE(last.contains("error_Q_J"));
    }
}

TEST_F(DissipativeEMTest, EnergyConservingMidpointClosesTheCurrentBudget)
{
    // AVF with the forcing at the midpoint: E is linear in D, so the averaged gradient is E at the
    // midpoint and H + sum W_J is kept to the solver tolerance, with dissipation too.
    for (const bool dissipative : {false, true}) {
        Config c = Config::load_string(kDriven);
        if (dissipative) {
            c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 0.5, heat_conduction: 0.2,"
                                           " magnetization_relaxation: 0.01, polarization_relaxation: 0.01}]");
            c.set("model.hamiltonian", "{type: maxwell, internal_energy: {heat_capacity: 2.0}}");
            c.set("model.entropy", "{type: total-entropy}");
        }
        c.set("timestepping", "{method: energy-conserving, dt: 0.01, num_steps: 10,"
                              " energy-conserving: {stages: 1, quadrature_points: 4, forcings: midpoint}}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto& last = sim.history().back();
        EXPECT_LT(std::abs(last.get("energy_balance")), 1e-10) << dissipative;
        EXPECT_GT(std::abs(last.get("energy_change")), 1e-4) << dissipative;
        if (!dissipative) EXPECT_LT(last.get("charge_balance"), 1e-12); // conduction moves charge too
    }
    // Without the option the forcing is refused.
    Config c = Config::load_string(kDriven);
    c.set("timestepping", "{method: energy-conserving, dt: 0.01, num_steps: 1}");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
}

namespace {

/// The driven plane wave advanced to t = 0.2 by @p method with @p steps steps: the final state and |energy_balance|.
std::pair<State, Real> driven_run(const std::string& method, const std::string& block, int steps)
{
    Config c = Config::load_string(kDriven);
    c.set("timestepping", "{method: " + method + ", dt: " + std::to_string(0.2 / steps) +
                              ", num_steps: " + std::to_string(steps) + ", " + method + ": " + block + "}");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    const auto& last = sim.history().back();
    EXPECT_LT(last.get("charge_balance"), 1e-12) << method << block;
    return {sim.state().copy(), std::abs(last.get("energy_balance"))};
}

/// |x_i - y_i| / |y_i| for states of separate runs (which own separate spaces: compare the vectors).
Real relative_difference(const State& x, const State& y, std::size_t i)
{
    Vec d;
    VecDuplicate(x[i].global_vec(), &d);
    VecWAXPY(d, -1.0, y[i].global_vec(), x[i].global_vec());
    PetscReal nd, nr;
    VecNorm(d, NORM_2, &nd);
    VecNorm(y[i].global_vec(), NORM_2, &nr);
    VecDestroy(&d);
    return nd / nr;
}

} // namespace

TEST_F(DissipativeEMTest, StaggeredMethodsAdvanceTheCurrent)
{
    // J enters each update at the midpoint of the interval the update covers, so Yee and Stormer-Verlet
    // stay second order and their compositions fourth order with the current; the fourth-order
    // modified-equation methods stay fourth order with the J' and J'' terms. The Blanes-Moan splittings, which are not
    // compositions, take J at the time of B.
    const State ref = driven_run("rk4", "{}", 800).first;
    struct Case {
        const char* method;
        const char* block;
        int steps;
        Real order;
        std::size_t var; // a variable at the run's time (Yee holds its half-step group dt/2 ahead)
        bool energy;     // check the order of energy_balance (synchronized methods)
    };
    const std::size_t iD = 0, iB = 1;
    for (const Case& k : {Case{"yee", "{}", 20, 2, iD, false}, Case{"stormer-verlet", "{}", 20, 2, iD, true},
                          Case{"stormer-verlet", "{half_steps: D}", 20, 2, iD, true},
                          Case{"composition", "{table: yoshida4}", 10, 4, iD, true},
                          Case{"composition", "{table: blanes-moan-prk4}", 5, 4, iD, true},
                          Case{"composition", "{table: blanes-moan-prk6}", 4, 6, iD, true},
                          Case{"yee", "{order: 4}", 10, 4, iD, false},
                          Case{"yee", "{order: 4, half_steps: D}", 10, 4, iB, false},
                          Case{"stormer-verlet", "{order: 4}", 10, 4, iD, true},
                          Case{"stormer-verlet", "{order: 4, half_steps: D}", 10, 4, iD, true},
                          Case{"leapfrog-me4", "{}", 10, 4, iD, true}}) {
        Real err[2], energy[2];
        for (int r = 0; r < 2; ++r) {
            auto [x, e] = driven_run(k.method, k.block, k.steps << r);
            err[r] = relative_difference(x, ref, k.var);
            energy[r] = e;
        }
        EXPECT_NEAR(std::log2(err[0] / err[1]), k.order, 0.3) << k.method << k.block << " " << err[0] << " " << err[1];
        if (k.energy)
            EXPECT_GT(std::log2(energy[0] / energy[1]), k.order - 0.3)
                << k.method << k.block << " energy_balance " << energy[0] << " " << energy[1];
    }
}

// ---------------------------------------------------------------- split steps

namespace {

/// A lossy run without heat conduction, with the star @p star, walls or not, and the integrator block @p stepping.
Config conducting(const std::string& star, bool walls, const std::string& stepping)
{
    Config c = Config::load_string(walls ? kWalls : kPeriodic);
    c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 2.0}]");
    c.set("model.hamiltonian", "{type: maxwell, epsilon: 1.5, internal_energy: {heat_capacity: 2.0}, hodge_star: " + star + "}");
    if (!walls)
        c.set("initial-conditions", "{name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1],"
                                    " temperature: {shape: gaussian, amplitude: 0.5, background: 1.0, width: 0.2}}}");
    c.set("timestepping", stepping);
    return c;
}

std::string strang(const std::string& waves, const std::string& losses, int steps)
{
    return "{method: split, split: {scheme: strang, groups: [{terms: [dissipative-em], " + losses + "}, {terms: [model], " + waves +
           "}]}, dt: " + std::to_string(0.2 / steps) + ", num_steps: " + std::to_string(steps) + "}";
}

const char* kExact = "method: exact-ohmic";
const char* kMidpoint = "method: energy-conserving, energy-conserving: {stages: 1, quadrature_points: 4, rtol: 1e-13}";

} // namespace

TEST_F(DissipativeEMTest, ExactOhmicStepDecaysTheFieldAndHeatsTheMedium)
{
    for (const bool walls : {false, true})
        for (const char* star : {"{scheme: diagonal}", "{scheme: collocation, order: 4, tolerance: 1e-13}", "{scheme: metric-averaged}"}) {
            Config c = conducting(star, walls, strang("method: stormer-verlet", kExact, 1));
            c.set("mesh.cells", "[10, 10, 10]"); // the fewest of collocation 4 between walls
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const std::size_t iD = sys.variables().index("D"), iB = sys.variables().index("B");
            const TermSubsystem losses(sys, sys.select_terms({"dissipative-em"}, "terms", {"dissipative-em"}));
            auto method = IntegratorRegistry::instance().create("exact-ohmic", "method", Config::load_string("{}"));
            method->check(losses, "method");
            const State start = sim.state().copy();
            // The decay is e^(-sigma dt / eps) for any step, the energy stays, the entropy grows.
            for (const Real dt : {1e-3, 0.3, 30.0}) {
                State x = start.copy();
                method->step(losses, x, 0, dt);
                State expected = start.copy();
                expected[iD].scale(std::exp(-2.0 / 1.5 * dt));
                EXPECT_LT(relative_difference(x, expected, iD), 1e-12) << star << walls << dt;
                VecAXPY(expected[iB].global_vec(), -1, x[iB].global_vec());
                EXPECT_EQ(expected[iB].norm2(), 0);
                EXPECT_NEAR(sys.energy(x) / sys.energy(start), 1, 1e-12) << star << walls << dt;
                EXPECT_GT(sys.entropy(x), sys.entropy(start)) << star << walls << dt;
            }
            // Two half steps are one step (T is not uniform in the periodic case).
            State one = start.copy(), two = start.copy();
            method->step(losses, one, 0, 0.4);
            method->step(losses, two, 0, 0.2);
            method->step(losses, two, 0.2, 0.2);
            for (const char* v : {"D", "s"}) EXPECT_LT(relative_difference(two, one, sys.variables().index(v)), 1e-10) << star << walls << v;
        }
}

TEST_F(DissipativeEMTest, ExactOhmicStepSolvesTheBracket)
{
    // With the diagonal star the field is that of the bracket. The heat of an edge goes to its ends in equal parts, in the
    // bracket the entropy does: at a varying temperature the entropies differ by O(h^2).
    Real error[2];
    for (int r = 0; r < 2; ++r) {
        Config c = conducting("{scheme: diagonal}", false, strang("method: stormer-verlet", kExact, 1));
        const std::string n = std::to_string(12 << r);
        c.set("mesh.cells", "[" + n + ", " + n + ", " + n + "]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const TermSubsystem losses(sys, sys.select_terms({"dissipative-em"}, "terms", {"dissipative-em"}));
        State exact = sim.state().copy(), x = sim.state().copy();
        IntegratorRegistry::instance().create("exact-ohmic", "method", Config::load_string("{}"))->step(losses, exact, 0, 0.2);
        auto rk4 = IntegratorRegistry::instance().create("rk4", "method", Config::load_string("{}"));
        for (int k = 0; k < 20; ++k) rk4->step(losses, x, 0.01 * k, 0.01);
        EXPECT_LT(relative_difference(x, exact, sys.variables().index("D")), 1e-8);
        error[r] = relative_difference(x, exact, sys.variables().index("s"));
    }
    EXPECT_NEAR(std::log2(error[0] / error[1]), 2, 0.3) << error[0] << " " << error[1];
}

TEST_F(DissipativeEMTest, SplitStepsWithStaggeredWavesAreSecondOrder)
{
    const auto run = [](const std::string& stepping) {
        Simulation sim(PETSC_COMM_WORLD, conducting("{scheme: diagonal}", true, stepping));
        sim.run();
        return std::make_pair(sim.state().copy(), std::abs(sim.history().back().get("energy_change")));
    };
    const State ref = run("{method: rk4, dt: 0.0005, num_steps: 400}").first;
    for (const char* waves : {"method: stormer-verlet", "method: leapfrog-me4", "method: composition, composition: {table: blanes-moan-prk4}"})
        for (const char* losses : {kExact, kMidpoint, "method: sdirk2"}) {
            Real error[2];
            for (int r = 0; r < 2; ++r) error[r] = relative_difference(run(strang(waves, losses, 8 << r)).first, ref, 0);
            EXPECT_NEAR(std::log2(error[0] / error[1]), 2, 0.3) << waves << losses << " " << error[0] << " " << error[1];
        }
    // Both groups conserve the energy.
    EXPECT_LT(run(strang("method: energy-conserving, energy-conserving: {stages: 1, quadrature_points: 4, rtol: 1e-13}", kExact, 8)).second, 1e-11);
}

// ---------------------------------------------------------------- conductivity that varies, good conductors

namespace {

/// `conductivity` of a slab that conducts next to an insulator, the interface on a grid plane of 10 cells.
const char* const kSlab = "{shape: layers, axis: 0, interfaces: [0.3, 0.7], values: [0.0, 40.0, 0.0]}";
const char* const kSmooth = "{shape: sine, background: 3.0, amplitude: 2.0, wavenumbers: [1, 1, 0]}";

/// conducting() with 10 cells along each axis, @p sigma as the conductivity and @p eps as epsilon, in one group.
Config conductor(const std::string& star, bool walls, const std::string& sigma, const std::string& eps, const std::string& how, Real dt, int steps)
{
    Config c = conducting(star, walls, "{method: leapfrog-ohmic, leapfrog-ohmic: {conduction: " + how + "}, dt: " + std::to_string(dt) +
                                           ", num_steps: " + std::to_string(steps) + "}");
    c.set("mesh.cells", "[10, 10, 10]");
    c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: " + sigma + "}]");
    c.set("model.hamiltonian.epsilon", eps);
    return c;
}

} // namespace

TEST_F(DissipativeEMTest, CoefficientsAsProfilesAndTensorsAreTheNumbersWhereTheyAreConstant)
{
    for (const char* star : {"{scheme: diagonal}", kCollocation, kWhitney})
        for (const char* place : {"edges", "vertices"}) {
            const auto tendency = [&](const std::string& c1, const std::string& c2) {
                Config c = star_config(star, std::string(star) == "{scheme: diagonal}" ? "box" : "wavy", false, 8, "", "hat", place);
                c.set("model.metric_brackets", "[{type: dissipative-em, temperature: " + std::string(place) + ", heat_conduction: " + c1 + ", conductivity: " + c2 +
                                                   ", magnetization_relaxation: " + c2 + ", polarization_relaxation: " + c1 + "}]");
                c.set("model.hamiltonian.internal_energy", "{heat_capacity: 1.0}");
                Simulation sim(PETSC_COMM_WORLD, c);
                State x = random_state(metriplectic(sim), 7), xdot = x.copy();
                metriplectic(sim).rhs(0, x, xdot);
                return xdot;
            };
            const State number = tendency("0.3", "0.02");
            const State profile = tendency("{shape: constant, value: 0.3}", "{shape: constant, value: 0.02}");
            const State tensor = tendency("{tensor: [0.3, 0.3, 0.3]}", "{parallel: 2.0, perpendicular: 2.0, direction: [1, 2, 3], profile: {shape: constant, value: 0.01}}");
            for (std::size_t v = 0; v < number.size(); ++v) {
                EXPECT_LT(relative_difference(profile, number, v), 1e-9) << star << place << v;
                EXPECT_LT(relative_difference(tensor, number, v), 1e-9) << star << place << v;
            }
        }
}

TEST_F(DissipativeEMTest, EveryCoefficientKeepsTheStructureAsAProfileOrTensor)
{
    struct Case {
        const char *star, *grid, *form, *temperature;
        bool full; // tensors with entries off the diagonal
    };
    for (const auto& [star, grid, form, temperature, full] :
         {Case{"{scheme: diagonal}", "box", "hat", "edges", false}, Case{"{scheme: diagonal}", "box", "ottinger", "vertices", false},
          Case{kCollocation, "box", "hat", "vertices", false}, Case{kAveraged, "wavy", "ottinger", "edges", true},
          Case{kWhitney, "wavy", "hat", "edges", true}, Case{kWhitney, "box", "hat", "vertices", true}}) {
        const std::string what = std::string(star) + " " + grid + " " + form + " " + temperature;
        const std::string tensor = full ? "{parallel: 1.0, perpendicular: 0.1, direction: [1, 1, 0.5]}" : "{tensor: [0.5, 0.0, 0.2]}";
        const std::string wave = "{shape: sine, wavenumbers: [1, 0, 0], amplitude: 0.01, background: 0.02}";
        Config c = star_config(star, grid, false, 8);
        c.set("model.metric_brackets", "[{type: dissipative-em, coefficients: " + std::string(form) + ", temperature: " + temperature + ", heat_conduction: " + tensor +
                                           ", conductivity: " + tensor + ", magnetization_relaxation: " + (full ? "{tensor: [0.01, 0.002, 0, 0.02, 0, 0.03]}" : wave) +
                                           ", polarization_relaxation: " + wave + "}]");
        c.set("model.hamiltonian.internal_energy", "{heat_capacity: 1.0}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const State x = random_state(sys, 7);
        Gradient a = sys.variables().make_gradient(), g = a.copy(), dH = a.copy(), dS = a.copy();
        randomize(a, 1);
        randomize(g, 2);
        sys.energy_gradient(x, dH);
        sys.entropy_gradient(x, dS);
        const Real ag = metric_bilinear(sys, x, a, g), ga = metric_bilinear(sys, x, g, a), aa = metric_bilinear(sys, x, a, a);
        EXPECT_LT(std::abs(ag - ga), 1e-10 * aa) << what;
        EXPECT_GT(aa, 0) << what;
        EXPECT_LT(std::abs(metric_bilinear(sys, x, a, dH)), 1e-10 * aa) << what;
        EXPECT_GT(metric_bilinear(sys, x, dS, dS), 0) << what;
    }
}

TEST_F(DissipativeEMTest, ATensorTurnsTheCurrent)
{
    // A uniform field: D_t is the flux of -K D. K has the axis (1, 1, 0) / sqrt(2).
    const auto fluxes = [](const declib::Form& like, std::array<Real, 3> v) {
        return like.space().from_vector_field([v](std::span<const Real>, std::span<Scalar> out) { std::copy(v.begin(), v.end(), out.begin()); },
                                          declib::FieldKind::NMinusOneForm);
    };
    for (const auto& [star, grid] : {std::pair{kWhitney, "wavy"}, std::pair{kAveraged, "box"}, std::pair{kWhitney, "box"}}) {
        Config c = star_config(star, grid, false, 8);
        c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: {parallel: 3.0, perpendicular: 1.0, direction: [1, 1, 0]}}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const std::size_t iD = sys.variables().index("D");
        State x = sys.variables().make_state(), xdot = x.copy();
        x[iD].fill(0).axpy(1, fluxes(x[iD], {1, 0, 2}));
        sys.rhs(0, x, xdot);
        declib::Form exact = fluxes(x[iD], {-2, -1, -2});
        const Real size = exact.norm2();
        exact.axpy(-1, xdot[iD]);
        EXPECT_LT(exact.norm2(), (std::string(grid) == "box" ? 1e-9 : 2e-2) * size) << star << grid; // to second order on a curved mesh
    }
}

namespace {

/// The fluxes of a vector field through the faces of the space of @p like.
template <class F>
declib::Form flux_of(const declib::Form& like, F f)
{
    return like.space().from_vector_field([f](std::span<const Real> x, std::span<Scalar> v) { f(x, v); }, declib::FieldKind::NMinusOneForm);
}

} // namespace

TEST_F(DissipativeEMTest, AHallCurrentDoesNoWorkAndMakesNoEntropy)
{
    // The matrix is skew for every star and mesh, so the energy and the entropy keep their rates whatever the state.
    for (const auto& [star, grid, walls] :
         {std::tuple{"{scheme: diagonal}", "box", true}, std::tuple{kCollocation, "box", false}, std::tuple{kCollocation, "wavy", true},
          std::tuple{kAveraged, "wavy", false}, std::tuple{kWhitney, "rough", true}, std::tuple{"{scheme: high-order, order: 4}", "box", false}}) {
        const std::string what = std::string(star) + " " + grid + (walls ? " walls" : "");
        Config c = star_config(star, grid, walls, 10);
        if (std::string(grid) == "rough") c.set("mesh.geometry", "{type: rough, amplitude: 0.1}");
        c.set("model.hamiltonian.internal_energy", "{heat_capacity: 1.0}");
        const auto current = [&](const std::string& losses) {
            c.set("model.metric_brackets", "[{type: dissipative-em, " + losses + "}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const State x = random_state(sys, 7);
            State xdot = x.copy();
            Gradient dH = sys.variables().make_gradient(), dS = dH.copy();
            sys.energy_gradient(x, dH);
            sys.entropy_gradient(x, dS);
            sys.rhs(0, x, xdot);
            return std::tuple{xdot.copy(), metric_bilinear(sys, x, dH, dS), metric_bilinear(sys, x, dS, dS)};
        };
        const auto [with, work, growth] = current("conductivity: 1.0, hall_conductivity: {value: -3.0, direction: [1, 2, 2], profile: {shape: sine, wavenumbers: [0, 1, 0]}}");
        const auto [without, none, same] = current("conductivity: 1.0");
        EXPECT_LT(std::abs(work), 1e-10 * std::abs(growth)) << what;
        EXPECT_NEAR(growth / same, 1, 1e-12) << what;
        EXPECT_GT(relative_difference(with, without, 0), 1e-2) << what;
        EXPECT_LT(relative_difference(with, without, 2), 1e-13) << what;
    }
}

TEST_F(DissipativeEMTest, AHallCurrentIsNormalToTheFieldAndTheAxis)
{
    // A uniform field D: D_t = -h x D, exactly on a box and to second order on a curved mesh.
    for (const auto& [star, grid] : {std::pair{"{scheme: diagonal}", "box"}, std::pair{kCollocation, "box"}, std::pair{kWhitney, "wavy"}, std::pair{kAveraged, "wavy"}}) {
        Real error[2];
        for (int r = 0; r < 2; ++r) {
            Config c = star_config(star, grid, false, 8 << r);
            c.set("model.metric_brackets", "[{type: dissipative-em, hall_conductivity: {value: 3.0, direction: [1, 2, 2]}}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            State x = sys.variables().make_state(), xdot = x.copy();
            x[0].fill(0).axpy(1, flux_of(x[0], [](auto, auto v) { v[0] = 1, v[1] = 0, v[2] = 2; }));
            sys.rhs(0, x, xdot);
            declib::Form exact = flux_of(x[0], [](auto, auto v) { v[0] = -4, v[1] = 0, v[2] = 2; }); // -(1, 2, 2) x (1, 0, 2)
            const Real size = exact.norm2();
            exact.axpy(-1, xdot[0]);
            error[r] = exact.norm2() / size;
        }
        if (std::string(grid) == "box") EXPECT_LT(error[1], 1e-9) << star;
        else EXPECT_GT(std::log2(error[0] / error[1]), 1.8) << star << error[0] << " " << error[1];
    }
}

TEST_F(DissipativeEMTest, TheExtraordinaryWaveConvergesAtTheOrderOfTheStar)
{
    // A wave along x that is polarized across the axis z of h: E_x' = s E_y, E_y' = -s E_x - dB_z/dx, B_z' = -dE_y/dx. From
    // E_y = B_z = cos qx it has the frequency w^2 = q^2 + s^2.
    const Real q = 2 * M_PI, s = 5, w = std::hypot(q, s), t = 0.25;
    using C = std::complex<Real>;
    const C i(0, 1), rate = -i * q, sum = std::sin(w * t) / w + rate * (1 - std::cos(w * t)) / (w * w);
    const C ey = std::cos(w * t) + rate * std::sin(w * t) / w, ex = s * sum, bz = 1.0 - i * q * sum;
    for (const auto& [star, grid, order] : {std::tuple{"{scheme: diagonal}", "box", 2}, std::tuple{"{scheme: metric-averaged, sparse_side: primal}", "box", 2}, std::tuple{kWhitney, "wavy", 2},
                                            std::tuple{kCollocation, "box", 4}, std::tuple{kCollocation, "wavy", 4}}) {
        Real error[2];
        for (int r = 0; r < 2; ++r) {
            const int n = 8 << r;
            Config c = star_config(star, grid, false, n);
            c.set("model.metric_brackets", "[{type: dissipative-em, hall_conductivity: {value: 5.0, direction: [0, 0, 1]}}]");
            const int steps = (order == 4 ? 15 : 10) << r;
            c.set("timestepping", "{method: rk4, dt: " + std::to_string(t / steps) + ", num_steps: " + std::to_string(steps) + "}");
            Simulation sim(PETSC_COMM_WORLD, c);
            State& x = sim.state();
            // D is the star of the edge integrals of E, and E is compared there.
            const auto& H = dynamic_cast<const MaxwellHamiltonian&>(metriplectic(sim).hamiltonian());
            const auto edges = H.electric_star()->range();
            const auto E = [&](C a, C b) {
                return edges->from_vector_field([=](std::span<const Real> p, std::span<Scalar> v) {
                    const C e = std::exp(i * q * p[0]);
                    v[0] = (a * e).real(), v[1] = (b * e).real(), v[2] = 0;
                }, declib::FieldKind::OneForm);
            };
            x[0].fill(0).axpy(1, (*ImplicitField::Maps(H).to_flux)((*H.edge_mass().mass)(E(0, 1))));
            x[1].fill(0).axpy(1, flux_of(x[1], [q](auto p, auto v) { v[0] = v[1] = 0, v[2] = std::cos(q * p[0]); }));
            sim.run();
            Gradient dH = metriplectic(sim).variables().make_gradient();
            metriplectic(sim).energy_gradient(x, dH);
            declib::Form e = E(ex, ey), B = flux_of(x[1], [&](auto p, auto v) { v[0] = v[1] = 0, v[2] = (bz * std::exp(i * q * p[0])).real(); });
            const Real se = e.norm2(), sb = B.norm2();
            e.axpy(-1, dH[0]);
            B.axpy(-1, x[1]);
            error[r] = std::hypot(e.norm2() / se, B.norm2() / sb);
        }
        PetscPrintf(PETSC_COMM_WORLD, "  %-50s %-5s order %.2f  %.2e\n", star, grid, std::log2(error[0] / error[1]), error[1]);
        EXPECT_GT(std::log2(error[0] / error[1]), order - 0.4) << star << grid << error[0] << " " << error[1];
    }
}

TEST_F(DissipativeEMTest, ConductivityProfileIsAWeightInsideTheStar)
{
    // With E of a uniform medium the current M_sigma E is the D of a medium with sigma in the place of epsilon.
    for (const char* star : {"{scheme: metric-averaged, sparse_side: primal}", kWhitney, kCollocation})
        for (const char* place : {"edges", "vertices"})
            for (const char* grid : {"box", "wavy"}) {
                if (std::string(place) == "vertices" && star == kCollocation && std::string(grid) == "wavy") continue; // another metric stencil
                const std::string what = std::string(star) + " " + place + " " + grid;
                Config c = star_config(star, grid, false, 10, "", "hat", place);
                c.set("model.hamiltonian.internal_energy", "{heat_capacity: 2.0}");
                c.set("initial-conditions.params", "{wavenumbers: [0, 1, 1], polarization: [1, 0, 0]}");
                c.set("model.metric_brackets", std::string("[{type: dissipative-em, temperature: ") + place + ", conductivity: " + kSmooth + "}]");
                Simulation sim(PETSC_COMM_WORLD, c);
                c.set("model.hamiltonian.epsilon", kSmooth);
                Simulation medium(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const std::size_t iD = sys.variables().index("D");
                State xdot = sys.variables().make_state();
                const TermSubsystem losses(sys, sys.select_terms({"dissipative-em"}, "terms", {"dissipative-em"}));
                losses.rhs(0, sim.state(), xdot);
                xdot[iD].scale(-1);
                EXPECT_LT(relative_difference(xdot, medium.state(), iD), 1e-9) << what;
            }
    // A constant profile is the number, with every process and both forms of the coefficients.
    for (const char* form : {"hat", "ottinger"})
        for (const char* star : {"{scheme: diagonal}", kWhitney})
            for (const char* place : {"edges", "vertices"}) {
                Config c = star_config(star, "box", true, 8, "", form, place);
                const auto tendency = [&](const std::string& sigma) {
                    c.set("model.metric_brackets", std::string("[{type: dissipative-em, heat_conduction: 0.3, magnetization_relaxation: 0.01,"
                                                               " coefficients: ") + form + ", temperature: " + place + ", conductivity: " + sigma + "}]");
                    Simulation sim(PETSC_COMM_WORLD, c);
                    State xdot = sim.system().variables().make_state();
                    sim.system().rhs(0, random_state(metriplectic(sim), 5), xdot);
                    return xdot;
                };
                const State a = tendency("0.7"), b = tendency("{shape: constant, value: 0.7}");
                for (std::size_t i = 0; i < a.size(); ++i) EXPECT_LT(relative_difference(b, a, i), 1e-9) << form << star << place << i;
            }
}

TEST_F(DissipativeEMTest, BracketWithAConductivityProfileKeepsItsStructure)
{
    struct Case {
        const char *star, *grid;
        bool walls;
        const char *form, *temperature;
    };
    for (const auto& [star, grid, walls, form, temperature] : // the averaged star takes no jump on a skewed grid
         {Case{"{scheme: diagonal}", "box", true, "hat", "edges"}, Case{"{scheme: diagonal}", "box", false, "ottinger", "vertices"},
          Case{kWhitney, "wavy", true, "hat", "edges"}, Case{kCollocation, "wavy", false, "hat", "vertices"},
          Case{kCollocation, "box", true, "ottinger", "edges"}, Case{kAveraged, "wavy", true, "hat", "vertices"}}) {
        const std::string what = std::string(star) + " " + grid + " " + form + " " + temperature;
        Config c = star_config(star, grid, walls, 10, "", "hat", temperature);
        c.set("model.hamiltonian.internal_energy", "{heat_capacity: 1.0}");
        c.set("model.metric_brackets", std::string("[{type: dissipative-em, heat_conduction: 0.3, magnetization_relaxation: 0.01, coefficients: ") +
                                           form + ", temperature: " + temperature + ", conductivity: " + (star == kAveraged ? kSmooth : kSlab) + "}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const State x = random_state(sys, 7);
        Gradient a = sys.variables().make_gradient(), g = sys.variables().make_gradient(), dH = sys.variables().make_gradient();
        randomize(a, 1);
        randomize(g, 2);
        sys.energy_gradient(x, dH);
        const Real aa = metric_bilinear(sys, x, a, a);
        EXPECT_GT(aa, 0) << what;
        EXPECT_LT(std::abs(metric_bilinear(sys, x, a, g) - metric_bilinear(sys, x, g, a)), 1e-10 * aa) << what;
        EXPECT_LT(std::abs(metric_bilinear(sys, x, a, dH)), 1e-10 * aa) << what;
    }
}

TEST_F(DissipativeEMTest, LeapfrogOhmicConservesTheShadowEnergy)
{
    // The field energy with <B^(n+1/2), B^(n-1/2)> and the internal energy, for sigma dt / eps up to 40 and with a rate per edge,
    // one rate and a solve; the entropy grows.
    struct Case {
        const char* star;
        bool walls;
        const char *sigma, *eps;
    };
    const char *const sine = "{shape: sine, background: 1.5, amplitude: 0.5, wavenumbers: [0, 1, 0]}", *const tight = "{scheme: collocation, order: 4, tolerance: 1e-14}",
                      *const whitney = "{scheme: galerkin, tolerance: 1e-14}", *const averaged = "{scheme: metric-averaged, sparse_side: primal, tolerance: 1e-14}";
    for (const auto& [star, walls, sigma, eps] :
         {Case{"{scheme: diagonal}", false, "1000.0", "1.5"}, Case{"{scheme: diagonal}", true, kSlab, sine}, Case{tight, false, "1000.0", "1.5"},
          Case{tight, true, "40.0", "1.0"}, Case{tight, false, kSlab, "1.5"}, Case{tight, true, "1000.0", sine}, Case{whitney, true, kSlab, sine},
          Case{averaged, false, kSlab, sine}}) {
        const std::string what = std::string(star) + (walls ? " walls " : " ") + sigma + " " + eps;
        Simulation sim(PETSC_COMM_WORLD, conductor(star, walls, sigma, eps, "midpoint", 0.03, 10));
        const Real S0 = metriplectic(sim).entropy(sim.state());
        sim.run();
        const auto& h = sim.history();
        const Real first = h.front().get("shadow_energy");
        for (const auto& row : h) EXPECT_NEAR(row.get("shadow_energy") / first, 1, 1e-12) << what;
        EXPECT_GT(metriplectic(sim).entropy(sim.state()), S0) << what;
        EXPECT_GT(h.front().get("electric_energy") - h.back().get("electric_energy"), 1e-2 * h.front().get("electric_energy")) << what;
    }
}

TEST_F(DissipativeEMTest, LeapfrogOhmicSolvesTheBracket)
{
    // Second order in the step, with either rule, with profiles, and with a current that also drives the fields.
    for (const char* star : {"{scheme: diagonal}", kCollocation})
        for (const bool driven : {false, true}) {
            const bool diagonal = std::string(star) == "{scheme: diagonal}";
            const auto run = [&](const std::string& stepping) {
                Config c = conductor(star, false, kSmooth, "1.5", "midpoint", 0.01, 1);
                if (driven) c.set("model.forcings", Config::load_string(kDriven).child("model").child("forcings").dump());
                c.set("timestepping", stepping);
                // One temperature, so that the current of the bracket does not feel it.
                c.set("initial-conditions.params", "{wavenumbers: [1, 1, 0], polarization: [0, 0, 1]}");
                c.set("model.hamiltonian.internal_energy", "{heat_capacity: 1e6}");
                Simulation sim(PETSC_COMM_WORLD, c);
                sim.run();
                return std::make_pair(sim.state().copy(), driven ? std::abs(sim.history().back().get("energy_balance")) : 0);
            };
            const State ref = run("{method: rk4, dt: 0.002, num_steps: 100}").first;
            for (const char* how : {"midpoint", "exact"}) {
                if (!diagonal && std::string(how) == "exact") continue; // refused: no single rate
                Real error[2];
                for (int r = 0; r < 2; ++r) {
                    const int n = 10 << r;
                    error[r] = relative_difference(run("{method: leapfrog-ohmic, leapfrog-ohmic: {conduction: " + std::string(how) + "}, dt: " +
                                                       std::to_string(0.2 / n) + ", num_steps: " + std::to_string(n) + "}").first, ref, 0);
                }
                EXPECT_NEAR(std::log2(error[0] / error[1]), 2, 0.3) << star << how << driven << " " << error[0] << " " << error[1];
            }
        }
}

TEST_F(DissipativeEMTest, LeapfrogOhmicTakesTheOtherLosses)
{
    // Magnetization relaxation (with conduction and open faces' worth of stars), polarization relaxation, which swaps the roles of D
    // and B, and heat conduction. The shadow energy is kept to round-off for coefficients far beyond an explicit step.
    struct Case {
        const char* star;
        bool walls;
        const char* losses;
    };
    const char *const diagonal = "{scheme: diagonal}", *const collocation = "{scheme: collocation, order: 4, tolerance: 1e-14}",
                      *const whitney = "{scheme: galerkin, tolerance: 1e-14}", *const dual = "{scheme: metric-averaged}";
    const std::string slab = std::string("conductivity: ") + kSlab;
    // Coefficients that vary in space and with the direction.
    const std::string varying = std::string("magnetization_relaxation: ") + kSmooth + ", conductivity: {tensor: [30.0, 0.0, 1.0], profile: " + kSmooth +
                                "}, heat_conduction: " + kSlab;
    const std::string turned = "conductivity: {parallel: 40.0, perpendicular: 1.0, direction: [1, 1, 1]}, heat_conduction: {parallel: 5.0, perpendicular: 0.1, direction: [0, 1, 1]}";
    const std::string hall = "conductivity: 1.0, magnetization_relaxation: 0.01, hall_conductivity: {value: 40.0, direction: [1, 1, 1]}";
    const std::string relaxation = std::string("polarization_relaxation: ") + kSmooth;
    for (const auto& [star, walls, losses] :
         {Case{diagonal, true, "magnetization_relaxation: 2.0"}, Case{diagonal, false, "magnetization_relaxation: 0.1, conductivity: 40.0, heat_conduction: 5.0"},
          Case{collocation, true, "magnetization_relaxation: 2.0, conductivity: 1.0"}, Case{dual, true, "magnetization_relaxation: 0.1"},
          Case{dual, true, slab.c_str()}, Case{diagonal, true, "polarization_relaxation: 2.0"},
          Case{collocation, true, "polarization_relaxation: 0.1, heat_conduction: 5.0, heat_law: fourier"}, Case{dual, true, "polarization_relaxation: 2.0"},
          Case{whitney, false, "polarization_relaxation: 0.1, temperature: vertices"}, Case{collocation, false, "heat_conduction: 5.0, conductivity: 2.0"},
          Case{diagonal, false, "heat_conduction: 5.0, coefficients: ottinger"}, Case{diagonal, true, varying.c_str()}, Case{collocation, true, varying.c_str()},
          Case{whitney, false, turned.c_str()}, Case{dual, true, relaxation.c_str()},
          Case{diagonal, true, hall.c_str()}, Case{collocation, false, hall.c_str()}, Case{dual, true, hall.c_str()}}) {
        const std::string what = std::string(star) + (walls ? " walls " : " ") + losses;
        Config c = conductor(star, walls, "1.0", kSmooth, "midpoint", 0.03, 8);
        c.set("model.metric_brackets", std::string("[{type: dissipative-em, ") + losses + "}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const Real S0 = metriplectic(sim).entropy(sim.state());
        sim.run();
        const auto& h = sim.history();
        const Real first = h.front().get("shadow_energy");
        for (const auto& row : h) EXPECT_NEAR(row.get("shadow_energy") / first, 1, 1e-11) << what;
        EXPECT_GT(metriplectic(sim).entropy(sim.state()), S0) << what;
        EXPECT_LT(h.back().get("max_divB"), h.front().get("max_divB") + 1e-11) << what;
    }
}

TEST_F(DissipativeEMTest, LeapfrogOhmicSolvesTheBracketWithTheOtherLosses)
{
    // Second order in the step against RK4 on the bracket, in the fields, and in the entropy where the two share the heat alike (heat
    // conduction with the diagonal star, or in its potential form).
    struct Case {
        const char *star, *losses;
        bool driven;
        std::size_t var;
    };
    for (const auto& [star, losses, driven, var] :
         {Case{"{scheme: diagonal}", "magnetization_relaxation: 0.02, conductivity: 1.0", false, 0}, Case{kCollocation, "magnetization_relaxation: 0.01", true, 0},
          Case{"{scheme: diagonal}", "polarization_relaxation: 0.02", true, 1}, Case{kCollocation, "polarization_relaxation: 0.01", false, 1},
          Case{"{scheme: diagonal}", "heat_conduction: 0.05", false, 2}, Case{"{scheme: diagonal}", "heat_conduction: 0.05, heat_law: fourier", false, 2},
          Case{kCollocation, "heat_conduction: 0.05, heat_form: potential", false, 2},
          Case{kCollocation, "magnetization_relaxation: {shape: sine, background: 0.01, amplitude: 0.008, wavenumbers: [1, 0, 0]}", false, 0},
          Case{"{scheme: diagonal}", "hall_conductivity: {value: 5.0, direction: [0, 1, 1]}", false, 0},
          Case{kCollocation, "conductivity: 1.0, hall_conductivity: {value: -5.0, direction: [0, 1, 1], profile: {shape: sine, background: 1.0, amplitude: 0.5, wavenumbers: [1, 0, 0]}}", true, 0},
          Case{kWhitney, "conductivity: {parallel: 3.0, perpendicular: 0.5, direction: [1, 1, 1]}", true, 0},
          Case{"{scheme: diagonal}", "polarization_relaxation: {shape: sine, background: 0.02, amplitude: 0.01, wavenumbers: [0, 1, 0]}", true, 1},
          Case{kCollocation, "heat_form: potential, heat_law: fourier, heat_conduction: {tensor: [0.05, 0.01, 0.0], profile: {shape: sine, background: 1.0, amplitude: 0.5, wavenumbers: [1, 0, 0]}}", false, 2}}) {
        const auto run = [&, star = star, losses = losses, driven = driven, var = var](const std::string& stepping) {
            Config c = conductor(star, false, "1.0", "1.5", "midpoint", 0.01, 1);
            c.set("model.metric_brackets", std::string("[{type: dissipative-em, ") + losses + "}]");
            if (driven) c.set("model.forcings", Config::load_string(kDriven).child("model").child("forcings").dump());
            c.set("timestepping", stepping);
            if (var != 2) { // one temperature, so that the bracket's losses do not feel it
                c.set("initial-conditions.params", "{wavenumbers: [1, 1, 0], polarization: [0, 0, 1]}");
                c.set("model.hamiltonian.internal_energy", "{heat_capacity: 1e6}");
            }
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            return sim.state().copy();
        };
        // With a constant C_qq the edge carries C T_1 T_2 / Tbar dT in the bracket and C Tbar dT in the step, which differ by O(h^2).
        const bool quadratic = std::string(losses) == "heat_conduction: 0.05";
        const State ref = run(quadratic ? "{method: leapfrog-ohmic, dt: 0.001, num_steps: 200}" : "{method: rk4, dt: 0.001, num_steps: 200}");
        if (quadratic) EXPECT_LT(relative_difference(run("{method: rk4, dt: 0.001, num_steps: 200}"), ref, var), 1e-3);
        Real error[2];
        for (int r = 0; r < 2; ++r)
            error[r] = relative_difference(run("{method: leapfrog-ohmic, dt: " + std::to_string(0.2 / (10 << r)) + ", num_steps: " + std::to_string(10 << r) + "}"), ref, var);
        PetscPrintf(PETSC_COMM_WORLD, "  %-60s %.2e %.2e\n", losses, error[0], error[1]);
        EXPECT_NEAR(std::log2(error[0] / error[1]), 2, 0.35) << star << losses << " " << error[0] << " " << error[1];
    }
}

TEST_F(DissipativeEMTest, ALargeStepOfHeatConductionStaysWithinTheTemperatures)
{
    // A step 1000 times the explicit one brings the temperatures together without a new extremum.
    Config c = conductor("{scheme: diagonal}", false, "1.0", "1.5", "midpoint", 0.05, 2);
    c.set("model.metric_brackets", "[{type: dissipative-em, heat_conduction: 100.0, heat_law: fourier}]");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    const auto& h = sim.history();
    const Real low = h.front().get("min_T"), high = h.front().get("max_T");
    ASSERT_GT(high - low, 0.1);
    EXPECT_GE(h.back().get("min_T"), low - 1e-10);
    EXPECT_LE(h.back().get("max_T"), high + 1e-10);
    EXPECT_LT(h.back().get("max_T") - h.back().get("min_T"), 0.1 * (high - low));
    EXPECT_NEAR(h.back().get("internal_energy") / h.front().get("internal_energy"), 1, 1e-12);
}

TEST_F(DissipativeEMTest, HeatThroughTheWallsClosesTheEnergy)
{
    // Every kind of wall at once: the energy less what has entered is constant, with the implicit step and with the energy-conserving
    // method, and the vertices of the wall with a given temperature keep it.
    struct Case {
        const char *star, *grid, *losses, *stepping;
        Real tolerance;
    };
    const char *const leapfrog = "{method: leapfrog-ohmic, dt: 0.02, num_steps: 8}",
                     *const conserving = "{method: energy-conserving, energy-conserving: {stages: 1, quadrature_points: 6, rtol: 1e-13}, dt: 0.0005, num_steps: 4}";
    for (const auto& [star, grid, losses, stepping, tolerance] :
         {Case{"{scheme: diagonal}", "box", "conductivity: 5.0, heat_law: fourier", leapfrog, 1e-11}, Case{"{scheme: diagonal}", "box", "conductivity: 5.0", leapfrog, 1e-11},
          Case{kCollocation, "box", "polarization_relaxation: 0.1", leapfrog, 1e-11}, Case{kWhitney, "wavy", "conductivity: 5.0, heat_law: fourier", leapfrog, 1e-11},
          Case{"{scheme: diagonal}", "box", "conductivity: 5.0", conserving, 1e-10},
          Case{kWhitney, "wavy", "conductivity: 5.0, heat_law: fourier, temperature: vertices", conserving, 1e-10}}) {
        const std::string what = std::string(star) + " " + grid + " " + losses + " " + stepping;
        Config c = star_config(star, grid, true, 10);
        c.set("model.hamiltonian.internal_energy", "{heat_capacity: 2.0}");
        c.set("model.metric_brackets", std::string("[{type: dissipative-em, heat_conduction: 0.5, ") + losses +
                                           ", heat_walls: {x-low: {temperature: {shape: sine, background: 2.0, amplitude: 0.5, wavenumbers: [0, 1, 0]}}, x-high: {heat_flux: -0.3}, "
                                           "y-low: {temperature: 3.0, transfer: 2.0}, z-high: {temperature: 1.5}}}]");
        c.set("timestepping", stepping);
        c.set("output", "{stats_every: 1}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& vars = metriplectic(sim).variables();
        const declib::Form start = sim.state()[vars.index("s")].copy();
        sim.run();
        const auto& h = sim.history();
        const char* const energy = std::string(stepping) == leapfrog ? "shadow_energy" : "energy";
        const Real first = h.front().get(energy), entered = h.back().get("wall_heat");
        EXPECT_EQ(h.front().get("wall_heat"), 0) << what;
        EXPECT_GT(std::abs(entered), 1e-4 * first) << what;
        for (const auto& row : h) EXPECT_NEAR((row.get(energy) - row.get("wall_heat")) / first, 1, tolerance) << what;
        // The entropies move, but not on the two walls.
        const auto vertices = vars.dual_space("s");
        declib::Form change = (*declib::layout_identity(start.space_ptr(), vertices))(sim.state()[vars.index("s")] - start);
        EXPECT_GT(change.norm_max(), 1e-8) << what;
        declib::Form inside = vertices->zeros();
        declib::boundary_projection(vertices, {declib::BoundaryRegion::face(0, declib::Side::Low), declib::BoundaryRegion::face(2, declib::Side::High)})->apply(change, inside);
        change.axpy(-1, inside);
        EXPECT_LT(change.norm_max(), 1e-16) << what;
    }
}

TEST_F(DissipativeEMTest, HeatedWallsConvergeToTheHeatEquation)
{
    // c T_t = k T_xx with T = 1 at x = 0 and the flux q into x = 1: T = 1 + q x / k + sin(pi x / 2) exp(-k (pi / 2)^2 t / c). The other end as a surface with
    // k T_x = h (T_w - T): the steady line.
    const Real k = 0.5, c = 2, q = 0.3;
    for (const auto& [star, grid] : {std::pair{"{scheme: diagonal}", "box"}, std::pair{kWhitney, "wavy"}})
        for (const char* stepping : {"leapfrog-ohmic", "rk4"}) {
            if (std::string(grid) == "wavy" && std::string(stepping) == "rk4") continue; // as on the box, with a small step
            Real error[2];
            for (int r = 0; r < 2; ++r) {
                const int steps = std::string(stepping) == "rk4" ? 50 << (2 * r) : 10 << r;
                Config config = star_config(star, grid, true, 8 << r);
                config.set("model.hamiltonian.internal_energy", "{heat_capacity: 2.0}");
                config.set("model.metric_brackets", "[{type: dissipative-em, heat_conduction: 0.5, heat_law: fourier, heat_walls: {x-low: {temperature: 1.0}, x-high: {heat_flux: 0.3}}}]");
                config.set("timestepping", std::string("{method: ") + stepping + ", dt: " + std::to_string(0.5 / steps) + ", num_steps: " + std::to_string(steps) + "}");
                config.set("initial-conditions.params", "{modes: [1, 1, 1], polarization: [1, -2, 1], amplitude: 0.0}");
                Simulation sim(PETSC_COMM_WORLD, config);
                const auto& vars = metriplectic(sim).variables();
                const auto& H = dynamic_cast<const MaxwellHamiltonian&>(metriplectic(sim).hamiltonian());
                declib::Form& s = sim.state()[vars.index("s")];
                const auto vertices = vars.dual_space("s");
                const auto entropy = [&](Real t) {
                    const Real decay = std::exp(-k * M_PI * M_PI / 4 * t / c);
                    return H.entropies((*declib::layout_identity(vertices, s.space_ptr()))(vertices->from_function([&](std::span<const Real> x, std::span<Scalar> v) {
                        v[0] = 1 + q / k * x[0] + decay * std::sin(M_PI / 2 * x[0]);
                    })));
                };
                s.fill(0).axpy(1, entropy(0));
                sim.run();
                const declib::Form T = H.temperatures(entropy(0.5)), d = H.temperatures(s) - T;
                error[r] = d.norm2() / T.norm2();
            }
            PetscPrintf(PETSC_COMM_WORLD, "  %-25s %-5s %-15s order %.2f  %.2e\n", star, grid, stepping, std::log2(error[0] / error[1]), error[1]);
            EXPECT_NEAR(std::log2(error[0] / error[1]), 2, 0.35) << star << grid << stepping << " " << error[0] << " " << error[1];
        }
    // 0.5 (2 - T_1) = 3 (T_1 - 1): T_1 = 4/3.5.
    Config config = star_config("{scheme: diagonal}", "box", true, 8);
    config.set("model.hamiltonian.internal_energy", "{heat_capacity: 2.0}");
    config.set("model.metric_brackets", "[{type: dissipative-em, heat_conduction: 0.5, heat_law: fourier, heat_walls: {x-low: {temperature: 2.0}, x-high: {temperature: 1.0, transfer: 3.0}}}]");
    config.set("timestepping", "{method: leapfrog-ohmic, dt: 20.0, num_steps: 12}");
    config.set("initial-conditions.params", "{modes: [1, 1, 1], polarization: [1, -2, 1], amplitude: 0.0}");
    Simulation sim(PETSC_COMM_WORLD, config);
    sim.run();
    EXPECT_NEAR(sim.history().back().get("max_T"), 2, 1e-12);
    EXPECT_NEAR(sim.history().back().get("min_T"), 4 / 3.5, 1e-9);
}

TEST_F(DissipativeEMTest, AConductorThatEndsInsideACellKeepsSecondOrder)
{
    // A slab in 0.3 < x < 0.7, whose faces are at the same places in their cells on 16, 26 and 86 cells. A conductivity read at the
    // midpoints leaves errors of 3.1 % and 2.5 % of the energy of E on the first two.
    const auto energy = [](const std::string& star, int n) {
        Simulation sim(PETSC_COMM_WORLD, Config::load_string(
            "mesh: {dim: 3, cells: [" + std::to_string(n) + ", 4, 4], lengths: [1, 0.25, 0.25], periodic: true, stencil_width: 3, grid_mapping: straight-on-primal}\n"
            "model:\n  poisson_brackets: [{type: born-infeld}]\n"
            "  metric_brackets: [{type: dissipative-em, conductivity: {shape: layers, axis: 0, interfaces: [0.3, 0.7], values: [0.0, 20.0, 0.0]}}]\n"
            "  hamiltonian: {type: maxwell, internal_energy: {}" + star + "}\n  entropy: {type: total-entropy}\n"
            "initial-conditions: {name: plane-wave, params: {wavenumbers: [1, 0, 0], polarization: [0, 1, 0]}}\n"
            "timestepping: {method: leapfrog-ohmic, cfl: 0.5, final_time: 0.3}\n"));
        sim.run();
        return sim.history().back().get("electric_energy");
    };
    for (const std::string star : {"", ", hodge_star: {scheme: collocation}"}) {
        const Real end = energy(star, 86), coarse = std::abs(energy(star, 16) - end), fine = std::abs(energy(star, 26) - end);
        PetscPrintf(PETSC_COMM_WORLD, "  %.4e %.2e %.2e\n", end, coarse, fine);
        EXPECT_LT(coarse, 0.03 * end) << star;
        EXPECT_GT(std::log(coarse / fine) / std::log(26.0 / 16), 1.6) << star;
    }
}

TEST_F(DissipativeEMTest, LeapfrogOhmicKeepsTheDiffusionInGoodConductors)
{
    // The slow mode of a wave in a good conductor, B_t = curl curl B / (sigma mu), against small steps: sigma dt / eps
    // is 20 and 10. A split step has no diffusion left.
    const auto run = [](const std::string& stepping) {
        Config c = conducting("{scheme: diagonal}", false, stepping);
        c.set("mesh.cells", "[10, 10, 10]");
        c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 400.0}]");
        c.set("model.hamiltonian.epsilon", "1.0");
        c.set("initial-conditions.params", "{wavenumbers: [1, 1, 0], polarization: [0, 0, 1], conductivity: 400.0}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        return sim.state().copy();
    };
    const auto leapfrog = [](const char* how, int n) {
        return std::string("{method: leapfrog-ohmic, leapfrog-ohmic: {conduction: ") + how + "}, dt: " + std::to_string(2.0 / n) +
               ", num_steps: " + std::to_string(n) + "}";
    };
    const State ref = run(leapfrog("midpoint", 1000));
    const auto error = [&](const std::string& stepping) { return relative_difference(run(stepping), ref, 1); };
    const Real middle[2] = {error(leapfrog("midpoint", 40)), error(leapfrog("midpoint", 80))};
    const Real exact[2] = {error(leapfrog("exact", 40)), error(leapfrog("exact", 80))};
    EXPECT_NEAR(std::log2(middle[0] / middle[1]), 2, 0.2) << middle[0] << " " << middle[1];
    EXPECT_LT(middle[0], 1e-4);
    EXPECT_NEAR(std::log2(exact[0] / exact[1]), 1, 0.4) << exact[0] << " " << exact[1];
    EXPECT_LT(exact[0], 1e-2);
    EXPECT_GT(error("{method: split, split: {scheme: strang, groups: [{terms: [dissipative-em], method: exact-ohmic}, {terms: [model],"
                    " method: stormer-verlet}]}, dt: 0.05, num_steps: 40}"), 0.1);
}

TEST_F(DissipativeEMTest, SplitStepsRefuseWhatTheyDoNotCover)
{
    const auto refuses = [](const Config& c, const std::string& text) {
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
            ADD_FAILURE() << "accepted; expected: " << text;
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(text), std::string::npos) << e.what();
        }
    };
    const std::string split = strang("method: stormer-verlet", kExact, 1);
    Config c = conducting("{scheme: diagonal}", false, split);
    c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 1.0, heat_conduction: 0.1}]");
    refuses(c, "conductivity alone");
    c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 1.0, coefficients: ottinger}]");
    refuses(c, "hat");
    c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 1.0, hodge_star: {scheme: collocation, order: 4}}]");
    refuses(c, "hodge_star of its own");
    // The staggered method still refuses the bracket in its own group, and the exact step anything but the bracket.
    refuses(conducting("{scheme: diagonal}", false, "{method: stormer-verlet, dt: 0.01, num_steps: 1}"), "metric brackets");
    refuses(conducting("{scheme: diagonal}", false, "{method: exact-ohmic, dt: 0.01, num_steps: 1}"), "split group");
    // The step with the drift: what it covers, and what the exact rule does.
    const char* const leapfrog = "{method: leapfrog-ohmic, dt: 0.01, num_steps: 1}";
    c = conducting("{scheme: diagonal}", false, leapfrog);
    c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 1.0, polarization_relaxation: 0.1}]");
    refuses(c, "does not go with conductivity");
    c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 1.0, heat_conduction: 1.0, thermoelectric: 0.1}]");
    refuses(c, "thermoelectric");
    c = conducting("{scheme: diagonal}", false, "{method: leapfrog-ohmic, leapfrog-ohmic: {conduction: exact}, dt: 0.01, num_steps: 1}");
    c.set("model.metric_brackets", "[{type: dissipative-em, magnetization_relaxation: 0.1}]");
    refuses(c, "no exact step");
    refuses(conducting("{scheme: diagonal}", false, strang("method: leapfrog-ohmic", kExact, 1)), "terms: [model, dissipative-em]");
    refuses(conductor(kCollocation, false, kSmooth, "1.0", "exact", 0.01, 1), "constant epsilon and conductivity");
    refuses(conductor("{scheme: diagonal}", false, "1.0", "1.0", "both", 0.01, 1), "midpoint or exact");
    c = conductor("{scheme: diagonal}", false, kSmooth, "1.0", "midpoint", 0.01, 1);
    c.set("model.metric_brackets", std::string("[{type: dissipative-em, heat_conduction: 1.0, thermoelectric: 0.1, conductivity: ") + kSmooth + "}]");
    refuses(c, "constant conductivity");
    c = conducting("{scheme: diagonal}", false, "{method: leapfrog-ohmic, leapfrog-ohmic: {conduction: exact}, dt: 0.01, num_steps: 1}");
    c.set("model.metric_brackets", "[{type: dissipative-em, hall_conductivity: {value: 1.0, direction: [0, 0, 1]}}]");
    refuses(c, "no exact step");
    c.set("model.metric_brackets", "[{type: dissipative-em, coefficients: ottinger, hall_conductivity: {value: 1.0, direction: [0, 0, 1]}}]");
    refuses(c, "coefficients: hat");
    c.set("model.metric_brackets", "[{type: dissipative-em, hall_conductivity: {value: 1.0, direction: [0, 0, 0]}}]");
    refuses(c, "not all zero");
    // Walls that exchange heat.
    const auto walls = [&](const std::string& faces, const std::string& text, bool periodic = false, const std::string& heat = "1.0") {
        Config w = conducting("{scheme: diagonal}", !periodic, leapfrog);
        w.set("model.metric_brackets", "[{type: dissipative-em, heat_conduction: " + heat + ", conductivity: 1.0, heat_walls: " + faces + "}]");
        refuses(w, text);
    };
    walls("{x-low: {temperature: 1.0}}", "periodic", true);
    walls("{x-low: {temperature: 1.0}}", "needs heat_conduction", false, "0.0");
    walls("{x-low: {heat_flux: 1.0, temperature: 1.0}}", "needs one of");
    walls("{x-low: {transfer: 1.0}}", "needs one of");
    walls("{x-low: {temperature: -1.0}}", "must be positive");
    walls("{x-low: {temperature: 1.0, transfer: -1.0}}", "must be nonnegative");
}
