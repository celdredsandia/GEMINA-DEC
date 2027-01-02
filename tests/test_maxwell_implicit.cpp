// The stages of the implicit Runge-Kutta methods for Maxwell's equations as one solve for E (MaxwellStage): the equation of a
// step for every kind of star, wall and source, and iterations that grow neither with the grid nor with the step. CTest runs
// this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <string>

#include <declib/declib.hpp>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/hall_current.hpp"
#include "gemina/functionals/implicit_field.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/discrete/auxiliary_space.hpp"

using namespace gemina;

namespace {

struct Case {
    std::string label, star, mesh;    // `mesh`: geometry, periodic and boundaries
    std::string wave = "{name: cavity-mode, params: {modes: [1, 1, 1], polarization: [1, -2, 1]}}";
    std::string medium = "", forcings = "";
    bool closed = true; // the energy is kept

    [[nodiscard]] Case in(const std::string& m) const { Case c = *this; c.medium = m; return c; }
    [[nodiscard]] Case open() const { Case c = *this; c.closed = false; return c; }
    [[nodiscard]] Case driven(const std::string& f) const { Case c = *this; c.forcings = f; return c; }
};

std::ostream& operator<<(std::ostream& os, const Case& c) { return os << c.label; }

Config config(const Case& c, int n, const std::string& time)
{
    const std::string N = std::to_string(n);
    return Config::load_string("mesh: {dim: 3, cells: [" + N + ", " + N + ", " + N + "], stencil_width: 4, grid_mapping: straight-on-primal, " + c.mesh + "}\n" +
                               "model:\n  poisson_brackets: [{type: born-infeld}]\n  hamiltonian: {type: maxwell, hodge_star: " + c.star + c.medium + "}\n" +
                               (c.forcings.empty() ? "" : "  forcings: [" + c.forcings + "]\n") + "initial-conditions: " + c.wave + "\ntimestepping: {" + time + "}\n");
}

class MaxwellStages : public ::testing::TestWithParam<Case> {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

class MaxwellStageSolver : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

const std::string kPlaneWave = "{name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [1, -1, 1]}}";
const std::string kBetweenWalls = "{name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1]}}";
const std::string kMedium = ", epsilon: {shape: gaussian, center: [0.5, 0.5, 0.5], width: 0.2, amplitude: 9.0, background: 1.0}"
                            ", mu: {shape: sine, wavenumbers: [1, 0, 1], amplitude: 0.3, background: 1.5}";
const std::string kPulse = "{type: current, amplitude: 10.0, direction: [0, 0, 1], profile: {shape: gaussian, amplitude: 1.0, background: 0.0, width: 0.1}, "
                           "time: {shape: gaussian-pulse, center: 0.3, width: 0.1}}";
const std::string kWavy = "periodic: false, geometry: {type: wavy, amplitude: 0.04}";

} // namespace

TEST_P(MaxwellStages, AStepSolvesItsEquation)
{
    // implicit-midpoint at 8 times the explicit step: x1 - x0 = dt F(t + dt / 2, (x0 + x1) / 2), for every variable.
    const Case& c = GetParam();
    Simulation sim(PETSC_COMM_WORLD, config(c, 10, "method: implicit-midpoint, cfl: 8, num_steps: 1"));
    const State x0 = sim.state().copy();
    sim.run();
    const State& x1 = sim.state();
    const Real dt = sim.history().back().get("time");
    State mean = x0.copy(), f = x0.copy();
    mean.axpy(1, x1);
    mean.scale(0.5);
    sim.system().rhs(dt / 2, mean, f);
    State r = x1.copy();
    r.axpy(-1, x0);
    const Real size = r.norm2();
    r.axpy(-dt, f);
    EXPECT_LT(r.norm2(), 1e-9 * size);
    const StatsRow &a = sim.history().front(), &b = sim.history().back();
    EXPECT_GT(b.get("linear_iterations"), 0);
    EXPECT_NEAR(b.get("max_divB"), a.get("max_divB"), 1e-12);
    if (c.forcings.empty()) EXPECT_LT(b.get("charge_drift"), 1e-12);
    if (c.closed) EXPECT_NEAR(b.get("energy"), a.get("energy"), 1e-10 * a.get("energy"));
}

INSTANTIATE_TEST_SUITE_P(
    Every, MaxwellStages,
    ::testing::Values(
        Case{"diagonal_box", "{scheme: diagonal}", "periodic: false"}, Case{"collocation4_box", "{scheme: collocation}", "periodic: false"},
        Case{"collocation4_dual_box", "{scheme: collocation, sparse_side: dual}", "periodic: false"}.in(kMedium),
        Case{"mgd4_periodic", "{scheme: galerkin, order: 4}", "periodic: true", kPlaneWave},
        Case{"whitney_wavy", "{scheme: galerkin}", kWavy}.in(kMedium),
        Case{"averaged_wavy", "{scheme: metric-averaged}", kWavy}.in(kMedium),
        Case{"averaged_primal_wavy", "{scheme: metric-averaged, sparse_side: primal}", kWavy},
        Case{"full4_periodic", "{scheme: high-order, variant: full}", "periodic: true", kPlaneWave, ", epsilon: 2.0, mu: 0.5"},
        Case{"diagonal_open", "{scheme: diagonal}", "periodic: false, boundaries: {default: transmissive}", kPlaneWave}.open(),
        Case{"collocation4_open", "{scheme: collocation}", "periodic: [false, true, true], boundaries: {x-low: {type: inflow, moving: true}, x-high: transmissive}", kPlaneWave}.open(),
        Case{"averaged_dual_open", "{scheme: metric-averaged, sparse_side: dual}", "periodic: [false, true, false], boundaries: {x-low: {type: inflow, moving: true}, x-high: transmissive}", kBetweenWalls}.open(),
        Case{"whitney_driven", "{scheme: galerkin}", "periodic: false"}.driven(kPulse).open()),
    [](const auto& info) { return info.param.label; });

TEST_F(MaxwellStageSolver, IterationsDependNeitherOnTheGridNorOnTheStep)
{
    if (!auxiliary_space_available()) GTEST_SKIP() << "PETSc without hypre";
    const auto iterations = [](const std::string& star, int n, int cfl) {
        const Case c = Case{"", star, "periodic: false, geometry: {type: stretched, amplitude: 0.1}"}.in(kMedium);
        Simulation sim(PETSC_COMM_WORLD, config(c, n, "method: implicit-midpoint, cfl: " + std::to_string(cfl) + ", num_steps: 1"));
        sim.run();
        return sim.history().back().get("linear_iterations");
    };
    for (const std::string star : {"{scheme: diagonal}", "{scheme: collocation}", "{scheme: metric-averaged}"}) {
        const Real coarse = iterations(star, 10, 50), fine = iterations(star, 20, 50), large = iterations(star, 10, 1000);
        PetscPrintf(PETSC_COMM_WORLD, "  %-26s %g %g %g\n", star.c_str(), coarse, fine, large);
        EXPECT_LT(fine, 1.35 * coarse + 2) << star;
        EXPECT_LT(large, 1.35 * coarse + 2) << star;
        EXPECT_LT(fine, 50) << star;
    }
}

TEST_F(MaxwellStageSolver, ASkewPartKeepsTheSolveAndItsTranspose)
{
    // (M + Q + K) E = r with the matrix K of a Hall current: <y, A^-1 r> = <A^-T y, r>, for both unknowns (E, and D where the inverse star is sparse).
    for (const Case& c : {Case{"", "{scheme: collocation, order: 4}", "periodic: true", kPlaneWave}, Case{"", "{scheme: metric-averaged}", kWavy}}) {
        Simulation sim(PETSC_COMM_WORLD, config(c, 10, "method: rk4, dt: 0.01, num_steps: 1"));
        const auto& sys = dynamic_cast<const MetriplecticSystem&>(sim.system());
        const auto& H = dynamic_cast<const MaxwellHamiltonian&>(sys.hamiltonian());
        const DecContext& ctx = sys.variables().context();
        const ImplicitField::Maps maps(H);
        declib::OpPtr K = HallConductivity::read(Config::load_string("{hall: {value: 20.0, direction: [1, 2, -1]}}"), "hall", ctx, Unit::one())
                              .matrix(ctx, maps.edges, H.stars().electric);
        if (maps.keep) K = maps.keep * K * maps.keep;
        const auto waves = maps.curl_curl(H.face_star());
        const ImplicitField solve(H, H.edge_mass(), {0.01 * waves.op, 0.01 * waves.low, 0.1 * K}, "skew_");
        PetscRandom random;
        PetscRandomCreate(PETSC_COMM_WORLD, &random);
        PetscRandomSetSeed(random, 3);
        PetscRandomSeed(random);
        declib::Form r = maps.flux->zeros(), y = maps.edges->zeros(), E = y.copy(), x = r.copy();
        VecSetRandom(r.global_vec(), random);
        VecSetRandom(y.global_vec(), random);
        PetscRandomDestroy(&random);
        if (maps.keep) y = (*maps.keep)(y);
        // The skew part is twice the mass matrix: the eigenvalues lie on a segment of length 4 across the real axis, times those of the waves.
        EXPECT_LT(solve.solve(r, E).iterations, 150) << c.star;
        solve.apply_transpose(y, x);
        PetscScalar left = 0, right = 0, skew = 0;
        VecTDot(y.global_vec(), E.global_vec(), &left);
        VecTDot(x.global_vec(), r.global_vec(), &right);
        VecTDot(E.global_vec(), (*K)(E).global_vec(), &skew);
        EXPECT_NEAR(PetscRealPart(left / right), 1, 1e-8) << c.star;
        EXPECT_LT(std::abs(PetscRealPart(skew)), 1e-12 * E.norm2() * (*K)(E).norm2()) << c.star;
    }
}
