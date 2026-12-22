// The heat flow u_t = -L u of the hodge-laplacian model (step 9 of plans/advection-and-hodge-laplacian-models.md):
// box modes decay at their eigenvalues for every degree, orientation and boundary set, constant coefficients split
// the decay into exact and coexact parts, and the implicit methods reach their temporal orders against the
// semi-discrete exact decay of a discrete eigenvector.

#include <gtest/gtest.h>

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

#include "gemina/core/errors.hpp"
#include "hodge_case.hpp"

using namespace gemina;
using namespace gemina::test::hodge;

namespace {

// A number in full precision for a configuration (std::to_string keeps 6 decimals).
std::string num(Real x)
{
    std::ostringstream o;
    o << std::setprecision(17) << x;
    return o.str();
}

// The configuration of @p c started from eigenform number @p mode of the box, with no source.
std::string heat_config(Case c, int mode, const std::string& run)
{
    c.source = "none";
    std::string s = config(c, run);
    const std::string from = "params: {family: trig, boundary_data: inhomogeneous}";
    s.replace(s.find(from), from.size(), "params: {family: mode, mode: " + std::to_string(mode) + "}");
    return s;
}

// The number of the first eigenform of @p c's box with a nonzero eigenvalue, and that eigenvalue.
std::pair<int, Real> first_decaying_mode(const Case& c)
{
    const auto ctx = context(c);
    const auto modes = exact_modes(BoxDomain::of(*ctx), c.k, 12);
    for (std::size_t i = 0; i < modes.size(); ++i)
        if (modes[i].lambda > 0) return {static_cast<int>(i), modes[i].lambda};
    throw Error("no decaying mode");
}

// The weighted relative error of the final state against the exact decay, and the run's time.
struct HeatRun {
    Real error = 0, time = 0;
};

HeatRun heat(const Case& c, int mode, Real final_time, int steps, const std::string& method = "sdirk3")
{
    const std::string run = "timestepping: {method: " + method + ", dt: " + num(final_time / steps) +
                            ", final_time: " + num(final_time) + "}\noutput: {stats_every: 100000}";
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(heat_config(c, mode, run)));
    sim.run();
    const auto* model = dynamic_cast<const HodgeLaplacian*>(&sim.system());
    const std::string u = model->plan().hodge_dual ? "star_u" : "u";
    return {sim.history().back().get("error_weighted_" + u), sim.history().back().get("time")};
}

// Every degree and orientation of dimension @p n on the boundary sets @p sets: the mode decays at its eigenvalue
// to t = 1 / lambda, with second order in space (3/2 for the half-cell class, as for the source problems).
void expect_decay(int n, const std::vector<std::vector<Axis>>& sets, const std::vector<const char*>& orientations,
                  int cells)
{
    for (const auto& axes : sets)
        for (int k = 0; k <= n; ++k)
            for (const char* o : orientations) {
                Case c{n, k, o, "straight-on-primal", axes, "primal", "declib", cells};
                c.source = "none";
                SCOPED_TRACE(c.label());
                const auto [mode, lambda] = first_decaying_mode(c);
                const RateClass cls = classify(build(c).model->plan());
                const HeatRun coarse = heat(c, mode, 1 / lambda, 40);
                c.cells *= 2;
                const HeatRun fine = heat(c, mode, 1 / lambda, 40);
                EXPECT_NEAR(fine.time, 1 / lambda, 1e-12);
                EXPECT_LT(fine.error, 0.05);
                EXPECT_GT(rate(coarse.error, fine.error), cls.half_cells ? 1.4 : 1.8)
                    << coarse.error << " " << fine.error;
            }
}

} // namespace

TEST(HodgeHeat, ModesDecayAtTheirEigenvalues1D) { expect_decay(1, boundary_sets(1), {"straight", "twisted"}, 16); }

TEST(HodgeHeat, ModesDecayAtTheirEigenvalues2D) { expect_decay(2, boundary_sets(2), {"straight", "twisted"}, 16); }

// 3D: the per-face mix with a periodic axis, straight forms.
TEST(HodgeHeat, ModesDecayAtTheirEigenvalues3D) { expect_decay(3, {boundary_sets(3).back()}, {"straight"}, 8); }

// The exact solution of a mode at t = 0 is the projected initial state, and the error columns follow it.
TEST(HodgeHeat, TheExactSolutionStartsAtTheInitialState)
{
    const Case c{2, 1, "straight", "straight-on-primal", {EN, NE}};
    const auto [mode, lambda] = first_decaying_mode(c);
    Simulation sim(PETSC_COMM_WORLD,
                   Config::load_string(heat_config(c, mode, "timestepping: {method: sdirk2, dt: 0.001, num_steps: 2}")));
    sim.run();
    EXPECT_LT(sim.history().front().get("error_weighted_u"), 1e-12);
    EXPECT_GT(sim.history().back().get("error_weighted_u"), 0);
    EXPECT_GT(sim.history().back().get("u_norm"), 0);
    EXPECT_LT(sim.history().back().get("u_norm"), sim.history().front().get("u_norm"));
    (void)lambda;
}

// Constant coefficients decay the exact part of a mode at lambda w_k / w_{k-1} and the coexact part at
// lambda w_{k+1} / w_k. A 2D 1-form mode of the mixed box has both parts.
TEST(HodgeHeat, ConstantCoefficientsSplitTheDecay)
{
    for (const char* coefficients : {"{physics: electromagnetics, gauge: 7, permittivity: 2, permeability: 3}",
                                     "{physics: diffusion, gauge: 5, density: 2, conductivity: 3}"}) {
        Case c{2, 1, "straight", "straight-on-primal", {EN, NE}};
        c.coefficients = coefficients;
        SCOPED_TRACE(c.label());
        const auto [mode, lambda] = first_decaying_mode(c);
        const HeatRun coarse = heat(c, mode, 0.2 / lambda, 40);
        c.cells *= 2;
        const HeatRun fine = heat(c, mode, 0.2 / lambda, 40);
        EXPECT_LT(fine.error, 0.02);
        EXPECT_GT(rate(coarse.error, fine.error), 1.8) << coarse.error << " " << fine.error;
    }
    // Variable coefficients have no exact decay: no error columns.
    Case c{2, 0, "straight", "straight-on-primal", {EE, EE}};
    c.coefficients = "{physics: diffusion, conductivity: {shape: sine, background: 2, amplitude: 1}}";
    c.source = "none";
    Simulation sim(PETSC_COMM_WORLD,
                   Config::load_string(heat_config(c, 0, "timestepping: {method: sdirk2, dt: 0.001, num_steps: 2}")));
    sim.run();
    EXPECT_FALSE(sim.history().back().contains("error_weighted_u"));
}

// The temporal orders of the implicit methods, against the semi-discrete exact solution e^{-lambda_h t} v: on a
// uniform grid the projected box mode v is an eigenvector of the discrete operator (lambda_h its Rayleigh
// quotient), so the only error is the time integrator's. lambda_h t = 2 at the end, with steps far above the
// explicit stability limit.
TEST(HodgeHeat, ImplicitMethodsReachTheirOrders)
{
    struct Method {
        const char* name;
        int order;
    };
    for (const Case& c : {Case{2, 0, "straight", "straight-on-primal", {EE, EE}, "primal", "declib", 16},
                          Case{2, 1, "straight", "straight-on-primal", {EN, NE}, "primal", "declib", 16}}) {
        SCOPED_TRACE(c.label());
        const auto [mode, lambda] = first_decaying_mode(c);
        // The discrete eigenvalue: L v = lambda_h v, checked.
        Simulation probe(PETSC_COMM_WORLD, Config::load_string(heat_config(
                                               c, mode, "timestepping: {method: sdirk2, dt: 1, num_steps: 1}")));
        const State& v = probe.state();
        State Lv = v.copy();
        probe.system().rhs(0, v, Lv);
        PetscScalar vv, vLv;
        PetscCallAbort(PETSC_COMM_WORLD, VecDot(v.global_vec(), v.global_vec(), &vv));
        PetscCallAbort(PETSC_COMM_WORLD, VecDot(v.global_vec(), Lv.global_vec(), &vLv));
        const Real lambda_h = -PetscRealPart(vLv) / PetscRealPart(vv);
        State r = Lv.copy();
        r.axpy(lambda_h, v);
        EXPECT_LT(r.norm_max(), 1e-10 * lambda_h * v.norm_max());
        EXPECT_NEAR(lambda_h, lambda, 0.05 * lambda);
        const Real T = 2 / lambda_h;
        State exact = v.copy();
        exact.scale(std::exp(-lambda_h * T));

        for (const Method m : {Method{"implicit-midpoint", 2}, Method{"crank-nicolson", 2}, Method{"sdirk2", 2},
                               Method{"sdirk3", 3}}) {
            SCOPED_TRACE(m.name);
            std::vector<Real> errors;
            for (int steps : {8, 16, 32}) {
                const std::string run = "timestepping: {method: " + std::string(m.name) + ", dt: " +
                                        num(T / steps) + ", num_steps: " + std::to_string(steps) +
                                        "}\noutput: {stats_every: 100000}";
                Simulation sim(PETSC_COMM_WORLD, Config::load_string(heat_config(c, mode, run)));
                sim.run();
                // Another run, so other spaces: compare the values.
                State e = sim.state().copy();
                PetscCallAbort(PETSC_COMM_WORLD, VecAXPY(e.global_vec(), -1, exact.global_vec()));
                errors.push_back(e.norm_max() / exact.norm_max());
            }
            if (std::getenv("GEMINA_HODGE_VERBOSE"))
                PetscPrintf(PETSC_COMM_WORLD, "  %-60s %-18s errors %.2e %.2e %.2e rates %.2f %.2f\n", c.label().c_str(),
                            m.name, (double)errors[0], (double)errors[1], (double)errors[2],
                            (double)rate(errors[0], errors[1]), (double)rate(errors[1], errors[2]));
            EXPECT_GT(rate(errors[1], errors[2]), m.order - 0.2) << errors[0] << " " << errors[1] << " " << errors[2];
        }
    }
}

// Steps far above the explicit limit stay stable: the L-stable sdirk2 at lambda_max dt ~ 1e3 keeps the norm
// decreasing and damps the mode.
TEST(HodgeHeat, StiffStepsStayStable)
{
    const Case c{2, 1, "straight", "straight-on-primal", {EN, NE}, "primal", "declib", 32};
    const auto [mode, lambda] = first_decaying_mode(c);
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(heat_config(
                                         c, mode, "timestepping: {method: sdirk2, dt: 0.1, num_steps: 10}\n"
                                                  "output: {stats_every: 1}")));
    sim.run();
    const auto& h = sim.history();
    for (std::size_t i = 1; i < h.size(); ++i) EXPECT_LE(h[i].get("u_norm"), h[i - 1].get("u_norm") * (1 + 1e-12));
    const Real decay = std::exp(-lambda * 1.0);
    EXPECT_NEAR(h.back().get("u_norm") / h.front().get("u_norm"), decay, 0.25 * decay);
}
