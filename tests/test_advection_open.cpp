// prescribed-advection on open grids (inflow data from mesh.boundaries), the skew form with SAT and strong
// inflow, density-weighted velocities and the adjoint fiber term. Ported from AdvectionModelDEC's test_solver
// (its open-box, density and adjoint-fiber cases) and test_time (the skew form and the advected density).
// CTest runs this file on 1, 2 and 4 ranks.
#include "advection_case.hpp"

#include <algorithm>
#include <limits>

#include "gemina/models/prescribed_advection.hpp"
#include "gemina/time/integrator.hpp"

using namespace gemina;
using namespace gemina::advection_test;

namespace {

/// Every face an inflow face whose data are the exact solution at the stage time.
const char* const exact_inflow = "{default: {type: inflow, moving: true}}";
/// Every face an inflow face with zero data.
const char* const zero_inflow =
    "{default: {type: inflow, state: {name: form-fields, params: {q: {shape: constant, value: 0}}}}}";

/// AdvectionModelDEC's step for SSPRK(10,4) in a rotation or vortex: CFL 0.2 times the SSP coefficient 6, with its
/// speed max |X|, which is ours (sum_a |X^a|) over sqrt 2.
constexpr Real ssprk104_step = 0.2 * 6 * 1.4142135623730951;

/// A run on an open box with the form hosted on the primal complex (@p dual: on the dual complex).
Case open_box(int dim, int cells, int degree, const std::string& orientation, bool dual = false)
{
    Case c;
    c.dim = dim;
    c.cells = cells;
    c.degree = degree;
    c.orientation = orientation;
    c.boundaries = exact_inflow;
    c.mesh_extra = ", stencil_width: 4"; // WENO5 reads 3 cells, and the exterior values of d alpha one more
    c.mapping = (orientation == "twisted") != dual ? "twisted-on-primal" : "straight-on-primal";
    return c;
}

std::unique_ptr<Simulation> simulate(const Case& c, int n)
{
    auto sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, c.config(n));
    sim->run();
    return sim;
}

const PrescribedAdvection& model(const Simulation& sim)
{
    return dynamic_cast<const PrescribedAdvection&>(sim.system());
}

class AdvectionOpen : public Advection {};

} // namespace

TEST_F(AdvectionOpen, TranslationConvergesOnAnOpenBox)
{
    // The sine profile enters through the inflow faces with the exact solution as data and leaves through the
    // outflow faces: the periodic rates hold.
    const std::pair<const char*, Real> schemes[] = {{"upwind", 0.85}, {"centered", 1.85}, {"weno3", 2.5}, {"weno5", 4.3}};
    for (int k : {0, 1})
        for (const char* o : {"straight", "twisted"})
            for (const auto& [recon, want] : schemes) {
                Case c = open_box(1, 32, k, o);
                c.reconstruction = recon;
                // Small steps for the rate in space: SSPRK3 has third order in time.
                if (c.reconstruction == "weno5") c.cfl = 0.1;
                EXPECT_GT(rate(c), want) << c.describe();
            }
    for (int k : {0, 1, 2})
        for (const char* o : {"straight", "twisted"})
            for (const char* rep : {"flux", "vector"}) {
                Case c = open_box(2, 16, k, o);
                c.velocity = "{type: uniform, value: [1.0, -0.6]}";
                c.representation = rep;
                c.reconstruction = "centered";
                EXPECT_GT(rate(c), 1.85) << c.describe();
            }
}

TEST_F(AdvectionOpen, SmoothFormsCrossOpenMappedGrids)
{
    // The data beyond a face are the exact solution at the image of the reference point: the orders of the box hold on a
    // wavy grid, whose walls are bent, and on a quarter annulus.
    const std::tuple<const char*, const char*> grids[] = {
        {"{type: wavy, amplitude: 0.05, shape: transverse}", "[0.4, 0.45]"},
        {"{type: annulus, radii: [0.5, 1.5], center: [0, 0], angles: [0, 90]}", "[0.7, 0.7]"}};
    for (const auto& [grid, center] : grids)
        for (const auto& [k, o, rep] : {std::tuple{0, "straight", "vector"}, {1, "straight", "vector"}, {2, "twisted", "flux"}}) {
            Case c = open_box(2, 24, k, o);
            c.mesh_extra = std::string(", stencil_width: 5, geometry: ") + grid;
            c.velocity = "{type: uniform, value: [0.8, 0.5]}";
            c.representation = rep;
            c.reconstruction = "weno5";
            c.method = "ssprk104";
            c.cfl = 0.8;
            c.profile = std::string("{shape: gaussian, width: 0.2, center: ") + center + (k == 1 ? ", components: [1.0, 0.7]}" : "}");
            EXPECT_GT(rate(c), 3) << c.describe() << " " << grid;
        }
}

TEST_F(AdvectionOpen, RoughOpenGridsAreStable)
{
    // Vertices moved by up to a quarter of a cell: no order for k > 0, but nothing grows at the walls either.
    for (const auto& [k, o, rep] : {std::tuple{0, "twisted", "flux"}, {0, "straight", "vector"}, {1, "straight", "flux"}, {2, "twisted", "vector"}}) {
        Case c = open_box(2, 32, k, o);
        c.mesh_extra = ", stencil_width: 5, geometry: {type: rough, amplitude: 0.25}";
        c.velocity = "{type: uniform, value: [0.8, 0.5]}";
        c.representation = rep;
        c.reconstruction = "weno5";
        c.profile = std::string("{shape: gaussian, width: 0.2, center: [0.4, 0.45]") + (k == 1 ? ", components: [1.0, 0.7]}" : "}");
        EXPECT_LT(l2_error(c, 32), 0.15) << c.describe();
    }
}

TEST_F(AdvectionOpen, ZeroInflowEmptiesAnOpenBox)
{
    // A density leaves through the outflow face and nothing comes in; upwind stays monotone, so the box ends
    // up empty to rounding. A transmissive face takes no data, so it gives the same run as zero inflow data.
    for (bool dual : {false, true})
        for (const char* o : {"straight", "twisted"})
            for (const char* recon : {"upwind", "weno5"}) {
                Case c = open_box(1, 64, 1, o, dual);
                c.boundaries = zero_inflow;
                c.reconstruction = recon;
                c.profile = recon == std::string("upwind") && !dual
                                ? "{shape: step, low: [0.3], high: [0.6], inside: 1, outside: 0}"
                                : "{shape: gaussian}";
                c.final_time = 1.5;
                const auto sim = simulate(c, c.cells);
                const auto& h = sim->history();
                EXPECT_GT(h.front().get("mass_q"), 0.05) << c.describe();
                EXPECT_LT(std::abs(h.back().get("mass_q")), 1e-6 * h.front().get("mass_q")) << c.describe();
                if (recon == std::string("upwind") && !dual) {
                    EXPECT_LT(h.back().get("undershoot_q"), 1e-12) << c.describe();
                    EXPECT_LT(h.back().get("overshoot_q"), 1e-12) << c.describe();
                }
                EXPECT_FALSE(h.back().contains("error_l2_q")) << "zero inflow data are not the exact solution";
                c.boundaries = "{default: transmissive}";
                const auto out = simulate(c, c.cells);
                for (const char* key : {"mass_q", "norm2_q"})
                    EXPECT_NEAR(out->history().back().get(key), h.back().get(key), 1e-14) << c.describe();
            }
}

TEST_F(AdvectionOpen, SolidBodyRotationConvergesOnAnOpenBox)
{
    // One revolution of a Gaussian whose tails cross the box boundary. With inflow data the jump of the
    // rotation field across a periodic boundary is gone, and WENO5 beats its periodic error.
    for (const char* rep : {"flux", "vector"}) {
        Case c = open_box(2, 24, 2, "twisted");
        c.velocity = "{type: solid-body}";
        c.representation = rep;
        c.profile = "{shape: gaussian, center: [0.5, 0.9], width: 0.08}";
        c.final_time = 1;
        c.cfl = 0.4 * std::sqrt(2.0); // AdvectionModelDEC's step: its speed is max |X| = 2 pi / sqrt 2, ours 2 pi
        // Centered is still far from its asymptotic rate at 24 cells (0.56 from 24 to 48 here; AdvectionModelDEC
        // measured 0.73 there for a Gaussian that also wrapped around the bounded axis): measured from 48 cells.
        for (const auto& [recon, want, cells] : {std::tuple{"centered", 0.6, 48}, std::tuple{"weno5", 2.0, 24}}) {
            c.reconstruction = recon;
            c.cells = cells;
            EXPECT_GT(rate(c), want) << c.describe();
        }
        c.cells = 24;
        Case p = c;
        p.boundaries.clear();
        EXPECT_LT(l2_error(c, 48), l2_error(p, 48)) << c.describe();
    }
}

TEST_F(AdvectionOpen, NothingCrossesSlipWalls)
{
    // Where the scheme interpolates the normal velocity at a wall it must still be zero there: densities keep their
    // total and closed 1-forms stay closed, on boxes and on mapped meshes, in both layouts of the grid. With values of
    // the velocity on both sides of the wall alone, d of the 1-form grew to 0.02 and the total changed by up to 0.5 %.
    struct Variant {
        int degree;
        const char *orientation, *mapping, *representation, *mesh, *transport;
    };
    const char* const box = "";
    const char* const wavy = ", geometry: {type: wavy, amplitude: 0.05}";
    const char* const rough = ", geometry: {type: rough, amplitude: 0.25}";
    for (const Variant& v : std::initializer_list<Variant>{
             {1, "twisted", "twisted-on-primal", "vector", box, ", velocity_order: 2"},
             {1, "twisted", "twisted-on-primal", "vector", box, ""},
             {1, "straight", "straight-on-primal", "flux", box, ", velocity_order: 6"},
             {1, "straight", "straight-on-primal", "flux", rough, ""},
             {1, "straight", "straight-on-primal", "flux", wavy, ""},
             {1, "twisted", "twisted-on-primal", "vector", rough, ""},
             {2, "twisted", "twisted-on-primal", "vector", box, ""},
             {2, "twisted", "twisted-on-primal", "vector", wavy, ", geometric_carrier: true"},
             {2, "twisted", "straight-on-primal", "flux", box, ""},     // cells cut by the walls
             {2, "twisted", "straight-on-primal", "vector", wavy, ""}}) {
        Case c = open_box(2, 16, v.degree, v.orientation);
        c.boundaries = "{default: slip-wall}";
        c.mapping = v.mapping;
        c.representation = v.representation;
        c.velocity = "{type: deformation, period: 1.0}";
        c.reconstruction = "weno5";
        c.transport_extra = v.transport;
        c.mesh_extra = std::string(", stencil_width: 5") + v.mesh;
        c.profile = v.degree == 1 ? "{potential: {shape: gaussian, center: [0.1, 0.1], width: 0.15}}"
                                  : "{shape: gaussian, center: [0.1, 0.1], width: 0.15}";
        c.final_time = 0.1;
        std::unique_ptr<Simulation> sim;
        const StatsRow& last = run(c, 16, sim);
        const std::string what = c.describe() + v.mesh + v.transport;
        if (v.degree == 1) EXPECT_LT(last.get("linf_d_q"), 1e-12) << what;
        else EXPECT_LT(std::abs(last.get("mass_q") - sim->history().front().get("mass_q")), 1e-14) << what;
    }
}

TEST_F(AdvectionOpen, NothingCrossesSlipWallsBesideAnOpenFace)
{
    // The density lies at a slip wall, far from the open face: its total stays, in cells cut by the walls too, which
    // the data of the open face once opened everywhere.
    for (const char* mapping : {"straight-on-primal", "twisted-on-primal"})
        for (const char* representation : {"flux", "vector"})
            for (const char* transport : {"", ", density_bounds: {lower: 0}"}) {
                if (*transport && std::string(representation) == "vector") continue; // bounds in cut cells need a flux
                Case c = open_box(2, 16, 2, "twisted");
                c.boundaries = "{default: slip-wall, x-low: {type: inflow, state: {name: form-fields, params: {q: {shape: constant, value: 0}}}}}";
                c.mapping = mapping;
                c.representation = representation;
                c.velocity = "{type: deformation, period: 1.0}";
                c.reconstruction = "weno5";
                c.transport_extra = transport;
                c.profile = "{shape: gaussian, center: [0.8, 0.1], width: 0.08}";
                c.final_time = 0.1;
                std::unique_ptr<Simulation> sim;
                const StatsRow& last = run(c, 16, sim);
                EXPECT_LT(std::abs(last.get("mass_q") - sim->history().front().get("mass_q")), 1e-12)
                    << c.describe() << transport;
            }
}

TEST_F(AdvectionOpen, VectorAndCovectorFormsRotateOnAnOpenBox)
{
    // The velocity gradient of a rotation jumps across a periodic boundary, but not on an open box: the
    // fiber term uses one-sided stencils at the boundary and is exact for the affine rotation field.
    for (const auto& [bundle, k] : {std::pair{"bundle: tangent", 0}, std::pair{"bundle: cotangent", 1}}) {
        Case c = open_box(2, 24, k, "straight");
        c.bundle = bundle;
        c.velocity = "{type: solid-body}";
        c.profile = "{fiber: [{shape: gaussian, center: [0.5, 0.75], width: 0.1}, "
                    "{shape: gaussian, center: [0.52, 0.75], width: 0.09}]}";
        c.reconstruction = "weno5";
        c.method = "ssprk104";
        c.cfl = ssprk104_step;
        EXPECT_GT(rate(c), 2.5) << c.describe();
    }
}

TEST_F(AdvectionOpen, DualHostedFormsTranslateAcrossAnOpenBox)
{
    // Dual-hosted forms have cells cut in half by the boundary, closed by boundary fluxes. The truncation
    // error there is first order relative to the values of k-forms, k >= 1, in one strip of cells: centered
    // keeps second order, WENO5 drops to about 2 for k >= 1 (1.90 from 16 to 32 cells and 2.15 from 32 to
    // 64 for this profile, so it is measured from 32) and keeps its order on 0-forms, which have no cut cells.
    for (int k : {0, 1, 2})
        for (const char* o : {"straight", "twisted"})
            for (const char* recon : {"centered", "weno5"}) {
                Case c = open_box(2, recon == std::string("weno5") && k > 0 ? 32 : 16, k, o, true);
                c.velocity = "{type: uniform, value: [1.0, -0.6]}";
                c.reconstruction = recon;
                const Real want = recon == std::string("centered") ? 1.8 : k == 0 ? 4.0 : 2.1;
                EXPECT_GT(rate(c), want) << c.describe();
            }
}

TEST_F(AdvectionOpen, StageDataKeepTheOrderInTime)
{
    // Steps in proportion to the cells: the data that a stage of the method itself would reach keep its order,
    // those at the time of the stage lower it to 2.
    struct Method {
        const char* name;
        Real cfl, order;
    };
    for (const auto& m : {Method{"ssprk3", 0.8, 2.8}, Method{"rk4", 1.0, 3.9}, Method{"ssprk104", 1.7, 4.4}, Method{"sdirk3", 0.8, 2.85}}) {
        Case c = open_box(1, 32, 0, "straight", true);
        c.reconstruction = "weno5";
        c.method = m.name;
        c.cfl = m.cfl;
        c.final_time = 1;
        PetscPrintf(PETSC_COMM_WORLD, "  %s\n", m.name);
        EXPECT_GT(rate(c), m.order) << m.name;
        const Real consistent = l2_error(c, 64);
        c.transport_extra = ", stage_data: exact";
        EXPECT_GT(l2_error(c, 64), (std::string(m.name) == "sdirk3" ? 1.2 : 5.0) * consistent) << m.name;
    }
    Case c = open_box(1, 32, 0, "straight", true);
    c.transport_extra = ", stage_data: none";
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c.config(32)), ConfigError);
}

TEST_F(AdvectionOpen, BoundsHoldWithMovingData)
{
    // A bound takes the data at the times of the stages, which stay in the range of the solution.
    Case c = open_box(1, 32, 1, "twisted");
    c.reconstruction = "weno5";
    c.transport_extra = ", density_bounds: {rule: local}";
    c.profile = "{shape: step, low: [0.25], high: [0.75], inside: 2, outside: 1}";
    c.final_time = 1;
    std::unique_ptr<Simulation> sim;
    const StatsRow& last = run(c, 32, sim);
    EXPECT_LT(last.get("undershoot_q"), 1e-12);
    EXPECT_LT(last.get("overshoot_q"), 1e-12);
}

TEST_F(AdvectionOpen, SegmentsTakeTheirOwnState)
{
    // Only the x-low face lets anything in, with the constant state 2 of its segment (not moving); the
    // box starts empty and upwind fills it with 2 behind the front, without overshoot.
    Case c;
    c.dim = 2;
    c.degree = 2;
    c.orientation = "twisted";
    c.velocity = "{type: uniform, value: [1.0, 0.0]}";
    c.boundaries = "{x-low: {type: inflow, state: {name: form-fields, params: {q: {shape: constant, value: 2}}}}, "
                   "x-high: transmissive}";
    c.profile = "{shape: constant, value: 0}";
    c.final_time = 5; // the smeared front is about 8 of its widths past the outflow face
    const auto sim = simulate(c, 16);
    const auto& last = sim->history().back();
    const Real h2 = 1.0 / (16 * 16);
    EXPECT_NEAR(last.get("min_q"), 2 * h2, 1e-10 * h2);
    EXPECT_NEAR(last.get("max_q"), 2 * h2, 1e-10 * h2);
    EXPECT_NEAR(last.get("mass_q"), 2.0, 1e-10);
}

TEST_F(AdvectionOpen, InflowEntersTheTendencyAffinely)
{
    // With inflow data the tendency is affine in the state: f(x + v) - f(x) is the linearization applied to v.
    for (const char* recon : {"upwind", "centered"}) {
        Case c = open_box(2, 16, 1, "straight");
        c.velocity = "{type: uniform, value: [1.0, -0.6]}";
        c.reconstruction = recon;
        Simulation sim(PETSC_COMM_WORLD, c.config(16));
        const auto& m = model(sim);
        const State& x = sim.state();
        State v = x.copy(), xv = x.copy(), f0 = x.copy(), f1 = x.copy(), Jv = x.copy();
        v.component(0).fill(0);
        {
            declib::Form r = v.component(0).space().from_function(
                [](std::span<const Real> p, std::span<Scalar> out) {
                    for (std::size_t i = 0; i < out.size(); ++i) out[i] = std::cos(3 * p[0] + i) * std::sin(2 * p[1]);
                },
                declib::FieldKind::OneForm);
            v[0].axpy(1, r);
        }
        xv[0].axpy(1, v[0]);
        m.rhs(0.0, x, f0);
        m.rhs(0.0, xv, f1);
        m.linearization(0.0, x)->apply(v, Jv);
        f1[0].axpy(-1, f0[0]).axpy(-1, Jv[0]);
        EXPECT_LT(f1[0].norm_max(), 1e-12 * std::max(Real(1), Jv[0].norm_max())) << recon;
        // The data matter: without the inflow the tendency of the initial state differs.
        EXPECT_GT(f0[0].norm_max(), 0) << recon;
    }
}

TEST_F(AdvectionOpen, AdjointFiberTermConvergesInAVortexAndOnAnOpenBox)
{
    // A covector-valued density in the smooth part of a vortex (periodic) and rotating through an open box,
    // with the fiber term from the velocity gradient and from the adjoint of the transport term: both
    // converge at second order. On the open box the adjoint term reads the inflow data and the velocity
    // beyond the boundary.
    for (bool open : {false, true})
        for (const char* fiber : {"gradient", "adjoint"}) {
            Case c = open ? open_box(2, 24, 2, "twisted") : Case{};
            c.dim = 2;
            c.cells = 24;
            c.degree = 2;
            c.orientation = "twisted";
            c.bundle = "bundle: cotangent";
            c.velocity = open ? "{type: solid-body}" : "{type: vortex, inner_radius: 0.1}";
            c.representation = "vector";
            const std::string y = open ? "0.75" : "0.7";
            c.profile = "{fiber: [{shape: gaussian, center: [0.5, " + y + "], width: 0.12}, "
                        "{shape: gaussian, center: [0.52, " + y + "], width: 0.11}]}";
            c.reconstruction = "weno5";
            c.transport_extra = std::string(", fiber_term: ") + fiber;
            c.method = "ssprk104";
            c.cfl = ssprk104_step;
            EXPECT_GT(rate(c), 1.8) << c.describe() << " " << fiber << (open ? " open" : " periodic");
        }
}

TEST_F(AdvectionOpen, DensityWeightedVelocitiesConverge)
{
    // X = F / rho_bar approximates u at second order, so every scheme converges at second order with a
    // varying density; also on an open box.
    for (const char* recon : {"centered", "weno5"})
        for (bool open : {false, true}) {
            Case c = open ? open_box(2, 24, 0, "straight") : Case{};
            c.dim = 2;
            c.cells = 24;
            c.velocity_extra = ", density: {shape: sine, background: 2}";
            c.reconstruction = recon;
            EXPECT_GT(rate(c), 1.8) << recon << (open ? " open" : " periodic");
        }
}

TEST_F(AdvectionOpen, FourthOrderFaceDensitiesConverge)
{
    // With density_order: 4 and fourth-order velocity interpolation, F / rho_bar no longer caps WENO5 at
    // second order. On an open box the form is on the primal complex (a twisted 0-form).
    for (bool open : {false, true}) {
        Case c = open ? open_box(2, 16, 0, "twisted") : Case{};
        c.dim = 2;
        c.cells = 16;
        c.mapping = "twisted-on-primal";
        c.velocity_extra = ", density: {shape: sine, background: 2}";
        c.reconstruction = "weno5";
        c.transport_extra = ", velocity_order: 4, density_order: 4";
        c.method = "ssprk104";
        c.cfl = 0.2;
        EXPECT_GT(rate(c), 3.4) << (open ? "open" : "periodic");
    }
}

TEST_F(AdvectionOpen, AdvectedDensitiesConverge)
{
    // velocity.density: advected transports the density by F / rho_bar(rho), with F from the exact density,
    // explicitly and with implicit midpoint (Newton on a nonlinear stage), on a periodic and an open box. On
    // the open box the fourth-order case is third order (3.14 from 16 to 32 cells, 3.04 from 32 to 64): the
    // WENO5 closure at the outflow faces is third order. AdvectionModelDEC measured 3.42 and 3.32 for its
    // profile 2 + sin(2 pi (x + y)).
    struct Row {
        const char* recon;
        int order;
        const char* method;
        bool open;
        Real min_rate;
    };
    const Row rows[] = {{"centered", 2, "ssprk104", false, 1.8}, {"weno5", 2, "ssprk104", true, 1.8},
                        {"weno5", 4, "ssprk104", false, 3.4},    {"weno5", 4, "ssprk104", true, 2.9},
                        {"centered", 2, "implicit-midpoint", false, 1.8}};
    for (const auto& k : rows) {
        Case c = k.open ? open_box(2, 16, 2, "twisted") : Case{};
        c.dim = 2;
        c.cells = 16;
        c.degree = 2;
        c.orientation = "twisted";
        c.profile = "{shape: sine, background: 2}";
        c.velocity_extra = ", density: advected";
        c.reconstruction = k.recon;
        c.transport_extra = ", density_order: " + std::to_string(k.order) + (k.order == 4 ? ", velocity_order: 4" : "");
        c.method = k.method;
        c.cfl = 0.2;
        EXPECT_GT(rate(c), k.min_rate) << k.recon << " " << k.order << " " << k.method << (k.open ? " open" : "");
    }
}

TEST_F(AdvectionOpen, AdvectedDensityUsesNewtonWithTheExactJacobian)
{
    // An advected density with the centered scheme has an exact Jacobian, so the implicit stages run Newton's
    // method with the assembled Jacobian; upwind has only an approximate one and runs Jacobian-free
    // Newton-Krylov. Both take a few iterations per stage and conserve mass. The fourth-order face density
    // keeps the centered stage nonlinear.
    for (const char* recon : {"centered", "upwind"}) {
        Case c;
        c.dim = 2;
        c.degree = 2;
        c.orientation = "twisted";
        c.profile = "{shape: sine, background: 2}";
        c.velocity_extra = ", density: advected";
        c.reconstruction = recon;
        c.transport_extra = ", density_order: 4";
        c.method = "implicit-midpoint";
        c.cfl = 2;
        const auto sim = simulate(c, 16);
        const auto& m = model(*sim);
        EXPECT_FALSE(m.linear()) << recon;
        EXPECT_FALSE(m.autonomous()) << recon;
        EXPECT_EQ(m.linearization_quality() == LinearizationQuality::Exact, std::string(recon) == "centered") << recon;
        const auto& h = sim->history();
        Real iterations = 0;
        for (const auto& row : h) iterations += row.contains("nonlinear_iterations") ? row.get("nonlinear_iterations") : 0;
        const Real per_step = iterations / static_cast<Real>(sim->num_steps());
        PetscPrintf(PETSC_COMM_WORLD, "  advected density %-8s implicit midpoint: %.2f Newton iterations per step\n",
                    recon, per_step);
        EXPECT_GT(iterations, 0) << recon;
        EXPECT_LE(per_step, 5.0) << recon;
        EXPECT_NEAR(h.back().get("mass_q"), h.front().get("mass_q"), 1e-8 * std::abs(h.front().get("mass_q"))) << recon;
    }
}

TEST_F(AdvectionOpen, SkewFormWithMidpointConservesEnergy)
{
    // A solid-body rotation (a Killing field, so the skew form is consistent for every degree) at CFL 2, for
    // each degree and orientation and both representations: implicit midpoint keeps the energy to the solver
    // tolerance; the Cartan form with SDIRK2 (L-stable) loses energy.
    Real worst = 0;
    for (int k = 0; k <= 2; ++k)
        for (const char* o : {"straight", "twisted"})
            for (const char* rep : {"flux", "vector"}) {
                Case c;
                c.dim = 2;
                c.degree = k;
                c.orientation = o;
                c.representation = rep;
                c.velocity = "{type: solid-body}";
                c.profile = "{shape: gaussian, center: [0.5, 0.7], width: 0.1}";
                c.reconstruction = "centered";
                c.transport_extra = ", lie_form: skew";
                c.method = "implicit-midpoint";
                c.cfl = 2 * std::sqrt(2.0); // AdvectionModelDEC's CFL 2 (its speed is max |X|, ours sum_a |X^a|)
                const auto r = simulate(c, 16);
                const auto& h = r->history();
                const Real drift = std::abs(h.back().get("energy_q") - h.front().get("energy_q")) / h.front().get("energy_q");
                EXPECT_LT(drift, 1e-12) << c.describe();
                worst = std::max(worst, drift);
                c.transport_extra = ", velocity_order: 2"; // that of the skew form
                c.method = "sdirk2";
                const auto d = simulate(c, 16);
                EXPECT_LT(d->history().back().get("energy_q"), h.back().get("energy_q") * (1 - 1e-6)) << c.describe();
            }
    PetscPrintf(PETSC_COMM_WORLD, "  largest relative energy change, skew + midpoint: %.1e\n", worst);
}

TEST_F(AdvectionOpen, SkewFormConverges)
{
    // The skew form is a consistent discretization: second order in space with midpoint at fixed CFL.
    Case c;
    c.dim = 2;
    c.cells = 16;
    c.degree = 1;
    c.reconstruction = "centered";
    c.transport_extra = ", lie_form: skew";
    c.method = "implicit-midpoint";
    c.cfl = 0.5;
    EXPECT_GT(rate(c), 1.8);
}

namespace {

/// A scalar 0-form on an open 2D box with the skew form and exact inflow data.
Case open_skew(const char* field, const char* inflow)
{
    Case c = open_box(2, 16, 0, "straight");
    c.velocity = std::string(field) == "solid-body" ? "{type: solid-body}" : "{type: uniform, value: [1.0, -0.6]}";
    c.reconstruction = "centered";
    c.transport_extra = std::string(", lie_form: skew, inflow: ") + inflow;
    c.method = "implicit-midpoint";
    c.cfl = 0.5;
    return c;
}

} // namespace

TEST_F(AdvectionOpen, SkewFormOnAnOpenBoxChangesEnergyByTheBoundaryTerms)
{
    // With SAT inflow and implicit midpoint, the energy change of each step is dt times the boundary terms at
    // the midpoint, to round-off.
    for (const char* field : {"uniform", "solid-body"}) {
        Case c = open_skew(field, "sat");
        c.method = "implicit-midpoint";
        Simulation sim(PETSC_COMM_WORLD, c.config(16));
        const auto& m = model(sim);
        auto midpoint = IntegratorRegistry::instance().create("implicit-midpoint", "timestepping.method",
                                                              Config::load_string("{rtol: 1e-12, atol: 1e-13}"));
        State u = sim.state().copy();
        const Real dt = 1.0 / 64;
        const FormMeasures measures(sim.state()[0].space_ptr());
        auto energy = [&](const State& x) { return measures.energy(x[0]); };
        Real worst = 0;
        for (int n = 0; n < 8; ++n) {
            const Real e0 = energy(u);
            State mid = u.copy();
            midpoint->step(m, u, n * dt, dt);
            const Real e1 = energy(u);
            mid[0].axpy(1, u[0]).scale(0.5);
            const auto rate_ = m.boundary_flux(0, (n + 0.5) * dt, mid);
            ASSERT_TRUE(rate_.has_value());
            worst = std::max(worst, std::abs((e1 - e0) / dt - *rate_) / (e0 / dt));
            EXPECT_GT(std::abs(*rate_), 1e-6 * e0) << field; // the boundary terms are not negligible here
        }
        PetscPrintf(PETSC_COMM_WORLD, "  skew SAT on an open box, %s: energy balance %.1e\n", field, worst);
        EXPECT_LT(worst, 1e-11) << field;
    }
}

TEST_F(AdvectionOpen, SkewFormConvergesOnAnOpenBox)
{
    // Second order for translation and rotation, SAT and strong inflow; strong inflow keeps the inflow vertices
    // equal to the data.
    for (const char* field : {"uniform", "solid-body"})
        for (const char* inflow : {"sat", "strong"}) {
            const Case c = open_skew(field, inflow);
            EXPECT_GT(rate(c), 1.8) << field << " " << inflow;
            const auto sim = simulate(c, 16);
            EXPECT_TRUE(sim->history().back().contains("boundary_flux_q")) << field << " " << inflow;
            EXPECT_EQ(model(*sim).constrained(), std::string(inflow) == "strong");
        }
    Case c = open_skew("uniform", "strong");
    c.method = "ssprk3";
    const auto sim = simulate(c, 16);
    State exact = sim->state().copy();
    ASSERT_TRUE(sim->system().exact_state(sim->initial_condition(), sim->time(), exact));
    exact[0].axpy(-1, sim->state()[0]);
    VecPointwiseMult(exact[0].global_vec(), exact[0].global_vec(), model(*sim).skew(0)->inflow_cells().global_vec());
    EXPECT_LT(exact[0].norm_max(), 1e-12);
}

TEST_F(AdvectionOpen, ImplicitMethodsFollowATimeDependentVelocity)
{
    // The deformation field changes with t, so every stage takes a new linearization: Crank-Nicolson and
    // SDIRK3 keep their orders in time (against a fine RK4 run of the same semi-discretization).
    Case c;
    c.dim = 2;
    c.velocity = "{type: deformation}";
    c.profile = "{shape: gaussian, center: [0.5, 0.5], width: 0.15}";
    for (const auto& [method, order] : {std::pair{"crank-nicolson", 2}, std::pair{"sdirk3", 3}}) {
        auto run_with = [&](const std::string& m, int steps) {
            Case k = c;
            k.method = m;
            Config cfg = k.config(16);
            cfg.set("timestepping.cfl", "null");
            cfg.set("timestepping.dt", exact(0.25 / steps));
            if (m != "rk4") cfg.set("timestepping." + m, "{rtol: 1e-13, atol: 1e-15}");
            auto sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, cfg);
            sim->run();
            return sim;
        };
        const auto ref = run_with("rk4", 32 * 16);
        auto err = [&](int steps) {
            const auto s = run_with(method, steps);
            State d = s->state().copy(); // the two runs have their own grids: compare the vectors
            VecAXPY(d[0].global_vec(), -1, ref->state()[0].global_vec());
            return d[0].norm_max();
        };
        const Real r = std::log2(err(16) / err(32));
        PetscPrintf(PETSC_COMM_WORLD, "  time order %-16s deformation %.2f\n", method, r);
        EXPECT_NEAR(r, order, 0.3) << method;
    }
}

TEST_F(AdvectionOpen, ImplicitStepsBeyondTheExplicitLimit)
{
    // CFL 4 with WENO5 in 1D: SSPRK3 blows up, SDIRK3 stays bounded and accurate.
    Case c;
    c.reconstruction = "weno5";
    c.cfl = 4;
    c.final_time = 1;
    c.method = "sdirk3";
    const auto sim = simulate(c, 64);
    EXPECT_LT(sim->history().back().get("error_l2_q"), 0.1);
    c.method = "ssprk3";
    const auto e = simulate(c, 64);
    EXPECT_FALSE(e->history().back().get("error_l2_q") < 1); // NaN or large
}

TEST_F(AdvectionOpen, ImplicitWenoConvergesOnNonsmoothData)
{
    // A cosine bell at CFL 3 (AdvectionModelDEC's) with WENO5 and SDIRK3: Jacobian-free Newton-Krylov (the
    // default) and the Picard iteration with the frozen-reconstruction Jacobian (`jacobian: picard`) reach the
    // same solution, the Picard iteration in more iterations, and mass is kept.
    Case c;
    c.dim = 2;
    c.cells = 24;
    c.degree = 2;
    c.orientation = "twisted";
    c.velocity = "{type: solid-body}";
    c.profile = "{shape: cosine-bell, center: [0.5, 0.7], radius: 0.15}";
    c.reconstruction = "weno5";
    c.method = "sdirk3";
    c.cfl = 3 * std::sqrt(2.0);
    c.final_time = 0.1;
    const auto jfnk = simulate(c, c.cells);
    Config picard_config = c.config(c.cells);
    picard_config.set("timestepping.sdirk3", "{jacobian: picard}");
    Simulation picard(PETSC_COMM_WORLD, picard_config);
    picard.run();
    const auto& a = jfnk->history().back();
    const auto& b = picard.history().back();
    EXPECT_NEAR(a.get("error_l2_q"), b.get("error_l2_q"), 1e-8);
    PetscPrintf(PETSC_COMM_WORLD, "  sdirk3 WENO5 at CFL 3: %g Newton-Krylov and %g Picard iterations\n",
                a.get("nonlinear_iterations"), b.get("nonlinear_iterations"));
    EXPECT_GT(b.get("nonlinear_iterations"), a.get("nonlinear_iterations"));
    EXPECT_NEAR(a.get("mass_q"), jfnk->history().front().get("mass_q"), 1e-10 * std::abs(a.get("mass_q")));
}

TEST_F(AdvectionOpen, MistakesAreConfigErrors)
{
    auto refuses = [](const Case& c, const std::string& what) {
        try {
            Simulation sim(PETSC_COMM_WORLD, c.config(c.cells));
            ADD_FAILURE() << "accepted: " << what;
        } catch (const ConfigError& e) {
            PetscPrintf(PETSC_COMM_WORLD, "  %s: %s\n", what.c_str(), e.what());
        }
    };
    Case skew;
    skew.dim = 2;
    skew.cells = 16;
    skew.reconstruction = "centered";
    skew.transport_extra = ", lie_form: skew";
    {
        Case c = skew;
        c.reconstruction = "weno5";
        refuses(c, "skew form with WENO5");
        c = skew;
        c.velocity = "{type: deformation}";
        refuses(c, "skew form with an unsteady velocity");
        c = skew;
        c.velocity = "{type: compressible}";
        refuses(c, "skew form with a compressible velocity");
        c = skew;
        c.velocity_extra = ", density: {shape: sine, background: 2}";
        refuses(c, "skew form with a density");
        c = open_skew("uniform", "sat");
        c.degree = 1;
        refuses(c, "skew form on an open box with a 1-form");
        c = open_skew("uniform", "sat");
        c.mapping = "twisted-on-primal";
        refuses(c, "skew form on an open box with a dual-hosted 0-form");
    }
    Case c;
    c.dim = 2;
    c.cells = 16;
    c.transport_extra = ", inflow: sat";
    refuses(c, "inflow without the skew form");
    c.transport_extra = ", fiber_term: adjoint";
    refuses(c, "adjoint fiber term on a scalar 0-form");
    c.transport_extra = ", lie_form: strang";
    refuses(c, "unknown lie_form");
    c.transport_extra = ", density_order: 4";
    refuses(c, "density_order without a density");
    c.transport_extra = ", density_order: 3";
    c.velocity_extra = ", density: {shape: sine, background: 2}";
    refuses(c, "density_order 3");
    c.transport_extra.clear();
    c.velocity_extra = ", density: advected";
    refuses(c, "advected density on a 0-form");
    c = open_box(2, 16, 2, "twisted");
    c.velocity = "{type: deformation}";
    refuses(c, "moving inflow with a flow known only at some times");
    c = open_box(2, 16, 2, "twisted");
    c.boundaries = "{x-low: {type: inflow, moving: true}, x-high: transmissive}";
    refuses(c, "slip walls crossed by the uniform velocity (1, 0.5)");
    c.velocity = "{type: uniform, value: [1.0, 0.0]}";
    EXPECT_NO_THROW(Simulation(PETSC_COMM_WORLD, c.config(c.cells))) << "slip walls along the flow";
    c = open_box(1, 32, 0, "straight");
    c.reconstruction = "weno5";
    c.mesh_extra.clear();
    refuses(c, "WENO5 on a 0-form with inflow data in a halo of 3 cells");
}
