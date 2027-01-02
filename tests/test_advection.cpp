// prescribed-advection on periodic grids: forms of every degree and bundle, the velocity registry, exact
// solutions by pullback. Ported from AdvectionModelDEC's test_solver (its periodic cases). CTest runs this
// file on 1, 2 and 4 ranks.
#include "advection_case.hpp"

#include "gemina/models/prescribed_advection.hpp"

using namespace gemina;
using namespace gemina::advection_test;

TEST_F(Advection, ConvergesIn1D)
{
    // Expected rates with dt ~ h and SSPRK3: upwind 1, centered 2, WENO5 3 (limited by the time error).
    const std::pair<const char*, Real> schemes[] = {{"upwind", 0.85}, {"centered", 1.85}, {"weno5", 2.7}};
    for (int k : {0, 1})
        for (const char* o : {"straight", "twisted"})
            for (const char* rep : {"flux", "vector"})
                for (const auto& [recon, want] : schemes) {
                    Case c;
                    c.degree = k;
                    c.orientation = o;
                    c.representation = rep;
                    c.reconstruction = recon;
                    EXPECT_GT(rate(c), want) << c.describe();
                }
}

TEST_F(Advection, ConvergesIn2D)
{
    for (const char* mapping : {"straight-on-primal", "twisted-on-primal"})
        for (int k : {0, 1, 2})
            for (const char* o : {"straight", "twisted"})
                for (const char* rep : {"flux", "vector"}) {
                    Case c;
                    c.dim = 2;
                    c.cells = 16;
                    c.mapping = mapping;
                    c.degree = k;
                    c.orientation = o;
                    c.representation = rep;
                    c.reconstruction = "centered";
                    EXPECT_GT(rate(c), 1.8) << c.describe();
                }
}

TEST_F(Advection, ConvergesIn3D)
{
    for (int k : {0, 1, 2, 3})
        for (const char* rep : {"flux", "vector"}) {
            Case c;
            c.dim = 3;
            c.cells = 8;
            c.degree = k;
            c.orientation = k % 2 ? "twisted" : "straight";
            c.representation = rep;
            c.reconstruction = "centered";
            EXPECT_GT(rate(c), 1.7) << c.describe();
        }
}

TEST_F(Advection, WenoReachesHighOrderIn2D)
{
    for (int k : {0, 1, 2}) {
        Case c;
        c.dim = 2;
        c.cells = 16;
        c.degree = k;
        c.orientation = k == 2 ? "twisted" : "straight";
        c.reconstruction = "weno5";
        c.cfl = 0.2;
        EXPECT_GT(rate(c), 2.6) << c.describe();
    }
}

TEST_F(Advection, CompressibleFlowReturnsAfterOnePeriod)
{
    // Every point comes back after P = 1 / sqrt(1 - eps^2), the only time the exact solution is known; scalars and
    // densities both converge, and the errors at the other times are NaN.
    for (int k : {0, 1}) {
        Case c;
        c.velocity = "{type: compressible, epsilon: 0.5}";
        c.degree = k;
        c.orientation = k ? "twisted" : "straight";
        c.reconstruction = "weno5";
        c.final_time = 1 / std::sqrt(1 - 0.25);
        EXPECT_GT(rate(c), 2.5) << c.describe();
        std::unique_ptr<Simulation> sim;
        (void)run(c, 32, sim);
        const auto& h = sim->history();
        ASSERT_GT(h.size(), 2u);
        EXPECT_EQ(h.front().get("error_l2_q"), 0.0);
        EXPECT_TRUE(std::isnan(h[1].get("error_l2_q")));
        EXPECT_TRUE(std::isnan(h[1].get("error_q")));
        EXPECT_TRUE(std::isfinite(h.back().get("error_l2_q")));
    }
}

TEST_F(Advection, DensitiesConserveMass)
{
    // d i_X alpha is exactly conservative for top-degree forms, in compressible and time-dependent flows alike.
    struct Flow {
        int dim;
        const char* velocity;
        const char* recon;
    };
    for (const Flow& f : {Flow{1, "{type: compressible}", "weno5"}, Flow{2, "{type: deformation}", "weno3"},
                          Flow{2, "{type: compressible}", "upwind"}, Flow{3, "{type: deformation}", "centered"}})
        for (const char* o : {"straight", "twisted"}) {
            Case c;
            c.dim = f.dim;
            c.cells = f.dim == 3 ? 8 : 16;
            c.velocity = f.velocity;
            c.degree = f.dim;
            c.orientation = o;
            c.profile = "{shape: gaussian}";
            c.reconstruction = f.recon;
            c.final_time = 0.1;
            std::unique_ptr<Simulation> sim;
            const StatsRow& last = run(c, c.cells, sim);
            const Real m0 = sim->history().front().get("mass_q");
            EXPECT_NEAR(last.get("mass_q"), m0, 1e-12 * std::abs(m0)) << c.describe() << " " << f.velocity;
        }
}

TEST_F(Advection, UpwindIsMonotoneAndCenteredIsNot)
{
    for (int k : {0, 1}) {
        Case c;
        c.cells = 64;
        c.degree = k;
        c.orientation = k ? "twisted" : "straight";
        c.profile = "{shape: step, low: [0.25], high: [0.75]}";
        c.reconstruction = "upwind";
        std::unique_ptr<Simulation> sim;
        const StatsRow& up = run(c, c.cells, sim);
        ASSERT_TRUE(up.contains("undershoot_q") && up.contains("overshoot_q"));
        EXPECT_LT(up.get("undershoot_q"), 1e-12);
        EXPECT_LT(up.get("overshoot_q"), 1e-12);
        c.reconstruction = "centered";
        std::unique_ptr<Simulation> sim2;
        EXPECT_GT(run(c, c.cells, sim2).get("overshoot_q"), 1e-2);
    }
}

TEST_F(Advection, IntermediateDegreesHaveNoBounds)
{
    Case c;
    c.dim = 2;
    c.cells = 8;
    c.degree = 1;
    c.final_time = 0.05;
    std::unique_ptr<Simulation> sim;
    const StatsRow& last = run(c, c.cells, sim);
    EXPECT_FALSE(last.contains("undershoot_q"));
    EXPECT_FALSE(last.contains("mass_q"));
    EXPECT_TRUE(last.contains("energy_q"));
}

TEST_F(Advection, StepsLandOnTheFinalTime)
{
    Case c;
    c.cells = 16;
    Config cfg = c.config(16);
    cfg.set("timestepping", "{method: ssprk3, dt: 0.03, final_time: 0.1}");
    Simulation sim(PETSC_COMM_WORLD, cfg);
    sim.run();
    EXPECT_EQ(sim.num_steps(), 4);
    EXPECT_DOUBLE_EQ(sim.dt(), 0.025);
    EXPECT_DOUBLE_EQ(sim.history().back().get("time"), 0.1);
}

TEST_F(Advection, SolidBodyRotationConverges)
{
    // One revolution of a Gaussian that stays well inside the box (the rotation is not periodic, so the solution
    // must vanish near the edges): a straight 0-form and a twisted 2-form, both velocity representations, every
    // reconstruction. The Gaussian spans 2 to 4 cells on these grids, so the rates are pre-asymptotic; the test
    // checks that the errors fall at roughly the rates seen there.
    const std::pair<const char*, Real> schemes[] = {{"upwind", 0.1}, {"centered", 0.75}, {"weno3", 0.65}, {"weno5", 2.0}};
    for (const auto& [k, o] : {std::pair{0, "straight"}, std::pair{2, "twisted"}})
        for (const char* rep : {"flux", "vector"})
            for (const auto& [recon, want] : schemes) {
                Case c;
                c.dim = 2;
                c.cells = 24;
                c.velocity = "{type: solid-body}";
                c.degree = k;
                c.orientation = o;
                c.representation = rep;
                c.profile = "{shape: gaussian, center: [0.5, 0.7], width: 0.08}";
                c.reconstruction = recon;
                c.final_time = 1;
                EXPECT_GT(rate(c), want) << c.describe();
            }
}

TEST_F(Advection, TrivialBundleComponentsMatchScalarRuns)
{
    // Each component of a trivial bundle is advected on its own: its error equals that of the scalar run with the
    // same initial data, and the fiber errors make up the total.
    const char* parts[] = {"{shape: sine, components: [1, 0.5]}",
                           "{shape: gaussian, width: 0.2, components: [-1, 2]}"};
    for (const char* recon : {"upwind", "weno5"}) {
        Case b;
        b.dim = 2;
        b.cells = 16;
        b.degree = 1;
        b.reconstruction = recon;
        b.bundle = "bundle: trivial, rank: 2";
        b.profile = std::string("{fiber: [") + parts[0] + ", " + parts[1] + "]}";
        std::unique_ptr<Simulation> sim;
        const StatsRow& rb = run(b, b.cells, sim);
        ASSERT_TRUE(rb.contains("error_l2_q_0") && rb.contains("error_l2_q_1"));
        Real sum2 = 0;
        for (int i = 0; i < 2; ++i) {
            Case s = b;
            s.bundle.clear();
            s.profile = parts[i];
            std::unique_ptr<Simulation> ss;
            const Real e = run(s, s.cells, ss).get("error_l2_q");
            EXPECT_NEAR(rb.get("error_l2_q_" + std::to_string(i)), e, 1e-12 * (1 + e)) << recon;
            sum2 += e * e;
        }
        EXPECT_NEAR(rb.get("error_l2_q"), std::sqrt(sum2), 1e-12);
    }
}

TEST_F(Advection, VectorAndCovectorFormsConvergeInAVortex)
{
    // A Gaussian in the smooth (non-affine) part of a vortex, so the velocity-gradient term matters; these grids are too
    // coarse for more than second order with WENO5.
    for (const char* bundle : {"tangent", "cotangent"})
        for (int k : {0, 1}) {
            Case c;
            c.dim = 2;
            c.cells = 24;
            c.velocity = "{type: vortex, inner_radius: 0.1}";
            c.degree = k;
            c.bundle = std::string("bundle: ") + bundle;
            c.profile = "{fiber: [{shape: gaussian, center: [0.5, 0.7], width: 0.12},"
                        " {shape: gaussian, center: [0.52, 0.7], width: 0.11}]}";
            c.reconstruction = "weno5";
            c.method = "ssprk104";
            c.cfl = 0.2;
            c.final_time = 0.25;
            EXPECT_GT(rate(c), 1.8) << c.describe();
        }
}

TEST_F(Advection, VectorAndCovectorFormsFollowTheOrderOfTheVelocity)
{
    // The fiber term has the order of the velocity's interpolation, 4 by default: WENO7-Z is limited by nothing else here.
    // So it is on a wavy mesh, by a flux as by a vector, and with the fiber term that is the adjoint of the transport.
    Case c;
    c.dim = 2;
    c.cells = 48;
    c.velocity = "{type: vortex, inner_radius: 0.1}";
    c.profile = "{fiber: [{shape: gaussian, center: [0.5, 0.7], width: 0.12}, {shape: gaussian, center: [0.52, 0.7], width: 0.11}]}";
    c.reconstruction = "weno7-z";
    c.mesh_extra = ", stencil_width: 4";
    c.method = "ssprk104";
    c.cfl = 0.8;
    for (const auto& [bundle, k, rep] : {std::tuple{"tangent", 0, "flux"}, {"cotangent", 1, "flux"}, {"tangent", 0, "vector"}}) {
        c.bundle = std::string("bundle: ") + bundle, c.degree = k, c.representation = rep;
        EXPECT_GT(rate(c), 4) << c.describe();
    }
    c.transport_extra = ", velocity_order: 2";
    EXPECT_LT(rate(c), 3) << c.describe();
    c.transport_extra.clear();
    c.degree = 2, c.orientation = "twisted", c.bundle = "bundle: cotangent";
    c.transport_extra = ", fiber_term: adjoint";
    EXPECT_GT(rate(c), 4) << c.describe() << " adjoint";
    c.mesh_extra += ", geometry: {type: wavy, amplitude: 0.05}";
    EXPECT_GT(rate(c), 3.7) << c.describe() << " adjoint, wavy";
    c.transport_extra.clear();
    for (const auto& [bundle, k, rep] : {std::tuple{"tangent", 0, "flux"}, {"cotangent", 1, "flux"}, {"cotangent", 1, "vector"}}) {
        c.bundle = std::string("bundle: ") + bundle, c.degree = k, c.orientation = "straight", c.representation = rep;
        EXPECT_GT(rate(c), 3.7) << c.describe() << " wavy";
    }
}

TEST_F(Advection, SmoothUpwindSwitchesKeepTheOrder)
{
    // A translation with a smooth switch: the blend of two fifth-order reconstructions, so WENO5 keeps its order.
    for (const char* sw : {"sign", "tanh", "algebraic"}) {
        Case c;
        c.reconstruction = "weno5";
        c.transport_extra = std::string(", upwind_switch: ") + sw + (std::string(sw) == "sign" ? "" : ", switch_width: 0.2");
        c.method = "ssprk104";
        c.cfl = 0.2;
        EXPECT_GT(rate(c), 4.3) << sw;
    }
}

TEST_F(Advection, TimeDependentVelocityIsRediscretized)
{
    // The deformation flow reverses at t = T/2 and returns every point at T: the run's tendency follows the
    // velocity at each stage time, so the error at T converges, and the model is not autonomous.
    Case c;
    c.dim = 2;
    c.cells = 16;
    c.velocity = "{type: deformation, period: 0.5}";
    c.profile = "{shape: gaussian, center: [0.5, 0.6], width: 0.15}";
    c.reconstruction = "weno5";
    c.method = "ssprk104";
    c.cfl = 0.3;
    c.final_time = 0.5;
    EXPECT_GT(rate(c), 1.8) << c.describe();
    Simulation sim(PETSC_COMM_WORLD, c.config(8));
    const auto* model = dynamic_cast<const PrescribedAdvection*>(&sim.system());
    ASSERT_NE(model, nullptr);
    EXPECT_FALSE(model->autonomous());
}

TEST_F(Advection, SeparableVelocityIsAFactorTimesItsStart)
{
    // The deformation field is cos(pi t / T) times its value at t = 0, so the run integrates it over the cells
    // once. At another time it is that multiple, also after the time has gone through T/2, where it is zero.
    Case c;
    c.dim = 3;
    c.velocity = "{type: deformation, period: 1.5}";
    c.reconstruction = "weno5";
    Simulation sim(PETSC_COMM_WORLD, c.config(8));
    const auto& model = dynamic_cast<const PrescribedAdvection&>(sim.system());
    const declib::Form start = model.velocity_form().copy();
    State f = sim.state().copy();
    PetscReal size = 0;
    PetscCallAbort(PETSC_COMM_WORLD, VecNorm(start.global_vec(), NORM_INFINITY, &size));
    ASSERT_GT(size, 0);
    for (const Real t : {0.3, 0.75, 1.1}) {
        model.rhs(t, sim.state(), f); // takes the velocity at t
        declib::Form d = model.velocity_form().copy();
        PetscCallAbort(PETSC_COMM_WORLD, VecAXPY(d.global_vec(), -std::cos(M_PI * t / 1.5), start.global_vec()));
        PetscReal off = 0;
        PetscCallAbort(PETSC_COMM_WORLD, VecNorm(d.global_vec(), NORM_INFINITY, &off));
        EXPECT_LT(off, 1e-14 * size) << "t = " << t;
    }
}

TEST_F(Advection, SeparableVelocityScalesBeyondWallsToo)
{
    // Between walls the values beyond them and their closure are linear in the field, so the same factor scales them. The
    // transport is linear in a velocity whose signs stay, so the tendency of the same form is that multiple too (without
    // the values beyond the walls it would not be).
    Case c;
    c.dim = 2;
    c.velocity = "{type: deformation, period: 1.5}";
    c.reconstruction = "weno5";
    c.mesh_extra = ", stencil_width: 4";
    c.profile = "{shape: gaussian, center: [0.3, 0.2], width: 0.2}";
    for (const char* walls : {"{default: slip-wall}", "{default: {type: inflow, state: {name: form-fields, params: {q: {shape: constant, value: 0}}}}}"})
        for (const auto& [k, o, rep] : {std::tuple{0, "straight", "vector"}, {2, "twisted", "flux"}, {2, "straight", "vector"}}) {
            c.boundaries = walls, c.degree = k, c.orientation = o, c.representation = rep;
            Simulation sim(PETSC_COMM_WORLD, c.config(16));
            const auto& model = dynamic_cast<const PrescribedAdvection&>(sim.system());
            State f0 = sim.state().copy(), f = sim.state().copy();
            model.rhs(0.0, sim.state(), f0);
            const declib::Form start = model.velocity_form().copy();
            ASSERT_TRUE(start.has_exterior_values()) << c.describe();
            PetscReal size = 0;
            PetscCallAbort(PETSC_COMM_WORLD, VecNorm(f0[0].global_vec(), NORM_INFINITY, &size));
            ASSERT_GT(size, 0);
            for (const Real t : {0.3, 0.6}) {
                model.rhs(t, sim.state(), f);
                PetscCallAbort(PETSC_COMM_WORLD, VecAXPY(f[0].global_vec(), -std::cos(M_PI * t / 1.5), f0[0].global_vec()));
                PetscReal off = 0;
                PetscCallAbort(PETSC_COMM_WORLD, VecNorm(f[0].global_vec(), NORM_INFINITY, &off));
                EXPECT_LT(off, 1e-12 * size) << c.describe() << " " << walls << " t = " << t;
            }
        }
}

TEST_F(Advection, TendencyIsOneExpressionGraph)
{
    // The tendency of two variables is one composed operator with an argument and an output each; its Jacobian
    // is the linearization, block diagonal, and agrees with finite differences of rhs().
    Case c;
    c.dim = 2;
    c.cells = 8;
    c.reconstruction = "weno5";
    Config cfg = c.config(8);
    cfg.set("model.variables.tracers", "[{name: q, degree: 0}, {name: p, degree: 1, bundle: cotangent}]");
    cfg.set("initial-conditions.params",
            "{q: {shape: gaussian, width: 0.2}, p: {fiber: [{shape: sine}, {shape: gaussian, width: 0.2}]}}");
    Simulation sim(PETSC_COMM_WORLD, cfg);
    const auto& model = dynamic_cast<const PrescribedAdvection&>(sim.system());
    EXPECT_EQ(model.tendency().num_arguments(), 2);
    EXPECT_EQ(model.tendency().num_outputs(), 2);
    const State& x = sim.state();
    auto J = model.linearization(0, x);
    State v = x.copy(), Jv = x.copy(), f0 = x.copy(), f1 = x.copy(), xp = x.copy();
    v.scale(0.5);
    J->apply(v, Jv);
    const Real h = 1e-6;
    xp.axpy(h, v);
    model.rhs(0, x, f0);
    model.rhs(0, xp, f1);
    f1.axpy(-1, f0);
    f1.scale(1 / h);
    f1.axpy(-1, Jv);
    EXPECT_LT(f1.norm2(), 1e-4 * (1 + Jv.norm2()));
}
