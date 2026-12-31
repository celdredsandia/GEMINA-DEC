// The Lie-Poisson bracket and the (moist) thermal shallow water equations.
// CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "bracket_graph.hpp"
#include "gemina/brackets/lie_poisson.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/models/prescribed_advection.hpp"
#include "gemina/core/config.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

const char* kDoubleVortex = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [5.0e6, 5.0e6], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}, coriolis: 6.147e-5}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: double-vortex, params: {f: 6.147e-5}}
timestepping: {method: ssprk3, cfl: 0.4, num_steps: 2}
)";

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

class ShallowWater : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

namespace {

const char* kUnitBox = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: lie-poisson, coriolis: 5.0}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: density-wave}
timestepping: {method: ssprk3, cfl: 0.4, num_steps: 2}
)";

const char* kMoist = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [5.0e6, 5.0e6], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: weno3}, coriolis: 6.147e-5}]
  hamiltonian: {type: moist-thermal-shallow-water, latent_energy: 3.677e4}
  entropy: {type: moist-shallow-water}
  metric_brackets: [{type: phase-change, condensation: {tau: 0.0}}]
  forcings: [{type: rain-formation, rate: 2.5e-6}]
initial-conditions: {name: double-vortex, params: {f: 6.147e-5, zeta: -0.02}}
timestepping:
  method: split
  split:
    scheme: lie
    groups:
      - {terms: [model], method: ssprk3, subcycles: 2}
      - {terms: [rain-formation], method: euler}
      - {terms: [phase-change], method: saturation-adjustment}
  dt: 400.0
  num_steps: 6
)";

void randomize(declib::MultiForm& f, unsigned seed)
{
    PetscRandom r;
    PetscRandomCreate(PETSC_COMM_WORLD, &r);
    PetscRandomSetSeed(r, seed);
    PetscRandomSeed(r);
    PetscRandomSetInterval(r, -1.0, 1.0);
    VecSetRandom(f.global_vec(), r);
    PetscRandomDestroy(&r);
}

/// A random state with positive densities: m in [-1, 1], every density in [1, 3] per cell.
State random_state(const MetriplecticSystem& sys, unsigned seed)
{
    const auto& vars = sys.variables();
    State x = vars.make_state();
    randomize(x, seed);
    for (std::size_t i = 0; i < vars.size(); ++i)
        if (vars[i].name != "m") VecShift(x[i].global_vec(), 2.0);
    return x;
}

Real pairing(const declib::Form& a, const declib::Form& b)
{
    return PetscRealPart((*declib::TopologicalPairing::create(a.space_ptr()))(a, b));
}

std::string sci(Real v)
{
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.3e", v);
    return buf;
}

const LiePoissonBracket& lie_poisson(const MetriplecticSystem& sys)
{
    return dynamic_cast<const LiePoissonBracket&>(*sys.poisson_brackets().at(0));
}

/// The bracket blocks of every transport scheme and momentum option.
std::vector<std::string> bracket_variants()
{
    std::vector<std::string> v;
    for (const char* rec : {"centered", "upwind", "weno3", "weno5"})
        for (const char* adv : {"adjoint-fiber", "velocity-gradient"})
            v.push_back(std::string("[{type: lie-poisson, coriolis: 5.0, transport: {reconstruction: ") + rec +
                        "}, momentum_advection: " + adv + "}]");
    // Bound-preserving limiters, with S carried by h as a mixing ratio.
    for (const char* vo : {"2", "4"})
        v.push_back(std::string("[{type: lie-poisson, coriolis: 5.0, transport: {reconstruction: weno5, velocity_order: ") +
                    vo + ", bound: positive, ratio_bounds: relaxed}, mixing_ratios: {S: {carrier: h, lower: 0.0}}}]");
    v.push_back("[{type: lie-poisson, coriolis: 5.0, transport: {reconstruction: mp5}}]");
    v.push_back("[{type: lie-poisson, coriolis: 5.0, transport: {reconstruction: weno5-z, ratio_bounds: smooth-extrema, "
                "ratio_neighbourhood: star}, mixing_ratios: {S: {carrier: h}}}]");
    // Smooth upwind switches, without and with a mixing ratio.
    v.push_back("[{type: lie-poisson, coriolis: 5.0, transport: {reconstruction: weno3, upwind_switch: tanh, switch_width: 0.1}}]");
    v.push_back("[{type: lie-poisson, coriolis: 5.0, transport: {reconstruction: weno5, upwind_switch: algebraic, "
                "switch_width: 0.1, bound: positive}, mixing_ratios: {S: {carrier: h}}}]");
    return v;
}

} // namespace

// ---------------------------------------------------------------- the bracket

TEST_F(ShallowWater, BracketIsSkewAndConservesEnergyForEveryScheme)
{
    for (const auto& brackets : bracket_variants()) {
        for (bool moist : {false, true}) {
            Config c = Config::load_string(kUnitBox);
            c.set("model.poisson_brackets", brackets);
            if (moist) {
                c.set("model.hamiltonian.type", "moist-thermal-shallow-water");
                c.set("model.variables", "{tracers: [{name: q}]}");
                c.set("initial-conditions",
                      "{name: density-wave, params: {tracers: {Qv: {shape: constant, value: 1}, Qc: {shape: constant, "
                      "value: 0}, Qr: {shape: constant, value: 0}, q: {shape: gaussian}}}}");
            }
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = random_state(sys, 3);
            Gradient a = vars.make_gradient(), b = vars.make_gradient();
            randomize(a, 1);
            randomize(b, 2);
            const Real ab = sys.poisson_bilinear(x, a, b), ba = sys.poisson_bilinear(x, b, a);
            const Real aa = sys.poisson_bilinear(x, a, a);
            const Real scale = std::abs(ab) + 1;
            EXPECT_LT(std::abs(ab + ba), 1e-12 * scale) << brackets << " moist " << moist;
            EXPECT_LT(std::abs(aa), 1e-12 * scale) << brackets << " moist " << moist;
            State xdot = vars.make_state();
            Gradient g = vars.make_gradient();
            sys.rhs(0, x, xdot);
            sys.energy_gradient(x, g);
            EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-12 * (xdot.norm2() * g.norm2() + 1)) << brackets;
        }
    }
}

TEST_F(ShallowWater, DiamondTermsArePairingAdjointsOfTheTransport)
{
    for (const auto& brackets : bracket_variants()) {
        Config c = Config::load_string(kUnitBox);
        c.set("model.poisson_brackets", brackets);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const auto& br = lie_poisson(sys);
        const State x = random_state(sys, 7);
        Gradient g = vars.make_gradient();
        sys.energy_gradient(x, g);
        br.prepare(x, g);
        Gradient X = vars.make_gradient(), B = vars.make_gradient();
        randomize(X, 8);
        randomize(B, 9);
        for (const char* name : {"h", "S"}) {
            const std::size_t i = vars.index(name);
            declib::Form t = vars.space(name)->zeros(), d = vars.space("m")->zeros();
            br.transport(i, X[0], t);
            br.diamond(i, B[i], d);
            const Real lhs = pairing(d, X[0]), rhs = pairing(t, B[i]);
            EXPECT_LT(std::abs(lhs - rhs), 1e-12 * (std::abs(lhs) + 1)) << brackets << " " << name;
        }
    }
}

TEST_F(ShallowWater, AtTheVelocityTheBracketAppliesDecLibLieDerivatives)
{
    // With w = u = dH/dm the bracket's transport is DecLib++'s L_u a, and with the
    // adjoint fiber its momentum advection is L_u m with LieFiber::Adjoint. On a
    // bounded mesh the bracket closes the boundary faces: the transport is
    // L_u a - d Q i_u a, Q the projection onto the boundary faces, and the
    // momentum term is built from that closed transport K_c = d P K the same way,
    // K_c - K_c^+.
    for (bool periodic : {true, false})
        for (const char* rec : {"centered", "upwind", "weno3, upwind_switch: sign", "weno3, upwind_switch: tanh, switch_width: 0.1"}) {
            Config c = Config::load_string(kUnitBox);
            c.set("mesh.periodic", periodic ? "true" : "false");
            c.set("model.poisson_brackets", std::string("[{type: lie-poisson, transport: {reconstruction: ") + rec + "}, wall_cells: compatible}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const auto& br = lie_poisson(sys);
            const State x = random_state(sys, 11);
            Gradient g = vars.make_gradient();
            sys.energy_gradient(x, g);
            br.prepare(x, g);
            const auto scheme = make_transport_scheme(Config::load_string(std::string("{reconstruction: ") + rec + "}"));
            std::vector<declib::BoundaryRegion> regions;
            if (!periodic)
                for (int a = 0; a < 2; ++a)
                    for (auto side : {declib::Side::Low, declib::Side::High})
                        regions.push_back(declib::BoundaryRegion::face(a, side));
            // d Q i_u a, the flux through the boundary faces, for a form a.
            auto boundary_flux = [&](const declib::Form& a, declib::Form& out, declib::OpPtr* K = nullptr,
                                     declib::OpPtr* dQ = nullptr) {
                const auto ik = declib::InteriorProduct::create(g[0].space_ptr(), a.space_ptr(), scheme);
                const auto& F = ik->range();
                const declib::OpPtr d = F->type().bundle.is_trivial()
                                            ? declib::OpPtr(declib::ExteriorDerivative::create(F))
                                            : declib::OpPtr(declib::CovariantExteriorDerivative::create(F));
                const auto k = ik->held_jacobian_left(g[0], a);
                const auto q = declib::identity(F) - declib::boundary_projection(F, regions);
                (d * q * k)->apply(g[0], out);
                if (K) *K = k;
                if (dQ) *dQ = d * q;
            };
            for (const char* name : {"h", "S"}) {
                const std::size_t i = vars.index(name);
                declib::Form t = vars.space(name)->zeros(), ref = vars.space(name)->zeros();
                br.transport(i, g[0], t);
                declib::LieDerivative::create(g[0], vars.space(name), scheme)->apply(x[i], ref);
                if (!periodic) {
                    declib::Form b = vars.space(name)->zeros();
                    boundary_flux(x[i], b);
                    ref.axpy(-1, b);
                }
                const Real nref = ref.norm2();
                ref.axpy(-1, t);
                EXPECT_LT(ref.norm2(), 1e-12 * nref) << rec << " " << name << " periodic " << periodic;
            }
            // Only the momentum block: zero B_h and B_S.
            Gradient w = g.copy();
            w[vars.index("h")].fill(0);
            w[vars.index("S")].fill(0);
            State xdot = vars.make_state();
            gemina::test::apply_poisson(br, vars, x, g, w, xdot);
            auto L = declib::LieDerivative::create(g[0], vars.space("m"), scheme,
                                                   declib::LieOptions{.fiber = declib::LieFiber::Adjoint});
            declib::Form ref = vars.space("m")->zeros();
            L->apply(x[0], ref);
            if (!periodic) {
                // L_u m = K u - K^+ u; the closed version replaces K by K - d Q K.
                declib::Form b = vars.space("m")->zeros(), bt = vars.space("m")->zeros();
                declib::OpPtr K, dQ;
                boundary_flux(x[0], b, &K, &dQ);
                (dQ * K)->pairing_adjoint()->apply(g[0], bt);
                ref.axpy(-1, b).axpy(1, bt);
            }
            ref.scale(-1);
            const Real nref = ref.norm2();
            ref.axpy(-1, xdot[0]);
            EXPECT_LT(ref.norm2(), 1e-12 * nref) << rec << " periodic " << periodic;
        }
}

TEST_F(ShallowWater, SmoothUpwindSwitchKeepsTheForceContinuousAcrossAFlow)
{
    // A flow along x with a velocity across it of either sign, 1e-13 of the speed. The pressure force across the flow
    // takes the depth at the faces along it from the upwind side: it jumps with the sign and stays with a smooth switch.
    for (const char* rec : {"weno3", "weno5"})
        for (const bool smooth : {false, true}) {
            Config c = Config::load_string(kUnitBox);
            c.set("model.poisson_brackets", std::string("[{type: lie-poisson, transport: {reconstruction: ") + rec +
                                                (smooth ? "" : ", upwind_switch: sign") + "}}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto rate = [&](Real across) {
                State x = random_state(sys, 13);
                // m = h u with the depth h = 1 per unit area; the buoyancy stays random.
                x[sys.variables().index("h")] =
                    sys.variables().space("h")->from_function([](std::span<const Real>, std::span<Scalar> v) { v[0] = 1; });
                x[0] = sys.variables().space("m")->from_function([across](std::span<const Real> p, std::span<Scalar> v) {
                    v[0] = 1 + 0.5 * std::sin(17 * p[0]) * std::cos(31 * p[1]);
                    v[1] = across;
                });
                State xdot = sys.variables().make_state();
                sys.rhs(0, x, xdot);
                return xdot;
            };
            const State up = rate(1e-13), down = rate(-1e-13);
            declib::Form d = up[0].copy();
            VecAXPY(d.global_vec(), -1, down[0].global_vec());
            const Real change = d.norm2() / up[0].norm2();
            if (smooth) EXPECT_LT(change, 1e-10) << rec;
            else EXPECT_GT(change, 1e-3) << rec;
        }
}

TEST_F(ShallowWater, DefaultSwitchHasTheWidthOfTheInitialState)
{
    // The default is the smooth switch with 5% of the largest initial speed as its width, and at rest 0.2% of the largest
    // wave speed: the same tendency as with that width given.
    for (const bool rest : {false, true}) {
        const auto rate = [&](const std::string& extra, Real* speeds) {
            Config c = Config::load_string(kUnitBox);
            c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: weno5" + extra + "}}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            State x = random_state(sys, 17), xdot = sys.variables().make_state();
            if (rest) x[0].fill(0);
            Gradient g = sys.variables().make_gradient();
            sys.energy_gradient(x, g);
            const auto& ctx = sim.context();
            const PetscScalar *u, *S, *v;
            PetscInt n;
            VecGetLocalSize(x[1].global_vec(), &n);
            VecGetArrayRead(g[0].global_vec(), &u);
            VecGetArrayRead(x[sys.variables().index("S")].global_vec(), &S);
            VecGetArrayRead(ctx.cell_volumes().global_vec(), &v);
            speeds[0] = speeds[1] = 0;
            for (PetscInt i = 0; i < n; ++i) {
                speeds[0] = std::max(speeds[0], std::hypot(PetscRealPart(u[2 * i]), PetscRealPart(u[2 * i + 1])));
                speeds[1] = std::max(speeds[1], std::sqrt(PetscRealPart(S[i]) / PetscRealPart(v[i])));
            }
            VecRestoreArrayRead(g[0].global_vec(), &u);
            VecRestoreArrayRead(x[sys.variables().index("S")].global_vec(), &S);
            VecRestoreArrayRead(ctx.cell_volumes().global_vec(), &v);
            MPI_Allreduce(MPI_IN_PLACE, speeds, 2, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
            const_cast<LiePoissonBracket&>(lie_poisson(sys)).initialized(x);
            // The tendency of another state, so that the width is not measured from the state it is applied to.
            State y = random_state(sys, 18);
            sys.rhs(0, y, xdot);
            return std::pair{xdot[0].copy(), xdot[1].copy()};
        };
        Real speeds[2], again[2];
        const auto measured = rate("", speeds);
        const Real width = std::max(0.05 * speeds[0], 0.002 * speeds[1]);
        char text[64];
        std::snprintf(text, sizeof text, "%.17g", width);
        const auto given = rate(std::string(", upwind_switch: algebraic, switch_width: ") + text, again);
        const auto sharp = rate(", upwind_switch: sign", again);
        const auto distance = [](const declib::Form& a, const declib::Form& b) {
            declib::Form d = a.copy();
            VecAXPY(d.global_vec(), -1, b.global_vec());
            return d.norm2() / b.norm2();
        };
        EXPECT_LT(distance(measured.first, given.first), 1e-12) << rest;
        EXPECT_LT(distance(measured.second, given.second), 1e-12) << rest;
        EXPECT_GT(distance(measured.first, sharp.first), 1e-6) << rest;
    }
}

TEST_F(ShallowWater, SmoothUpwindSwitchKeepsMixingRatios)
{
    // The transport has the face values of the scheme, so that S = s0 h stays so and S / h keeps its bounds. With the
    // derivative of the switch in it, neither holds.
    Config c = Config::load_string(kUnitBox);
    c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: weno5, upwind_switch: tanh, "
                                    "switch_width: 0.5}, mixing_ratios: {S: {carrier: h}}}]");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const std::size_t ih = vars.index("h"), iS = vars.index("S");
    State x = random_state(sys, 5), xdot = vars.make_state();
    x[iS].fill(0).axpy(7.0, x[ih]);
    sys.rhs(0, x, xdot);
    const Real scale = 7.0 * xdot[ih].norm2();
    xdot[iS].axpy(-7.0, xdot[ih]);
    EXPECT_LT(xdot[iS].norm2(), 1e-12 * scale);

    // Buoyancies 1 and 2 in stripes, one Euler step at a small Courant number.
    x = random_state(sys, 6);
    PetscScalar *h, *S;
    PetscInt n;
    VecGetLocalSize(x[ih].global_vec(), &n);
    VecGetArray(x[ih].global_vec(), &h);
    VecGetArray(x[iS].global_vec(), &S);
    for (PetscInt i = 0; i < n; ++i) S[i] = (i / 3 % 2 ? 2.0 : 1.0) * h[i];
    VecRestoreArray(x[iS].global_vec(), &S);
    VecRestoreArray(x[ih].global_vec(), &h);
    sys.rhs(0, x, xdot);
    x.axpy(0.005, xdot);
    Vec ratio;
    VecDuplicate(x[ih].global_vec(), &ratio);
    VecPointwiseDivide(ratio, x[iS].global_vec(), x[ih].global_vec());
    PetscReal lo, hi;
    VecMin(ratio, nullptr, &lo);
    VecMax(ratio, nullptr, &hi);
    VecDestroy(&ratio);
    EXPECT_GE(lo, 1 - 1e-12);
    EXPECT_LE(hi, 2 + 1e-12);
}

TEST_F(ShallowWater, SmoothUpwindSwitchHasDerivatives)
{
    // The tendency with a smooth switch passes the Taylor test at a random state, where the sign switch would do as well,
    // and next to rest, where the velocities change sign within the difference and it would not.
    // Also between walls, with face velocities of order 4.
    for (const bool walls : {false, true}) {
        Config c = Config::load_string(kUnitBox);
        if (walls) c.set("mesh.periodic", "false");
        c.set("model.poisson_brackets", std::string("[{type: lie-poisson, coriolis: 5.0, transport: {reconstruction: weno3, velocity_order: ") +
                                            (walls ? "4" : "2") + ", upwind_switch: tanh, switch_width: 0.2}}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        EXPECT_NE(sys.linearization_quality(), LinearizationQuality::Approximate);
        const auto& G = sys.tendency_graph(sys.all_terms());
        for (const bool still : {false, true}) {
            State x = random_state(sys, 31), d = vars.make_state(), w = vars.make_state(), jd = vars.make_state();
            if (still) x[0].scale(1e-9);
            randomize(d, 32);
            randomize(w, 33);
            EXPECT_LT(declib::check_adjoint(G, x, d, w, declib::Linearization::Piecewise), 1e-13) << still;
            sys.linearization(0, x)->apply(d, jd);
            const Real e = 1e-5;
            State xp = x.copy(), xm = x.copy(), fp = vars.make_state(), fm = vars.make_state();
            xp.axpy(e, d);
            xm.axpy(-e, d);
            sys.rhs(0, xp, fp);
            sys.rhs(0, xm, fm);
            fp.axpy(-1, fm);
            fp.scale(0.5 / e);
            fp.axpy(-1, jd);
            EXPECT_LT(fp.norm2(), 1e-6 * jd.norm2()) << still;
        }
    }
}

TEST_F(ShallowWater, BracketIsSkewOnBoundedMeshes)
{
    for (const auto& brackets : bracket_variants()) {
        if (brackets.find("weno5") != std::string::npos) continue; // needs a wider stencil than the default
        Config c = Config::load_string(kUnitBox);
        c.set("mesh.periodic", "[false, true]");
        c.set("model.poisson_brackets", brackets);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = random_state(sys, 31);
        Gradient a = vars.make_gradient(), b = vars.make_gradient();
        randomize(a, 32);
        randomize(b, 33);
        const Real ab = sys.poisson_bilinear(x, a, b), ba = sys.poisson_bilinear(x, b, a);
        EXPECT_LT(std::abs(ab + ba), 1e-12 * (std::abs(ab) + 1)) << brackets;
        State xdot = vars.make_state();
        Gradient g = vars.make_gradient();
        sys.rhs(0, x, xdot);
        sys.energy_gradient(x, g);
        EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-12 * (xdot.norm2() * g.norm2() + 1)) << brackets;
    }
}

TEST_F(ShallowWater, GibbsDuhemFaceValuesConserveTheTotalMomentum)
{
    // Without rotation and topography, on uniform periodic axes: the momentum update of a random state is a difference
    // of face fluxes with the face value mean(h) mean(u), and not with mean(h u). Between walls that holds along them.
    for (const std::string periodic : {"[true, true]", "[true, false]"})
        for (const std::string order : {"2", "4"})
            for (const bool means : {true, false}) {
                Config c = Config::load_string(kUnitBox);
                c.set("mesh.periodic", periodic);
                c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered, velocity_order: " + order +
                                                    "}" + (means ? ", face_means: gibbs-duhem" : "") + "}]");
                const std::string what = periodic + " " + order + (means ? " gibbs-duhem" : "");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = random_state(sys, 41);
                State xdot = vars.make_state();
                Gradient g = vars.make_gradient(), a = vars.make_gradient(), b = vars.make_gradient();
                sys.rhs(0, x, xdot);
                sys.energy_gradient(x, g);
                EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-12 * (xdot.norm2() * g.norm2() + 1)) << what;
                const Real scale = xdot[vars.index("m")].norm2();
                for (int k = 0; k < (periodic == "[true, true]" ? 2 : 1); ++k) {
                    // The pairing with the unit vector field along axis k is the total of that component.
                    Gradient e = vars.make_gradient();
                    std::vector<Scalar> unit(2, 0);
                    unit[static_cast<std::size_t>(k)] = 1;
                    declib::Form one = vars.space("h")->zeros();
                    one.fill(1);
                    declib::fiber_map(vars.space("h"), vars.dual_space("m"), unit)->apply(one, e[vars.index("m")]);
                    const Real change = std::abs(sys.pair(xdot, e));
                    if (means) EXPECT_LT(change, 1e-12 * scale) << what << " " << k;
                    else EXPECT_GT(change, 1e-5 * scale) << what << " " << k;
                }
                randomize(a, 42);
                randomize(b, 43);
                const Real ab = sys.poisson_bilinear(x, a, b), ba = sys.poisson_bilinear(x, b, a);
                EXPECT_LT(std::abs(ab + ba), 1e-12 * (std::abs(ab) + 1)) << what;
            }
}

TEST_F(ShallowWater, GibbsDuhemFaceValuesAreSecondOrderAndDifferentiable)
{
    const auto tendencies = [](const std::string& more, const std::string& cells, bool random, const auto& use) {
        Config c = Config::load_string(kUnitBox);
        c.set("mesh.cells", cells);
        c.set("model.poisson_brackets", "[{type: lie-poisson, coriolis: 5.0, transport: {reconstruction: centered}" + more + "}]");
        c.set("initial-conditions", "{name: zonal-flow, params: {profile: sine, U0: 0.5, f0: 5.0, g: 10.0, H0: 1.0, diagonal: true}}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const State x = random ? random_state(sys, 51) : sim.state().copy();
        State y = sys.variables().make_state();
        sys.rhs(0, x, y);
        use(sys, x, y);
    };
    // The face values differ from the means of the state by the square of the cell.
    Real difference[2] = {0, 0};
    for (int level = 0; level < 2; ++level) {
        const std::string cells = level == 0 ? "[16, 16]" : "[32, 32]";
        tendencies("", cells, false, [&](const MetriplecticSystem&, const State&, const State& means) {
            tendencies(", face_means: gibbs-duhem", cells, false, [&](const MetriplecticSystem& sys, const State& x, const State& y) {
                declib::Form d = y[sys.variables().index("m")].copy();
                VecAXPY(d.global_vec(), -1, means[sys.variables().index("m")].global_vec());
                difference[level] = d.norm2() / x[sys.variables().index("m")].norm2();
            });
        });
    }
    EXPECT_GT(difference[1], 0);
    EXPECT_NEAR(std::log2(difference[0] / difference[1]), 2, 0.25);
    // The derivative of the tendency against differences.
    tendencies(", face_means: gibbs-duhem", "[16, 16]", true, [](const MetriplecticSystem& sys, const State& x, const State&) {
        State dx = sys.variables().make_state();
        randomize(dx, 52);
        State Jdx = sys.variables().make_state(), w = sys.variables().make_state();
        randomize(w, 53);
        EXPECT_LT(declib::check_adjoint(sys.tendency_graph(sys.all_terms()), x, dx, w), 1e-13);
        sys.linearization(0, x)->apply(dx, Jdx);
        const Real eps = 1e-5;
        State xp = x.copy(), xm = x.copy(), fp = sys.variables().make_state(), fm = sys.variables().make_state();
        xp.axpy(eps, dx);
        xm.axpy(-eps, dx);
        sys.rhs(0, xp, fp);
        sys.rhs(0, xm, fm);
        fp.axpy(-1, fm);
        fp.scale(0.5 / eps);
        fp.axpy(-1, Jdx);
        EXPECT_LT(fp.norm2(), 1e-7 * Jdx.norm2());
    });
}

TEST_F(ShallowWater, GibbsDuhemFaceValuesNeedCenteredTransport)
{
    const auto fails_at = [](const std::string& bracket, const std::string& path) {
        Config c = Config::load_string(kUnitBox);
        c.set("model.poisson_brackets", "[{type: lie-poisson, face_means: gibbs-duhem, " + bracket + "}]");
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
            ADD_FAILURE() << bracket << " was accepted";
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(path), std::string::npos) << e.what();
        }
    };
    fails_at("transport: {reconstruction: weno5}", "face_means");
    fails_at("transport: {reconstruction: centered}, per_variable: {S: {reconstruction: weno5}}", "face_means");
    fails_at("transport: {reconstruction: centered}, mixing_ratios: {S: {carrier: h}}", "mixing ratio");
    fails_at("transport: {reconstruction: centered}, momentum_advection: velocity-gradient", "momentum_advection");
    fails_at("transport: {reconstruction: centered}, expanding_faces: {}", "expanding_faces");
    fails_at("transport: {reconstruction: centered}, point_jacobians: cached", "point_jacobians");
}

TEST_F(ShallowWater, FaceVelocitiesOfOrderFourKeepTheBracketSkewNextToWalls)
{
    const std::vector<std::string> meshes{
        "lengths: [1.0, 1.0], periodic: false", "lengths: [1.0, 1.0], periodic: [true, false], geometry: {type: stretched, amplitude: 0.05}",
        "periodic: [false, true], geometry: {type: annulus, radii: [1.0, 2.0], angles: [0, 360]}",
        "periodic: false, geometry: {type: annulus, radii: [1.0, 2.0], angles: [0, 90]}"};
    for (const auto& mesh : meshes)
        for (const std::string more : {"coriolis: 5.0", "coriolis: 5.0, coriolis_force: pointwise, mixing_ratios: {S: {carrier: h}}",
                                       "momentum_advection: velocity-gradient"}) {
            if (&mesh != &meshes.front() && more != "coriolis: 5.0") continue;
            Config c = Config::load_string(kUnitBox);
            c.set("mesh", "{dim: 2, cells: [12, 12], stencil_width: 4, grid_mapping: twisted-on-primal, " + mesh + "}");
            c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: weno5, velocity_order: 4}, " + more + "}]");
            const std::string what = mesh + " " + more;
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = random_state(sys, 31);
            Gradient a = vars.make_gradient(), b = vars.make_gradient(), g = vars.make_gradient();
            randomize(a, 32);
            randomize(b, 33);
            const Real ab = sys.poisson_bilinear(x, a, b), ba = sys.poisson_bilinear(x, b, a);
            EXPECT_GT(std::abs(ab), 1e-6) << what;
            EXPECT_LT(std::abs(ab + ba), 1e-12 * (std::abs(ab) + 1)) << what;
            State xdot = vars.make_state();
            sys.rhs(0, x, xdot);
            sys.energy_gradient(x, g);
            EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-12 * (xdot.norm2() * g.norm2() + 1)) << what;
            if (more == "coriolis: 5.0") { // the derivative with the balanced Coriolis force, the default
                const State dx = random_state(sys, 34), w = random_state(sys, 35);
                EXPECT_LT(declib::check_adjoint(sys.tendency_graph(sys.all_terms()), x, dx, w, declib::Linearization::Piecewise), 1e-13) << what;
            }
            for (const char* q : {"h", "S"}) {
                PetscScalar sum;
                PetscReal size;
                VecSum(xdot[vars.index(q)].global_vec(), &sum);
                VecNorm(xdot[vars.index(q)].global_vec(), NORM_1, &size);
                EXPECT_LT(std::abs(PetscRealPart(sum)), 1e-12 * size) << what << " " << q;
            }
        }
}

TEST_F(ShallowWater, FaceVelocitiesOfOrderFourSayWhatTheyNeedNextToWalls)
{
    const auto message = [](const std::string& bracket, const std::string& mesh = "cells: [12, 12], periodic: false") -> std::string {
        Config c = Config::load_string(kUnitBox);
        c.set("mesh", "{dim: 2, lengths: [1.0, 1.0], stencil_width: 4, grid_mapping: twisted-on-primal, " + mesh + "}");
        c.set("model.poisson_brackets", "[{type: lie-poisson, " + bracket + "}]");
        try {
            Simulation(PETSC_COMM_WORLD, c);
        } catch (const ConfigError& e) {
            return e.what();
        }
        return "";
    };
    const std::string four = "transport: {reconstruction: weno3, velocity_order: 4}";
    EXPECT_EQ(message(four), "");
    EXPECT_NE(message("transport: {velocity_order: 6}").find("2 or 4"), std::string::npos);
    EXPECT_NE(message(four + ", wall_cells: compatible").find("wall_cells"), std::string::npos);
    EXPECT_NE(message(four + ", per_variable: {S: {reconstruction: weno3}}").find("same order"), std::string::npos);
    // Long enough to be split along x only: PETSc refuses parts narrower than the stencil before the check is reached.
    EXPECT_NE(message(four, "cells: [40, 5], periodic: false").find("six cells"), std::string::npos);
    EXPECT_EQ(message(four, "cells: [12, 12], periodic: false, boundaries: {default: slip-wall, x-low: transmissive}"), "");
}

TEST_F(ShallowWater, WallCellsFeelTheWholePressureForce)
{
    // At rest with h = 2 + 0.1 (sin(x) + cos(2 y)) and s = 3 the force is -grad(s h^2 / 2), also in the cells beside slip walls,
    // in corners, beside an open face and on a mapped mesh. Without the correction these cells get half of it.
    struct Mesh {
        std::string name, extra;
        int factor;
    };
    const std::vector<Mesh> meshes{
        {"closed box", "lengths: [2.0, 2.0], periodic: false", 1},
        {"stretched channel", "lengths: [2.0, 2.0], periodic: [true, false], geometry: {type: stretched, amplitude: 0.1}", 1},
        {"open face", "lengths: [2.0, 2.0], periodic: false, boundaries: {default: slip-wall, x-low: transmissive}", 1},
        {"annulus", "periodic: [false, true], geometry: {type: annulus, radii: [1.0, 2.0], angles: [0, 360]}", 4}};
    const auto depth = [](std::span<const Real> p) { return 2 + 0.1 * (std::sin(p[0]) + std::cos(2 * p[1])); };
    for (const auto& mesh : meshes)
        for (const std::string cells : {"corrected", "compatible", "order 4"}) {
            if (cells == "order 4" && mesh.name == "open face") continue;
            std::vector<Real> error;
            for (const int n : {16, 32}) {
                Config c = Config::load_string(kUnitBox);
                c.set("mesh", "{dim: 2, cells: [" + std::to_string(n) + ", " + std::to_string(mesh.factor * n) + "], " + mesh.extra +
                                  ", stencil_width: 3, grid_mapping: twisted-on-primal}");
                c.set("model.poisson_brackets", cells == "order 4" ? "[{type: lie-poisson, transport: {reconstruction: centered, velocity_order: 4}}]"
                                                                   : "[{type: lie-poisson, transport: {reconstruction: centered}, wall_cells: " + cells + "}]");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                State x = vars.make_state(), f = vars.make_state();
                x[0].fill(0);
                x[vars.index("h")] = vars.space("h")->from_function([&](auto p, auto v) { v[0] = depth(p); });
                x[vars.index("S")] = vars.space("S")->from_function([&](auto p, auto v) { v[0] = 3 * depth(p); });
                sys.rhs(0, x, f);
                const auto from = [&](auto g) { return vars.space("m")->from_function(g); };
                declib::Form& force = f[vars.index("m")];
                force.axpy(-1, from([&](auto p, auto v) {
                               v[0] = -3 * depth(p) * 0.1 * std::cos(p[0]);
                               v[1] = 3 * depth(p) * 0.2 * std::sin(2 * p[1]);
                           }));
                const declib::Form one = from([](auto, auto v) { v[0] = v[1] = 1; });
                VecPointwiseDivide(force.global_vec(), force.global_vec(), one.global_vec());
                // Along the channel the depth is not periodic, and an open face has a condition of its own.
                const declib::Form kept = from([&](auto p, auto v) {
                    v[0] = mesh.name == "stretched channel" || (mesh.name == "open face" && p[0] < 1) ? 0 : 1;
                    v[1] = mesh.name == "open face" && p[0] < 1 ? 0 : 1;
                });
                VecPointwiseMult(force.global_vec(), force.global_vec(), kept.global_vec());
                VecPointwiseDivide(force.global_vec(), force.global_vec(), one.global_vec());
                PetscReal e;
                VecNorm(force.global_vec(), NORM_INFINITY, &e);
                error.push_back(e);
            }
            // The closure of order 4 has the force of the first cells exact where it is linear.
            if (cells == "order 4") EXPECT_GT(std::log2(error[0] / error[1]), 1.6) << mesh.name << " " << error[0] << " " << error[1];
            else if (cells == "corrected") EXPECT_GT(std::log2(error[0] / error[1]), 0.8) << mesh.name << " " << error[0] << " " << error[1];
            else EXPECT_GT(error[1], 0.1) << mesh.name;
        }
}

TEST_F(ShallowWater, FlowsAlongWallsConvergeAtSecondOrder)
{
    // A steady jet in a channel on an f-plane, for six hours. The pointwise Coriolis force does not make up for the missing half of
    // the pressure force, as the balanced one does for a jet along the wall.
    std::map<std::string, std::vector<Real>> error;
    for (const std::string cells : {"corrected", "compatible", "order 4"})
        for (const int n : {16, 32}) {
            Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/shallow-water/channel-jet-curl-form.yaml");
            c.set("mesh.cells", "[4, " + std::to_string(n) + "]");
            c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: weno3, velocity_order: " +
                                                std::string(cells == "order 4" ? "4" : "2") + "}, coriolis: 1.0313e-4, coriolis_force: pointwise, wall_cells: " +
                                                (cells == "order 4" ? "corrected" : cells) + "}]");
            c.set("timestepping.dt", std::to_string(19200 / n));
            c.set("timestepping.final_time", "21600.0");
            Simulation sim(PETSC_COMM_WORLD, c);
            const State start = sim.state().copy();
            sim.run();
            State e = sim.state().copy();
            e.axpy(-1, start);
            error[cells].push_back(e[0].norm2() / start[0].norm2());
        }
    const auto &good = error["corrected"], &old = error["compatible"], &fourth = error["order 4"];
    EXPECT_GT(std::log2(fourth[0] / fourth[1]), 1.7) << fourth[0] << " " << fourth[1];
    EXPECT_LT(fourth[1], good[1]) << fourth[1] << " " << good[1];
    EXPECT_GT(std::log2(good[0] / good[1]), 1.7) << good[0] << " " << good[1];
    EXPECT_LT(good[1], 0.03 * old[1]) << good[1] << " " << old[1];
}

TEST_F(ShallowWater, MomentumOptionsAgreeOnSmoothFields)
{
    // Both options approximate L_u m: their difference shrinks with the mesh.
    std::vector<Real> diff;
    for (int n : {16, 32}) {
        Real d[2];
        std::vector<declib::Form> out;
        for (const char* adv : {"adjoint-fiber", "velocity-gradient"}) {
            Config c = Config::load_string(kUnitBox);
            c.set("mesh.cells", "[" + std::to_string(n) + ", " + std::to_string(n) + "]");
            c.set("model.poisson_brackets",
                  std::string("[{type: lie-poisson, transport: {reconstruction: centered}, momentum_advection: ") + adv + "}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            State xdot = sys.variables().make_state();
            sys.rhs(0, sim.state(), xdot);
            out.push_back(xdot[0].copy());
        }
        d[0] = out[0].norm2();
        VecAXPY(out[0].global_vec(), -1, out[1].global_vec()); // different simulations: different space objects
        d[1] = out[0].norm2();
        diff.push_back(d[1] / d[0]);
    }
    RecordProperty("ratio", std::to_string(diff[0] / diff[1]));
    EXPECT_LT(diff[1], 0.4 * diff[0]) << diff[0] << " " << diff[1];
}

// ---------------------------------------------------------------- the Hamiltonian

TEST_F(ShallowWater, GradientPassesTheTaylorTest)
{
    for (bool topography : {false, true}) {
        Config c = Config::load_string(kUnitBox);
        if (topography) c.set("model.hamiltonian.topography", "{shape: gaussian, amplitude: 0.1}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const State x = random_state(sys, 21);
        State v = sys.variables().make_state();
        randomize(v, 22);
        Gradient g = sys.variables().make_gradient();
        sys.energy_gradient(x, g);
        const Real H = sys.energy(x), dH = sys.pair(v, g);
        std::vector<Real> r;
        for (Real e : {1e-2, 5e-3, 2.5e-3}) {
            State xe = x.copy();
            xe.axpy(e, v);
            r.push_back(std::abs(sys.energy(xe) - H - e * dH));
        }
        EXPECT_NEAR(std::log2(r[0] / r[1]), 2.0, 0.05) << "topography " << topography;
        EXPECT_NEAR(std::log2(r[1] / r[2]), 2.0, 0.05) << "topography " << topography;
    }
}

TEST_F(ShallowWater, MomentumIsDiscretizedFromDepthAndVelocity)
{
    // Density wave: h u has x component 0 and y component h sin(2 pi x).
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kUnitBox));
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    Gradient g = vars.make_gradient();
    sys.energy_gradient(sim.state(), g);
    declib::Form u = vars.dual_space("m")->from_function([](std::span<const Real> p, std::span<Scalar> v) {
        v[0] = 0;
        v[1] = std::sin(2 * M_PI * p[0]);
    });
    const Real nu = u.norm2();
    u.axpy(-1, g[0]);
    EXPECT_LT(u.norm2(), 0.01 * nu); // u = m / h is second order at the cell centers
}

TEST_F(ShallowWater, VorticityFieldsConvergeAtSecondOrder)
{
    // u = (sin(2 x + y), cos(x - 3 y)) and h = 2 + sin(x) sin(y) in a box of length 2 pi, up to the walls; the annulus has its
    // own coordinates.
    struct Mesh {
        std::string name, extra;
    };
    const std::vector<Mesh> meshes{
        {"periodic", "lengths: [6.283185307179586, 6.283185307179586], periodic: true, grid_mapping: twisted-on-primal"},
        {"straight-on-primal", "lengths: [6.283185307179586, 6.283185307179586], periodic: true, grid_mapping: straight-on-primal"},
        {"walls", "lengths: [6.283185307179586, 6.283185307179586], periodic: false, grid_mapping: twisted-on-primal"},
        {"annulus", "periodic: [false, true], geometry: {type: annulus, radii: [1.0, 2.0], angles: [0, 360]}, grid_mapping: twisted-on-primal"}};
    for (const auto& mesh : meshes) {
        std::vector<Real> ez, eq;
        for (const int n : {16, 32}) {
            Config c = Config::load_string(kUnitBox);
            c.set("mesh", "{dim: 2, cells: [" + std::to_string(n) + ", " + std::to_string(mesh.name == "annulus" ? 4 * n : n) + "], " +
                              mesh.extra + "}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x = sim.state().copy();
            const auto depth = [](std::span<const Real> p) { return 2 + std::sin(p[0]) * std::sin(p[1]); };
            x[vars.index("h")] = vars.space("h")->from_function([&](auto p, auto v) { v[0] = depth(p); });
            x[vars.index("m")] = vars.space("m")->from_function([&](auto p, auto v) {
                v[0] = depth(p) * std::sin(2 * p[0] + p[1]);
                v[1] = depth(p) * std::cos(p[0] - 3 * p[1]);
            });
            auto fields = sys.diagnostic_fields(x);
            ASSERT_EQ(fields.size(), 2u);
            EXPECT_EQ(fields[0].name, "potential_vorticity");
            EXPECT_EQ(fields[1].name, "relative_vorticity");
            const auto curl = [](std::span<const Real> p) { return -std::sin(p[0] - 3 * p[1]) - std::cos(2 * p[0] + p[1]); };
            const auto& V = fields[0].form.space();
            const auto error = [](declib::Form& f, const declib::Form& exact) {
                PetscReal v;
                f.axpy(-1, exact);
                VecNorm(f.global_vec(), NORM_INFINITY, &v);
                return v;
            };
            ez.push_back(error(fields[1].form, V.from_function([&](auto p, auto v) { v[0] = curl(p); })));
            eq.push_back(error(fields[0].form, V.from_function([&](auto p, auto v) { v[0] = (curl(p) + 5) / depth(p); })));
        }
        EXPECT_GT(std::log2(ez[0] / ez[1]), 1.7) << mesh.name << " " << ez[0] << " " << ez[1];
        // The depth on a wall is the one of the half cells beside it: first order there, as in the curl form.
        EXPECT_GT(std::log2(eq[0] / eq[1]), mesh.name == "walls" || mesh.name == "annulus" ? 0.8 : 1.7)
            << mesh.name << " " << eq[0] << " " << eq[1];
    }
}

TEST_F(ShallowWater, UniformDepthHasTheVorticityOverItAsPotentialVorticity)
{
    // At rest q = f / h to round-off, also at walls and corners.
    for (const char* periodic : {"true", "[true, false]", "[false, false]"}) {
        Config c = Config::load_string(kUnitBox);
        c.set("mesh.periodic", periodic);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        State x = sim.state().copy();
        x[0].fill(0);
        x[sys.variables().index("h")] = sys.variables().space("h")->from_function([](auto, auto v) { v[0] = 2.0; });
        const auto fields = sys.diagnostic_fields(x);
        ASSERT_EQ(fields.size(), 2u);
        PetscReal lo, hi, zeta;
        VecMin(fields[0].form.global_vec(), nullptr, &lo);
        VecMax(fields[0].form.global_vec(), nullptr, &hi);
        VecNorm(fields[1].form.global_vec(), NORM_INFINITY, &zeta);
        EXPECT_NEAR(lo, 2.5, 1e-13) << periodic;
        EXPECT_NEAR(hi, 2.5, 1e-13) << periodic;
        EXPECT_EQ(zeta, 0) << periodic;
    }
}

// ---------------------------------------------------------------- runs

TEST_F(ShallowWater, MassIsConservedToRoundOff)
{
    for (const char* rec : {"upwind", "weno5"}) {
        Config c = Config::load_string(kDoubleVortex);
        c.set("model.poisson_brackets", std::string("[{type: lie-poisson, coriolis: 6.147e-5, transport: {reconstruction: ") +
                                            rec + "}}]");
        c.set("timestepping.num_steps", "5");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto& first = sim.history().front();
        const auto& last = sim.history().back();
        for (const char* k : {"mass_h", "mass_S"})
            EXPECT_LT(std::abs(last.get(k) - first.get(k)), 1e-13 * std::abs(first.get(k))) << rec << " " << k;
    }
}

TEST_F(ShallowWater, RunsInOneDimension)
{
    Config c = Config::load_string(R"(
mesh: {dim: 1, cells: [64], lengths: [1.0], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: weno3}}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: shallow-water-gaussian}
timestepping: {method: ssprk3, cfl: 0.4, num_steps: 10}
)");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    const auto& first = sim.history().front();
    const auto& last = sim.history().back();
    EXPECT_LT(std::abs(last.get("mass_h") - first.get("mass_h")), 1e-13 * first.get("mass_h"));
    EXPECT_LT(std::abs(last.get("energy_change")), 1e-4);
    EXPECT_GT(last.get("kinetic_energy"), 0); // the bump has started to spread
}

TEST_F(ShallowWater, DoubleVortexConservesEnergyWithTheEnergyConservingIntegrator)
{
    Config c = Config::load_string(kDoubleVortex);
    c.set("model.poisson_brackets", "[{type: lie-poisson, coriolis: 6.147e-5, transport: {reconstruction: upwind}}]");
    c.set("timestepping", "{method: energy-conserving, energy-conserving: {quadrature_points: 6, rtol: 1e-13, atol: 1e-30},"
                          " dt: 1800.0, num_steps: 4}");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    const auto& last = sim.history().back();
    // The kinetic energy is rational, so energy is conserved to the quadrature error (and the solver tolerance).
    RecordProperty("ec_energy_change", sci(last.get("energy_change")));
    EXPECT_LT(std::abs(last.get("energy_change")), 1e-11) << last.get("energy_change");
    // An explicit method at the same step drifts by far more.
    Config r = Config::load_string(kDoubleVortex);
    r.set("model.poisson_brackets", "[{type: lie-poisson, coriolis: 6.147e-5, transport: {reconstruction: upwind}}]");
    r.set("timestepping", "{method: ssprk3, dt: 1800.0, num_steps: 4}");
    Simulation rk(PETSC_COMM_WORLD, r);
    rk.run();
    RecordProperty("rk_energy_change", sci(rk.history().back().get("energy_change")));
    EXPECT_GT(std::abs(rk.history().back().get("energy_change")), 100 * std::abs(last.get("energy_change")));
}

// ---------------------------------------------------------------- moist physics and split integrators

TEST_F(ShallowWater, NewtonConvergesInSiUnits)
{
    // The increment of the difference Jacobian is relative to the size of the unknown: a step takes a few iterations, not more than ten.
    Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/shallow-water/double-vortex-curl-form.yaml");
    c.set("mesh.cells", "[16, 16]");
    c.set("timestepping", "{method: energy-conserving, dt: 1800.0, num_steps: 3, energy-conserving: {solver: newton, rtol: 1.0e-9, "
                          "atol: 0.0, quadrature_points: 3}}");
    c.set("output.stats_every", "1");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    for (std::size_t k = 1; k < sim.history().size(); ++k) EXPECT_LE(sim.history()[k].get("solver_iterations"), 6) << k;
}

TEST_F(ShallowWater, NewtonKeepsALakeAtRestInSiUnits)
{
    // The tendencies are small here, and cannot give the size of the increment. (atol is above their round-off, about 30. No
    // first-order upwind: |u| has no derivative at rest.)
    for (const std::string bracket : {"type: curl-form", "type: lie-poisson, transport: {reconstruction: weno5}"}) {
        Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/shallow-water/double-vortex-curl-form.yaml");
        c.set("mesh.cells", "[16, 16]");
        c.set("model.poisson_brackets", "[{" + bracket + ", coriolis: 6.147e-5}]");
        c.set("initial-conditions", "{name: lake-at-rest, params: {variant: b}}");
        c.set("timestepping", "{method: energy-conserving, dt: 1800.0, num_steps: 3, energy-conserving: {solver: newton, rtol: 1.0e-9, "
                              "atol: 1.0e+2, quadrature_points: 3}}");
        c.set("output.stats_every", "1");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto& last = sim.history().back();
        EXPECT_LE(last.get("solver_iterations"), 2) << bracket;
        EXPECT_NEAR(last.get("error_h"), 0, 1e-2) << bracket;
    }
}

TEST_F(ShallowWater, MoistRunConservesWaterMassAndEnergy)
{
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kMoist));
    sim.run();
    const auto& first = sim.history().front();
    const auto& last = sim.history().back();
    for (const char* k : {"total_water", "mass_h"})
        EXPECT_LT(std::abs(last.get(k) - first.get(k)), 1e-13 * std::abs(first.get(k))) << k;
    // Supersaturated air (zeta < 0) condenses: cloud water appears, at the cost of S.
    EXPECT_GT(last.get("mass_Qc"), 0);
    EXPECT_LT(last.get("mass_S"), first.get("mass_S"));
    EXPECT_GT(last.get("entropy"), first.get("entropy"));
    // The energy with its latent part changes by the time error of the bracket steps only.
    EXPECT_LT(std::abs(last.get("energy_change")), 1e-7);
}

TEST_F(ShallowWater, SplitConfigurationErrorsNameTheKey)
{
    auto fails = [](const std::string& key, const std::string& value, const std::string& expect) {
        Config c = Config::load_string(kMoist);
        c.set(key, value);
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
            ADD_FAILURE() << "no error for " << key << " = " << value;
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(expect), std::string::npos) << e.what();
        }
    };
    fails("timestepping.split.groups", "[{terms: [model], method: ssprk3}]", "rain-formation");
    fails("timestepping.split.groups", "[{terms: [model, rain], method: ssprk3}]", "rain");
    fails("timestepping.split.groups",
          "[{terms: [model, rain-formation], method: ssprk3}, {terms: [rain-formation], method: euler}]",
          "rain-formation");
    fails("timestepping.split.scheme", "yoshida", "timestepping.split.scheme");
    fails("timestepping.method", "energy-conserving", "split");
    fails("model.forcings", "[{type: rain-formation}]", "model.forcings[0].rate");
}

TEST_F(ShallowWater, SweepsSolverNeedsAHamiltonianThatCanCloseTheEnergyAndThreeSweeps)
{
    const auto refused = [](Config c, const std::string& sweeps, const std::string& expect) {
        c.set("timestepping", "{method: energy-conserving, energy-conserving: {solver: sweeps, sweeps: " + sweeps +
                                  ", quadrature_points: 6}, dt: 100.0, num_steps: 1}");
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(expect), std::string::npos) << e.what();
            return true;
        }
        return false;
    };
    const Config vortex = Config::load_string(kDoubleVortex);
    EXPECT_FALSE(refused(vortex, "converged", ""));
    EXPECT_FALSE(refused(vortex, "3", ""));
    EXPECT_TRUE(refused(vortex, "2", "energy-conserving.sweeps"));
    // The Maxwell Hamiltonian has neither an entropy nor a velocity.
    const Config maxwell = Config::load_string(R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: true, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian: {type: maxwell, epsilon: 1.0, mu: 1.0}
initial-conditions: {name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1]}}
timestepping: {method: rk4, dt: 0.01, num_steps: 1}
)");
    EXPECT_TRUE(refused(maxwell, "converged", "energy-conserving.solver"));
}

TEST_F(ShallowWater, StrangSplittingIsSecondOrder)
{
    // A short window of smooth condensation, with a relaxation time that resolves it.
    auto final_qv = [](Real dt, int steps) {
        Config c = Config::load_string(kMoist);
        c.set("timestepping.split.scheme", "strang");
        c.set("timestepping.split.groups",
              "[{terms: [model], method: rk4}, {terms: [phase-change], method: rk4}]");
        c.set("model.forcings", "null");
        c.set("model.metric_brackets", "[{type: phase-change, condensation: {tau: 4000.0}}]");
        c.set("timestepping.dt", std::to_string(dt));
        c.set("timestepping.num_steps", std::to_string(steps));
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        return sim.state().copy();
    };
    const State a = final_qv(400, 2), b = final_qv(200, 4), ref = final_qv(50, 16);
    State ea = a.copy(), eb = b.copy();
    VecAXPY(ea.global_vec(), -1, ref.global_vec()); // different simulations: different space objects
    VecAXPY(eb.global_vec(), -1, ref.global_vec());
    const Real rate = std::log2(ea.norm2() / eb.norm2());
    RecordProperty("rate", std::to_string(rate));
    EXPECT_GT(rate, 1.8) << rate;
}
