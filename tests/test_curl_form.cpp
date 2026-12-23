// The curl-form bracket (velocity 1-form on TRiSK operators) with the thermal shallow water energy.
// CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <petscvec.h>
#include <sstream>

#include "bracket_graph.hpp"
#include "declib/declib.hpp"
#include "gemina/brackets/curl_form.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/shallow_water.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

const char* kUnitBox = R"(
mesh: {dim: 2, cells: [16, 12], lengths: [1.0, 1.5], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: curl-form, coriolis: 5.0}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: density-wave}
timestepping: {method: ssprk3, cfl: 0.4, num_steps: 2}
)";

const char* kDoubleVortex = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [5.0e6, 5.0e6], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: curl-form, coriolis: 6.147e-5}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: double-vortex, params: {f: 6.147e-5}}
timestepping: {method: ssprk3, cfl: 0.4, num_steps: 5}
)";

const std::vector<std::string> kMappings{"twisted-on-primal", "straight-on-primal"};
const std::vector<std::string>& kWallMappings = kMappings;
const std::vector<std::string> kBuoyancy{"ratio-of-means", "mean-of-ratios"};

class CurlForm : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

Config config(const char* text, const std::string& mapping, const std::string& buoyancy = "ratio-of-means")
{
    Config c = Config::load_string(text);
    c.set("mesh.grid_mapping", mapping);
    const auto f = c.child("model").child("poisson_brackets").at(0).get<std::string>("coriolis");
    c.set("model.poisson_brackets", "[{type: curl-form, coriolis: " + f + ", transport: {buoyancy: " + buoyancy + "}}]");
    return c;
}

/// The moist Hamiltonian and a tracer: four passive densities.
void add_passive_densities(Config& c)
{
    c.set("model.hamiltonian.type", "moist-thermal-shallow-water");
    c.set("model.variables", "{tracers: [{name: q}]}");
    c.set("initial-conditions", "{name: density-wave, params: {tracers: {Qv: {shape: constant, value: 1}, Qc: {shape: constant, "
                                "value: 0}, Qr: {shape: constant, value: 0}, q: {shape: gaussian}}}}");
}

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

/// Random velocities in [-1, 1] and densities in [1, 3] per cell.
State random_state(const MetriplecticSystem& sys, unsigned seed)
{
    const auto& vars = sys.variables();
    State x = vars.make_state();
    randomize(x, seed);
    for (std::size_t i = 0; i < vars.size(); ++i)
        if (vars[i].name != "v") VecShift(x[i].global_vec(), 2.0);
    return x;
}

Real total(const declib::Form& f)
{
    PetscScalar s;
    VecSum(f.global_vec(), &s);
    return PetscRealPart(s);
}

Real vmax(const declib::Form& f)
{
    PetscReal v;
    VecNorm(f.global_vec(), NORM_INFINITY, &v);
    return v;
}

Real l1(const declib::Form& f)
{
    PetscReal v;
    VecNorm(f.global_vec(), NORM_1, &v);
    return v;
}

/// max |a - b| for forms whose values are laid out alike.
Real difference(const declib::Form& a, const declib::Form& b)
{
    declib::Form d = a.copy();
    VecAXPY(d.global_vec(), -1.0, b.global_vec());
    return vmax(d);
}

} // namespace

// ---------------------------------------------------------------- the bracket

TEST_F(CurlForm, BracketIsSkewAndConservesEnergyAndMasses)
{
    for (const auto& mapping : kMappings)
        for (const auto& buoyancy : kBuoyancy)
            for (bool passive : {false, true}) {
                if (passive && buoyancy != kBuoyancy[0]) continue; // the passive densities use the same edge values
                Config c = config(kUnitBox, mapping, buoyancy);
                if (passive) add_passive_densities(c);
                const std::string what = mapping + " " + buoyancy + (passive ? " passive" : "");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                ASSERT_EQ(vars.size(), passive ? 7u : 3u);
                const State x = random_state(sys, 3);
                Gradient a = vars.make_gradient(), b = vars.make_gradient();
                randomize(a, 1);
                randomize(b, 2);
                const Real ab = sys.poisson_bilinear(x, a, b), ba = sys.poisson_bilinear(x, b, a);
                EXPECT_GT(std::abs(ab), 1e-3) << what;
                EXPECT_LT(std::abs(ab + ba), 1e-12 * (std::abs(ab) + 1)) << what;
                EXPECT_LT(std::abs(sys.poisson_bilinear(x, a, a)), 1e-12 * (std::abs(ab) + 1)) << what;

                State xdot = vars.make_state();
                Gradient g = vars.make_gradient();
                sys.rhs(0, x, xdot);
                sys.energy_gradient(x, g);
                EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * xdot.norm2() * g.norm2()) << what;
                for (std::size_t i = 0; i < vars.size(); ++i)
                    if (vars[i].name != "v") {
                        EXPECT_GT(l1(xdot[i]), 0) << what << " " << vars[i].name;
                        EXPECT_LT(std::abs(total(xdot[i])), 1e-13 * l1(xdot[i])) << what << " " << vars[i].name;
                    }
            }
}

TEST_F(CurlForm, GradientInTheVelocityIsTheTriskMassFlux)
{
    for (const auto& mapping : kMappings) {
        Simulation sim(PETSC_COMM_WORLD, config(kUnitBox, mapping));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = random_state(sys, 5);
        Gradient g = vars.make_gradient();
        sys.energy_gradient(x, g);
        const declib::Form F = (*declib::MassFlux::create(vars.space("v")))(x[vars.index("h")], x[vars.index("v")]);
        EXPECT_LT(difference(g[vars.index("v")], F), 1e-13 * vmax(F)) << mapping;
    }
}

TEST_F(CurlForm, TendencyMatchesTheTriskOperators)
{
    // The graph against the scheme written with DecLib++'s operators one by one, at a random state.
    namespace dl = declib;
    for (const auto& mapping : kMappings) {
        Simulation sim(PETSC_COMM_WORLD, config(kUnitBox, mapping));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const std::size_t iv = vars.index("v"), ih = vars.index("h"), iS = vars.index("S");
        const State x = random_state(sys, 7);
        State xdot = vars.make_state();
        Gradient g = vars.make_gradient();
        sys.rhs(0, x, xdot);
        sys.energy_gradient(x, g);

        const auto S1 = vars.space("v"), T1 = vars.dual_space("v"), S0 = vars.dual_space("h");
        dl::Form eta = (*dl::ExteriorDerivative::create(S1))(x[iv]);
        eta.axpy(1, eta.space().from_function([](auto, auto v) { v[0] = 5.0; }));
        const dl::Form Rh = (*dl::TriskR::create(vars.space("h")))(x[ih]);
        dl::Form q = eta.space().dual_space()->zeros();
        VecPointwiseDivide(q.global_vec(), eta.global_vec(), Rh.global_vec());
        dl::Form vt = (*dl::TriskQ::create(T1))(q, g[iv]);
        vt.axpy(1, (*dl::ExteriorDerivative::create(S0))(g[ih]));
        // sigma = S_e / h_e: the fluxes of S and h by the same velocity have this ratio.
        const auto flux = dl::MassFlux::create(S1);
        const dl::Form FS = (*flux)(x[iS], x[iv]);
        dl::Form thermal = (*dl::ExteriorDerivative::create(S0))(g[iS]);
        Vec sigma;
        VecDuplicate(FS.global_vec(), &sigma);
        VecPointwiseDivide(sigma, FS.global_vec(), g[iv].global_vec());
        VecPointwiseMult(thermal.global_vec(), thermal.global_vec(), sigma);
        VecDestroy(&sigma);
        vt.axpy(1, thermal);
        vt.scale(-1);
        EXPECT_LT(difference(xdot[iv], vt), 1e-12 * vmax(vt)) << mapping;
        dl::Form St = (*dl::ExteriorDerivative::create(T1))(FS);
        St.scale(-1);
        EXPECT_LT(difference(xdot[iS], St), 1e-12 * vmax(St)) << mapping;
    }
}

TEST_F(CurlForm, UniformBuoyancyStaysUniformAndUnitPotentialVorticityIsKept)
{
    for (const auto& mapping : kMappings)
        for (const auto& buoyancy : kBuoyancy) {
            const std::string what = mapping + " " + buoyancy;
            Simulation sim(PETSC_COMM_WORLD, config(kUnitBox, mapping, buoyancy));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t iv = vars.index("v"), ih = vars.index("h"), iS = vars.index("S");
            State x = random_state(sys, 11);
            const Real s0 = 7.0;
            x[iS].fill(0).axpy(s0, x[ih]);
            State xdot = vars.make_state();
            sys.rhs(0, x, xdot);
            xdot[iS].axpy(-s0, xdot[ih]);
            EXPECT_LT(vmax(xdot[iS]), 1e-13 * s0 * vmax(xdot[ih])) << what;

            // A fluid at rest with depth f = 5 has q = 1. For every flux F and every B, d v_t = R h_t: the
            // potential vorticity stays 1.
            x[iv].fill(0);
            x[ih] = vars.space("h")->from_function([](auto, auto v) { v[0] = 5.0; });
            x[iS].fill(0).axpy(s0, x[ih]);
            Gradient a = vars.make_gradient();
            randomize(a, 12);
            State ja = vars.make_state();
            gemina::test::apply_poisson(*sys.poisson_brackets().at(0), vars, x, a, a, ja);
            const declib::Form dvt = (*declib::ExteriorDerivative::create(vars.space("v")))(ja[iv]);
            const declib::Form Rht = (*declib::TriskR::create(vars.space("h")))(ja[ih]);
            EXPECT_GT(vmax(Rht), 0.1) << what;
            EXPECT_LT(difference(dvt, Rht), 1e-13 * (vmax(Rht) + s0)) << what;
        }
}

TEST_F(CurlForm, CenteredEdgeValuesKeepTheirInvariants)
{
    for (const auto& mapping : kMappings) {
        // mean-of-ratios: d/dt sum S^2 / h = 0 at a random state; ratio-of-means changes it.
        std::map<std::string, Real> rate, force;
        for (const auto& buoyancy : kBuoyancy) {
            Simulation sim(PETSC_COMM_WORLD, config(kUnitBox, mapping, buoyancy));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t iv = vars.index("v"), ih = vars.index("h"), iS = vars.index("S");
            State x = random_state(sys, 13);
            State xdot = vars.make_state();
            sys.rhs(0, x, xdot);
            declib::Form s = x[iS].copy();
            VecPointwiseDivide(s.global_vec(), s.global_vec(), x[ih].global_vec());
            PetscScalar p, r;
            VecDot(s.global_vec(), xdot[iS].global_vec(), &p);
            VecPointwiseMult(s.global_vec(), s.global_vec(), s.global_vec());
            VecDot(s.global_vec(), xdot[ih].global_vec(), &r);
            rate[buoyancy] = std::abs(PetscRealPart(2.0 * p - r)) / l1(xdot[iS]);
            // At rest with S h uniform over a flat bottom: the pressure is uniform.
            x[iv].fill(0);
            VecSet(x[iS].global_vec(), 6.0);
            VecPointwiseDivide(x[iS].global_vec(), x[iS].global_vec(), x[ih].global_vec());
            sys.rhs(0, x, xdot);
            Gradient g = vars.make_gradient();
            sys.energy_gradient(x, g);
            force[buoyancy] = vmax(xdot[iv]) / vmax(g[ih]);
        }
        EXPECT_LT(rate["mean-of-ratios"], 1e-13) << mapping;
        EXPECT_GT(rate["ratio-of-means"], 1e-4) << mapping;
        EXPECT_LT(force["ratio-of-means"], 1e-14) << mapping;
        EXPECT_GT(force["mean-of-ratios"], 1e-4) << mapping;
    }
}

TEST_F(CurlForm, LakeAtRestWithUniformBuoyancyIsSteadyOverTopography)
{
    for (const auto& mapping : kMappings)
        for (const auto& buoyancy : kBuoyancy) {
            Config c = config(kUnitBox, mapping, buoyancy);
            c.set("model.hamiltonian.topography", "{shape: gaussian, amplitude: 0.1}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t ih = vars.index("h"), iS = vars.index("S");
            const auto& H = dynamic_cast<const ThermalShallowWaterHamiltonian&>(sys.hamiltonian());
            // h / |c| + b = 2, S = 3 h.
            State x = vars.make_state();
            VecCopy(H.topography().global_vec(), x[ih].global_vec());
            VecScale(x[ih].global_vec(), -1);
            VecShift(x[ih].global_vec(), 2);
            VecPointwiseDivide(x[ih].global_vec(), x[ih].global_vec(), H.inverse_volumes().global_vec());
            x[iS].axpy(3, x[ih]);
            State xdot = vars.make_state();
            sys.rhs(0, x, xdot);
            EXPECT_LT(vmax(xdot[vars.index("v")]), 1e-13) << mapping << " " << buoyancy;
            EXPECT_EQ(vmax(xdot[ih]), 0) << mapping << " " << buoyancy;
        }
}

// ---------------------------------------------------------------- walls

namespace {

/// The unit box with walls on the axes that @p periodic turns off, wall options @p vorticity.
Config walled(const std::string& mapping, const std::string& periodic, const std::string& vorticity = "{}",
              const std::string& buoyancy = "ratio-of-means")
{
    Config c = Config::load_string(kUnitBox);
    c.set("mesh.grid_mapping", mapping);
    c.set("mesh.periodic", periodic);
    c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 5.0, vorticity: " + vorticity +
                                        ", transport: {buoyancy: " + buoyancy + "}}]");
    c.set("initial-conditions", "{name: shallow-water-gaussian}");
    return c;
}

const std::vector<std::string> kWalled{"[true, false]", "[false, true]", "[false, false]"};

/// The names of the wall loops' statistics end in these.
std::vector<std::string> loop_suffixes(const std::string& periodic)
{
    if (periodic == "[true, false]") return {"_y_low", "_y_high"};
    if (periodic == "[false, true]") return {"_x_low", "_x_high"};
    return {""};
}

StatsRow bracket_statistics(const MetriplecticSystem& sys, const State& x)
{
    StatsRow row;
    sys.poisson_brackets().at(0)->statistics(x, row);
    return row;
}

} // namespace

TEST_F(CurlForm, WallsKeepEnergyMassesAndTheCirculationBalance)
{
    for (const auto& mapping : kWallMappings)
        for (const auto& periodic : kWalled)
            for (const auto& buoyancy : kBuoyancy) {
                if (buoyancy != kBuoyancy[0] && periodic != kWalled[2]) continue;
                const std::string what = mapping + " " + periodic + " " + buoyancy;
                Simulation sim(PETSC_COMM_WORLD, walled(mapping, periodic, "{}", buoyancy));
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = random_state(sys, 3);
                Gradient a = vars.make_gradient(), b = vars.make_gradient(), g = vars.make_gradient();
                randomize(a, 1);
                randomize(b, 2);
                // The bracket is one of functionals that do not depend on v_wall, as the energy.
                if (vars.contains("v_wall")) {
                    a[vars.index("v_wall")].fill(0);
                    b[vars.index("v_wall")].fill(0);
                }
                const Real ab = sys.poisson_bilinear(x, a, b), ba = sys.poisson_bilinear(x, b, a);
                EXPECT_GT(std::abs(ab), 1e-3) << what;
                EXPECT_LT(std::abs(ab + ba), 1e-12 * (std::abs(ab) + 1)) << what;
                State xdot = vars.make_state();
                sys.rhs(0, x, xdot);
                sys.energy_gradient(x, g);
                EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * xdot.norm2() * g.norm2()) << what;
                for (const char* q : {"h", "S"}) {
                    const auto& t = xdot[vars.index(q)];
                    EXPECT_LT(std::abs(total(t)), 1e-13 * l1(t)) << what << " " << q;
                }

                // The circulation of every wall loop changes by the baroclinic source, and the loops add up to the
                // sum of the vorticity. The statistics are linear in v (and v_wall), so those of a state with the
                // tendency as its velocity are the rates.
                const StatsRow row = bracket_statistics(sys, x);
                State y = x.copy();
                for (std::size_t i = 0; i < vars.size(); ++i)
                    if (vars[i].name[0] == 'v') y[i].fill(0).axpy(1, xdot[i]);
                const StatsRow rate = bracket_statistics(sys, y);
                Real sum = 0;
                for (const auto& s : loop_suffixes(periodic)) {
                    const Real source = row.get("baroclinic_wall_source" + s);
                    EXPECT_GT(std::abs(source), 1e-3) << what << s;
                    EXPECT_NEAR(rate.get("wall_circulation" + s), source, 1e-12 * l1(xdot[vars.index("v")])) << what << s;
                    sum += row.get("wall_circulation" + s);
                }
                const Real f = 5.0 * 1.5; // the Coriolis part of the total
                EXPECT_NEAR(row.get("total_vorticity") - f, sum, 1e-12 * (f + l1(x[vars.index("v")]))) << what;
            }
}

TEST_F(CurlForm, UniformBuoyancyKeepsCirculationAndUnitPotentialVorticityWithWalls)
{
    for (const auto& mapping : kWallMappings)
        for (const auto& periodic : kWalled)
            for (const std::string rule : {"boundary-data", "loop-mean", "plain"}) {
                if (rule != "boundary-data" && (mapping != "straight-on-primal" || periodic == kWalled[1])) continue;
                const std::string what = mapping + " " + periodic + " " + rule;
                Simulation sim(PETSC_COMM_WORLD, walled(mapping, periodic, "{wall_rule: " + rule + "}"));
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const std::size_t iv = vars.index("v"), ih = vars.index("h"), iS = vars.index("S");
                State x = random_state(sys, 11);
                const Real s0 = 7.0;
                x[iS].fill(0).axpy(s0, x[ih]);
                State xdot = vars.make_state();
                sys.rhs(0, x, xdot);
                State d = xdot.copy();
                d[iS].axpy(-s0, d[ih]);
                EXPECT_LT(vmax(d[iS]), 1e-13 * s0 * vmax(xdot[ih])) << what;
                Real drift = 0;
                for (const auto& s : loop_suffixes(periodic)) {
                    State y = x.copy();
                    for (std::size_t i = 0; i < vars.size(); ++i)
                        if (vars[i].name[0] == 'v') y[i].fill(0).axpy(1, xdot[i]);
                    drift = std::max(drift, std::abs(bracket_statistics(sys, y).get("wall_circulation" + s)));
                }
                if (rule == "plain") EXPECT_GT(drift, 1e-3) << what;
                else EXPECT_LT(drift, 1e-12 * l1(xdot[iv])) << what;

                // At rest with depth f = 5 everywhere q = 1, and it stays 1 in every cell for any flux.
                if (rule == "plain") continue;
                x.fill(0);
                x[ih] = vars.space("h")->from_function([](auto, auto v) { v[0] = 5.0; });
                x[iS].axpy(s0, x[ih]);
                auto& bracket = const_cast<PoissonBracket&>(*sys.poisson_brackets().at(0));
                bracket.initialized(x);
                Gradient a = vars.make_gradient();
                randomize(a, 12);
                State ja = vars.make_state();
                gemina::test::apply_poisson(bracket, vars, x, a, a, ja);
                declib::Form vt = ja[iv].copy();
                if (vars.contains("v_wall")) vt.set_boundary_values(ja[vars.index("v_wall")]);
                const declib::Form dvt = (*declib::ExteriorDerivative::create(vars.space("v")))(vt);
                const declib::Form Rht = (*declib::TriskR::create(vars.space("h")))(ja[ih]);
                EXPECT_GT(vmax(Rht), 0.1) << what;
                EXPECT_LT(difference(dvt, Rht), 1e-13 * (vmax(Rht) + s0)) << what;
            }
}

TEST_F(CurlForm, LakesAtRestAreSteadyBetweenWalls)
{
    for (const auto& mapping : kWallMappings)
        for (const auto& periodic : kWalled) {
            const std::string what = mapping + " " + periodic;
            Config c = walled(mapping, periodic);
            c.set("model.hamiltonian.topography", "{shape: gaussian, amplitude: 0.1, center: [0.2, 0.3]}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t ih = vars.index("h"), iS = vars.index("S");
            const auto& H = dynamic_cast<const ThermalShallowWaterHamiltonian&>(sys.hamiltonian());
            // h / |c| + b = 2, S = 3 h over topography.
            State x = vars.make_state();
            VecCopy(H.topography().global_vec(), x[ih].global_vec());
            VecScale(x[ih].global_vec(), -1);
            VecShift(x[ih].global_vec(), 2);
            VecPointwiseDivide(x[ih].global_vec(), x[ih].global_vec(), H.inverse_volumes().global_vec());
            x[iS].axpy(3, x[ih]);
            State xdot = vars.make_state();
            sys.rhs(0, x, xdot);
            EXPECT_LT(xdot.norm_max(), 1e-13) << what;

            // S h uniform over a flat bottom, with a random depth.
            Simulation flat(PETSC_COMM_WORLD, walled(mapping, periodic));
            const auto& fs = metriplectic(flat);
            State y = random_state(fs, 13);
            const declib::Form& iv = dynamic_cast<const ThermalShallowWaterHamiltonian&>(fs.hamiltonian()).inverse_volumes();
            for (std::size_t i = 0; i < vars.size(); ++i)
                if (vars[i].name[0] == 'v') y[i].fill(0);
            // S_c h_c / |c|^2 = 6
            VecSet(y[iS].global_vec(), 6.0);
            for (const Vec d : {y[ih].global_vec(), iv.global_vec(), iv.global_vec()})
                VecPointwiseDivide(y[iS].global_vec(), y[iS].global_vec(), d);
            State ydot = fs.variables().make_state();
            fs.rhs(0, y, ydot);
            Gradient g = fs.variables().make_gradient();
            fs.energy_gradient(y, g);
            EXPECT_LT(ydot.norm_max(), 1e-13 * vmax(g[ih])) << what;
        }
}

TEST_F(CurlForm, HeldWallVelocityKeepsEnergyButNotUnitPotentialVorticity)
{
    Simulation sim(PETSC_COMM_WORLD, walled("twisted-on-primal", "[true, false]", "{wall_circulation: hold}"));
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    EXPECT_FALSE(vars.contains("v_wall"));
    State x = random_state(sys, 3), xdot = vars.make_state();
    Gradient g = vars.make_gradient(), a = vars.make_gradient();
    sys.rhs(0, x, xdot);
    sys.energy_gradient(x, g);
    EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * xdot.norm2() * g.norm2());
    EXPECT_LT(std::abs(total(xdot[vars.index("h")])), 1e-13 * l1(xdot[vars.index("h")]));
    x.fill(0);
    x[vars.index("h")] = vars.space("h")->from_function([](auto, auto v) { v[0] = 5.0; });
    x[vars.index("S")].axpy(7.0, x[vars.index("h")]);
    randomize(a, 12);
    State ja = vars.make_state();
    gemina::test::apply_poisson(*sys.poisson_brackets().at(0), vars, x, a, a, ja);
    const declib::Form dvt = (*declib::ExteriorDerivative::create(vars.space("v")))(ja[vars.index("v")]);
    const declib::Form Rht = (*declib::TriskR::create(vars.space("h")))(ja[vars.index("h")]);
    EXPECT_GT(difference(dvt, Rht), 1e-3 * vmax(Rht));
}

TEST_F(CurlForm, VelocityVanishesOnTheEdgesThatCrossAWall)
{
    // In the initial state and in every tendency, with v_wall the circulation of u along the wall edges.
    Config c = walled("twisted-on-primal", "[true, false]");
    c.set("initial-conditions", "{name: zonal-flow, params: {profile: uniform, U0: 2.0, f0: 5.0, H0: 30.0}}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const std::size_t iv = vars.index("v"), iw = vars.index("v_wall");
    EXPECT_TRUE(vars[iw].boundary);
    EXPECT_FALSE(sys.has_exact_variable(iw));
    EXPECT_NEAR(vmax(sim.state()[iw]), 2.0 / 16, 1e-14);
    EXPECT_NEAR(l1(sim.state()[iw]), 2 * 2.0, 1e-13); // two walls of length 1
    const StatsRow row = bracket_statistics(sys, sim.state());
    EXPECT_NEAR(row.get("wall_circulation_y_low"), 2.0, 1e-13);
    EXPECT_NEAR(row.get("wall_circulation_y_high"), -2.0, 1e-13);
    State x = random_state(sys, 5), xdot = vars.make_state();
    sys.rhs(0, x, xdot);
    const auto flux = vars.dual_space("v");
    const auto P = declib::boundary_projection(flux, {declib::BoundaryRegion::all()});
    const declib::Form vt = (*declib::layout_identity(vars.space("v"), flux))(xdot[iv]);
    EXPECT_GT(vmax(vt), 0.1);
    EXPECT_EQ(difference((*P)(vt), vt), 0);
}

TEST_F(CurlForm, PassiveDensitiesAndMoistEntropyAreConservedBetweenWalls)
{
    for (const auto& mapping : kWallMappings) {
        Config c = walled(mapping, "[false, false]", "{}", "entropy-conserving");
        c.set("model.hamiltonian", "{type: moist-thermal-shallow-water, latent_energy: 1.0, topography: {shape: gaussian, amplitude: 0.1}}");
        c.set("model.entropy", "{type: moist-shallow-water, q0: 0.1, H0: 2.0, g: 2.0}");
        c.set("initial-conditions", "{name: shallow-water-gaussian, params: {tracers: {Qv: {shape: constant, value: 1}, Qc: "
                                    "{shape: constant, value: 1}, Qr: {shape: constant, value: 1}}}}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = random_state(sys, 3);
        State xdot = vars.make_state();
        Gradient g = vars.make_gradient();
        sys.rhs(0, x, xdot);
        sys.energy_gradient(x, g);
        EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * xdot.norm2() * g.norm2()) << mapping;
        sys.entropy_gradient(x, g);
        EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-12 * xdot.norm2() * g.norm2()) << mapping;
        for (const char* q : {"h", "S", "Qv", "Qc", "Qr"})
            EXPECT_LT(std::abs(total(xdot[vars.index(q)])), 1e-13 * l1(xdot[vars.index(q)])) << mapping << " " << q;
    }
}

TEST_F(CurlForm, LinearFlowsAlongWallsConverge)
{
    // A Kelvin wave and a steady gyre against their linear solutions: second order where the walls cross the
    // edges of v; next to the half cells of the other mapping the order is about 1.5.
    for (const auto& mapping : kWallMappings)
        for (const std::string ic : {"kelvin-wave", "geostrophic-gyre"}) {
            const std::string what = mapping + " " + ic;
            std::vector<Real> ev;
            for (int n : {16, 32}) {
                Config c = Config::load_string(R"(
mesh: {dim: 2, cells: [16, 16], lengths: [5.0e6, 5.0e6], periodic: [true, false]}
model:
  poisson_brackets: [{type: curl-form, coriolis: 1.0e-4}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: kelvin-wave}
timestepping: {method: rk4, dt: 1200.0, final_time: 21600.0}
)");
                c.set("mesh.grid_mapping", mapping);
                c.set("mesh.cells", "[" + std::to_string(n) + ", " + std::to_string(n) + "]");
                c.set("timestepping.dt", std::to_string(19200 / n) + ".0");
                c.set("initial-conditions.name", ic);
                if (ic == "geostrophic-gyre") c.set("mesh.periodic", "false");
                Simulation sim(PETSC_COMM_WORLD, c);
                sim.run();
                const auto& first = sim.history().front();
                const auto& last = sim.history().back();
                ev.push_back(last.get("error_v"));
                EXPECT_LT(std::abs(last.get("mass_h") / first.get("mass_h") - 1), 1e-13) << what;
                // Uniform buoyancy: the circulation of every wall is kept.
                EXPECT_NEAR(last.get("total_vorticity") / first.get("total_vorticity"), 1.0, 1e-13) << what;
            }
            EXPECT_GT(ev[0] / ev[1], mapping == "twisted-on-primal" ? 3.6 : 2.2) << what << " " << ev[0] << " " << ev[1];
        }
}

TEST_F(CurlForm, EnergyConservingStepsKeepTheWallBalances)
{
    for (const auto& mapping : kWallMappings) {
        Config c = walled(mapping, "[false, false]");
        c.set("initial-conditions", "{name: shallow-water-gaussian, params: {g: 1.0, H0: 1.0, dh: 0.1, sigma: 0.3, c: 0.3}}");
        c.set("model.hamiltonian.topography", "{shape: gaussian, amplitude: 0.1, width: 0.3, center: [0.2, 0.3]}");
        c.set("timestepping", "{method: energy-conserving, energy-conserving: {rtol: 1e-13, atol: 1e-30}, dt: 0.02, num_steps: 3}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto& first = sim.history().front();
        const auto& last = sim.history().back();
        EXPECT_LT(std::abs(last.get("energy_change")), 2e-13) << mapping;
        EXPECT_LT(std::abs(last.get("mass_S") / first.get("mass_S") - 1), 1e-12) << mapping;
        // The circulation started at 0 and is the time integral of the source.
        EXPECT_NEAR(last.get("total_vorticity") - first.get("total_vorticity"), last.get("wall_circulation"), 1e-12) << mapping;
        EXPECT_GT(std::abs(last.get("wall_circulation")), 1e-8) << mapping;
    }
}

TEST_F(CurlForm, WalledTendencyHasExactDerivatives)
{
    for (const auto& mapping : kWallMappings) {
        Simulation sim(PETSC_COMM_WORLD, walled(mapping, "[false, false]"));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        EXPECT_EQ(sys.linearization_quality(), LinearizationQuality::Exact) << mapping;
        const auto& G = sys.tendency_graph(sys.all_terms());
        const State x = random_state(sys, 31);
        State d = vars.make_state(), w = vars.make_state(), jd = vars.make_state();
        randomize(d, 32);
        randomize(w, 33);
        EXPECT_LT(declib::check_adjoint(G, x, d, w), 1e-13) << mapping;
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
        EXPECT_LT(fp.norm2(), 1e-7 * jd.norm2()) << mapping;
    }
}

// ---------------------------------------------------------------- the Hamiltonian

TEST_F(CurlForm, EnergyIsCubicInTheState)
{
    // H(x + d) - H(x) = <d, integral of the gradient along the segment>, which two Gauss points give exactly.
    for (const auto& mapping : kMappings) {
        Config c = config(kUnitBox, mapping);
        c.set("model.hamiltonian.topography", "{shape: gaussian, amplitude: 0.1}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        EXPECT_EQ(sys.functional_degree(), 3);
        const State x = random_state(sys, 21);
        State d = sys.variables().make_state();
        randomize(d, 22);
        State y = x.copy();
        y.axpy(1, d);
        Real work = 0;
        for (Real t : {0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0)}) {
            State z = x.copy();
            z.axpy(t, d);
            Gradient g = sys.variables().make_gradient();
            sys.energy_gradient(z, g);
            work += 0.5 * sys.pair(d, g);
        }
        const Real H0 = sys.energy(x), H1 = sys.energy(y);
        EXPECT_GT(std::abs(work), 1e-6 * H0) << mapping;
        EXPECT_NEAR(H1 - H0, work, 1e-13 * (std::abs(H0) + std::abs(H1))) << mapping;
    }
}

TEST_F(CurlForm, VelocityIsDiscretizedAsCirculations)
{
    // Density wave: u = (0, sin(2 pi x)); the energies in v and in m agree to second order.
    for (const auto& mapping : kMappings) {
        Simulation sim(PETSC_COMM_WORLD, config(kUnitBox, mapping));
        const auto& vars = sim.system().variables();
        declib::Form v = vars.space("v")->from_function(
            [](std::span<const Real> p, std::span<Scalar> u) {
                u[0] = 0;
                u[1] = std::sin(2 * M_PI * p[0]);
            },
            declib::FieldKind::OneForm);
        EXPECT_GT(vmax(v), 0.1 * 1.5 / 12) << mapping;
        EXPECT_LT(difference(sim.state()[vars.index("v")], v), 1e-15) << mapping;
    }
}

// ---------------------------------------------------------------- derivatives and kernels

TEST_F(CurlForm, TendencyHasExactFirstAndSecondDerivatives)
{
    for (const auto& mapping : kMappings)
        for (const auto& buoyancy : kBuoyancy) {
            if (buoyancy != kBuoyancy[0] && mapping != kMappings[0]) continue; // compiling the derivatives takes long
            const std::string what = mapping + " " + buoyancy;
            Simulation sim(PETSC_COMM_WORLD, config(kUnitBox, mapping, buoyancy));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            EXPECT_EQ(sys.linearization_quality(), LinearizationQuality::Exact) << what;
            const auto& G = sys.tendency_graph(sys.all_terms());
            EXPECT_EQ(G.derivative_quality(2), declib::DerivativeQuality::Exact) << what;
            const State x = random_state(sys, 31);
            State d = vars.make_state(), w = vars.make_state(), jd = vars.make_state();
            randomize(d, 32);
            randomize(w, 33);
            EXPECT_LT(declib::check_adjoint(G, x, d, w), 1e-13) << what;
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
            EXPECT_LT(fp.norm2(), 1e-7 * jd.norm2()) << what;
        }
}

TEST_F(CurlForm, TendencyRunsInGeneratedKernels)
{
    // The steps that DecLib++ still evaluates node by node. The list may only get shorter.
    const std::vector<std::string> known{"(pairing signs)", "(trisk-phi^T(left))", "(trisk-phi^T(right))"};
    for (const auto& mapping : kMappings) {
        Simulation sim(PETSC_COMM_WORLD, config(kDoubleVortex, mapping));
        const auto& sys = metriplectic(sim);
        const auto& G = sys.tendency_graph(sys.all_terms());
        State xdot = sys.variables().make_state();
        sys.rhs(0, sim.state(), xdot);
        std::istringstream report(G.explain());
        std::string line;
        int opaque = 0;
        while (std::getline(report, line)) {
            if (line.find("node by node (") == std::string::npos) continue;
            ++opaque;
            bool expected = false;
            for (const auto& k : known) expected = expected || line.find(k) != std::string::npos;
            EXPECT_TRUE(expected) << mapping << ": " << line;
        }
        EXPECT_LE(opaque, 7) << mapping;
    }
}

// ---------------------------------------------------------------- runs

TEST_F(CurlForm, DoubleVortexConservesTheCasimirsOfTheScheme)
{
    for (const auto& mapping : kMappings) {
        Simulation sim(PETSC_COMM_WORLD, config(kDoubleVortex, mapping));
        sim.run();
        const auto& first = sim.history().front();
        const auto& last = sim.history().back();
        for (const char* k : {"mass_h", "mass_S", "total_vorticity"})
            EXPECT_LT(std::abs(last.get(k) - first.get(k)), 1e-13 * std::abs(first.get(k))) << mapping << " " << k;
        // The buoyancy variance and the potential enstrophy change by the scheme's error only.
        for (const char* k : {"buoyancy_variance", "potential_enstrophy"})
            EXPECT_LT(std::abs(last.get(k) - first.get(k)), 1e-3 * std::abs(first.get(k))) << mapping << " " << k;
        EXPECT_LT(std::abs(last.get("energy_change")), 1e-6) << mapping;
    }
}

TEST_F(CurlForm, EnergyConservingIntegratorIsExactWithAutomaticQuadrature)
{
    for (const auto& mapping : kMappings) {
        Config c = config(kDoubleVortex, mapping);
        c.set("timestepping", "{method: energy-conserving, energy-conserving: {rtol: 1e-13, atol: 1e-30}, dt: 900.0, "
                              "num_steps: 3}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto& last = sim.history().back();
        RecordProperty("ec_energy_change_" + mapping.substr(0, 7), std::to_string(last.get("energy_change") * 1e15));
        EXPECT_LT(std::abs(last.get("energy_change")), 2e-13) << mapping << " " << last.get("energy_change");
    }
}

TEST_F(CurlForm, ImplicitStepsConvergeWithTheExactJacobian)
{
    Config c = config(kUnitBox, "twisted-on-primal");
    c.set("timestepping", "{method: sdirk2, dt: 0.02, num_steps: 2}");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    const auto& first = sim.history().front();
    const auto& last = sim.history().back();
    EXPECT_LT(std::abs(last.get("mass_h") - first.get("mass_h")), 1e-10 * first.get("mass_h"));
    EXPECT_LT(std::abs(last.get("energy_change")), 1e-3);
}

TEST_F(CurlForm, SteadyJetConvergesAtSecondOrder)
{
    // A sine jet in thermal geostrophic balance (M1a without moisture), steady: the error after a fixed time.
    for (const auto& mapping : kMappings) {
        std::vector<Real> ev, eh;
        for (int n : {16, 32}) {
            Config c = Config::load_string(R"(
mesh: {dim: 2, cells: [16, 16], lengths: [2.8306e7, 2.0016e7], periodic: true}
model:
  poisson_brackets: [{type: curl-form, coriolis: 1.0313e-4}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: zonal-flow, params: {profile: sine, U0: 20.0, f0: 1.0313e-4, H0: 3059.2, delta: 0.05, diagonal: false}}
timestepping: {method: rk4, dt: 900.0, final_time: 21600.0}
)");
            c.set("mesh.grid_mapping", mapping);
            c.set("mesh.cells", "[8, " + std::to_string(n) + "]");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            ev.push_back(sim.history().back().get("error_v"));
            eh.push_back(sim.history().back().get("error_h"));
        }
        EXPECT_GT(ev[0] / ev[1], 3.5) << mapping << " " << ev[0] << " " << ev[1];
        EXPECT_GT(eh[0] / eh[1], 3.5) << mapping << " " << eh[0] << " " << eh[1];
        EXPECT_LT(ev[1], 0.02) << mapping;
    }
}

TEST_F(CurlForm, DiagnosticFieldsAreTheVorticities)
{
    // Solid values: v = 0 and a uniform depth give q = f / h and zeta = 0; a shear flow gives zeta = du_y/dx.
    for (const auto& mapping : kMappings) {
        Simulation sim(PETSC_COMM_WORLD, config(kUnitBox, mapping));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        State x = sim.state().copy();
        const auto fields = sys.diagnostic_fields(x);
        ASSERT_EQ(fields.size(), 2u);
        EXPECT_EQ(fields[0].first, "potential_vorticity");
        EXPECT_EQ(fields[1].first, "relative_vorticity");
        const declib::Form& zeta = fields[1].second;
        const declib::Form exact = zeta.space().from_function(
            [](std::span<const Real> p, std::span<Scalar> v) { v[0] = 2 * M_PI * std::cos(2 * M_PI * p[0]); });
        EXPECT_LT(difference(zeta, exact), 0.01 * 2 * M_PI) << mapping;
        x[vars.index("v")].fill(0);
        x[vars.index("h")] = vars.space("h")->from_function([](auto, auto v) { v[0] = 2.0; });
        const auto rest = sys.diagnostic_fields(x);
        declib::Form q = rest[0].second.copy();
        VecShift(q.global_vec(), -2.5);
        EXPECT_LT(vmax(q), 1e-13) << mapping;
        EXPECT_EQ(vmax(rest[1].second), 0) << mapping;
    }
}

TEST_F(CurlForm, ConfigurationErrorsNameTheKey)
{
    const auto message = [](const Config& c) -> std::string {
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
        } catch (const ConfigError& e) {
            return e.what();
        }
        return "";
    };
    const auto with = [](const std::string& key, const std::string& value) {
        Config c = Config::load_string(kUnitBox);
        c.set(key, value);
        return c;
    };
    EXPECT_NE(message(with("model.poisson_brackets", "[{type: curl-form, vorticity: {wall_circulation: drop}}]")).find("wall_circulation"),
              std::string::npos);
    Config open = with("mesh.periodic", "[true, false]");
    open.set("mesh.boundaries", "{default: transmissive}");
    EXPECT_NE(message(open).find("mesh.boundaries"), std::string::npos);
    EXPECT_NE(message(with("model.poisson_brackets", "[{type: curl-form, vorticity: {wall_rule: mean}}]")).find("wall_rule"),
              std::string::npos);
    EXPECT_NE(message(with("mesh", "{dim: 1, cells: [16], periodic: true}")).find("mesh.dim 2"), std::string::npos);
    EXPECT_NE(message(with("model.poisson_brackets", "[{type: curl-form, transport: {buoyancy: upwind}}]")).find("buoyancy"),
              std::string::npos);
    EXPECT_NE(message(with("model.poisson_brackets", "[{type: curl-form, transport: {depth: weno5}}]")).find("depth"),
              std::string::npos);
    EXPECT_NE(message(with("model.poisson_brackets", "[{type: curl-form}, {type: lie-poisson}]")).find("'m'"), std::string::npos);
    EXPECT_NE(message(with("model.variables", "{tracers: [{name: a, degree: 1}]}")).find("'a'"), std::string::npos);
    EXPECT_NE(message(with("model.hamiltonian", "{type: compressible-euler}")).find("reads 'm'"), std::string::npos);
}
