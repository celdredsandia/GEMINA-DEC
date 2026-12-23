// The kinetic energies of the curl form (`hamiltonian.kinetic_energy`): the energy, its gradient and the bracket.
// CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <petscvec.h>

#include "curl_form_case.hpp"
#include "declib/declib.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

class CurlFormEnergy : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

struct Scheme {
    std::string yaml;
    declib::PhiOptions options;
};

std::vector<Scheme> schemes()
{
    declib::PhiOptions blended(declib::PhiScheme::Blended), cross(declib::PhiScheme::Hollingsworth);
    blended.blend = 0.625;
    cross.cross_weight = 0.4;
    return {{"combinatorial", declib::PhiScheme::Combinatorial},
            {"metric", declib::PhiScheme::Metric},
            {"{scheme: blended, blend: 0.625}", blended},
            {"hollingsworth", declib::PhiScheme::Hollingsworth},
            {"{scheme: hollingsworth, cross_weight: 0.4}", cross}};
}

const std::vector<std::string> kPeriodic{"true", "[true, false]", "false"};

Config case_of(const std::string& scheme, const std::string& mapping, const std::string& periodic)
{
    Config c = config(kUnitBox, mapping);
    c.set("mesh.periodic", periodic);
    c.set("model.hamiltonian.kinetic_energy", scheme);
    return c;
}

/// A random state with no flow through the walls.
State admissible_state(const MetriplecticSystem& sys, unsigned seed)
{
    State x = random_state(sys, seed);
    sys.constrain(0, x);
    return x;
}

} // namespace

TEST_F(CurlFormEnergy, GradientIsTheMassFluxOfTheSameEnergy)
{
    for (const auto& s : schemes())
        for (const auto& mapping : kMappings)
            for (const auto& periodic : kPeriodic) {
                const std::string what = s.yaml + " " + mapping + " " + periodic;
                Simulation sim(PETSC_COMM_WORLD, case_of(s.yaml, mapping, periodic));
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const std::size_t iv = vars.index("v"), ih = vars.index("h"), iS = vars.index("S");
                const State x = admissible_state(sys, 5);
                Gradient g = vars.make_gradient();
                sys.energy_gradient(x, g);
                const declib::Form F = (*declib::MassFlux::create(vars.space("v"), s.options))(x[ih], x[iv]);
                EXPECT_LT(difference(g[iv], F), 1e-13 * vmax(F)) << what;
                // B_h = (K + S / 2) / |c|, and the energy is sum h B_h without topography.
                declib::Form Bh = (*declib::KineticEnergy::create(vars.space("v"), s.options))(x[iv]);
                Bh.axpy(0.5, x[iS]);
                declib::Form one = vars.space("h")->zeros();
                one.fill(1);
                const declib::Form iV = (*declib::HodgeStar::create(vars.space("h")))(one);
                VecPointwiseMult(Bh.global_vec(), Bh.global_vec(), iV.global_vec());
                EXPECT_LT(difference(g[ih], Bh), 1e-13 * vmax(Bh)) << what;
                PetscScalar H = 0;
                VecDot(x[ih].global_vec(), Bh.global_vec(), &H);
                EXPECT_NEAR(sys.energy(x), PetscRealPart(H), 1e-13 * PetscRealPart(H)) << what;
            }
}

TEST_F(CurlFormEnergy, EveryEnergyIsConservedWithTheMasses)
{
    for (const auto& s : schemes())
        for (const auto& mapping : kMappings)
            for (const auto& periodic : kPeriodic) {
                const std::string what = s.yaml + " " + mapping + " " + periodic;
                Simulation sim(PETSC_COMM_WORLD, case_of(s.yaml, mapping, periodic));
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = admissible_state(sys, 6);
                State xdot = vars.make_state();
                Gradient g = vars.make_gradient();
                sys.rhs(0, x, xdot);
                sys.energy_gradient(x, g);
                EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * xdot.norm2() * g.norm2()) << what;
                for (const char* name : {"h", "S"}) {
                    const auto& f = xdot[vars.index(name)];
                    EXPECT_LT(std::abs(total(f)), 1e-13 * l1(f)) << what << " " << name;
                }
            }
}

TEST_F(CurlFormEnergy, LimitsOfTheParametersAreTheDefaultEnergy)
{
    // On a uniform periodic grid the diamond of an edge has half its area in each of its two cells.
    // Every simulation makes the same random state on a mesh of its own.
    const auto tendency = [](const std::string& scheme, const std::string& mapping) {
        Simulation sim(PETSC_COMM_WORLD, case_of(scheme, mapping, "true"));
        const auto& sys = metriplectic(sim);
        State xdot = sys.variables().make_state();
        sys.rhs(0, random_state(sys, 7), xdot);
        return xdot;
    };
    for (const auto& mapping : kMappings) {
        const State expected = tendency("combinatorial", mapping);
        for (const char* s : {"metric", "{scheme: blended, blend: 1}", "{scheme: hollingsworth, cross_weight: 0}"}) {
            const State xdot = tendency(s, mapping);
            for (std::size_t i = 0; i < xdot.size(); ++i)
                EXPECT_LT(difference(xdot[i], expected[i]), 1e-12 * vmax(expected[i])) << s << " " << mapping;
        }
        for (const char* s : {"blended", "hollingsworth"})
            EXPECT_GT(difference(tendency(s, mapping)[0], expected[0]), 1e-3 * vmax(expected[0])) << s << " " << mapping;
    }
}

TEST_F(CurlFormEnergy, EnergyConservingStepsKeepEveryEnergy)
{
    for (const auto& s : schemes()) {
        Config c = config(kDoubleVortex, "twisted-on-primal");
        c.set("model.hamiltonian.kinetic_energy", s.yaml);
        c.set("timestepping", "{method: energy-conserving, energy-conserving: {rtol: 1e-13, atol: 1e-30}, dt: 900.0, num_steps: 3}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto& last = sim.history().back();
        EXPECT_LT(std::abs(last.get("energy_change")), 2e-13) << s.yaml << " " << last.get("energy_change");
    }
}

TEST_F(CurlFormEnergy, TendencyHasExactDerivatives)
{
    for (const char* s : {"blended", "hollingsworth"}) {
        Simulation sim(PETSC_COMM_WORLD, case_of(s, "twisted-on-primal", "true"));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        EXPECT_EQ(sys.linearization_quality(), LinearizationQuality::Exact) << s;
        const State x = random_state(sys, 31);
        State d = vars.make_state(), w = vars.make_state(), jd = vars.make_state();
        randomize(d, 32);
        randomize(w, 33);
        EXPECT_LT(declib::check_adjoint(sys.tendency_graph(sys.all_terms()), x, d, w), 1e-13) << s;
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
        EXPECT_LT(fp.norm2(), 1e-7 * jd.norm2()) << s;
    }
}

TEST_F(CurlFormEnergy, ConfigurationErrorsNameTheKey)
{
    const auto message = [](const std::string& energy, bool momentum) -> std::string {
        Config c = config(kUnitBox, "twisted-on-primal");
        if (momentum) c.set("model.poisson_brackets", "[{type: lie-poisson, coriolis: 5.0}]");
        c.set("model.hamiltonian.kinetic_energy", energy);
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
        } catch (const ConfigError& e) {
            return e.what();
        }
        return "";
    };
    const auto has = [&](const std::string& energy, const std::string& key, bool momentum = false) {
        EXPECT_NE(message(energy, momentum).find(key), std::string::npos) << energy << ": " << message(energy, momentum);
    };
    has("sadourny", "model.hamiltonian.kinetic_energy");
    has("{scheme: sadourny}", "model.hamiltonian.kinetic_energy.scheme");
    has("{scheme: blended, blend: 1.5}", "model.hamiltonian.kinetic_energy.blend");
    has("{scheme: blended, cross_weight: 0.3}", "model.hamiltonian.kinetic_energy.cross_weight");
    has("{scheme: hollingsworth, cross_weight: -0.1}", "model.hamiltonian.kinetic_energy.cross_weight");
    has("{scheme: blended, weight: 1}", "weight");
    has("combinatorial", "model.hamiltonian.kinetic_energy", true);
}
