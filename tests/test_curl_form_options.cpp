// The options of the curl-form bracket: edge values of the potential vorticity, upwinded depth and buoyancy,
// transport by Lie derivatives, and the vorticity term as an interior product. CTest runs this file on 1, 2
// and 4 ranks. Most graphs are evaluated node by node, which gives the same numbers without compiling a
// kernel per option.
#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <petscvec.h>

#include "bracket_graph.hpp"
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

class CurlFormOptions : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

struct Case {
    std::string vorticity, transport, more; // YAML blocks; `more` holds further keys of the bracket
    [[nodiscard]] std::string name() const { return vorticity + " " + transport + more; }
    [[nodiscard]] bool has(const std::string& word) const { return name().find(word) != std::string::npos; }
    /// On the bounded mesh, lie needs whole cells.
    [[nodiscard]] bool runs(const std::string& mapping, const std::string& periodic) const
    {
        return !has("lie") || periodic == "true" || mapping == "twisted-on-primal";
    }
};

const Case kUpwind{"{edge: apvm}", "{depth: upwind, buoyancy: upwind}", ""};
const Case kWeno5{"{edge: weno5}", "{depth: weno5, buoyancy: weno5}", ""};
const Case kVariance{"{edge: weno3, weights: combinatorial}", "{depth: weno3, buoyancy: mean-of-ratios}", ""};
const Case kLieRatio{"{}", "{scheme: lie, reconstruction: weno5}", ", mixing_ratios: {S: {carrier: h}}"};
const Case kLieVorticity{"{scheme: interior-product, reconstruction: weno3}", "{scheme: lie, reconstruction: upwind}",
                         ", per_variable: {S: {reconstruction: weno5}}"};
const Case kVorticity{"{scheme: interior-product, reconstruction: centered}", "{}", ""};
const std::vector<Case> kCases{kUpwind, kWeno5, kVariance, kLieRatio, kLieVorticity, kVorticity};
const std::vector<std::string> kPeriodic{"true", "[true, false]", "[false, false]"};

std::string brackets(const Case& o)
{
    return "[{type: curl-form, coriolis: 5.0, vorticity: " + o.vorticity + ", transport: " + o.transport + o.more + "}]";
}

Config configured(const std::string& mapping, const std::string& periodic, const Case& o)
{
    Config c = Config::load_string(kUnitBox);
    c.set("mesh.grid_mapping", mapping);
    c.set("mesh.periodic", periodic);
    c.set("model.poisson_brackets", brackets(o));
    c.set("initial-conditions", "{name: shallow-water-gaussian}");
    return c;
}

/// J(x; frozen) a, node by node.
State apply(const MetriplecticSystem& sys, const State& x, const Gradient& frozen, const Gradient& a)
{
    State out = sys.variables().make_state();
    declib::ComposedOptions options;
    options.evaluation = declib::Evaluation::PerNode;
    apply_poisson(*sys.poisson_brackets().at(0), sys.variables(), x, frozen, a, out, options);
    return out;
}

/// J(x; dH) dH.
State tendency(const MetriplecticSystem& sys, const State& x)
{
    Gradient g = sys.variables().make_gradient();
    sys.energy_gradient(x, g);
    return apply(sys, x, g, g);
}

/// A random gradient of a functional that does not depend on v_wall.
Gradient random_gradient(const MetriplecticSystem& sys, unsigned seed)
{
    const auto& vars = sys.variables();
    Gradient a = vars.make_gradient();
    randomize(a, seed);
    if (vars.contains("v_wall")) a[vars.index("v_wall")].fill(0);
    return a;
}

/// The bracket's constants of the state @p x, as at the start of a run from it.
void start_from(const MetriplecticSystem& sys, const State& x)
{
    const_cast<PoissonBracket&>(*sys.poisson_brackets().at(0)).initialized(x);
}

} // namespace

TEST_F(CurlFormOptions, EveryOptionKeepsTheBracketSkewAndTheMasses)
{
    for (const auto& o : kCases)
        for (const auto& mapping : kMappings)
            for (const auto& periodic : kPeriodic) {
                if (!o.runs(mapping, periodic)) continue;
                const std::string what = o.name() + " " + mapping + " " + periodic;
                Simulation sim(PETSC_COMM_WORLD, configured(mapping, periodic, o));
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = random_state(sys, 3);
                start_from(sys, x);
                Gradient g = vars.make_gradient();
                sys.energy_gradient(x, g);
                const Gradient a = random_gradient(sys, 1), b = random_gradient(sys, 2);
                const Real ab = sys.pair(apply(sys, x, g, b), a), ba = sys.pair(apply(sys, x, g, a), b);
                EXPECT_GT(std::abs(ab), 1e-3) << what;
                EXPECT_LT(std::abs(ab + ba), 1e-12 * (std::abs(ab) + 1)) << what;

                const State xdot = tendency(sys, x);
                EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * xdot.norm2() * g.norm2()) << what;
                for (const char* q : {"h", "S"}) {
                    const auto& t = xdot[vars.index(q)];
                    EXPECT_GT(l1(t), 0) << what << " " << q;
                    EXPECT_LT(std::abs(total(t)), 1e-13 * l1(t)) << what << " " << q;
                }
            }
}

TEST_F(CurlFormOptions, UniformBuoyancyStaysUniform)
{
    // S_t = s0 h_t when S = s0 h: both densities are reconstructed relative to their means, so the WENO
    // weights are the same.
    for (const auto& o : kCases) {
        if (o.has("per_variable")) continue; // two reconstructions
        for (const auto& mapping : kMappings)
            for (const auto& periodic : kPeriodic) {
                if (!o.runs(mapping, periodic) || (o.has("depth: weno3") && periodic != "true")) continue;
                const std::string what = o.name() + " " + mapping + " " + periodic;
                Simulation sim(PETSC_COMM_WORLD, configured(mapping, periodic, o));
                const auto& sys = metriplectic(sim);
                const std::size_t ih = sys.variables().index("h"), iS = sys.variables().index("S");
                State x = random_state(sys, 11);
                const Real s0 = 7.0;
                x[iS].fill(0).axpy(s0, x[ih]);
                start_from(sys, x);
                State xdot = tendency(sys, x);
                xdot[iS].axpy(-s0, xdot[ih]);
                EXPECT_LT(vmax(xdot[iS]), 1e-12 * s0 * vmax(xdot[ih])) << what;
            }
    }
}

TEST_F(CurlFormOptions, BuoyancyVarianceIsKeptOrDissipated)
{
    // d/dt sum S^2 / h = sum (2 s S_t - s^2 h_t): zero with mean-of-ratios for every depth, negative with an
    // upwind buoyancy ratio carried by h.
    const Case upwind_ratio{"{}", "{scheme: lie, reconstruction: upwind}", ", mixing_ratios: {S: {carrier: h}}"};
    for (const auto& o : {kVariance, upwind_ratio})
        for (const auto& mapping : kMappings)
            for (const auto& periodic : {kPeriodic[0], kPeriodic[2]}) {
                if (!o.runs(mapping, periodic)) continue;
                const std::string what = o.name() + " " + mapping + " " + periodic;
                Simulation sim(PETSC_COMM_WORLD, configured(mapping, periodic, o));
                const auto& sys = metriplectic(sim);
                const std::size_t ih = sys.variables().index("h"), iS = sys.variables().index("S");
                const State x = random_state(sys, 17);
                start_from(sys, x);
                const State xdot = tendency(sys, x);
                Vec s, t;
                VecDuplicate(x[ih].global_vec(), &s);
                VecDuplicate(x[ih].global_vec(), &t);
                VecPointwiseDivide(s, x[iS].global_vec(), x[ih].global_vec());
                PetscScalar first, second, size;
                VecDot(s, xdot[iS].global_vec(), &first);
                VecPointwiseMult(t, s, s);
                VecDot(t, xdot[ih].global_vec(), &second);
                VecPointwiseMult(t, s, xdot[iS].global_vec());
                VecNorm(t, NORM_1, &size);
                const Real rate = PetscRealPart(2.0 * first - second);
                if (o.has("mean-of-ratios")) EXPECT_LT(std::abs(rate), 1e-13 * PetscRealPart(size)) << what;
                else EXPECT_LT(rate, -1e-3 * PetscRealPart(size)) << what;
                VecDestroy(&s);
                VecDestroy(&t);
            }
}

TEST_F(CurlFormOptions, WallCirculationChangesByTheBaroclinicSourceOnly)
{
    for (const auto& o : kCases)
        for (const auto& mapping : kMappings) {
            // The interior product has no rule for the flux of vorticity along straight-on-primal walls.
            if (!o.runs(mapping, "[true, false]") || (o.has("interior-product") && mapping == "straight-on-primal")) continue;
            const std::string what = o.name() + " " + mapping;
            Simulation sim(PETSC_COMM_WORLD, configured(mapping, "[true, false]", o));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = random_state(sys, 3);
            start_from(sys, x);
            const State xdot = tendency(sys, x);
            State y = x.copy();
            for (std::size_t i = 0; i < vars.size(); ++i)
                if (vars[i].name[0] == 'v') y[i].fill(0).axpy(1, xdot[i]);
            const StatsRow row = bracket_statistics(sys, x), rate = bracket_statistics(sys, y);
            for (const char* s : {"_y_low", "_y_high"}) {
                const Real source = row.get(std::string("baroclinic_wall_source") + s);
                EXPECT_GT(std::abs(source), 1e-3) << what << s;
                EXPECT_NEAR(rate.get(std::string("wall_circulation") + s), source, 1e-12 * l1(xdot[vars.index("v")])) << what << s;
            }
            if (mapping == "twisted-on-primal") {
                const auto flux = vars.dual_space("v");
                const auto P = declib::boundary_projection(flux, {declib::BoundaryRegion::all()});
                const declib::Form vt = (*declib::layout_identity(vars.space("v"), flux))(xdot[vars.index("v")]);
                EXPECT_LT(difference((*P)(vt), vt), 1e-14 * vmax(vt)) << what;
            }
        }
}

TEST_F(CurlFormOptions, CenteredLieTransportIsTheTriskScheme)
{
    const Case trisk{"{}", "{}", ""}, lie{"{}", "{scheme: lie, reconstruction: centered}", ""};
    for (const auto& mapping : kMappings)
        for (const auto& periodic : kPeriodic) {
            if (!lie.runs(mapping, periodic)) continue;
            const std::string what = mapping + " " + periodic;
            Simulation one(PETSC_COMM_WORLD, configured(mapping, periodic, trisk));
            Simulation two(PETSC_COMM_WORLD, configured(mapping, periodic, lie));
            const State x = random_state(metriplectic(one), 5);
            const State a = tendency(metriplectic(one), x);
            State y = metriplectic(two).variables().make_state();
            VecCopy(x.global_vec(), y.global_vec());
            const State b = tendency(metriplectic(two), y);
            for (std::size_t i = 0; i < a.size(); ++i)
                EXPECT_LT(difference(a[i], b[i]), 1e-12 * vmax(a[i])) << what << " " << metriplectic(one).variables()[i].name;
        }
}

TEST_F(CurlFormOptions, ReconstructionsDoNotDependOnTheUnits)
{
    // With depths a thousand times larger and the same buoyancy density, v_t is the same and h_t a
    // thousand times larger: the smoothness weights compare relative variations.
    const Real scale = 1000;
    for (const auto& mapping : kMappings) {
        Simulation sim(PETSC_COMM_WORLD, configured(mapping, "[true, false]", kWeno5));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const std::size_t ih = vars.index("h");
        // Variations of 1e-3, where the epsilon of the weights matters.
        State x = random_state(sys, 7);
        for (const char* q : {"h", "S"}) {
            auto& f = x[vars.index(q)];
            VecShift(f.global_vec(), -2.0);
            f.scale(1e-3);
            VecShift(f.global_vec(), 2.0);
        }
        start_from(sys, x);
        const State a = tendency(sys, x);
        x[ih].scale(scale);
        start_from(sys, x);
        State b = tendency(sys, x);
        b[ih].scale(1 / scale);
        for (std::size_t i = 0; i < vars.size(); ++i)
            EXPECT_LT(difference(a[i], b[i]), 1e-9 * vmax(a[i])) << mapping << " " << vars[i].name;
    }
}

TEST_F(CurlFormOptions, RoundOffAcrossAFlowDoesNotChangeTheVorticityFlux)
{
    // A flow along x with a velocity across it of either sign, 1e-13 of the speed: the WENO edge values on the
    // edges along the flow stay with the smooth upwinding (the default) and jump with the sign.
    for (const auto& mapping : kMappings)
        for (const bool sign : {false, true}) {
            const Case o{sign ? "{edge: weno5, weno_upwind: sign}" : "{edge: weno5}", "{}", ""};
            Simulation sim(PETSC_COMM_WORLD, configured(mapping, "true", o));
            const auto& sys = metriplectic(sim);
            const std::size_t iv = sys.variables().index("v");
            const auto rate = [&](Real across) {
                State x = random_state(sys, 13);
                x[iv] = sys.variables().space("v")->from_vector_field(
                    [across](auto p, auto v) {
                        v[0] = 1 + 0.5 * std::sin(17 * p[0]) * std::cos(31 * p[1]);
                        v[1] = across;
                    },
                    declib::FieldKind::OneForm);
                start_from(sys, x);
                return tendency(sys, x);
            };
            const State up = rate(1e-13), down = rate(-1e-13);
            const Real change = difference(up[iv], down[iv]) / vmax(up[iv]);
            if (sign) EXPECT_GT(change, 1e-3) << mapping;
            else EXPECT_LT(change, 1e-10) << mapping;
        }
}

TEST_F(CurlFormOptions, UpwindedTendenciesHavePiecewiseDerivatives)
{
    // One mapping: compiling the derivatives takes long.
    Simulation sim(PETSC_COMM_WORLD, configured(kMappings[0], "[true, false]", kUpwind));
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    EXPECT_EQ(sys.linearization_quality(), LinearizationQuality::Piecewise);
    const State x = random_state(sys, 31);
    State d = vars.make_state(), w = vars.make_state();
    randomize(d, 32);
    randomize(w, 33);
    EXPECT_LT(declib::check_adjoint(sys.tendency_graph(sys.all_terms()), x, d, w, declib::Linearization::Piecewise), 1e-13);
    // The operators of a Lie derivative hold their weights, or (DecLib++ with every operator on generated
    // statements) differentiate them on their active branches.
    Simulation lie(PETSC_COMM_WORLD, configured(kMappings[0], "true", kLieRatio));
    const auto q = metriplectic(lie).linearization_quality();
    EXPECT_TRUE(q == LinearizationQuality::Approximate || q == LinearizationQuality::Piecewise);
}

TEST_F(CurlFormOptions, ConfigurationErrorsNameTheKey)
{
    const auto expect = [](const Case& o, const std::string& key, const std::string& mapping = "twisted-on-primal",
                           const std::string& periodic = "true") {
        std::string message;
        try {
            Simulation sim(PETSC_COMM_WORLD, configured(mapping, periodic, o));
        } catch (const ConfigError& e) {
            message = e.what();
        }
        EXPECT_NE(message.find(key), std::string::npos) << o.name() << ": '" << message << "'";
    };
    expect({"{scheme: lie}", "{}", ""}, "vorticity.scheme");
    expect({"{edge: weno7}", "{}", ""}, "vorticity.edge");
    expect({"{weights: area}", "{}", ""}, "vorticity.weights");
    expect({"{apvm_c: 0.5}", "{}", ""}, "vorticity.apvm_c");
    expect({"{edge: apvm, weno_epsilon: 1e-6}", "{}", ""}, "vorticity.weno_epsilon");
    expect({"{edge: apvm, weno_upwind: sign}", "{}", ""}, "vorticity.weno_upwind");
    expect({"{edge: weno5, weno_upwind: tanh}", "{}", ""}, "vorticity.weno_upwind");
    expect({"{scheme: interior-product, edge: weno5}", "{}", ""}, "edge");
    expect({"{scheme: interior-product, wall_rule: plain}", "{}", ""}, "wall_rule");
    expect({"{}", "{scheme: upwind}", ""}, "transport.scheme");
    expect({"{}", "{depth: weno7}", ""}, "transport.depth");
    expect({"{}", "{buoyancy: centered}", ""}, "transport.buoyancy");
    expect({"{}", "{weno_epsilon: 1e-6}", ""}, "transport.weno_epsilon");
    expect({"{}", "{reconstruction: weno5}", ""}, "reconstruction");
    expect({"{}", "{scheme: lie, depth: upwind}", ""}, "depth");
    expect({"{}", "{}", ", mixing_ratios: {S: {carrier: h}}"}, "mixing_ratios");
    expect({"{}", "{}", ", per_variable: {S: {reconstruction: weno5}}"}, "per_variable");
    expect({"{}", "{scheme: lie, reconstruction: weno5}", ", mixing_ratios: {S: {carrier: q}}"}, "mixing_ratios.S.carrier");
    expect({"{}", "{scheme: lie}", ""}, "transport.scheme", "straight-on-primal", "[true, false]");
}
