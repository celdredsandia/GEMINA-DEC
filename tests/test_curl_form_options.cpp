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
const Case kSmooth{"{scheme: interior-product, reconstruction: weno3, upwind_switch: tanh, switch_width: 0.2}",
                   "{scheme: lie, reconstruction: weno5, upwind_switch: tanh, switch_width: 0.2}", ", mixing_ratios: {S: {carrier: h}}"};
const Case kFourth{"{edge: weno5, coriolis_edge: centered4}", "{}", ""};
const Case kCombined{"{edge: weno3, coriolis_edge: combined}", "{}", ""};
const Case kCombinedLie{"{scheme: interior-product, reconstruction: weno3, coriolis_edge: combined}", "{}", ""};
const Case kCentredRatio{"{edge: weno5}", "{buoyancy: ratio-weno5}", ""};
const Case kUpwindRatio{"{}", "{depth: weno3, buoyancy: ratio-upwind}", ""};
const Case kLieCentredRatio{"{edge: weno5}", "{scheme: lie, reconstruction: centered, buoyancy: ratio-weno3}", ""};
const std::vector<Case> kCases{kUpwind, kWeno5, kVariance, kLieRatio, kLieVorticity, kVorticity, kSmooth, kFourth,
                               kCombined, kCombinedLie, kCentredRatio, kUpwindRatio, kLieCentredRatio};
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
    // upwind buoyancy ratio on the mass flux, whatever the depth in it.
    const Case upwind_ratio{"{}", "{scheme: lie, reconstruction: upwind}", ", mixing_ratios: {S: {carrier: h}}"};
    const Case centred_depth{"{}", "{buoyancy: ratio-upwind}", ""}, lie_depth{"{}", "{scheme: lie, reconstruction: centered, buoyancy: ratio-upwind}", ""};
    for (const auto& o : {kVariance, upwind_ratio, centred_depth, kUpwindRatio, lie_depth})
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

TEST_F(CurlFormOptions, CoriolisIsNotUpwinded)
{
    // An irrotational flow, v = d phi: only f / h, which varies with h, enters the vorticity term, so every edge value of the
    // relative vorticity gives the same tendency. The combined form upwinds f / h.
    struct Run {
        std::string options;
        bool same;
    };
    for (const auto& mapping : kMappings)
        for (const std::string order : {"centered", "centered4", "centered6"}) {
            const auto rate = [&](const std::string& options, const std::string& periodic) {
                Simulation sim(PETSC_COMM_WORLD, configured(mapping, periodic, {"{" + options + "}", "{}", ""}));
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                State x = random_state(sys, 41);
                const declib::OpPtr d = declib::ExteriorDerivative::create(vars.dual_space("h"));
                Gradient phi = vars.make_gradient();
                randomize(phi, 42);
                x[vars.index("v")] = (*d)(phi[vars.index("h")]);
                start_from(sys, x);
                return tendency(sys, x)[vars.index("v")].copy();
            };
            for (const auto& periodic : kPeriodic) {
                // With twisted-on-primal walls d phi has a velocity along the walls, which v does not hold.
                if (mapping == "twisted-on-primal" && periodic != "true") continue;
                const declib::Form centred = rate("coriolis_edge: " + order, periodic);
                for (const Run& r : {Run{"edge: centered6", true}, {"edge: apvm", true}, {"edge: weno3", true}, {"edge: weno5", true},
                                     {"edge: weno5, weno_upwind: sign", true}, {"scheme: interior-product, reconstruction: weno3", true},
                                     {"edge: apvm, coriolis_edge: combined", false}, {"edge: weno5, coriolis_edge: combined", false},
                                     {"scheme: interior-product, reconstruction: weno3, coriolis_edge: combined", false}}) {
                    // The interior product has neither the correction nor the values at straight-on-primal walls.
                    const bool lie = r.options.find("interior") != std::string::npos;
                    if (lie && periodic != "true") continue;
                    const std::string what = mapping + " " + periodic + " " + order + " " + r.options;
                    const Real change = difference(rate(r.options + (r.same ? ", coriolis_edge: " + order : ""), periodic), centred) / vmax(centred);
                    if (r.same) EXPECT_LT(change, 1e-11) << what;
                    else EXPECT_GT(change, 1e-4) << what;
                }
            }
        }
}

TEST_F(CurlFormOptions, TheVorticityTermIsTheSumOfItsParts)
{
    // The term is linear in the edge values of zeta / h and of f / h: a(4, 2) + a(2, 4) = a(4, 4) + a(2, 2), where the
    // right-hand side has one operator for both.
    for (const auto& mapping : kMappings)
        for (const auto& periodic : kPeriodic)
            for (const std::string rule : {"boundary-data", "loop-mean"}) {
                if (rule == "loop-mean" && (mapping != "straight-on-primal" || periodic != "[true, false]")) continue;
                const std::string what = mapping + " " + periodic + " " + rule;
                const auto rate = [&](const std::string& zeta, const std::string& f) {
                    const std::string options = "{edge: " + zeta + ", coriolis_edge: " + f + ", wall_rule: " + rule + "}";
                    Simulation sim(PETSC_COMM_WORLD, configured(mapping, periodic, {options, "{}", ""}));
                    const auto& sys = metriplectic(sim);
                    const State x = random_state(sys, 43);
                    start_from(sys, x);
                    return tendency(sys, x)[sys.variables().index("v")].copy();
                };
                const declib::Form a22 = rate("centered", "centered"), a44 = rate("centered4", "centered4");
                declib::Form mixed = rate("centered4", "centered"), one = a22.copy();
                EXPECT_GT(difference(mixed, a22), 1e-4 * vmax(a22)) << what;
                EXPECT_GT(difference(mixed, a44), 1e-4 * vmax(a22)) << what;
                VecAXPY(mixed.global_vec(), 1, rate("centered", "centered4").global_vec()); // the forms of two simulations
                VecAXPY(one.global_vec(), 1, a44.global_vec());
                EXPECT_LT(difference(mixed, one), 1e-12 * vmax(one)) << what;
            }
}

TEST_F(CurlFormOptions, UniformPotentialVorticityIsKeptWithOneEdgeValue)
{
    // h(x) and v_y(x) with q = 1. Where zeta / h and f / h have the same edge values these are 1 and d v_t = R h_t for every
    // flux. The edge values of two reconstructions add up to 1 only up to their errors.
    for (const auto& mapping : kMappings) {
        const auto defect = [&](const std::string& options) {
            Simulation sim(PETSC_COMM_WORLD, configured(mapping, "true", {"{" + options + "}", "{}", ""}));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t iv = vars.index("v"), ih = vars.index("h"), iS = vars.index("S");
            State x = vars.make_state();
            x[ih] = vars.space("h")->from_function([](auto p, auto v) { v[0] = 5 + std::sin(2 * M_PI * p[0]); });
            x[iS].fill(0).axpy(7, x[ih]);
            x[iv] = vars.space("v")->from_vector_field(
                [](auto p, auto v) {
                    v[0] = 0;
                    v[1] = -std::cos(2 * M_PI * p[0]);
                },
                declib::FieldKind::OneForm);
            const declib::OpPtr d = declib::ExteriorDerivative::create(vars.space("v")), R = declib::TriskR::create(vars.space("h"));
            // d v and R h - f are multiples of the same sine.
            declib::Form gap = (*R)(x[ih]), zeta = (*d)(x[iv]);
            gap.axpy(-1, d->range()->from_function([](auto, auto v) { v[0] = 5; }));
            PetscScalar both, own;
            VecDot(gap.global_vec(), zeta.global_vec(), &both);
            VecDot(zeta.global_vec(), zeta.global_vec(), &own);
            x[iv].scale(PetscRealPart(both) / PetscRealPart(own));
            EXPECT_LT(difference((*d)(x[iv]), gap), 1e-13 * vmax(gap));
            start_from(sys, x);
            Gradient a = vars.make_gradient();
            randomize(a, 45);
            const State xdot = apply(sys, x, a, a);
            const declib::Form Rht = (*R)(xdot[ih]);
            return difference((*d)(xdot[iv]), Rht) / vmax(Rht);
        };
        for (const std::string options : {"edge: centered", "edge: centered4, coriolis_edge: centered4", "edge: weno5, coriolis_edge: combined",
                                          "edge: apvm, coriolis_edge: combined"})
            EXPECT_LT(defect(options), 1e-11) << mapping << " " << options;
        for (const std::string options : {"edge: weno5", "edge: weno5, coriolis_edge: centered6"})
            EXPECT_GT(defect(options), 1e-6) << mapping << " " << options;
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
    expect({"{edge: weno5, coriolis_edge: weno5}", "{}", ""}, "vorticity.coriolis_edge");
    expect({"{scheme: interior-product, coriolis_edge: upwind}", "{}", ""}, "vorticity.coriolis_edge");
    // Order 6 reads three cells on each side.
    Config narrow = configured("twisted-on-primal", "true", {"{coriolis_edge: centered6}", "{}", ""});
    narrow.set("mesh.stencil_width", "2");
    try {
        Simulation sim(PETSC_COMM_WORLD, narrow);
        ADD_FAILURE() << "a stencil width of 2 with centered6";
    } catch (const ConfigError& e) {
        EXPECT_NE(std::string(e.what()).find("vorticity.coriolis_edge"), std::string::npos) << e.what();
    }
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
