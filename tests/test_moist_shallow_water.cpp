// Moist thermal shallow water: the entropy moist-shallow-water, the phase-change bracket, its steps by
// saturation-adjustment, rain-formation and the entropy-conserving edge values, in curl form and in Lie-Poisson
// form. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/brackets/phase_change.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"
#include "gemina/functionals/shallow_water.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

constexpr Real kL = 3.677e4, kg = 9.80616, kq0 = 0.002, kH0 = 750, kalpha = 20;

const char* kModel = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [5.0e6, 5.0e6], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: []
  hamiltonian: {type: moist-thermal-shallow-water, latent_energy: 3.677e4, topography: {shape: gaussian, width: 5.0e5, amplitude: 150.0}}
  entropy: {type: moist-shallow-water, q0: 0.002, H0: 750.0}
  metric_brackets: [{type: phase-change, condensation: {tau: 900.0}, rain_evaporation: {tau: 3600.0}}]
initial-conditions: {name: double-vortex, params: {f: 6.147e-5, zeta: -0.02}}
timestepping: {method: rk4, dt: 200.0, num_steps: 1}
)";

const char* kSplit = "{method: split, dt: 400.0, num_steps: 6, split: {scheme: lie, groups: "
                     "[{terms: [model], method: rk4, subcycles: 2}, {terms: [phase-change], method: saturation-adjustment}]}}";

/// The two models, with the edge values of the densities as an option.
struct Model {
    std::string name, mapping, bracket;
};

Model curl_form(const std::string& mapping, const std::string& buoyancy)
{
    return {"curl-form " + mapping + " " + buoyancy, mapping,
            "[{type: curl-form, coriolis: 6.147e-5, transport: {buoyancy: " + buoyancy + "}}]"};
}

Model lie_poisson(const std::string& reconstruction, bool conserving)
{
    return {"lie-poisson " + reconstruction + (conserving ? " entropy-conserving" : ""), "twisted-on-primal",
            "[{type: lie-poisson, coriolis: 6.147e-5, transport: {reconstruction: " + reconstruction + "}" +
                (conserving ? ", mixing_ratios: entropy-conserving" : "") + "}]"};
}

std::vector<Model> entropy_conserving_models()
{
    return {curl_form("twisted-on-primal", "entropy-conserving"), curl_form("straight-on-primal", "entropy-conserving"),
            lie_poisson("weno3", true)};
}

Config config(const Model& m)
{
    Config c = Config::load_string(kModel);
    c.set("mesh.grid_mapping", m.mapping);
    c.set("model.poisson_brackets", m.bracket);
    return c;
}

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

const PhaseChangeBracket& phase_change(const MetriplecticSystem& sys)
{
    return dynamic_cast<const PhaseChangeBracket&>(*sys.metric_brackets().at(0));
}

/// Values in [-1, 1] that vary generically from entry to entry.
Real generic(PetscInt i, unsigned seed) { return std::sin(12.9898 * static_cast<Real>(i + 1) + 78.233 * seed); }

/// The local values of the scalar densities of a state (one array entry per cell).
struct Cells {
    std::vector<Real> h, S, Qv, Qc, Qr;
};

std::vector<Real> values(const declib::Form& f)
{
    PetscInt n;
    const PetscScalar* a;
    VecGetLocalSize(f.global_vec(), &n);
    VecGetArrayRead(f.global_vec(), &a);
    std::vector<Real> v(static_cast<std::size_t>(n));
    for (PetscInt i = 0; i < n; ++i) v[static_cast<std::size_t>(i)] = PetscRealPart(a[i]);
    VecRestoreArrayRead(f.global_vec(), &a);
    return v;
}

Cells cells(const VariableSet& vars, const State& x)
{
    return {values(x[vars.index("h")]), values(x[vars.index("S")]), values(x[vars.index("Qv")]),
            values(x[vars.index("Qc")]), values(x[vars.index("Qr")])};
}

/// pi = h / (2 |c|) + b per cell, from the gradient of the energy.
std::vector<Real> pi_values(const MetriplecticSystem& sys, const State& x)
{
    Gradient g = sys.variables().make_gradient();
    sys.energy_gradient(x, g);
    return values(g[sys.variables().index("S")]);
}

Real q_sat(Real pi, Real s) { return kq0 * kH0 / (2 * pi) * std::exp(kalpha * (1 - s / kg)); }

/// The state of @p sim with vapour up to 50% off saturation on both sides, and cloud and rain in most cells:
/// condensation, full and partial evaporation all occur.
State disturbed_state(Simulation& sim)
{
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    State x = sim.state().copy();
    PetscInt first, n;
    VecGetOwnershipRange(x[vars.index("h")].global_vec(), &first, nullptr);
    VecGetLocalSize(x[vars.index("h")].global_vec(), &n);
    PetscScalar *h, *S, *Qv, *Qc, *Qr;
    auto array = [&x, &vars](const char* k, PetscScalar** a) { VecGetArray(x[vars.index(k)].global_vec(), a); };
    array("h", &h), array("S", &S), array("Qv", &Qv), array("Qc", &Qc), array("Qr", &Qr);
    for (PetscInt i = 0; i < n; ++i) {
        const PetscInt k = first + i;
        S[i] *= 1 + 0.02 * generic(k, 1);
        Qv[i] *= 1 + 0.5 * generic(k, 2);
        Qc[i] = h[i] * 1e-3 * std::max(0.0, generic(k, 3));
        Qr[i] = h[i] * 1e-3 * std::max(0.0, generic(k, 4));
    }
    auto restore = [&x, &vars](const char* k, PetscScalar** a) { VecRestoreArray(x[vars.index(k)].global_vec(), a); };
    restore("h", &h), restore("S", &S), restore("Qv", &Qv), restore("Qc", &Qc), restore("Qr", &Qr);
    return x;
}

/// A gradient with every entry of the size of the entropy gradient's (L / pi for the waters, 1 for S and h).
Gradient generic_gradient(const VariableSet& vars, unsigned seed)
{
    Gradient g = vars.make_gradient();
    for (std::size_t v = 0; v < vars.size(); ++v) {
        const Real scale = vars[v].name[0] == 'Q' ? kL / kH0 : 1;
        PetscInt first, n;
        PetscScalar* a;
        VecGetOwnershipRange(g[v].global_vec(), &first, nullptr);
        VecGetLocalSize(g[v].global_vec(), &n);
        VecGetArray(g[v].global_vec(), &a);
        for (PetscInt i = 0; i < n; ++i) a[i] = scale * generic(first + i, seed + static_cast<unsigned>(v));
        VecRestoreArray(g[v].global_vec(), &a);
    }
    return g;
}

Real vmax(const declib::Form& f)
{
    PetscReal v;
    VecNorm(f.global_vec(), NORM_INFINITY, &v);
    return v;
}

Real global_max(Real v)
{
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPIU_REAL, MPIU_MAX, PETSC_COMM_WORLD);
    return v;
}

Real global_sum(Real v)
{
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPIU_REAL, MPIU_SUM, PETSC_COMM_WORLD);
    return v;
}

std::string error_of(const Config& c)
{
    try {
        Simulation sim(PETSC_COMM_WORLD, c);
    } catch (const ConfigError& e) {
        return e.what();
    }
    return "";
}

class MoistShallowWater : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

// ---------------------------------------------------------------- the entropy

TEST_F(MoistShallowWater, EntropyGradientGivesTheTemperatureAndTheAffinity)
{
    Simulation sim(PETSC_COMM_WORLD, config(curl_form("twisted-on-primal", "ratio-of-means")));
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const State x = disturbed_state(sim);
    Gradient dS = vars.make_gradient();
    sys.entropy_gradient(x, dS);
    const Cells c = cells(vars, x);
    const auto pi = pi_values(sys, x);
    const auto y = values(dS[vars.index("S")]), a = values(dS[vars.index("Qv")]);
    Real worst = 0;
    for (std::size_t i = 0; i < c.h.size(); ++i) {
        const Real s = c.S[i] / c.h[i], qv = c.Qv[i] / c.h[i];
        worst = std::max(worst, std::abs(y[i] - std::exp(kalpha * (1 - s / kg))) / y[i]);
        // dS/dQv - dS/dQc + L / T = 2 L / (q0 H0) (q_sat - q_v), with T = pi / (dS/dS).
        const Real A = a[i] + kL * y[i] / pi[i], expected = 2 * kL / (kq0 * kH0) * (q_sat(pi[i], s) - qv);
        worst = std::max(worst, std::abs(A - expected) / std::abs(a[i]));
    }
    EXPECT_LT(global_max(worst), 1e-13);
    EXPECT_EQ(vmax(dS[vars.index("Qc")]), 0);
    EXPECT_EQ(vmax(dS[vars.index("v")]), 0);
    // The energy holds -L per mass of vapour.
    Gradient dH = vars.make_gradient();
    sys.energy_gradient(x, dH);
    VecShift(dH[vars.index("Qv")].global_vec(), kL);
    EXPECT_LT(vmax(dH[vars.index("Qv")]), 1e-10);
}

TEST_F(MoistShallowWater, BracketsConserveTheEntropyWithItsEdgeValues)
{
    // <dS, J dH>, the rate of the total entropy along the Poisson brackets, against the size of its terms.
    const auto rate = [](const Model& m) {
        Simulation sim(PETSC_COMM_WORLD, config(m));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = disturbed_state(sim);
        State xdot = vars.make_state();
        sys.rhs_terms(0, x, xdot, sys.select_terms({"model"}, "test", {"phase-change"}));
        Gradient dS = vars.make_gradient(), dH = vars.make_gradient();
        sys.entropy_gradient(x, dS);
        sys.energy_gradient(x, dH);
        Real size = 0, energy_size = 0;
        for (std::size_t i = 0; i < vars.size(); ++i) {
            declib::Form t = xdot[i].copy();
            PetscReal n;
            VecPointwiseMult(t.global_vec(), xdot[i].global_vec(), dS[i].global_vec());
            VecNorm(t.global_vec(), NORM_1, &n);
            size += n;
            VecPointwiseMult(t.global_vec(), xdot[i].global_vec(), dH[i].global_vec());
            VecNorm(t.global_vec(), NORM_1, &n);
            energy_size += n;
        }
        EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-13 * energy_size) << m.name;
        return std::abs(sys.pair(xdot, dS)) / size;
    };
    for (const auto& m : entropy_conserving_models()) EXPECT_LT(rate(m), 1e-13) << m.name;
    // Other edge values change it by their truncation error.
    for (const auto& m : {curl_form("twisted-on-primal", "ratio-of-means"), lie_poisson("weno3", false)})
        EXPECT_GT(rate(m), 1e-9) << m.name;
}

TEST_F(MoistShallowWater, EntropyConservingValuesKeepAUniformBuoyancy)
{
    for (const auto& m : entropy_conserving_models()) {
        Config c = config(m);
        c.set("initial-conditions.params", "{f: 6.147e-5, c: 0.0}");
        c.set("model.hamiltonian.topography", "0.0");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        // S = g h cell by cell.
        State x = sim.state().copy(), xdot = vars.make_state();
        VecCopy(x[vars.index("h")].global_vec(), x[vars.index("S")].global_vec());
        VecScale(x[vars.index("S")].global_vec(), kg);
        sys.rhs_terms(0, x, xdot, sys.select_terms({"model"}, "test", {"phase-change"}));
        const Real size = vmax(xdot[vars.index("S")]);
        EXPECT_GT(size, 0);
        VecAXPY(xdot[vars.index("S")].global_vec(), -kg, xdot[vars.index("h")].global_vec());
        EXPECT_LT(vmax(xdot[vars.index("S")]), 1e-11 * size) << m.name;
    }
}

TEST_F(MoistShallowWater, EntropyConservingBuoyancyIsSmoothInTheJump)
{
    // F(d) = d coth d - 1 and its first two derivatives, from jumps of zero to jumps far above those of a flow.
    Simulation sim(PETSC_COMM_WORLD, config(entropy_conserving_models().front()));
    const auto& sys = metriplectic(sim);
    const auto& S = dynamic_cast<const MoistShallowWaterEntropy&>(*sys.entropy_functional());
    const auto space = sim.state()[sys.variables().index("h")].space_ptr();
    const auto jump = declib::Expr::argument(space, "jump");
    const auto G = declib::ComposedOperator::create({S.entropy_conserving_buoyancy(jump, [](const declib::Expr& e) { return 0.0 * e; }, [](const declib::Expr& e) { return e; })}, {jump}, "s_e");
    declib::Form x = space->zeros(), one = space->zeros(), f = space->zeros(), f1 = space->zeros(), f2 = space->zeros();
    one.fill(1.0);
    for (const Real d : {0.0, 1e-12, 1e-8, 1e-4, 0.01, 0.3, 1.0, 3.0, 12.0, 40.0}) {
        SCOPED_TRACE(d);
        const Real per_jump = kalpha / (2 * kg);
        x.fill(d / per_jump);
        G->apply(std::vector<const declib::Form*>{&x}, std::vector<declib::Form*>{&f});
        G->apply_jacobian(x, one, f1);
        G->apply_second_derivative(x, one, one, f2);
        // By series where d is small, else by the closed forms.
        const Real c = 1 / std::tanh(d), q = c * c - 1; // coth d and 1 / sinh^2 d
        const bool small = d <= 0.01;
        const Real F = small ? d * d / 3 - std::pow(d, 4) / 45 : d * c - 1;
        const Real F1 = small ? 2 * d / 3 - 4 * std::pow(d, 3) / 45 : c - d * q;
        const Real F2 = small ? 2.0 / 3 - 12 * d * d / 45 : 2 * q * (d * c - 1);
        const Real k = -kg / kalpha;
        for (const Real v : values(f)) EXPECT_NEAR(v, k * F, 1e-12);
        for (const Real v : values(f1)) EXPECT_NEAR(v, k * F1 * per_jump, 1e-12);
        for (const Real v : values(f2)) EXPECT_NEAR(v / (k * per_jump * per_jump), F2, 1e-8);
    }
}

// ---------------------------------------------------------------- the bracket

TEST_F(MoistShallowWater, PhaseChangeIsSymmetricPositiveAndDegenerateOnTheEnergy)
{
    for (const auto& m : {curl_form("twisted-on-primal", "ratio-of-means"), curl_form("straight-on-primal", "ratio-of-means"),
                          lie_poisson("centered", false)}) {
        Simulation sim(PETSC_COMM_WORLD, config(m));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = disturbed_state(sim);
        const Gradient a = generic_gradient(vars, 1), b = generic_gradient(vars, 21);
        Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
        sys.energy_gradient(x, dH);
        sys.entropy_gradient(x, dS);
        const Real aa = sys.metric_bilinear(x, a, a), bb = sys.metric_bilinear(x, b, b), ab = sys.metric_bilinear(x, a, b);
        EXPECT_GT(aa, 0) << m.name;
        EXPECT_GT(bb, 0) << m.name;
        EXPECT_GT(sys.metric_bilinear(x, dS, dS), 0) << m.name;
        EXPECT_LT(std::abs(ab - sys.metric_bilinear(x, b, a)), 1e-13 * std::sqrt(aa * bb)) << m.name;
        EXPECT_LE(std::abs(ab), std::sqrt(aa * bb)) << m.name;
        // (A, H) = 0, against the size of the forces that cancel in it: N[H] = -L + L, N[a] of the same size.
        EXPECT_LT(std::abs(sys.metric_bilinear(x, a, dH)), 1e-13 * aa * kH0) << m.name;
    }
}

TEST_F(MoistShallowWater, PhaseChangeRelaxesToSaturationAndConservesWaterAndEnergyPerCell)
{
    for (const auto& m : {curl_form("straight-on-primal", "ratio-of-means"), lie_poisson("centered", false)}) {
        Simulation sim(PETSC_COMM_WORLD, config(m));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = disturbed_state(sim);
        State xdot = vars.make_state();
        sys.rhs_terms(0, x, xdot, sys.select_terms({"phase-change"}, "test"));
        EXPECT_EQ(vmax(xdot[vars.index("h")]), 0) << m.name;
        EXPECT_EQ(vmax(xdot[0]), 0) << m.name; // the momentum variable
        const Cells c = cells(vars, x), t = cells(vars, xdot);
        const auto pi = pi_values(sys, x);
        Real rates = 0, water = 0, energy = 0, scale = 0, entropy = 0;
        int branches[4] = {0, 0, 0, 0};
        for (std::size_t i = 0; i < c.h.size(); ++i) {
            const Real h = c.h[i], qv = c.Qv[i] / h, qc = c.Qc[i] / h, qr = c.Qr[i] / h;
            const Real off = q_sat(pi[i], c.S[i] / h) - qv;
            const Real cloud = h * (off <= 0 ? off : std::min(off, qc)) / 900.0;
            const Real rain = h * (off <= 0 ? 0.0 : std::min(off, qr)) / 3600.0;
            ++branches[off <= 0 ? 0 : qc == 0 ? 1 : qc < off ? 2 : 3];
            rates = std::max({rates, std::abs(t.Qc[i] + cloud), std::abs(t.Qr[i] + rain)});
            water = std::max(water, std::abs(t.Qv[i] + t.Qc[i] + t.Qr[i]));
            energy = std::max(energy, std::abs(pi[i] * t.S[i] - kL * t.Qv[i]) / kL);
            scale = std::max(scale, h * qv / 900.0);
            // N J of both reactions, the entropy produced.
            entropy += 2 * kL / (kq0 * kH0) * off * (cloud + rain);
        }
        for (int k : branches) EXPECT_GT(global_sum(k), 0); // condensing, dry, short of cloud, enough cloud
        EXPECT_LT(global_max(rates), 1e-13 * global_max(scale)) << m.name;
        EXPECT_LT(global_max(water), 1e-15 * global_max(scale)) << m.name;
        EXPECT_LT(global_max(energy), 1e-14 * global_max(scale)) << m.name;
        entropy = global_sum(entropy);
        Gradient dS = vars.make_gradient();
        sys.entropy_gradient(x, dS);
        EXPECT_NEAR(sys.pair(xdot, dS) / entropy, 1, 1e-11) << m.name;
        StatsRow row;
        sys.statistics(0, x, row);
        EXPECT_NEAR(row.get("entropy_production_phase-change") / entropy, 1, 1e-11) << m.name;
    }
}

TEST_F(MoistShallowWater, TendencyIsTheSumOfItsTermsAndHasItsDerivatives)
{
    for (const auto& m : {curl_form("twisted-on-primal", "entropy-conserving"), lie_poisson("centered", true)}) {
        Simulation sim(PETSC_COMM_WORLD, config(m));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = disturbed_state(sim);
        State all = vars.make_state(), part = vars.make_state();
        sys.rhs(0, x, all);
        const Real size = all.norm2();
        sys.rhs_terms(0, x, part, sys.select_terms({"model"}, "test", {"phase-change"}));
        all.axpy(-1, part);
        EXPECT_GT(all.norm2(), 0);
        sys.rhs_terms(0, x, part, sys.select_terms({"phase-change"}, "test"));
        all.axpy(-1, part);
        EXPECT_LT(all.norm2(), 1e-14 * size) << m.name;
        EXPECT_EQ(sys.linearization_obstacle(), "") << m.name;
        // The Jacobian against central differences, in a direction relative to the state, variable by variable.
        State d = x.copy(), jd = vars.make_state();
        for (std::size_t v = 0; v < vars.size(); ++v) {
            PetscInt first, n;
            PetscScalar* a;
            VecGetOwnershipRange(d[v].global_vec(), &first, nullptr);
            VecGetLocalSize(d[v].global_vec(), &n);
            VecGetArray(d[v].global_vec(), &a);
            for (PetscInt i = 0; i < n; ++i) a[i] *= generic(first + i, 40 + static_cast<unsigned>(v));
            VecRestoreArray(d[v].global_vec(), &a);
        }
        if (sys.linearization_quality() == LinearizationQuality::Approximate) continue;
        sys.linearization(0, x)->apply(d, jd);
        const Real e = 1e-6;
        State xp = x.copy(), xm = x.copy(), fp = vars.make_state(), fm = vars.make_state();
        xp.axpy(e, d);
        xm.axpy(-e, d);
        sys.rhs(0, xp, fp);
        sys.rhs(0, xm, fm);
        fp.axpy(-1, fm);
        fp.scale(0.5 / e);
        fp.axpy(-1, jd);
        for (std::size_t v = 0; v < vars.size(); ++v)
            EXPECT_LT(fp[v].norm2(), 1e-6 * jd[v].norm2()) << m.name << " " << vars[v].name;
    }
}

// ---------------------------------------------------------------- saturation adjustment

TEST_F(MoistShallowWater, AdjustmentReachesSaturationAtTheEnergyAndWaterOfTheCell)
{
    Config c = config(curl_form("twisted-on-primal", "ratio-of-means"));
    c.set("model.metric_brackets", "[{type: phase-change, condensation: {tau: 0.0}}]");
    c.set("timestepping", kSplit);
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const State x0 = disturbed_state(sim);
    const Cells a = cells(vars, x0);
    const auto pi = pi_values(sys, x0);
    for (int iterations : {1, 2, 4, 6}) {
        State x = x0.copy();
        phase_change(sys).advance(x, 400.0, iterations);
        const Cells b = cells(vars, x);
        Real water = 0, energy = 0, negative = 0, residual = 0, published = 0, less_entropy = 0;
        int dry = 0, saturated = 0;
        for (std::size_t i = 0; i < a.h.size(); ++i) {
            const Real h = a.h[i], s0 = a.S[i] / h, q0 = a.Qv[i] / h, s = b.S[i] / h, qv = b.Qv[i] / h, qc = b.Qc[i] / h;
            const Real q = q_sat(pi[i], s0);
            water = std::max(water, std::abs(b.Qv[i] + b.Qc[i] - a.Qv[i] - a.Qc[i]) / a.Qv[i]);
            energy = std::max(energy, std::abs(pi[i] * (s - s0) - kL * (qv - q0)) / (kL * q0));
            negative = std::max(negative, -b.Qc[i]);
            // Saturated, or below saturation without cloud.
            const Real off = (qv - q_sat(pi[i], s)) / q;
            residual = std::max(residual, b.Qc[i] == 0 ? std::max(off, 0.0) : std::abs(off));
            ++(b.Qc[i] == 0 ? dry : saturated);
            // The linearized adjustment: gamma (q_v - q_sat), gamma = 1 / (1 + alpha L q_sat / (g pi)).
            const Real e = std::max((q0 - q) / (1 + kalpha * kL * q / (kg * pi[i])), -a.Qc[i] / h);
            published = std::max(published, std::abs(qc - a.Qc[i] / h - e) / q0);
            const auto eta = [](Real s_, Real qv_) {
                return kg / kalpha * (1 - std::exp(kalpha * (1 - s_ / kg))) - kL / (kq0 * kH0) * qv_ * qv_;
            };
            less_entropy = std::max(less_entropy, eta(s0, q0) - eta(s, qv));
        }
        EXPECT_LT(global_max(water), 1e-15);
        EXPECT_LT(global_max(energy), 1e-13);
        EXPECT_EQ(global_max(negative), 0);
        EXPECT_GT(global_sum(dry), 0);
        EXPECT_GT(global_sum(saturated), 0);
        EXPECT_LT(global_max(less_entropy), 1e-14);
        EXPECT_LT(global_max(residual), iterations == 1 ? 1e-1 : iterations == 2 ? 1e-2 : iterations == 4 ? 1e-9 : 1e-14)
            << iterations << " iterations";
        if (iterations == 1) EXPECT_LT(global_max(published), 1e-14);
        for (const char* k : {"h", "v", "Qr"}) {
            declib::Form d = x[vars.index(k)].copy();
            VecAXPY(d.global_vec(), -1, x0[vars.index(k)].global_vec());
            EXPECT_EQ(vmax(d), 0) << k;
        }
    }
}

TEST_F(MoistShallowWater, StepsOfTheAdjustmentConvergeToTheRelaxation)
{
    // Backward Euler for both reactions against small Runge-Kutta steps of the tendency: first order in dt;
    // and with tau -> 0 to the adjustment, first order in tau.
    const auto system = [](const std::string& condensation, const std::string& rain) {
        Config c = config(curl_form("twisted-on-primal", "ratio-of-means"));
        c.set("mesh.cells", "[8, 8]");
        c.set("model.metric_brackets", "[{type: phase-change, condensation: {tau: " + condensation + "}, rain_evaporation: {tau: " +
                                           rain + "}}]");
        c.set("timestepping", kSplit);
        return std::make_unique<Simulation>(PETSC_COMM_WORLD, c);
    };
    const auto distance = [](State a, const State& b) {
        a.axpy(-1, b);
        return a.norm2();
    };
    const auto sim = system("900.0", "3600.0");
    const auto& sys = metriplectic(*sim);
    const State x0 = disturbed_state(*sim);
    const auto only = sys.select_terms({"phase-change"}, "test");
    const Real T = 600;
    State exact = x0.copy();
    {
        const int n = 400;
        State k = x0.copy(), mid = x0.copy();
        for (int i = 0; i < n; ++i) {
            sys.rhs_terms(0, exact, k, only);
            VecCopy(exact.global_vec(), mid.global_vec());
            mid.axpy(0.5 * T / n, k);
            sys.rhs_terms(0, mid, k, only);
            exact.axpy(T / n, k);
        }
    }
    Real err[2];
    for (int r = 0; r < 2; ++r) {
        State x = x0.copy();
        const int n = 8 << r;
        for (int i = 0; i < n; ++i) phase_change(sys).advance(x, T / n, 6);
        err[r] = distance(std::move(x), exact);
    }
    EXPECT_NEAR(std::log2(err[0] / err[1]), 1, 0.1) << err[0] << " " << err[1];

    // x0 advanced by the phase changes of another run, whose forms live on a mesh of their own.
    const auto advanced = [&x0, T](const Simulation& other) {
        const auto& osys = metriplectic(other);
        State y = osys.variables().make_state(), out = x0.copy();
        VecCopy(x0.global_vec(), y.global_vec());
        phase_change(osys).advance(y, T, 6);
        VecCopy(y.global_vec(), out.global_vec());
        return out;
    };
    const State adjusted = advanced(*system("0.0", "0.0"));
    Real off[2];
    int r = 0;
    for (const char* tau : {"1.0", "0.5"}) {
        off[r++] = distance(advanced(*system(tau, tau)), adjusted);
    }
    EXPECT_NEAR(off[0] / off[1], 2, 0.02);
}

TEST_F(MoistShallowWater, SaturatedStartStaysAsItIs)
{
    Config c = config(curl_form("twisted-on-primal", "ratio-of-means"));
    c.set("model.metric_brackets", "[{type: phase-change, condensation: {tau: 0.0}, initial_relative_humidity: 1.0}]");
    c.set("timestepping", kSplit);
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    State x = sim.state().copy();
    phase_change(sys).advance(x, 400.0, 4);
    // The start and the adjustment round s = S / h differently, by an ulp or two, and q_sat ~ exp(alpha (1 - s / g))
    // makes alpha = 20 times that of it.
    const Real rounding = 2 * 20 * std::numeric_limits<Real>::epsilon();
    EXPECT_LT(vmax(x[vars.index("Qc")]), rounding * vmax(x[vars.index("Qv")]));
}

// ---------------------------------------------------------------- runs

TEST_F(MoistShallowWater, SplitRunConservesEnergyAndRaisesTheEntropy)
{
    // The energy-conserving method for the brackets, in v with exact quadrature, and the adjustment: both parts
    // conserve the energy with its latent part, the first keeps the entropy to its time error.
    for (const char* mapping : {"twisted-on-primal", "straight-on-primal"}) {
        Config c = config(curl_form(mapping, "entropy-conserving"));
        c.set("model.metric_brackets", "[{type: phase-change, condensation: {tau: 0.0}}]");
        c.set("timestepping",
              "{method: split, dt: 600.0, num_steps: 6, split: {scheme: lie, groups: [{terms: [model], method: energy-conserving, "
              "energy-conserving: {rtol: 1e-13, atol: 1e-30}}, {terms: [phase-change], method: saturation-adjustment}]}}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto& h = sim.history();
        EXPECT_LT(std::abs(h.back().get("energy_change")), 2e-13) << mapping;
        EXPECT_GT(h.back().get("total_cloud"), 0) << mapping;
        for (std::size_t i = 1; i < h.size(); ++i) EXPECT_GT(h[i].get("entropy"), h[i - 1].get("entropy")) << mapping << " " << i;
        for (const char* k : {"mass_h", "total_water"})
            EXPECT_LT(std::abs(h.back().get(k) - h.front().get(k)), 1e-13 * h.front().get(k)) << mapping << " " << k;
    }
}

TEST_F(MoistShallowWater, RainFormationMovesCloudAboveTheThreshold)
{
    Config c = config(lie_poisson("centered", false));
    c.set("model.forcings", "[{type: rain-formation, rate: 1.0e-3, threshold: 5.0e-4}]");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const State x = disturbed_state(sim);
    State xdot = vars.make_state();
    sys.rhs_terms(0, x, xdot, sys.select_terms({"rain-formation"}, "test"));
    const Cells a = cells(vars, x), t = cells(vars, xdot);
    Real worst = 0, scale = 0;
    for (std::size_t i = 0; i < a.h.size(); ++i) {
        const Real j = 1e-3 * std::max(a.Qc[i] - 5e-4 * a.h[i], 0.0);
        worst = std::max({worst, std::abs(t.Qr[i] - j), std::abs(t.Qc[i] + t.Qr[i])});
        scale = std::max(scale, j);
    }
    EXPECT_GT(global_max(scale), 0);
    EXPECT_LT(global_max(worst), 1e-14 * global_max(scale));
    Gradient dS = vars.make_gradient(), dH = vars.make_gradient();
    sys.entropy_gradient(x, dS);
    sys.energy_gradient(x, dH);
    EXPECT_EQ(sys.pair(xdot, dS), 0);
    EXPECT_EQ(sys.pair(xdot, dH), 0);
}

// ---------------------------------------------------------------- configuration

TEST_F(MoistShallowWater, ConfigurationErrorsNameTheKey)
{
    const auto fails = [](const std::string& key, const std::string& value, const std::string& expect) {
        Config c = config(curl_form("twisted-on-primal", "ratio-of-means"));
        c.set(key, value);
        const std::string message = error_of(c);
        EXPECT_NE(message.find(expect), std::string::npos) << key << ": " << message;
    };
    fails("model.hamiltonian.latent_energy", "0.0", "latent_energy");
    fails("model.hamiltonian.latent_energy", "-1.0", "latent_energy");
    fails("model.hamiltonian", "{type: thermal-shallow-water, latent_energy: 1.0}", "latent_energy");
    fails("model.entropy.q0", "0.0", "model.entropy.q0");
    fails("model.entropy.family", "ideal-gas", "model.entropy.family");
    fails("model.entropy", "{type: total-entropy, variable: S}", "moist-shallow-water");
    fails("model.metric_brackets", "[{type: phase-change}]", "condensation");
    fails("model.metric_brackets", "[{type: phase-change, condensation: {tau: -1.0}}]", "condensation.tau");
    fails("model.metric_brackets", "[{type: phase-change, condensation: {}}]", "condensation");
    // Instantaneous reactions need their own integrator, and that integrator needs the reactions alone.
    fails("model.metric_brackets", "[{type: phase-change, condensation: {tau: 0.0}}]", "condensation.tau is 0");
    fails("timestepping.method", "saturation-adjustment", "phase-change");
    fails("timestepping",
          "{method: split, dt: 1.0, num_steps: 1, split: {groups: [{terms: [model, phase-change], method: saturation-adjustment}]}}",
          "phase-change");
    fails("timestepping", "{method: split, dt: 1.0, num_steps: 1, split: {groups: [{terms: [phase-change], method: euler}]}}",
          "'model' must be in exactly one group");
    fails("timestepping",
          "{method: split, dt: 1.0, num_steps: 1, split: {groups: [{terms: [model, phase-change], method: rk4}, "
          "{terms: [phase-change], method: euler}]}}",
          "'phase-change' must be in exactly one group");
    fails("model.forcings", "[{type: rain-formation}]", "model.forcings[0].rate");
    // pi = H / 2 + b must be positive.
    fails("model.hamiltonian.topography", "-400.0", "h / 2 + b > 0");
    // The entropy-conserving edge values belong to the entropy.
    for (const Model& m : {curl_form("twisted-on-primal", "entropy-conserving"), lie_poisson("weno3", true)}) {
        Config c = config(m);
        c.set("model.hamiltonian", "{type: thermal-shallow-water}");
        c.set("model.entropy", "null");
        c.set("model.metric_brackets", "null");
        EXPECT_NE(error_of(c).find("moist-shallow-water"), std::string::npos) << m.name << ": " << error_of(c);
    }
}
