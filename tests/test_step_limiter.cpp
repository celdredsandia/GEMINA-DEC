// The key step_limiter and energy-conserving with solver: sweeps for thermal shallow water: bounds in every step for any
// number of sweeps, energy closed by the velocity, water that diffuses and changes phase up to its equilibrium, in
// curl form on both mappings and
// in Lie-Poisson form, periodic and with walls. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <petscvec.h>

#include "curl_form_case.hpp"
#include "declib/declib.hpp"
#include "gemina/brackets/phase_change.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/step_tape.hpp"
#include "gemina/time/integrator.hpp"
#include "gemina/time/tableaux.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

constexpr Real pi = std::numbers::pi;

const char* const kModel = R"(
mesh: {dim: 2, cells: [16, 12], lengths: [1.0, 0.75], periodic: true, grid_mapping: twisted-on-primal, stencil_width: 3}
model:
  poisson_brackets: []
  hamiltonian: {type: moist-thermal-shallow-water, latent_energy: 0.3, topography: {shape: gaussian, width: 0.2, amplitude: 0.1}}
  entropy: {type: moist-shallow-water, q0: 0.2, H0: 1.0, g: 1.0, alpha: 2.0}
initial-conditions: {name: density-wave, params: {tracers: {Qv: {shape: constant, value: 0.5}, Qc: {shape: constant, value: 0.1}, Qr: {shape: constant, value: 0}}}}
timestepping: {method: energy-conserving, dt: 1.0e-3, num_steps: 1, energy-conserving: {solver: sweeps, sweeps: 3, quadrature_points: 3}}
)";

struct Model {
    std::string name, mapping, periodic;
    bool curl_form;
};

std::vector<Model> models()
{
    std::vector<Model> out;
    for (const char* p : {"[true, true]", "[true, false]", "[false, false]"}) {
        for (const auto& m : kMappings) out.push_back({"curl-form " + m + " " + p, m, p, true});
        out.push_back({std::string("lie-poisson ") + p, "twisted-on-primal", p, false});
    }
    return out;
}

/// The model with @p limiter (a step_limiter block, or empty) and upwind-biased face values of the densities.
Config config(const Model& m, const std::string& limiter, const std::string& metric = "", const std::string& scheme = "weno3")
{
    Config c = Config::load_string(kModel);
    c.set("mesh.grid_mapping", m.mapping);
    c.set("mesh.periodic", m.periodic);
    std::string b;
    if (m.curl_form)
        b = scheme == "centered" ? "{type: curl-form, coriolis: 2.0"
                                 : "{type: curl-form, coriolis: 2.0, transport: {buoyancy: " + scheme + ", tracers: " + scheme + "}";
    else
        b = "{type: lie-poisson, coriolis: 2.0, transport: {reconstruction: " + scheme + "}";
    c.set("model.poisson_brackets", "[" + b + (limiter.empty() ? "" : ", step_limiter: " + limiter) + "}]");
    if (!metric.empty()) c.set("model.metric_brackets", "[" + metric + "]");
    return c;
}

/// @p c with rain formation, inside the step.
Config with_rain(Config c, const std::string& rate, const std::string& threshold)
{
    c.set("model.forcings", "[{type: rain-formation, rate: " + rate + ", threshold: " + threshold + "}]");
    c.set("timestepping.energy-conserving.forcings", "midpoint");
    return c;
}

const char* const kEveryBound =
    "{default: {bounds: local}, per_variable: {Qv: {bounds: positive}, Qr: {bounds: global, lower: 0.0, upper: 1.0}}}";

std::unique_ptr<Integrator> sweeps(const MetriplecticSystem& sys, const std::string& number, const std::string& more = "")
{
    // The energy of the momentum is not a polynomial and needs a number of quadrature points.
    const std::string points = sys.variables().contains("m") ? ", quadrature_points: 3" : "";
    const Config block = Config::load_string("{solver: sweeps, max_iterations: 200, sweeps: " + number + points + more + "}");
    auto method = IntegratorRegistry::instance().create("energy-conserving", "timestepping.method", block);
    check_integrator(*method, sys, "timestepping.method");
    return method;
}

/// The Runge-Kutta method @p name, with @p block for its own keys.
std::unique_ptr<Integrator> runge_kutta(const MetriplecticSystem& sys, const std::string& name, const std::string& block = "{}")
{
    auto method = IntegratorRegistry::instance().create(name, "timestepping.method", Config::load_string(block));
    check_integrator(*method, sys, "timestepping.method");
    return method;
}

/// Linear drag on the velocity or the momentum, a forcing that does work.
class Drag final : public Forcing {
public:
    [[nodiscard]] std::string name() const override { return "test-drag"; }
    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"h"}; }
    void bind(const VariableSet& vars, const Hamiltonian&) override { index_ = vars.index(vars.contains("v") ? "v" : "m"); }
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs&) const override
    {
        std::vector<declib::Expr> f(x.size());
        f[index_] = -3.0 * x[index_];
        return f;
    }

private:
    std::size_t index_ = 0;
};

using Field = std::function<Real(Real, Real)>;

/// Cell integrals of a density, as its value in the middle of a cell times the area (so that signs and ratios are exact).
declib::Form density(const declib::SpacePtr& V, const Field& f)
{
    declib::Form out = V->from_function([&f](std::span<const Real> x, std::span<Scalar> o) { o[0] = f(x[0], x[1]); });
    return out;
}

bool inside(Real x, Real y, Real x0, Real y0) { return std::abs(x - x0) < 0.16 && std::abs(y - y0) < 0.16; }

/// A flow with speeds up to about @p speed in a uniform @p wind along x (then over a uniform depth), and patches of
/// buoyancy, vapour, cloud and rain on nothing.
State patches(const MetriplecticSystem& sys, Real speed, bool smooth = false, Real wind = 0)
{
    const auto& vars = sys.variables();
    State x = vars.make_state();
    const Field h = [wave = wind == 0 ? 0.2 : 0.0](Real a, Real b) { return 1 + wave * std::sin(2 * pi * a) * std::cos(2 * pi * b / 0.75); };
    for (std::size_t i = 0; i < vars.size(); ++i) {
        const std::string& name = vars[i].name;
        if (name == "v" || name == "m") {
            const auto u = [&, momentum = name == "m"](std::span<const Real> p, std::span<Scalar> o) {
                const Real w = speed * (momentum ? h(p[0], p[1]) : 1);
                o[0] = wind * (momentum ? h(p[0], p[1]) : 1) + w * (0.3 + std::sin(2 * pi * p[0]) * std::cos(pi * p[1] / 0.75));
                o[1] = w * std::cos(2 * pi * p[0] + 0.7) * std::sin(2 * pi * p[1] / 0.75);
            };
            x[i] = name == "v" ? vars.space(name)->from_function(u, declib::FieldKind::OneForm) : vars.space(name)->from_function(u);
        } else if (vars[i].boundary) {
            x[i].fill(0);
        } else {
            x[i] = density(vars.space(name), h);
            declib::Form c = density(vars.space(name), [&](Real a, Real b) {
                const Real wave = 0.5 + 0.2 * std::sin(2 * pi * (a + b / 0.75));
                if (name == "h") return 1.0;
                if (name == "S") return smooth ? 0.5 + wave : (inside(a, b, 0.4, 0.3) ? 1.2 : 1.0);
                if (smooth) return wave;
                if (name == "Qv") return inside(a, b, 0.5, 0.4) ? 1.0 : 0.0;
                if (name == "Qc") return inside(a, b, 0.3, 0.5) ? 0.8 : 0.1;
                return inside(a, b, 0.7, 0.2) ? 1.0 : 0.0;
            });
            // The mean of c over a cell takes the place of a step inside it.
            const declib::Form one = density(vars.space(name), [](Real, Real) { return 1.0; });
            VecPointwiseDivide(c.global_vec(), c.global_vec(), one.global_vec());
            VecPointwiseMult(x[i].global_vec(), x[i].global_vec(), c.global_vec());
        }
    }
    sys.hamiltonian().constrain(x, {vars.contains("v") ? vars.index("v") : vars.index("m")});
    return x;
}

/// The values of @p x as a state of @p sys, the same model built again.
State on(const MetriplecticSystem& sys, const State& x)
{
    State y = sys.variables().make_state();
    VecCopy(x.global_vec(), y.global_vec());
    return y;
}

declib::Form ratio(const State& x, std::size_t a, std::size_t h)
{
    declib::Form c = x[a].copy();
    VecPointwiseDivide(c.global_vec(), x[a].global_vec(), x[h].global_vec());
    return c;
}

Real least(const declib::Form& f)
{
    PetscReal v = 0;
    VecMin(f.global_vec(), nullptr, &v);
    return v;
}

Real most(const declib::Form& f)
{
    PetscReal v = 0;
    VecMax(f.global_vec(), nullptr, &v);
    return v;
}

/// How far @p c leaves the range of @p before over each cell and its neighbours.
Real outside_neighbours(const declib::Form& c, const declib::Form& before)
{
    Real worst = 0;
    for (const auto e : {declib::Extremum::Minimum, declib::Extremum::Maximum}) {
        const auto op = declib::NeighbourExtremum::create(c.space_ptr(), e);
        declib::Form bound = c.space_ptr()->zeros();
        op->apply({&before}, bound);
        bound.axpy(-1, c);
        worst = std::max(worst, e == declib::Extremum::Minimum ? most(bound) : -least(bound));
    }
    return worst;
}

StatsRow statistics(const Integrator& method, const MetriplecticSystem& sys, const State& x)
{
    StatsRow row = bracket_statistics(sys, x);
    method.statistics(row);
    return row;
}

/// The statistics of the metric brackets.
StatsRow metric_statistics(const MetriplecticSystem& sys, const State& x)
{
    StatsRow row;
    for (const auto& b : sys.metric_brackets()) b->statistics(x, row);
    return row;
}

Real relative_energy_change(const MetriplecticSystem& sys, const State& x, Real before) { return std::abs(sys.energy(x) / before - 1); }

/// @p x without the symmetries of its waves, where limiters switch.
void break_symmetries(State& x)
{
    State r = x.copy();
    randomize(r, 11);
    r.scale(0.05);
    VecShift(r.global_vec(), 1);
    VecPointwiseMult(x.global_vec(), x.global_vec(), r.global_vec());
}

/// Evaluates the graphs built during its life node by node: the kernels of derivatives take minutes to compile and serve
/// no other test.
class EvaluationPerNode {
public:
    EvaluationPerNode()
    {
        PetscOptionsGetString(nullptr, nullptr, "-declib_kernels", before_, sizeof before_, &set_);
        PetscOptionsSetValue(nullptr, "-declib_kernels", "pernode");
    }
    ~EvaluationPerNode()
    {
        if (set_) PetscOptionsSetValue(nullptr, "-declib_kernels", before_);
        else PetscOptionsClearValue(nullptr, "-declib_kernels");
    }
    EvaluationPerNode(const EvaluationPerNode&) = delete;
    EvaluationPerNode& operator=(const EvaluationPerNode&) = delete;

private:
    char before_[32] = {0};
    PetscBool set_ = PETSC_FALSE;
};

/// The derivatives of the bounded stage with @p c about the middle of a step from @p x0.
struct StageDerivatives {
    std::vector<Real> tangent; ///< Largest relative difference to central differences, per part of the tendency.
    Real adjoint = 0;          ///< Defect of the transpose over the sum of the magnitudes of the pairing's terms.
    Real largest = 0;          ///< Largest entry of the transpose times a random form.
    Real theta = 1;            ///< The mean factor of the transport of vapour.
};

/// moist-diffusion with cross effects of all kinds, with diffusivities @p D.
std::vector<std::string> crossed(Real D)
{
    const std::string d = std::to_string(D), water = "{type: moist-diffusion, conductivity: " + std::to_string(D / 2) + ", vapour_diffusivity: " + d,
                      all = water + ", cloud_diffusivity: " + d + ", rain_diffusivity: " + d;
    return {water + ", correlations: {heat_vapour: 0.6}}", all + ", correlations: {vapour_cloud: 0.6, vapour_rain: -0.6}}",
            all + ", correlations: {heat_cloud: 0.8, heat_rain: -0.5}}",
            all + ", odd_correlations: {heat_vapour: 0.4, vapour_cloud: 0.5, vapour_rain: 0.4}}"};
}

enum class Water { Smooth, Steep, Empty, Saturated, UniformTotal };

StageDerivatives stage_derivatives(const Config& c, Water water, Real dt)
{
    const EvaluationPerNode per_node;
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    State x0 = patches(sys, 0.3, water == Water::Smooth);
    if (water == Water::Steep)
        for (const char* name : {"Qv", "Qc", "Qr"}) x0[vars.index(name)].axpy(0.1, x0[vars.index("h")]);
    if (water == Water::UniformTotal)
        VecWAXPY(x0[vars.index("Qv")].global_vec(), -1, x0[vars.index("Qc")].global_vec(), x0[vars.index("h")].global_vec());
    if (water == Water::UniformTotal) x0[vars.index("Qr")].fill(0);
    const bool saturated = water == Water::Saturated;
    if (water == Water::Smooth || water == Water::Steep) {
        break_symmetries(x0);
    }
    State x1 = x0.copy(), Y = x0.copy();
    const auto method = sweeps(sys, "3", vars.contains("v") ? ", quadrature_points: 3" : "");
    method->step(sys, x1, 0, dt);
    Y.scale(0.5);
    Y.axpy(0.5, x1);
    Gradient g = vars.make_gradient(), sigma = vars.make_gradient();
    if (saturated) Y[vars.index("Qv")].scale(0.5);
    sys.energy_gradient(Y, g);
    sys.entropy_gradient(Y, sigma);
    if (saturated) {
        // Coefficients at saturation and gradients of dry air, as averaged ones can be: rates over a distance of zero.
        sys.metric_brackets().back()->adjust_initial_state(Y);
        Y[vars.index("Qc")].fill(0);
        Y[vars.index("Qr")].fill(0);
    }
    const auto& G = sys.bounded_stage().graph();
    EXPECT_NE(G.derivative_quality(1), declib::DerivativeQuality::Approximate);
    const auto in = sys.bounded_stage().inputs(dt, x0, x1, Y, g, sigma);
    declib::MultiForm x(G.domains()), v(G.domains()), z(G.domains()), y(G.ranges()), above(G.ranges()), below(G.ranges()), w(G.ranges());
    for (std::size_t i = 0; i < in.size(); ++i) VecCopy(in[i]->global_vec(), x[i].global_vec());
    randomize(v, 3);
    VecPointwiseMult(v.global_vec(), v.global_vec(), x.global_vec());
    v[in.size() - 1].fill(0); // the switch for the first sweeps
    G.apply_jacobian(x, v, y, declib::Linearization::Piecewise);
    StageDerivatives out;
    out.theta = statistics(*method, sys, x1).get("mean_limiter_theta_Qv");
    randomize(w, 5);
    out.tangent.assign(vars.size(), 1);
    // The best of three, because a limiter may switch between the points of the larger ones.
    for (const Real eps : {1e-6, 1e-7, 1e-8}) {
        declib::MultiForm a = x.copy(), b = x.copy();
        a.axpy(eps, v);
        b.axpy(-eps, v);
        G.apply(a, above);
        G.apply(b, below);
        above.axpy(-1, below);
        above.scale(1 / (2 * eps));
        for (std::size_t i = 0; i < vars.size(); ++i) {
            above[i].axpy(-1, y[i]);
            out.tangent[i] = std::min(out.tangent[i], vars[i].boundary ? 0 : vmax(above[i]) / vmax(y[i]));
        }
    }
    for (std::size_t i = vars.size(); i < G.ranges()->size(); ++i) w[i].fill(0);
    G.apply_jacobian_transpose(x, w, z, declib::Linearization::Piecewise);
    PetscScalar forward = 0, reverse = 0;
    VecDot(w.global_vec(), y.global_vec(), &forward);
    VecDot(z.global_vec(), v.global_vec(), &reverse);
    // The terms of a pairing with random forms cancel, by four digits at times, so the pairing itself is no scale.
    VecPointwiseMult(w.global_vec(), w.global_vec(), y.global_vec());
    PetscReal terms = 0;
    VecNorm(w.global_vec(), NORM_1, &terms);
    out.adjoint = std::abs(forward - reverse) / terms;
    for (std::size_t i = 0; i + 1 < in.size(); ++i) out.largest = std::max(out.largest, vmax(z[i]));
    return out;
}

class StepLimiterTest : public ::testing::Test {
protected:
    static void SetUpTestSuite()
    {
        register_builtin_components();
        ForcingRegistry::instance().add(
            "test-drag", [](std::shared_ptr<const DecContext>, const Config&) { return std::make_unique<Drag>(); }, "tests only: linear drag");
    }
};

} // namespace

TEST_F(StepLimiterTest, EveryStepIsBoundedAndConservesEnergyForAnyNumberOfSweeps)
{
    for (const auto& m : models())
        for (const std::string number : {"3", "4", "converged"}) {
            SCOPED_TRACE(m.name + ", sweeps " + number);
            Simulation sim(PETSC_COMM_WORLD, config(m, kEveryBound));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t ih = vars.index("h"), iS = vars.index("S"), iv = vars.index("Qv"), ic = vars.index("Qc"), ir = vars.index("Qr");
            State x = patches(sys, 0.5);
            const auto method = sweeps(sys, number);
            std::vector<Real> totals;
            for (const std::size_t i : {ih, iS, iv, ic, ir}) totals.push_back(total(x[i]));
            const Real H = sys.energy(x), dt = 0.012;
            Real theta = 1;
            for (int n = 0; n < 6; ++n) {
                const declib::Form s0 = ratio(x, iS, ih), c0 = ratio(x, ic, ih);
                method->step(sys, x, n * dt, dt);
                EXPECT_GE(least(x[iv]), 0.0);
                EXPECT_GE(least(x[ir]), 0.0);
                EXPECT_LT(most(ratio(x, ir, ih)), 1 + 1e-12);
                EXPECT_LT(outside_neighbours(ratio(x, ic, ih), c0), 1e-12);
                // S is bounded up to the flux through the faces that turn after the third sweep.
                EXPECT_LT(outside_neighbours(ratio(x, iS, ih), s0), number == "3" ? 1e-12 : 1e-4);
                const StatsRow row = statistics(*method, sys, x);
                EXPECT_LT(row.get("max_outflow_number"), 1);
                EXPECT_GT(row.get("max_outflow_number"), 0.05);
                theta = std::min(theta, row.get("mean_limiter_theta_Qv"));
                if (number == "converged") {
                    EXPECT_EQ(row.get("solver_unconverged"), 0);
                } else {
                    EXPECT_LT(std::abs(row.get("energy_closure")), 1e-2);
                }
            }
            EXPECT_LT(theta, 0.999); // the limiter had work to do
            EXPECT_LT(relative_energy_change(sys, x, H), number == "converged" ? 1e-10 : 1e-13);
            std::size_t k = 0;
            for (const std::size_t i : {ih, iS, iv, ic, ir}) {
                EXPECT_NEAR(total(x[i]), totals[k], 1e-13 * std::abs(totals[k])) << vars[i].name;
                ++k;
            }
        }
}

TEST_F(StepLimiterTest, WithoutItTheBoundsAreLostAndWithoutTheFactorTheEnergy)
{
    for (const auto& m : models()) {
        SCOPED_TRACE(m.name);
        Simulation sim(PETSC_COMM_WORLD, config(m, ""));
        const auto& sys = metriplectic(sim);
        const std::size_t iv = sys.variables().index("Qv");
        const State x0 = patches(sys, 0.5);
        const Real H = sys.energy(x0);
        State x = x0.copy(), y = x0.copy();
        const auto method = sweeps(sys, "3"), open = sweeps(sys, "3", ", close_energy: none");
        for (int n = 0; n < 6; ++n) {
            method->step(sys, x, n * 0.012, 0.012);
            open->step(sys, y, n * 0.012, 0.012);
        }
        EXPECT_LT(least(x[iv]), -1e-8);
        EXPECT_LT(relative_energy_change(sys, x, H), 1e-13);
        EXPECT_GT(relative_energy_change(sys, y, H), 1e-10);
    }
}

TEST_F(StepLimiterTest, SmoothPositiveDensitiesAreNotLimited)
{
    // The step is then the one of the same method without the limiter, and of solver: picard.
    for (const auto& m : models()) {
        SCOPED_TRACE(m.name);
        Simulation limited(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}")), plain(PETSC_COMM_WORLD, config(m, ""));
        const auto& sys = metriplectic(limited);
        const auto& ref = metriplectic(plain);
        const State x0 = patches(sys, 0.3, true);
        State x = x0.copy(), y = on(ref, x0), z = on(ref, x0);
        const auto a = sweeps(sys, "4", ", close_energy: none"), b = sweeps(ref, "4", ", close_energy: none");
        a->step(sys, x, 0, 0.01);
        b->step(ref, y, 0, 0.01);
        EXPECT_EQ(statistics(*a, sys, x).get("mean_limiter_theta_Qv"), 1);
        for (std::size_t i = 0; i < x.size(); ++i) EXPECT_LT(difference(x[i], y[i]), 1e-13 * vmax(y[i])) << sys.variables()[i].name;

        const std::string points = m.curl_form ? "" : ", quadrature_points: 3";
        const auto picard = IntegratorRegistry::instance().create("energy-conserving", "timestepping.method",
                                                                  Config::load_string("{solver: picard" + points + "}"));
        State w = x0.copy();
        sweeps(sys, "converged", ", close_energy: none")->step(sys, w, 0, 0.01);
        picard->step(ref, z, 0, 0.01);
        for (std::size_t i = 0; i < x.size(); ++i) EXPECT_LT(difference(w[i], z[i]), 1e-8 * vmax(z[i])) << sys.variables()[i].name;
    }
}

TEST_F(StepLimiterTest, UniformRatiosStayUniform)
{
    for (const auto& m : models())
        for (const char* scheme : {"weno3", "centered"}) {
            SCOPED_TRACE(m.name + " " + scheme);
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: local}}", "", scheme));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t ih = vars.index("h");
            State x = patches(sys, 0.5);
            const std::vector<std::pair<std::string, Real>> values{{"S", 1.3}, {"Qv", 0.7}, {"Qc", 0.01}, {"Qr", 0}};
            for (const auto& [name, c] : values) x[vars.index(name)].fill(0).axpy(c, x[ih]);
            const auto method = sweeps(sys, "4");
            for (int n = 0; n < 4; ++n) method->step(sys, x, n * 0.012, 0.012);
            for (const auto& [name, c] : values) {
                const declib::Form r = ratio(x, vars.index(name), ih);
                EXPECT_LT(std::max(most(r) - c, c - least(r)), 1e-13) << name;
            }
        }
}

TEST_F(StepLimiterTest, AStateAtRestStaysAtRestWithLocalBounds)
{
    // The curl form keeps rest with uniform S h over a flat bottom to round-off, with S / h at its bounds in many cells.
    for (const auto& m : models()) {
        if (!m.curl_form) continue;
        SCOPED_TRACE(m.name);
        Config c = config(m, "{default: {bounds: local}}", "", "centered");
        c.set("model.hamiltonian.topography", "0.0");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        State x = patches(sys, 0.0);
        const std::size_t iv = vars.index("v"), ih = vars.index("h"), iS = vars.index("S");
        const declib::Form area = density(vars.space("h"), [](Real, Real) { return 1.0; });
        VecPointwiseMult(x[iS].global_vec(), area.global_vec(), area.global_vec());
        VecPointwiseDivide(x[iS].global_vec(), x[iS].global_vec(), x[ih].global_vec());
        for (const std::string number : {"3", "converged"}) {
            State y = x.copy();
            const auto method = sweeps(sys, number);
            for (int n = 0; n < 20; ++n) method->step(sys, y, n * 0.012, 0.012);
            EXPECT_LT(vmax(y[iv]), 1e-14) << number;
        }
    }
}

TEST_F(StepLimiterTest, FastFlowTakesDonorCellSubsteps)
{
    for (const auto& m : models()) {
        if (m.periodic[1] == 'f') continue; // a stream through the box
        SCOPED_TRACE(m.name);
        // Bounds of a sum with weights hold over the substeps too.
        std::string limiter = kEveryBound;
        limiter.insert(limiter.size() - 1, ", sums: {w: {of: {Qv: 1.0, Qc: 0.5}, bounds: local}}");
        Config c = config(m, limiter);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const std::size_t ih = vars.index("h"), iv = vars.index("Qv"), ir = vars.index("Qr");
        // A uniform stream along the first axis, much faster than the waves, that changes h little.
        State x = patches(sys, 0.0);
        const declib::Form one = density(vars.space("h"), [](Real, Real) { return 1.0; });
        for (const char* name : {"Qv", "Qc", "Qr"}) {
            const declib::Form c = ratio(x, vars.index(name), ih);
            VecPointwiseMult(x[vars.index(name)].global_vec(), c.global_vec(), one.global_vec());
        }
        VecCopy(one.global_vec(), x[ih].global_vec());
        x[vars.index("S")].fill(0).axpy(0.02, one);
        const std::string name = m.curl_form ? "v" : "m";
        const auto u = [](std::span<const Real>, std::span<Scalar> o) {
            o[0] = 1.0;
            o[1] = 0.0;
        };
        x[vars.index(name)] = m.curl_form ? vars.space(name)->from_function(u, declib::FieldKind::OneForm) : vars.space(name)->from_function(u);
        const Real dt = 1.7 / 16;
        const auto method = sweeps(sys, "3");
        const auto weighted = [&] {
            State y = x.copy();
            y[iv].axpy(0.5, y[vars.index("Qc")]);
            return ratio(y, iv, ih);
        };
        const declib::Form before = weighted();
        method->step(sys, x, 0, dt);
        EXPECT_GE(least(weighted()), least(before) - 1e-12);
        EXPECT_LE(most(weighted()), most(before) + 1e-12);
        EXPECT_GT(statistics(*method, sys, x).get("max_outflow_number"), 1.5);
        EXPECT_GE(least(x[iv]), 0.0);
        EXPECT_GE(least(x[ir]), 0.0);
        EXPECT_LT(most(ratio(x, ir, ih)), 1 + 1e-12);
    }
}

TEST_F(StepLimiterTest, DiffusionAndPhaseChangesLeaveNoNegativeWater)
{
    // Relaxation times and diffusion fast enough to empty a cell within the step. The iteration does not converge then,
    // so its last sweep counts, after few and after many.
    const std::string plain = "{type: moist-diffusion, conductivity: 0.01, vapour_diffusivity: 0.2}, "
                              "{type: phase-change, condensation: {tau: 0.004}, rain_evaporation: {tau: 0.004}}";
    // The same with cross effects: forces of heat and vapour that move cloud and rain, along and across them.
    const std::string water = "{type: moist-diffusion, conductivity: 0.01, vapour_diffusivity: 0.2, cloud_diffusivity: 0.2, "
                              "rain_diffusivity: 0.1, correlations: {heat_vapour: 0.3, vapour_cloud: 0.6, vapour_rain: -0.3}",
                      reactions = "{type: phase-change, condensation: {tau: 0.004}, rain_evaporation: {tau: 0.004}, "
                                  "coupling: {reactions: -0.7, condensation: 0.02}}";
    const std::string coupled = water + "}, " + reactions, odd = water + ", odd_correlations: {vapour_cloud: 0.4}}, " + reactions;
    const std::vector<std::pair<std::string, std::string>> runs{{plain, "3"}, {plain, "15"}, {coupled, "3"}, {coupled, "15"}, {odd, "3"}, {odd, "15"}};
    for (const auto& m : models())
        for (const auto& [metric, number] : runs) {
            SCOPED_TRACE(m.name + ", sweeps " + number + " " + metric);
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}", metric)),
                free(PETSC_COMM_WORLD, config(m, "", metric));
            const auto& sys = metriplectic(sim);
            const auto& ref = metriplectic(free);
            const auto& vars = sys.variables();
            const std::vector<std::size_t> water{vars.index("Qv"), vars.index("Qc"), vars.index("Qr")};
            const auto content = [&](const State& y) {
                Real s = 0;
                for (const std::size_t i : water) s += total(y[i]);
                return s;
            };
            State x = patches(sys, 0.5), y = on(ref, x);
            // The quadrature of the entropy's gradient needs a number of points.
            const std::string more = m.curl_form ? ", quadrature_points: 3" : "";
            const auto method = sweeps(sys, number, more), other = sweeps(ref, "3", more);
            const Real H = sys.energy(x), W = content(x);
            const Real dt = 0.012;
            for (int n = 0; n < 6; ++n) {
                method->step(sys, x, n * dt, dt);
                for (const std::size_t i : water) EXPECT_GE(least(x[i]), 0.0) << vars[i].name << " step " << n;
            }
            other->step(ref, y, 0, dt);
            EXPECT_LT(std::min({least(y[water[0]]), least(y[water[1]]), least(y[water[2]])}), -1e-6); // not so without the limiter
            EXPECT_LT(relative_energy_change(sys, x, H), 1e-12);
            EXPECT_NEAR(content(x), W, 1e-13 * W);
        }
}

TEST_F(StepLimiterTest, SourcesStopAtTheirEquilibriumForAnyStep)
{
    // One stage of a fluid at rest: nothing is carried, h, pi and the velocity stay, so what changes water, energy
    // and entropy
    // are the sources. Steps from a hundredth of their times to a million of them.
    const std::string water = "{type: moist-diffusion, conductivity: 0.02, vapour_diffusivity: 0.05",
                      reactions = "{type: phase-change, condensation: {tau: 1.0}, rain_evaporation: {tau: 3.0}";
    const std::string separate = water + "}, " + reactions + "}";
    const std::string coupled = water + ", cloud_diffusivity: 0.05, correlations: {heat_vapour: 0.3, vapour_cloud: 0.6}}, " + reactions +
                                ", coupling: {reactions: -0.7}}";
    const std::string odd = water + ", odd_correlations: {heat_vapour: 0.4}}, " + reactions + "}";
    for (const auto& m : models())
        for (const std::string& metric : {separate, coupled, odd})
            for (const std::string family : {"zerroukat-allen", "ideal-gas-like"}) {
                // The cross effects with walls on two sides, which has cells of both kinds.
                if (metric != separate && m.periodic != "[true, false]") continue;
                SCOPED_TRACE(m.name + " " + family + " " + metric);
                Config c = config(m, "{default: {bounds: positive}}", metric), without = config(m, "{equilibrium: none}", metric);
                c.set("model.entropy.family", family);
                without.set("model.entropy.family", family);
                Simulation capped(PETSC_COMM_WORLD, c);
                for (const Real dt : {0.01, 1.0, 100.0, 1e6}) {
                    SCOPED_TRACE(dt);
                    const auto stage = [&](const MetriplecticSystem& sys) {
                        const State x = patches(sys, 0.0);
                        const auto& vars = sys.variables();
                        Gradient g = vars.make_gradient(), sigma = vars.make_gradient();
                        sys.energy_gradient(x, g);
                        sys.entropy_gradient(x, sigma);
                        const std::vector<bool> terms = sys.all_terms();
                        sys.step_sweep(0, dt, x, terms);
                        State r = vars.make_state(), y = x.copy();
                        sys.rhs_frozen(x, g, &sigma, r, terms);
                        r[vars.index(vars.contains("v") ? "v" : "m")].fill(0);
                        y.axpy(dt, r);
                        const StatsRow row = metric_statistics(sys, y);
                        sys.step_sweep(-1, 0, x, terms);
                        const Real S0 = sys.entropy(x), scale = std::abs(S0) + total(x[vars.index("h")]);
                        EXPECT_NEAR(sys.energy(y), sys.energy(x), 1e-13 * std::abs(sys.energy(x)));
                        for (const char* name : {"S", "Qv", "Qc", "Qr"}) EXPECT_GE(least(y[vars.index(name)]), 0.0) << name;
                        return std::pair((sys.entropy(y) - S0) / scale, row);
                    };
                    const auto [rise, row] = stage(metriplectic(capped));
                    EXPECT_GT(rise, 0);
                    EXPECT_NEAR(row.get("max_reaction_number") / dt, 2, 1.5);
                    EXPECT_GT(row.get("max_diffusion_number") / dt, 1);
                    if (dt > 0.5) EXPECT_GT(row.get("capped_cells") + row.get("capped_edges"), 0);
                    if (metric != separate || m.periodic != "[true, true]" || dt < 10) continue;
                    // Not so without the caps, with the same bounds.
                    Simulation plain(PETSC_COMM_WORLD, without);
                    const auto [other, none] = stage(metriplectic(plain));
                    EXPECT_LT(other, 0);
                    EXPECT_EQ(none.get("capped_cells") + none.get("capped_edges"), 0);
                }
            }
}

TEST_F(StepLimiterTest, AStageHasExactAndBoundedDerivatives)
{
    // In the start, the coefficients, the gradients and the size of the step.
    const auto metric = [](const std::string& tau, const std::string& more) {
        return "{type: moist-diffusion, conductivity: 0.01, vapour_diffusivity: 0.02}, {type: phase-change, condensation: {tau: " + tau +
               "}, rain_evaporation: {tau: 0.4}" + more + "}";
    };
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        SCOPED_TRACE(m.name);
        const std::string bounds = "{default: {bounds: local}, sums: {total_water: {of: [Qv, Qc, Qr], bounds: local}}}",
                          positive = "{default: {bounds: positive}}";
        for (const Water water : {Water::Smooth, Water::Steep})
            for (const char* tau : {"0.2", "0.004"}) {
                SCOPED_TRACE(std::string(water == Water::Steep ? "steep " : "smooth ") + tau);
                const auto d = stage_derivatives(config(m, water == Water::Steep ? bounds : positive, metric(tau, "")), water, 0.012);
                for (const Real e : d.tangent) EXPECT_LT(e, 1e-6);
                if (water == Water::Steep) EXPECT_LT(d.theta, 0.95);
                EXPECT_LT(d.adjoint, 1e-14);
                // No faster than the fastest process, the reactions.
                EXPECT_LT(d.largest, 4 / 0.004);
            }
        // Coupled reactions, whose cross term ends linearly where a water runs out.
        for (const Water water : {Water::Smooth, Water::Empty, Water::Saturated}) {
            SCOPED_TRACE("coupled");
            const std::string more = std::string(", coupling: {reactions: -0.7}") + (water == Water::Saturated ? ", initial_relative_humidity: 1.0" : "");
            const auto d = stage_derivatives(config(m, positive, metric("0.2", more)), water, 0.012);
            if (water == Water::Smooth)
                for (const Real e : d.tangent) EXPECT_LT(e, 1e-6);
            EXPECT_LT(d.adjoint, 1e-14);
            EXPECT_LT(d.largest, 1000);
        }
        // Coupled to the flow, each with a saturation value of its own, for slow and for fast reactions.
        for (const char* tau : {"0.2", "1.0e-4"})
            for (const Water water : {Water::Smooth, Water::Empty}) {
                SCOPED_TRACE(std::string("flow ") + tau);
                const std::string more = ", coupling: {reactions: -0.7, condensation: 0.02, rain_evaporation: 0.01}";
                const auto d = stage_derivatives(config(m, positive, metric(tau, more)), water, 0.012);
                if (water == Water::Smooth)
                    for (const Real e : d.tangent) EXPECT_LT(e, 1e-6);
                EXPECT_LT(d.adjoint, 1e-14);
                EXPECT_LT(d.largest, 1000);
            }
        // Cross effects of the diffusion, with cells that one of the waters leaves.
        for (const std::string& cross : crossed(0.1)) {
            SCOPED_TRACE(cross);
            const auto d = stage_derivatives(config(m, positive, cross), Water::Empty, 0.012);
            EXPECT_LT(d.adjoint, 1e-14);
            EXPECT_LT(d.largest, 1000);
        }
        for (const Water water : {Water::Empty, Water::Saturated, Water::UniformTotal}) {
            SCOPED_TRACE(water == Water::Saturated ? "saturated" : water == Water::Empty ? "empty cells" : "uniform total");
            const auto d = stage_derivatives(config(m, water == Water::UniformTotal ? bounds : positive, metric("0.2", water == Water::Saturated ? ", initial_relative_humidity: 1.0" : "")),
                                             water, 0.012);
            EXPECT_LT(d.adjoint, 1e-14);
            EXPECT_LT(d.largest, 1000);
        }
    }
}

TEST_F(StepLimiterTest, ASweepIsTheGraphOfTheStage)
{
    // The sweep of an integrator is the graph that has the derivatives, also with a step that needs more substeps.
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        SCOPED_TRACE(m.name);
        Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}",
                                                "{type: phase-change, condensation: {tau: 0.2}, rain_evaporation: {tau: 0.4}}"));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = patches(sys, 0.5);
        Gradient g = vars.make_gradient(), sigma = vars.make_gradient();
        sys.energy_gradient(x, g);
        sys.entropy_gradient(x, sigma);
        const Real dt = 0.012;
        State r = vars.make_state();
        sys.step_sweep(0, dt, x, sys.all_terms());
        sys.rhs_frozen(x, g, &sigma, r);
        sys.step_sweep(-1, 0, x, sys.all_terms());
        auto& stage = sys.bounded_stage();
        const auto in = stage.inputs(dt, x, x, x, g, sigma);
        for (const int substeps : {1, 2}) {
            SCOPED_TRACE(substeps);
            const auto& G = stage.graph(substeps);
            declib::MultiForm at(G.domains()), out(G.ranges());
            for (std::size_t i = 0; i < in.size(); ++i) VecCopy(in[i]->global_vec(), at[i].global_vec());
            G.apply(at, out);
            State y = x.copy(), change = vars.make_state();
            for (std::size_t i = 0; i < vars.size(); ++i) {
                VecCopy(out[i].global_vec(), change[i].global_vec());
                if (substeps == 1) EXPECT_LE(difference(out[i], r[i]), 1e-13 * vmax(r[i])) << vars[i].name;
                y[i].axpy(dt, out[i]);
            }
            EXPECT_LT(std::abs(sys.pair(change, g)), 1e-12 * std::abs(sys.energy(x)));
            for (const char* name : {"S", "Qv", "Qc", "Qr"}) {
                EXPECT_GE(least(y[vars.index(name)]), 0.0) << name;
            }
            const Real water = total(y[vars.index("Qv")]) + total(y[vars.index("Qc")]) + total(y[vars.index("Qr")]);
            EXPECT_NEAR(water, total(x[vars.index("Qv")]) + total(x[vars.index("Qc")]) + total(x[vars.index("Qr")]), 1e-13 * water);
        }
    }
}

TEST_F(StepLimiterTest, FastCondensationEndsAtSaturation)
{
    for (const auto& m : models())
        for (const auto& [tau, family] : {std::pair("1.0e-6", "zerroukat-allen"), std::pair("0", "zerroukat-allen"), std::pair("0", "ideal-gas-like")}) {
            SCOPED_TRACE(m.name + " " + family + " " + tau);
            Config c = config(m, "{default: {bounds: positive}}", std::string("{type: phase-change, condensation: {tau: ") + tau + "}}");
            c.set("model.entropy.family", std::string(family));
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = patches(sys, 0.0);
            State y = x.copy(), r = vars.make_state(), z = x.copy();
            Gradient g = vars.make_gradient(), sigma = vars.make_gradient();
            sys.energy_gradient(x, g);
            sys.entropy_gradient(x, sigma);
            sys.step_sweep(0, 0.1, x, sys.all_terms());
            sys.rhs_frozen(x, g, &sigma, r);
            sys.step_sweep(-1, 0, x, sys.all_terms());
            y.axpy(0.1, r);
            // The step of saturation-adjustment with many iterations.
            const auto* bracket = dynamic_cast<const PhaseChangeBracket*>(sys.metric_brackets().front().get());
            ASSERT_NE(bracket, nullptr);
            bracket->advance(z, 1e6, 12);
            for (const char* name : {"S", "Qv", "Qc"}) {
                const std::size_t i = vars.index(name);
                EXPECT_LT(difference(y[i], z[i]), 1e-9 * vmax(z[i])) << name;
            }
        }
}

TEST_F(StepLimiterTest, CapsThatAreNotReachedLeaveTheConvergedStep)
{
    const std::string metric = "{type: moist-diffusion, conductivity: 0.001, vapour_diffusivity: 0.001}, "
                               "{type: phase-change, condensation: {tau: 0.5}, rain_evaporation: {tau: 0.5}}";
    for (const auto& m : models())
        for (const bool rain : {false, true}) {
            SCOPED_TRACE(m.name + (rain ? " with rain formation" : ""));
            Config with = config(m, "{default: {bounds: positive}}", metric),
                   without = config(m, "{default: {bounds: positive}, equilibrium: none}", metric);
            for (Config* c : {&with, &without})
                if (rain) {
                    c->set("model.forcings", "[{type: rain-formation, rate: 2.0, threshold: 0.2}]");
                    c->set("timestepping.energy-conserving.forcings", "midpoint");
                }
            Simulation a(PETSC_COMM_WORLD, with), b(PETSC_COMM_WORLD, without);
            const State x0 = patches(metriplectic(a), 0.3, true);
            State x = x0.copy(), y = on(metriplectic(b), x0);
            const std::string more = std::string(m.curl_form ? ", quadrature_points: 3" : "") + (rain ? ", forcings: midpoint" : "");
            const auto one = sweeps(metriplectic(a), "converged", more), two = sweeps(metriplectic(b), "converged", more);
            one->step(metriplectic(a), x, 0, 0.005);
            two->step(metriplectic(b), y, 0, 0.005);
            // An exchange that the transport has turned around in the step rests, and is as small as the error of the step.
            for (std::size_t i = 0; i < x.size(); ++i) EXPECT_LT(difference(x[i], y[i]), 1e-6 * vmax(y[i])) << i;
            EXPECT_EQ(metric_statistics(metriplectic(a), x).get("capped_cells"), 0);
        }
}

TEST_F(StepLimiterTest, TheIterationSettlesForAnyTimeOfTheReactions)
{
    const auto reactions = [](const std::string& tau, const std::string& more = "", const std::string& rain = "") {
        return "{type: moist-diffusion, conductivity: 0.001, vapour_diffusivity: 0.001}, {type: phase-change, condensation: {tau: " + tau +
               "}, rain_evaporation: {tau: " + (rain.empty() ? tau : rain) + "}" + more + "}";
    };
    const std::vector<std::pair<std::string, std::string>> runs{
        {"1.0e-2", reactions("1.0e-2")}, {"1.0e-6", reactions("1.0e-6")}, {"0", reactions("0")},
        {"coupled", reactions("1.0e-2", ", coupling: {reactions: 0.7}")}, {"coupled", reactions("1.0e-4", ", coupling: {reactions: -0.7}")},
        {"coupled", reactions("1.0e-6", ", coupling: {reactions: 1.0}")},
        // One water grows out of the other, by many e-foldings in the step.
        {"coupled", reactions("1.0e-4", ", coupling: {reactions: -1.0}")}, {"coupled", reactions("1.0e-6", ", coupling: {reactions: -0.7}", "6.0e-6")},
        // Coupled to the flow: with one saturation value for both waters or with two, between which water moves as fast as tau lets it.
        {"flow", reactions("1.0e-2", ", coupling: {condensation: 0.1, rain_evaporation: 0.1}")},
        {"flow", reactions("1.0e-4", ", coupling: {condensation: 0.02, rain_evaporation: 0.01}")},
        {"flow", reactions("1.0e-6", ", coupling: {reactions: -0.7, condensation: 0.02, rain_evaporation: 0.05}")}};
    for (const auto& m : models()) {
        const std::string more = m.curl_form ? ", quadrature_points: 3" : "";
        // The sweeps that slow reactions need are those of the waves.
        Real slow = 0;
        for (const auto& [tau, metric] : std::vector<std::pair<std::string, std::string>>{{"slow", reactions("10.0")}}) {
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}", metric));
            State x = patches(metriplectic(sim), 0.3);
            const auto method = sweeps(metriplectic(sim), "converged", more);
            method->step(metriplectic(sim), x, 0, 0.012);
            slow = statistics(*method, metriplectic(sim), x).get("solver_iterations");
        }
        for (const auto& [tau, metric] : runs) {
            if ((tau == "coupled" || tau == "flow") && m.periodic != "[true, false]") continue;
            SCOPED_TRACE(m.name + " " + tau);
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}", metric));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x = patches(sys, 0.3);
            const Real H = sys.energy(x);
            const auto method = sweeps(sys, "converged", more);
            for (int n = 0; n < (tau == "flow" ? 8 : 3); ++n) {
                const Real before = sys.entropy(x);
                method->step(sys, x, n * 0.012, 0.012);
                EXPECT_GT(sys.entropy(x), before - 1e-13 * std::abs(before));
                const StatsRow row = statistics(*method, sys, x);
                EXPECT_EQ(row.get("solver_unconverged"), 0);
                EXPECT_LE(row.get("solver_iterations"), tau == "flow" ? 60 : slow + 6);
                for (const char* name : {"S", "Qv", "Qc", "Qr"}) EXPECT_GE(least(x[vars.index(name)]), 0.0) << name;
            }
            EXPECT_LT(relative_energy_change(sys, x, H), 1e-10);
        }
    }
}

TEST_F(StepLimiterTest, CrossEffectsOfDiffusionSettle)
{
    // Between patches with cells without vapour, cloud or rain.
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        for (const std::string& metric : crossed(0.1)) {
            SCOPED_TRACE(m.name + " " + metric);
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}", metric));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x = patches(sys, 0.3);
            const Real H = sys.energy(x);
            const auto method = sweeps(sys, "converged", m.curl_form ? ", quadrature_points: 3" : "");
            for (int n = 0; n < 3; ++n) {
                const Real before = sys.entropy(x);
                method->step(sys, x, n * 0.012, 0.012);
                const StatsRow row = statistics(*method, sys, x);
                EXPECT_EQ(row.get("solver_unconverged"), 0);
                EXPECT_LE(row.get("solver_iterations"), 60);
                EXPECT_GT(sys.entropy(x), before);
                for (const char* name : {"S", "Qv", "Qc", "Qr"}) EXPECT_GE(least(x[vars.index(name)]), 0.0) << name;
            }
            EXPECT_LT(relative_energy_change(sys, x, H), 1e-10);
        }
    }
}

TEST_F(StepLimiterTest, DryAirConductsHeatWithASoretEffect)
{
    // The vapour that the Soret effect would take from cells without any does not hold up the heat.
    const std::string diffusion = "{type: moist-diffusion, conductivity: 0.02, vapour_diffusivity: 0.05";
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        SCOPED_TRACE(m.name);
        std::vector<State> S;
        for (const std::string more : {"}", ", correlations: {heat_vapour: 0.6}}"}) {
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}", diffusion + more));
            const auto& sys = metriplectic(sim);
            State x = patches(sys, 0.1);
            x[sys.variables().index("Qv")].fill(0);
            const Real before = sys.entropy(x);
            const auto method = sweeps(sys, "3", m.curl_form ? ", quadrature_points: 3" : "");
            for (int n = 0; n < 3; ++n) method->step(sys, x, n * 0.012, 0.012);
            EXPECT_GT(sys.entropy(x), before);
            S.push_back(x.copy());
        }
        VecAXPY(S[1].global_vec(), -1, S[0].global_vec());
        PetscReal largest = 0;
        VecNorm(S[1].global_vec(), NORM_INFINITY, &largest);
        EXPECT_LT(largest, 1e-12);
    }
}

TEST_F(StepLimiterTest, CoupledReactionsGoWhereSmallStepsGo)
{
    // One step longer than the reactions against 64 small ones, from patches with cells without cloud, rain or vapour.
    const auto reactions = [](const std::string& tau, const std::string& c) {
        return "{type: phase-change, condensation: {tau: " + tau + "}, rain_evaporation: {tau: " + std::to_string(3 * std::stod(tau)) +
               "}, coupling: {reactions: " + c + "}}";
    };
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        for (const auto& [tau, c, bound] : {std::tuple("1.0e-1", "0.7", 5e-3), std::tuple("1.0e-1", "-0.7", 5e-3), std::tuple("1.0e-4", "0.7", 5e-2),
                                            std::tuple("1.0e-4", "-0.7", 5e-2), std::tuple("1.0e-4", "-1.0", 5e-2)}) {
            SCOPED_TRACE(m.name + " tau " + tau + " c " + c);
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}", reactions(tau, c)));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x = patches(sys, 0.3);
            // Rain in dry air without cloud, too.
            x[vars.index("Qc")].axpy(-0.1, x[vars.index("h")]);
            VecChop(x[vars.index("Qc")].global_vec(), 1e-14);
            const State x0 = x.copy();
            const auto method = sweeps(sys, "3", m.curl_form ? ", quadrature_points: 3" : "");
            const auto run = [&](int steps) {
                State y = x0.copy();
                for (int n = 0; n < steps; ++n) method->step(sys, y, 0, 0.012 / steps);
                return y;
            };
            const State one = run(1), fine = run(64);
            for (const char* name : {"S", "Qv", "Qc", "Qr"}) {
                const std::size_t i = vars.index(name);
                EXPECT_LT(difference(one[i], fine[i]), bound * vmax(fine[i])) << name;
                EXPECT_GE(least(one[i]), 0.0) << name;
            }
            EXPECT_GT(difference(one[vars.index("Qr")], x0[vars.index("Qr")]), 1e-3 * vmax(x0[vars.index("Qr")]));
            EXPECT_GT(sys.entropy(one), sys.entropy(x0));
        }
    }
}

TEST_F(StepLimiterTest, ThreeSweepsWithReactionsAreSecondOrder)
{
    const std::string plain = "{type: phase-change, condensation: {tau: 0.05}, rain_evaporation: {tau: 0.1}",
                      coupled = plain + ", coupling: {reactions: -0.6}}", flow = plain + ", coupling: {condensation: 0.02, rain_evaporation: 0.05}}";
    for (const auto& m : models())
        for (const std::string& metric : {plain + "}", coupled, flow}) {
            if (m.periodic != "[true, true]") continue;
            SCOPED_TRACE(m.name + " " + metric);
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}", metric));
            const auto& sys = metriplectic(sim);
            const auto method = sweeps(sys, "3", m.curl_form ? ", quadrature_points: 3" : "");
            const State x0 = patches(sys, 0.1, true);
            const auto run = [&](int steps) {
                State x = x0.copy();
                for (int n = 0; n < steps; ++n) method->step(sys, x, n * 0.04 / steps, 0.04 / steps);
                return x;
            };
            const State fine = run(64), a = run(2), b = run(16);
            for (const char* name : {"S", "Qv", "Qc"}) {
                const std::size_t i = sys.variables().index(name);
                EXPECT_GT(std::log2(difference(a[i], fine[i]) / difference(b[i], fine[i])) / 3, 1.7) << name;
            }
        }
}

TEST_F(StepLimiterTest, CondensationLeavesBuoyancy)
{
    // Far more vapour than the latent energy that S can give: without its budget S would become negative.
    const std::string metric = "{type: phase-change, condensation: {tau: 1.0e-3}}";
    for (const auto& m : models())
        for (const std::string equilibrium : {"cap", "none"}) {
            SCOPED_TRACE(m.name + " " + equilibrium);
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}, equilibrium: " + equilibrium + "}", metric));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x = patches(sys, 0.2);
            x[vars.index("S")].scale(0.05);
            x[vars.index("Qv")].scale(20);
            const Real H = sys.energy(x);
            const auto method = sweeps(sys, "3", m.curl_form ? ", quadrature_points: 3" : "");
            for (int n = 0; n < 3; ++n) {
                method->step(sys, x, n * 0.005, 0.005);
                for (const char* name : {"S", "Qv", "Qc"}) EXPECT_GE(least(x[vars.index(name)]), 0.0) << name;
            }
            EXPECT_LT(relative_energy_change(sys, x, H), 1e-12);
        }
}

TEST_F(StepLimiterTest, NearlyEmptyCellsStayNonNegative)
{
    // Contents near the smallest numbers a double can hold, where a small part of a cell is no longer exact.
    for (const auto& m : models()) {
        SCOPED_TRACE(m.name);
        Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}"));
        const auto& sys = metriplectic(sim);
        const std::vector<std::pair<std::string, Real>> scales{{"Qv", 1e-300}, {"Qc", 1e-304}, {"Qr", 1e-307}};
        State x = patches(sys, 0.5);
        for (const auto& [name, c] : scales) x[sys.variables().index(name)].scale(c);
        const auto method = sweeps(sys, "3");
        for (int n = 0; n < 12; ++n) {
            method->step(sys, x, n * 0.012, 0.012);
            for (const auto& [name, c] : scales) EXPECT_GE(least(x[sys.variables().index(name)]), 0.0) << name << " step " << n;
        }
    }
}

TEST_F(StepLimiterTest, BracketsWithLimitersStaySkewOutsideAStep)
{
    for (const auto& m : models()) {
        SCOPED_TRACE(m.name);
        Simulation sim(PETSC_COMM_WORLD, config(m, kEveryBound)), plain(PETSC_COMM_WORLD, config(m, ""));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        State x = patches(sys, 0.5);
        Gradient a = vars.make_gradient(), b = vars.make_gradient();
        randomize(a, 1);
        randomize(b, 2);
        // The bracket is one of functionals that do not depend on v_wall, as the energy.
        if (vars.contains("v_wall")) {
            a[vars.index("v_wall")].fill(0);
            b[vars.index("v_wall")].fill(0);
        }
        const Real ab = sys.poisson_bilinear(x, a, b);
        EXPECT_LT(std::abs(ab + sys.poisson_bilinear(x, b, a)), 1e-12 * (std::abs(ab) + 1));
        // Before and after a step the tendency is the bracket's own.
        State r = vars.make_state(), s = vars.make_state(), y = x.copy();
        State other = on(metriplectic(plain), x), t = other.copy();
        metriplectic(plain).rhs(0, other, t);
        VecCopy(t.global_vec(), s.global_vec());
        sys.rhs(0, x, r);
        for (std::size_t i = 0; i < x.size(); ++i) EXPECT_LT(difference(r[i], s[i]), 1e-13 * vmax(s[i])) << vars[i].name;
        sweeps(sys, "4")->step(sys, y, 0, 0.01);
        sys.rhs(0, x, r);
        for (std::size_t i = 0; i < x.size(); ++i) EXPECT_LT(difference(r[i], s[i]), 1e-13 * vmax(s[i])) << vars[i].name;
    }
}

TEST_F(StepLimiterTest, LieTransportOfTheCurlFormAndEntropyConservingRatios)
{
    // The other face values that the limiter can take: interior products, mixing ratios and two-point ratios.
    const std::string limiter = std::string(", step_limiter: ") + kEveryBound + "}]";
    for (const std::string bracket :
         {std::string("[{type: curl-form, coriolis: 2.0, transport: {scheme: lie, reconstruction: weno3}"),
          std::string("[{type: curl-form, coriolis: 2.0, transport: {depth: upwind, buoyancy: weno3, tracers: weno5}"),
          std::string("[{type: curl-form, coriolis: 2.0, transport: {buoyancy: entropy-conserving}"),
          std::string("[{type: lie-poisson, coriolis: 2.0, transport: {reconstruction: centered}, mixing_ratios: entropy-conserving"),
          std::string("[{type: lie-poisson, coriolis: 2.0, transport: {reconstruction: weno3}, mixing_ratios: {S: {carrier: h}, Qv: "
                      "{carrier: h, lower: 0, upper: 1}}")}) {
        SCOPED_TRACE(bracket);
        Config c = Config::load_string(kModel);
        c.set("mesh.periodic", "[true, false]");
        c.set("model.poisson_brackets", bracket + limiter);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const std::size_t ih = vars.index("h"), iv = vars.index("Qv"), ic = vars.index("Qc"), ir = vars.index("Qr");
        State x = patches(sys, 0.5);
        const Real H = sys.energy(x);
        const auto method = sweeps(sys, "4");
        for (int n = 0; n < 4; ++n) {
            const declib::Form c0 = ratio(x, ic, ih);
            method->step(sys, x, n * 0.012, 0.012);
            EXPECT_GE(least(x[iv]), 0.0);
            EXPECT_GE(least(x[ir]), 0.0);
            EXPECT_LT(most(ratio(x, ir, ih)), 1 + 1e-12);
            EXPECT_LT(outside_neighbours(ratio(x, ic, ih), c0), 1e-12);
        }
        EXPECT_LT(relative_energy_change(sys, x, H), 1e-13);
    }
}

TEST_F(StepLimiterTest, AndersonAccelerationKeepsBoundsAndEnergy)
{
    for (const auto& m : models()) {
        SCOPED_TRACE(m.name);
        Simulation sim(PETSC_COMM_WORLD, config(m, kEveryBound));
        const auto& sys = metriplectic(sim);
        const std::size_t iv = sys.variables().index("Qv");
        const State x0 = patches(sys, 0.5);
        State x = x0.copy(), y = x0.copy();
        const auto plain = sweeps(sys, "converged"), fast = sweeps(sys, "converged", ", anderson: 5");
        plain->step(sys, x, 0, 0.02);
        fast->step(sys, y, 0, 0.02);
        const StatsRow a = statistics(*plain, sys, x), b = statistics(*fast, sys, y);
        EXPECT_EQ(b.get("solver_unconverged"), 0);
        EXPECT_LT(b.get("solver_iterations"), a.get("solver_iterations"));
        EXPECT_GE(least(y[iv]), 0.0);
        EXPECT_LT(relative_energy_change(sys, y, sys.energy(x0)), 1e-10);
    }
}

TEST_F(StepLimiterTest, ASumOfDensitiesKeepsBoundsOfItsOwn)
{
    // A patch of cloud and one of rain in air with the same total water everywhere, which its members' limiters do not see.
    const std::string sum = ", sums: {total_water: {of: [Qv, Qc, Qr], bounds: local}}}", bounds = "{default: {bounds: local}";
    const std::string reactions = "{type: phase-change, condensation: {tau: 0.02}, rain_evaporation: {tau: 0.02}}";
    for (const auto& m : models())
        for (const std::string& metric : {std::string(), reactions}) {
            SCOPED_TRACE(m.name + " " + metric);
            const auto run = [&](const std::string& limiter, const std::string& number, Real dt) {
                Simulation sim(PETSC_COMM_WORLD, config(m, limiter, metric));
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const std::size_t ih = vars.index("h"), iv = vars.index("Qv"), ic = vars.index("Qc"), ir = vars.index("Qr");
                State x = patches(sys, 0.5);
                x[ir].scale(0.5);
                VecCopy(x[ih].global_vec(), x[iv].global_vec());
                x[iv].scale(2).axpy(-1, x[ic]).axpy(-1, x[ir]);
                const Real H = sys.energy(x), water = total(x[iv]) + total(x[ic]) + total(x[ir]);
                const auto method = sweeps(sys, number, m.curl_form ? ", quadrature_points: 3" : "");
                Real off = 0;
                for (int n = 0; n < 4; ++n) {
                    method->step(sys, x, n * dt, dt);
                    declib::Form Q = x[iv].copy();
                    Q.axpy(1, x[ic]).axpy(1, x[ir]);
                    VecPointwiseDivide(Q.global_vec(), Q.global_vec(), x[ih].global_vec());
                    off = std::max({off, most(Q) - 2, 2 - least(Q)});
                    for (const std::size_t i : {iv, ic, ir}) EXPECT_GE(least(x[i]), 0.0) << vars[i].name;
                }
                EXPECT_LT(relative_energy_change(sys, x, H), 1e-10);
                EXPECT_NEAR(total(x[iv]) + total(x[ic]) + total(x[ir]), water, 1e-12 * water);
                return std::pair(off, statistics(*method, sys, x));
            };
            EXPECT_GT(run(bounds + "}", "3", 0.012).first, 1e-5);
            for (const std::string number : {"3", "5", "converged"}) {
                const auto [off, row] = run(bounds + sum, number, 0.012);
                EXPECT_LT(off, 1e-12) << number;
                EXPECT_NEAR(row.get("max_ratio_total_water"), 2, 1e-12);
                if (number == "converged") EXPECT_EQ(row.get("solver_unconverged"), 0);
                EXPECT_NEAR(row.get("min_ratio_total_water"), 2, 1e-12);
                EXPECT_GT(row.get("mean_limiter_theta_total_water"), 0);
            }
        }
}

TEST_F(StepLimiterTest, EverySspMethodKeepsTheBoundsOfItsStages)
{
    // Steps that grow with the SSP coefficient of the method, so that every method has stages with an outflow number near 1.
    const std::string metric = "{type: moist-diffusion, conductivity: 0.01, vapour_diffusivity: 0.2}, "
                               "{type: phase-change, condensation: {tau: 0.004}, rain_evaporation: {tau: 0.004}}";
    for (const auto& m : models())
        for (const auto& name : tableau_names()) {
            const Tableau t = tableau(name);
            if (!t.shu_osher || t.stages > 10) continue;
            // Every method without walls, and two with them.
            const bool walls = m.periodic != "[true, true]";
            if (walls && name != "ssprk3" && name != "ssprk104") continue;
            SCOPED_TRACE(m.name + " " + name);
            Simulation sim(PETSC_COMM_WORLD, config(m, kEveryBound, metric)), free(PETSC_COMM_WORLD, config(m, "", metric));
            const auto& sys = metriplectic(sim);
            const auto& ref = metriplectic(free);
            const auto& vars = sys.variables();
            const std::size_t ih = vars.index("h"), iv = vars.index("Qv"), ic = vars.index("Qc"), ir = vars.index("Qr");
            const auto water = [&](const State& y) { return total(y[iv]) + total(y[ic]) + total(y[ir]); };
            const auto method = runge_kutta(sys, name, "{close_energy: velocity}"), other = runge_kutta(ref, name);
            // A wind that empties most of a cell in a step, faster than the waves; none along walls, which would make a vortex sheet.
            const Real wind = walls ? 0 : 8;
            State x = patches(sys, wind > 0 ? 0.05 : 0.5, false, wind), y = on(ref, x);
            const Real H = sys.energy(x), W = water(x), h = total(x[ih]), dt = 0.006 * t.ssp_coefficient;
            Real outflow = 0;
            // The waves are unstable for steps as long as the many-stage methods take here, which one step does not show yet.
            for (int n = 0; n < (t.ssp_coefficient > 2 ? 1 : 4); ++n) {
                method->step(sys, x, n * dt, dt);
                for (const std::size_t i : {iv, ic, ir, vars.index("S")}) EXPECT_GE(least(x[i]), 0.0) << vars[i].name << " step " << n;
                const StatsRow row = statistics(*method, sys, x);
                outflow = std::max(outflow, row.get("max_outflow_number"));
                EXPECT_LT(std::abs(row.get("energy_closure")), 0.05);
            }
            if (wind > 0) EXPECT_GT(outflow, 0.7);
            if (name == "ssprk3") {
                // Not so without the limiter.
                other->step(ref, y, 0, dt);
                EXPECT_LT(std::min({least(y[iv]), least(y[ic]), least(y[ir])}), -1e-6);
            }
            EXPECT_LT(relative_energy_change(sys, x, H), 1e-12);
            EXPECT_NEAR(water(x), W, 1e-13 * W);
            EXPECT_NEAR(total(x[ih]), h, 1e-13 * h);
        }
}

TEST_F(StepLimiterTest, LocalAndGlobalBoundsHoldInEveryStage)
{
    // Transport alone: a stage stays between the neighbours of what it starts from, and so a step between those of the first s.
    for (const auto& m : models()) {
        SCOPED_TRACE(m.name);
        Simulation sim(PETSC_COMM_WORLD, config(m, kEveryBound));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const std::size_t ih = vars.index("h"), iS = vars.index("S"), ic = vars.index("Qc"), ir = vars.index("Qr");
        State x = patches(sys, 1.0);
        const auto euler = runge_kutta(sys, "euler"), ssprk3 = runge_kutta(sys, "ssprk3");
        const declib::Form s0 = ratio(x, iS, ih), c0 = ratio(x, ic, ih);
        State one = x.copy();
        euler->step(sys, one, 0, 0.012);
        EXPECT_LT(outside_neighbours(ratio(one, ic, ih), c0), 1e-12);
        EXPECT_LT(outside_neighbours(ratio(one, iS, ih), s0), 1e-12);
        for (int n = 0; n < 6; ++n) ssprk3->step(sys, x, n * 0.012, 0.012);
        for (const auto& [i, before] : {std::pair(iS, &s0), std::pair(ic, &c0)}) {
            EXPECT_GT(least(ratio(x, i, ih)), least(*before) - 1e-12);
            EXPECT_LT(most(ratio(x, i, ih)), most(*before) + 1e-12);
        }
        EXPECT_LT(most(ratio(x, ir, ih)), 1 + 1e-12);
    }
}

TEST_F(StepLimiterTest, ExplicitStepsWithoutActiveLimitsAreThoseOfTheMethod)
{
    // Up to round-off the step without the limiter; third order with reactions, also with the energy closed. (The caps would
    // stop the exchange over a few edges where the difference changes its sign within the step.)
    const std::string metric = "{type: moist-diffusion, conductivity: 0.001, vapour_diffusivity: 0.001}, "
                               "{type: phase-change, condensation: {tau: 0.2}, rain_evaporation: {tau: 0.4}}";
    for (const auto& m : models()) {
        if (m.periodic != "[true, true]") continue;
        SCOPED_TRACE(m.name);
        Simulation limited(PETSC_COMM_WORLD, with_rain(config(m, "{equilibrium: none}", metric, "centered"), "2.0", "0.0")),
            plain(PETSC_COMM_WORLD, with_rain(config(m, "", metric, "centered"), "2.0", "0.0"));
        const auto& sys = metriplectic(limited);
        const auto& ref = metriplectic(plain);
        const State x0 = patches(sys, 0.2, true);
        for (const std::string name : {"ssprk3", "ssprk104"}) {
            State x = x0.copy(), y = on(ref, x0);
            runge_kutta(sys, name)->step(sys, x, 0, 0.01);
            runge_kutta(ref, name)->step(ref, y, 0, 0.01);
            for (std::size_t i = 0; i < x.size(); ++i) EXPECT_LT(difference(x[i], y[i]), 1e-12 * vmax(y[i])) << name << " " << sys.variables()[i].name;
            EXPECT_EQ(metric_statistics(sys, x).get("capped_cells"), 0);
        }
        // The tendency outside a step is that without the limiter.
        State r = x0.copy(), q = on(ref, x0);
        sys.rhs(0, x0, r);
        ref.rhs(0, on(ref, x0), q);
        for (std::size_t i = 0; i < r.size(); ++i) EXPECT_LT(difference(r[i], q[i]), 1e-13 * (vmax(q[i]) + 1));

        const auto run = [&](const std::string& name, const std::string& block, int steps) {
            const auto method = runge_kutta(sys, name, block);
            State x = x0.copy();
            for (int n = 0; n < steps; ++n) method->step(sys, x, n * 0.08 / steps, 0.08 / steps);
            return x;
        };
        const State fine = run("ssprk104", "{}", 32);
        for (const std::string block : {"{}", "{close_energy: velocity}"}) {
            const State a = run("ssprk3", block, 8), b = run("ssprk3", block, 16);
            for (std::size_t i = 0; i < fine.size(); ++i) {
                if (sys.variables()[i].boundary) continue;
                EXPECT_GT(std::log2(difference(a[i], fine[i]) / difference(b[i], fine[i])), 2.7) << block << " " << sys.variables()[i].name;
            }
        }
    }
}

TEST_F(StepLimiterTest, AClosedEnergyHasTheWorkOfTheForcings)
{
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        SCOPED_TRACE(m.name);
        Config c = config(m, "{default: {bounds: positive}}", "", "centered");
        c.set("model.forcings", "[{type: test-drag}, {type: rain-formation, rate: 2.0, threshold: 0.0}]");
        c.set("timestepping", "{method: ssprk3, dt: 0.01, num_steps: 1}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const State x0 = patches(sys, 0.5, true);
        const auto run = [&](const std::string& name, const std::string& block, int steps) {
            const auto method = runge_kutta(sys, name, block);
            State x = x0.copy();
            for (int n = 0; n < steps; ++n) method->step(sys, x, n * 0.08 / steps, 0.08 / steps);
            return x;
        };
        const State fine = run("ssprk104", "{}", 32);
        const Real lost = sys.energy(x0) - sys.energy(fine);
        EXPECT_GT(lost, 1e-3);
        // Third order in the energy and the state.
        const State a = run("ssprk3", "{close_energy: velocity}", 8), b = run("ssprk3", "{close_energy: velocity}", 16);
        EXPECT_NEAR(sys.energy(a), sys.energy(fine), 1e-4 * lost);
        const std::size_t i = sys.variables().index(m.curl_form ? "v" : "m");
        EXPECT_GT(std::abs(sys.energy(a) - sys.energy(fine)), 6 * std::abs(sys.energy(b) - sys.energy(fine)));
        EXPECT_GT(std::log2(difference(a[i], fine[i]) / difference(b[i], fine[i])), 2.5);
    }
}

TEST_F(StepLimiterTest, RainFormationTakesNoMoreCloudThanThereIs)
{
    // With diffusion and phase changes in one step, for rates from slower than the step to much faster.
    const std::string metric = "{type: moist-diffusion, conductivity: 0.01, vapour_diffusivity: 0.02}, "
                               "{type: phase-change, condensation: {tau: 0.05}, rain_evaporation: {tau: 0.1}}";
    const Real dt = 0.012;
    for (const auto& m : models())
        for (const std::string rate : {"10.0", "100.0", "1.0e+5"}) {
            SCOPED_TRACE(m.name + " rate " + rate);
            Simulation sim(PETSC_COMM_WORLD, with_rain(config(m, "{default: {bounds: positive}}", metric), rate, "0.05"));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t iv = vars.index("Qv"), ic = vars.index("Qc"), ir = vars.index("Qr");
            const State x0 = patches(sys, 0.5);
            const auto water = [&](const State& y) { return total(y[iv]) + total(y[ic]) + total(y[ir]); };
            const std::string more = std::string(m.curl_form ? ", quadrature_points: 3" : "") + ", forcings: midpoint";
            std::vector<std::unique_ptr<Integrator>> methods;
            methods.push_back(sweeps(sys, "3", more));
            methods.push_back(sweeps(sys, "6", more));
            methods.push_back(runge_kutta(sys, "ssprk3", "{close_energy: velocity}"));
            for (const auto& method : methods) {
                SCOPED_TRACE(method->name());
                State x = x0.copy();
                for (int n = 0; n < 4; ++n) {
                    method->step(sys, x, n * dt, dt);
                    for (const std::size_t i : {iv, ic, ir, vars.index("S")}) EXPECT_GE(least(x[i]), 0.0) << vars[i].name << " step " << n;
                }
                EXPECT_NEAR(water(x), water(x0), 1e-13 * water(x0));
                EXPECT_LT(relative_energy_change(sys, x, sys.energy(x0)), 1e-12);
            }
        }
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        SCOPED_TRACE(m.name);
        // Alone in a fluid at rest it ends at its threshold, or without the caps in a cell without cloud. Without the limiter it
        // goes past nothing.
        for (const std::string equilibrium : {"cap", "none", ""}) {
            SCOPED_TRACE(equilibrium);
            Simulation sim(PETSC_COMM_WORLD, with_rain(config(m, equilibrium.empty() ? "" : "{equilibrium: " + equilibrium + "}"), "1.0e+3", "0.05"));
            const auto& sys = metriplectic(sim);
            State x = patches(sys, 0.0);
            runge_kutta(sys, "euler")->step(sys, x, 0, dt);
            const Real left = least(ratio(x, sys.variables().index("Qc"), sys.variables().index("h")));
            if (equilibrium == "cap") EXPECT_NEAR(left, 0.05, 1e-3);
            else if (equilibrium == "none") EXPECT_LT(std::abs(left), 1e-12);
            else EXPECT_LT(left, -0.1);
        }
        // The converged step settles for rates up to 2 / dt.
        Simulation sim(PETSC_COMM_WORLD, with_rain(config(m, "{default: {bounds: positive}}", metric), "100.0", "0.05"));
        const auto& sys = metriplectic(sim);
        State x = patches(sys, 0.3);
        const auto method = sweeps(sys, "converged", std::string(m.curl_form ? ", quadrature_points: 3" : "") + ", forcings: midpoint");
        method->step(sys, x, 0, dt);
        const StatsRow row = statistics(*method, sys, x);
        EXPECT_EQ(row.get("solver_unconverged"), 0);
        EXPECT_LT(relative_energy_change(sys, x, sys.energy(patches(sys, 0.3))), 1e-10);
    }
}

TEST_F(StepLimiterTest, SourcesOfExplicitStepsStopAtTheirEquilibrium)
{
    // Reactions from slower than the step to instantaneous, in a fluid at rest, where they alone change the entropy.
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        for (const std::string tau : {"0.1", "1.0e-3", "1.0e-6", "0"}) {
            SCOPED_TRACE(m.name + " tau " + tau);
            Simulation sim(PETSC_COMM_WORLD, config(m, "{default: {bounds: positive}}",
                                                    "{type: phase-change, condensation: {tau: " + tau + "}, rain_evaporation: {tau: " + tau + "}}"));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x0 = patches(sys, 0.0);
            for (const std::string name : {"euler", "ssprk3", "ssprk43"}) {
                State x = x0.copy();
                runge_kutta(sys, name)->step(sys, x, 0, 0.005);
                EXPECT_GT(sys.entropy(x), sys.entropy(x0)) << name;
                for (const char* q : {"S", "Qv", "Qc", "Qr"}) EXPECT_GE(least(x[vars.index(q)]), 0.0) << name << " " << q;
            }
        }
    }
}

TEST_F(StepLimiterTest, AnExplicitStageHasExactAndBoundedDerivatives)
{
    const EvaluationPerNode per_node;
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        for (const bool smooth : {true, false}) {
            SCOPED_TRACE(m.name + (smooth ? " smooth" : " empty cells"));
            Simulation sim(PETSC_COMM_WORLD, with_rain(config(m, "{default: {bounds: positive}}",
                                                    "{type: moist-diffusion, conductivity: 0.01, vapour_diffusivity: 0.02}, "
                                                    "{type: phase-change, condensation: {tau: 0.2}, rain_evaporation: {tau: 0.4}}"),
                                             smooth ? "5.0" : "200.0", "0.05"));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x0 = patches(sys, 0.3, smooth);
            if (smooth) break_symmetries(x0);
            Gradient g = vars.make_gradient(), sigma = vars.make_gradient();
            sys.energy_gradient(x0, g);
            sys.entropy_gradient(x0, sigma);
            const auto in = sys.euler_stage().inputs(0.012, x0, g, sigma);
            const auto& G = sys.euler_stage().graph();
            EXPECT_NE(G.derivative_quality(1), declib::DerivativeQuality::Approximate);
            declib::MultiForm x(G.domains()), v(G.domains()), z(G.domains()), y(G.ranges()), above(G.ranges()), below(G.ranges()), w(G.ranges());
            for (std::size_t i = 0; i < in.size(); ++i) VecCopy(in[i]->global_vec(), x[i].global_vec());
            // The stage is what a step of the method evaluates.
            State r = vars.make_state();
            sys.set_euler_step(0.012);
            sys.rhs(0, x0, r);
            sys.set_euler_step(0);
            G.apply(x, y);
            for (std::size_t i = 0; i < vars.size(); ++i) EXPECT_EQ(difference(r[i], y[i]), 0) << vars[i].name;
            randomize(v, 3);
            VecPointwiseMult(v.global_vec(), v.global_vec(), x.global_vec());
            G.apply_jacobian(x, v, y, declib::Linearization::Piecewise);
            randomize(w, 5);
            for (std::size_t i = vars.size(); i < G.ranges()->size(); ++i) w[i].fill(0);
            G.apply_jacobian_transpose(x, w, z, declib::Linearization::Piecewise);
            PetscScalar forward = 0, reverse = 0;
            VecDot(w.global_vec(), y.global_vec(), &forward);
            VecDot(z.global_vec(), v.global_vec(), &reverse);
            EXPECT_LT(std::abs(forward - reverse), 1e-12 * std::abs(forward));
            for (std::size_t i = 0; i < in.size(); ++i) EXPECT_LT(vmax(z[i]), 1000);
            if (!smooth) continue;
            std::vector<Real> error(vars.size(), 1);
            for (const Real eps : {1e-6, 1e-7}) {
                declib::MultiForm a = x.copy(), b = x.copy();
                a.axpy(eps, v);
                b.axpy(-eps, v);
                G.apply(a, above);
                G.apply(b, below);
                above.axpy(-1, below);
                above.scale(1 / (2 * eps));
                for (std::size_t i = 0; i < vars.size(); ++i) {
                    above[i].axpy(-1, y[i]);
                    error[i] = std::min(error[i], vars[i].boundary ? 0 : vmax(above[i]) / vmax(y[i]));
                }
            }
            for (const Real e : error) EXPECT_LT(e, 1e-6);
        }
    }
}

TEST_F(StepLimiterTest, StepsHaveExactAndBoundedDerivatives)
{
    // Of three steps with transport, diffusion, phase changes, rain formation and the closed energy, as they ran.
    const EvaluationPerNode per_node;
    const Real dt = 0.012;
    const std::string metric = "{type: moist-diffusion, conductivity: 0.01, vapour_diffusivity: 0.02}, "
                               "{type: phase-change, condensation: {tau: 0.2}, rain_evaporation: {tau: 0.4}}";
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        for (const bool smooth : {true, false}) {
            Simulation sim(PETSC_COMM_WORLD, with_rain(config(m, "{default: {bounds: positive}}", metric), smooth ? "5.0" : "200.0", "0.05"));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x0 = patches(sys, 0.3, smooth);
            break_symmetries(x0); // where two branches of a limiter tie, differences give the mean of both
            std::vector<std::unique_ptr<Integrator>> methods;
            methods.push_back(runge_kutta(sys, "ssprk3"));
            methods.push_back(runge_kutta(sys, "ssprk3", "{close_energy: velocity}"));
            methods.push_back(sweeps(sys, "4", std::string(m.curl_form ? ", quadrature_points: 3" : "") + ", forcings: midpoint"));
            if (smooth) methods.push_back(sweeps(sys, "converged", std::string(m.curl_form ? ", quadrature_points: 3" : "") + ", forcings: midpoint"));
            for (std::size_t k = 0; k < methods.size(); ++k) {
                SCOPED_TRACE(m.name + (smooth ? " smooth " : " empty cells ") + std::to_string(k));
                const auto run = [&](const State& from, StepTape* tape) {
                    State x = from.copy();
                    if (tape) tape->start(x);
                    methods[k]->record(tape);
                    for (int n = 0; n < 3; ++n) methods[k]->step(sys, x, n * dt, dt);
                    methods[k]->record(nullptr);
                    return x;
                };
                StepTape tape;
                const State x1 = run(x0, &tape), same = run(x0, nullptr);
                EXPECT_GT(tape.size(), 0u);
                for (std::size_t i = 0; i < vars.size(); ++i) EXPECT_LE(difference(x1[i], same[i]), 1e-15) << vars[i].name;
                State v = vars.make_state(), w = vars.make_state();
                randomize(v, 3);
                VecPointwiseMult(v.global_vec(), v.global_vec(), x0.global_vec());
                randomize(w, 5);
                const State dx = tape.tangent(v), g = tape.adjoint(w);
                PetscScalar forward = 0, reverse = 0;
                VecDot(w.global_vec(), dx.global_vec(), &forward);
                VecDot(g.global_vec(), v.global_vec(), &reverse);
                EXPECT_LT(std::abs(forward - reverse), 1e-11 * std::abs(forward));
                for (std::size_t i = 0; i < vars.size(); ++i) EXPECT_LT(vmax(g[i]), 1000) << vars[i].name;
                std::vector<Real> error(vars.size(), 1);
                for (const Real eps : {1e-5, 1e-6, 1e-7}) {
                    State a = x0.copy(), b = x0.copy();
                    a.axpy(eps, v);
                    b.axpy(-eps, v);
                    State d = run(a, nullptr);
                    d.axpy(-1, run(b, nullptr));
                    d.scale(1 / (2 * eps));
                    for (std::size_t i = 0; i < vars.size(); ++i) {
                        d[i].axpy(-1, dx[i]);
                        error[i] = std::min(error[i], vars[i].boundary ? 0 : vmax(d[i]) / vmax(dx[i]));
                    }
                }
                for (std::size_t i = 0; i < vars.size(); ++i) EXPECT_LT(error[i], 1e-6) << vars[i].name;
            }
        }
    }
}

TEST_F(StepLimiterTest, ARecordOfStepsNeedsAllOfThem)
{
    const EvaluationPerNode per_node;
    Simulation sim(PETSC_COMM_WORLD, config(models().back(), "{default: {bounds: positive}}"));
    const auto& sys = metriplectic(sim);
    State x = patches(sys, 0.3, true);
    StepTape tape;
    EXPECT_THROW((void)tape.tangent(x), Error);
    const auto method = runge_kutta(sys, "ssprk3"), other = sweeps(sys, "converged", ", anderson: 3");
    EXPECT_THROW(other->record(&tape), Error);
    tape.start(x);
    method->record(&tape);
    method->step(sys, x, 0, 0.01);
    const std::size_t one = tape.size();
    x.scale(1.5); // not on the tape
    EXPECT_THROW(method->step(sys, x, 0, 0.01), Error);
    tape.start(x);
    EXPECT_EQ(tape.size(), 0u);
    method->step(sys, x, 0, 0.01);
    EXPECT_EQ(tape.size(), one);
    method->record(nullptr);
    method->step(sys, x, 0, 0.01);
    EXPECT_EQ(tape.size(), one);
}

TEST_F(StepLimiterTest, StepsWithTheWorkOfForcingsHaveDerivatives)
{
    // The drag is outside the bounded stage and its work is part of the closed energy; rk4 is not made of Euler steps.
    const EvaluationPerNode per_node;
    for (const auto& m : models()) {
        if (m.periodic != "[true, false]") continue;
        for (const std::string name : {"ssprk3", "sweeps", "rk4"}) {
            SCOPED_TRACE(m.name + " " + name);
            Config c = config(m, name == "rk4" ? "" : "{default: {bounds: positive}}");
            c.set("model.forcings", "[{type: test-drag}, {type: rain-formation, rate: 2.0, threshold: 0.0}]");
            c.set("timestepping", "{method: ssprk3, dt: 0.01, num_steps: 1}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto method = name == "sweeps" ? sweeps(sys, "3", std::string(m.curl_form ? ", quadrature_points: 3" : "") + ", forcings: midpoint")
                                                 : runge_kutta(sys, name, name == "rk4" ? "{}" : "{close_energy: velocity}");
            State x0 = patches(sys, 0.3, true);
            break_symmetries(x0);
            State v = x0.copy();
            randomize(v, 3);
            VecPointwiseMult(v.global_vec(), v.global_vec(), x0.global_vec());
            const auto run = [&](Real eps, StepTape* tape) {
                State x = x0.copy();
                x.axpy(eps, v);
                if (tape) tape->start(x);
                method->record(tape);
                for (int n = 0; n < 2; ++n) method->step(sys, x, n * 0.01, 0.01);
                method->record(nullptr);
                return x;
            };
            StepTape tape;
            (void)run(0, &tape);
            const State dx = tape.tangent(v), g = tape.adjoint(dx);
            PetscScalar forward = 0, reverse = 0;
            VecDot(dx.global_vec(), dx.global_vec(), &forward);
            VecDot(g.global_vec(), v.global_vec(), &reverse);
            EXPECT_LT(std::abs(forward - reverse), 1e-12 * std::abs(forward));
            State d = run(1e-6, nullptr);
            d.axpy(-1, run(-1e-6, nullptr));
            d.scale(0.5e6);
            for (std::size_t i = 0; i < d.size(); ++i) {
                d[i].axpy(-1, dx[i]);
                if (!sys.variables()[i].boundary) EXPECT_LT(vmax(d[i]), 1e-6 * vmax(dx[i])) << sys.variables()[i].name;
            }
        }
    }
}

TEST_F(StepLimiterTest, ARunRecordsTheBoundsTheEnergyAndTheErrorsOfTheTracers)
{
    // A square of tracer and a sharp disc of buoyancy carried a quarter of the way through a periodic box.
    for (const std::string bracket :
         {"{type: curl-form, transport: {buoyancy: weno3, tracers: weno3}", "{type: lie-poisson, transport: {reconstruction: weno3}"})
        for (const std::string bounds : {"local", "none"}) {
            SCOPED_TRACE(bracket + " " + bounds);
            Config c = Config::load_string(R"(
mesh: {dim: 2, cells: [24, 24], lengths: [1.0, 1.0], periodic: true, grid_mapping: twisted-on-primal, stencil_width: 3}
model:
  poisson_brackets: []
  variables: {tracers: [{name: q}]}
  hamiltonian: {type: thermal-shallow-water, topography: 0.0}
initial-conditions:
  name: buoyancy-patch
  params: {velocity: [1.0, 1.0], s0: 1.0, H0: 1.0, jump: 0.2, width: 0.0, tracers: {q: {shape: step, low: [0.2, 0.3], high: [0.6, 0.7], inside: 1.0, outside: 0.0}}}
timestepping: {method: energy-conserving, cfl: 0.6, final_time: 0.25, energy-conserving: {solver: sweeps, sweeps: 3, quadrature_points: 3}}
)");
            c.set("model.poisson_brackets", "[" + bracket + ", step_limiter: {default: {bounds: " + bounds + "}}}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            const StatsRow &first = sim.history().front(), &last = sim.history().back();
            EXPECT_EQ(first.entries().size(), last.entries().size());
            EXPECT_NEAR(last.get("energy") / first.get("energy"), 1, 1e-13);
            EXPECT_LT(last.get("error_q"), 0.45);
            EXPECT_GT(last.get("error_q"), 0.05);
            const bool limited = bounds == "local";
            Real low = 0, high = 0;
            for (const StatsRow& row : sim.history()) {
                low = std::min(low, row.get("min_ratio_q"));
                high = std::max(high, row.get("max_ratio_S"));
            }
            EXPECT_EQ(low >= 0, limited) << low;
            EXPECT_EQ(high < 1.2 * (1 + 1e-12), limited) << high;
        }
}

TEST_F(StepLimiterTest, Refusals)
{
    const Model curl = models()[0], lie = models()[2];
    const auto refused = [&](const Model& m, const std::string& limiter, const std::string& path) {
        try {
            Simulation sim(PETSC_COMM_WORLD, config(m, limiter));
            ADD_FAILURE() << "accepted " << limiter;
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(path), std::string::npos) << e.what();
        }
    };
    for (const Model& m : {curl, lie}) {
        refused(m, "{default: {bounds: tight}}", "step_limiter.default.bounds");
        refused(m, "{default: {bounds: local, lower: 0}}", "step_limiter.default.lower");
        refused(m, "{default: {bounds: global, lower: 0}}", "step_limiter.default");
        refused(m, "{default: {bounds: global, lower: 1, upper: 0}}", "step_limiter.default.lower");
        refused(m, "{per_variable: {T: {bounds: local}}}", "step_limiter.per_variable.T");
        refused(m, "{limits: 1}", "step_limiter");
        refused(m, "{equilibrium: half}", "step_limiter.equilibrium");
        const auto sum = [](const std::string& s) { return "{per_variable: {Qr: {bounds: none}}, sums: {w: " + s + "}}"; };
        refused(m, sum("{of: [Qv, Qc]}"), "sums.w.bounds");
        refused(m, sum("{of: [Qv, Qc], bounds: none}"), "sums.w.bounds");
        refused(m, sum("{of: [Qv], bounds: local}"), "sums.w.of");
        refused(m, sum("{of: [Qv, Qv], bounds: local}"), "sums.w.of");
        refused(m, sum("{of: [Qv, Qr], bounds: local}"), "sums.w.of");
        refused(m, sum("{of: [Qv, S], bounds: local}"), "sums.w.of");
        refused(m, sum("{of: {Qv: 1, Qc: 0}, bounds: local}"), "sums.w.of.Qc");
        refused(m, "{sums: {a: {of: [Qv, Qc], bounds: local}, b: {of: [Qc, Qr], bounds: local}}}", "sums.b.of");
        refused(m, "{sums: {Qv: {of: [Qv, Qc], bounds: local}}}", "sums.Qv");
    }
    // An instantaneous reaction needs the caps, and a step that announces its sweeps.
    const std::string instant = "{type: phase-change, condensation: {tau: 0}}";
    for (const std::string limiter : {"{equilibrium: none}", "{per_variable: {Qv: {bounds: none}}}"}) {
        Simulation sim(PETSC_COMM_WORLD, config(curl, "{default: {bounds: positive}}", instant));
        EXPECT_FALSE(sim.system().tendency_obstacle().empty());
        EXPECT_TRUE(sim.system().step_obstacle().empty());
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, config(curl, limiter, instant)), ConfigError) << limiter;
    }
    // The strong stability preserving methods take it, with an instantaneous reaction too.
    for (const std::string method : {"ssprk3", "ssprk104"}) {
        Config c = config(curl, "{default: {bounds: positive}}", instant);
        c.set("timestepping", "{method: " + method + ", dt: 0.001, num_steps: 1, " + method + ": {close_energy: velocity}}");
        EXPECT_NO_THROW(Simulation(PETSC_COMM_WORLD, c)) << method;
        c.set("timestepping", "{method: " + method + ", dt: 0.001, num_steps: 1, " + method + ": {close_energy: entropy}}");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << method;
    }
    // Integrators without bounded stages, and too few sweeps.
    for (const std::string method : {"{method: rk4, dt: 0.001, num_steps: 1}", "{method: rk4, dt: 0.001, num_steps: 1, rk4: {close_energy: velocity}}", "{method: energy-conserving, dt: 0.001, num_steps: 1, energy-conserving: {solver: picard}}",
                                     "{method: energy-conserving, dt: 0.001, num_steps: 1, energy-conserving: {solver: sweeps, sweeps: 2}}"}) {
        Config c = config(curl, "{default: {bounds: positive}}");
        c.set("timestepping", method);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << method;
    }
}
