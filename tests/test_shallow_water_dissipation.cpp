// The metric brackets shallow-water-viscosity and moist-diffusion, in curl form on both mappings and in
// Lie-Poisson form, periodic and with walls. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <petscvec.h>

#include "curl_form_case.hpp"
#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

constexpr Real pi = std::numbers::pi;
constexpr Real kL = 0.3, kg = 1, kq0 = 1, kH0 = 1, kalpha = 2;
constexpr Real kNu = 0.02, kLambda = 0.05, kKappa = 0.03, kD = 0.04;

const char* const kModel = R"(
mesh: {dim: 2, cells: [16, 12], lengths: [1.0, 1.5], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: []
  hamiltonian: {type: moist-thermal-shallow-water, latent_energy: 0.3, topography: {shape: gaussian, width: 0.2, amplitude: 0.1}}
  entropy: {type: moist-shallow-water, q0: 1.0, H0: 1.0, g: 1.0, alpha: 2.0}
  metric_brackets: []
initial-conditions: {name: density-wave, params: {tracers: {Qv: {shape: constant, value: 0.5}, Qc: {shape: constant, value: 0.1}, Qr: {shape: constant, value: 0}}}}
timestepping: {method: rk4, dt: 1.0e-3, num_steps: 1}
)";

const char* const kViscosity = "{type: shallow-water-viscosity, nu: 0.02, lambda: 0.05}";
const char* const kDiffusion = "{type: moist-diffusion, conductivity: 0.03, vapour_diffusivity: 0.04}";

struct Model {
    std::string name, bracket, mapping, periodic, boundaries = "{default: slip-wall}";
};

std::vector<Model> models(const std::vector<std::string>& boundaries)
{
    std::vector<Model> out;
    for (const auto& p : boundaries) {
        for (const auto& m : kMappings) out.push_back({"curl-form " + m + " " + p, "{type: curl-form, coriolis: 0.0}", m, p});
        out.push_back({"lie-poisson " + p, "{type: lie-poisson, coriolis: 0.0}", "twisted-on-primal", p});
    }
    return out;
}

/// The brackets with open sides: two between walls, and all four.
std::vector<Model> open_models()
{
    std::vector<Model> out;
    for (const char* sides : {"{default: slip-wall, x-low: inflow, x-high: transmissive}", "{default: inflow}"})
        for (Model m : models({"[false, false]"})) {
            m.name += std::string(" ") + sides;
            m.boundaries = sides;
            out.push_back(m);
        }
    return out;
}

std::vector<Model> with_open(std::vector<Model> closed)
{
    for (const Model& m : open_models()) closed.push_back(m);
    return closed;
}

const std::vector<std::string> kBoundaries{"[true, true]", "[true, false]", "[false, false]"};

Config config(const Model& m, const std::string& metric)
{
    Config c = Config::load_string(kModel);
    c.set("mesh.grid_mapping", m.mapping);
    c.set("mesh.periodic", m.periodic);
    if (m.periodic.find("false") != std::string::npos) c.set("mesh.boundaries", m.boundaries);
    c.set("model.poisson_brackets", "[" + m.bracket + "]");
    c.set("model.metric_brackets", "[" + metric + "]");
    return c;
}

using Field = std::function<Real(Real, Real)>;
using VectorField = std::function<std::array<Real, 2>(Real, Real)>;

/// Smooth fields. In y they are even about the walls y = 0 and y = 1.5 (the y velocity odd), so slip walls fit them.
struct Flow {
    static constexpr Real kx = 2 * pi, ky = 2 * pi / 1.5;
    static Real h(Real x, Real y) { return 1 + 0.2 * std::sin(kx * x) * std::cos(ky * y); }
    static Real s(Real x, Real y) { return 1 + 0.1 * std::cos(kx * x + 0.4) * std::cos(ky * y); }
    static Real qv(Real x, Real y) { return 0.5 + 0.2 * std::sin(kx * x + 1) * std::cos(2 * ky * y); }
    static std::array<Real, 2> u(Real x, Real y)
    {
        return {0.3 * std::sin(kx * x) * std::cos(ky * y) + 0.1, 0.2 * std::cos(kx * x + 0.7) * std::sin(ky * y)};
    }
    /// d_j u_i
    static std::array<Real, 4> gradient(Real x, Real y)
    {
        return {0.3 * kx * std::cos(kx * x) * std::cos(ky * y), -0.3 * ky * std::sin(kx * x) * std::sin(ky * y),
                -0.2 * kx * std::sin(kx * x + 0.7) * std::sin(ky * y), 0.2 * ky * std::cos(kx * x + 0.7) * std::cos(ky * y)};
    }
    /// tau = h (2 nu D + lambda div u): xx, xy, yy
    static std::array<Real, 3> stress(Real x, Real y)
    {
        const auto g = gradient(x, y);
        const Real div = g[0] + g[3];
        return {h(x, y) * (2 * kNu * g[0] + kLambda * div), h(x, y) * kNu * (g[1] + g[2]), h(x, y) * (2 * kNu * g[3] + kLambda * div)};
    }
    static Real temperature(Real x, Real y) { return h(x, y) / 2 / std::exp(kalpha * (1 - s(x, y) / kg)); }

    static constexpr Real e = 1e-4;
    static Real dx(const Field& f, Real x, Real y) { return (f(x + e, y) - f(x - e, y)) / (2 * e); }
    static Real dy(const Field& f, Real x, Real y) { return (f(x, y + e) - f(x, y - e)) / (2 * e); }
    static std::array<Real, 2> force(Real x, Real y)
    {
        const auto t = [](int i) { return [i](Real a, Real b) { return stress(a, b)[static_cast<std::size_t>(i)]; }; };
        return {dx(t(0), x, y) + dy(t(1), x, y), dx(t(1), x, y) + dy(t(2), x, y)};
    }
    static Real heating(Real x, Real y)
    {
        const auto g = gradient(x, y);
        const auto t = stress(x, y);
        return (t[0] * g[0] + t[1] * (g[1] + g[2]) + t[2] * g[3]) / (h(x, y) / 2);
    }
    /// div(h k grad f)
    static Real diffusion(const Field& f, Real k, Real x, Real y)
    {
        const Field a = [&](Real p, Real q) { return h(p, q) * k * dx(f, p, q); }, b = [&](Real p, Real q) { return h(p, q) * k * dy(f, p, q); };
        return dx(a, x, y) + dy(b, x, y);
    }
};

declib::Form density(const declib::SpacePtr& V, const Field& f)
{
    return V->from_function([&f](std::span<const Real> x, std::span<Scalar> o) { o[0] = f(x[0], x[1]); });
}

/// @p u as the momentum variable of a model: the circulations of u, or the integrals of u.
declib::Form velocity(const StateVariable& v, const declib::SpacePtr& V, const VectorField& u)
{
    const auto f = [&u](std::span<const Real> x, std::span<Scalar> o) {
        const auto w = u(x[0], x[1]);
        o[0] = w[0];
        o[1] = w[1];
    };
    return v.name == "v" ? V->from_function(f, declib::FieldKind::OneForm) : V->from_function(f);
}

State smooth_state(const VariableSet& vars)
{
    State x = vars.make_state();
    x[vars.index("h")] = density(vars.space("h"), Flow::h);
    x[vars.index("S")] = density(vars.space("S"), [](Real a, Real b) { return Flow::h(a, b) * Flow::s(a, b); });
    if (vars.contains("Qv")) x[vars.index("Qv")] = density(vars.space("Qv"), [](Real a, Real b) { return Flow::h(a, b) * Flow::qv(a, b); });
    const bool curl = vars.contains("v");
    const std::string name = curl ? "v" : "m";
    x[vars.index(name)] = velocity(vars[vars.index(name)], vars.space(name), [curl](Real a, Real b) {
        auto u = Flow::u(a, b);
        if (!curl)
            for (Real& c : u) c *= Flow::h(a, b);
        return u;
    });
    return x;
}

/// Positive densities with 20% noise and a random velocity.
State rough_state(const MetriplecticSystem& sys)
{
    const auto& vars = sys.variables();
    State x = smooth_state(vars);
    const std::string name = vars.contains("v") ? "v" : "m";
    State r = vars.make_state();
    randomize(r, 7);
    for (std::size_t i = 0; i < vars.size(); ++i) {
        const Real size = vmax(x[i]);
        if (vars[i].name == name) x[i].axpy(size, r[i]);
        else if (vars[i].name != "v_wall") {
            declib::Form noise = r[i].copy();
            VecPointwiseMult(noise.global_vec(), noise.global_vec(), x[i].global_vec());
            x[i].axpy(0.2, noise);
        }
    }
    sys.hamiltonian().constrain(x, {vars.index(name)});
    return x;
}

/// A random gradient; the velocity along the walls is no part of the metric form.
Gradient random_gradient(const VariableSet& vars, unsigned seed)
{
    Gradient g = vars.make_gradient();
    randomize(g, seed);
    if (vars.contains("v_wall")) g[vars.index("v_wall")].fill(0);
    return g;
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

class ShallowWaterDissipation : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(ShallowWaterDissipation, BracketsAreSymmetricPositiveAndDegenerateOnTheEnergy)
{
    for (const auto& m : with_open(models(kBoundaries)))
        for (const char* metric : {kViscosity, kDiffusion}) {
            const std::string what = m.name + " " + metric;
            Simulation sim(PETSC_COMM_WORLD, config(m, metric));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = rough_state(sys);
            const Gradient a = random_gradient(vars, 1), b = random_gradient(vars, 2);
            Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
            sys.energy_gradient(x, dH);
            sys.entropy_gradient(x, dS);
            const Real aa = sys.metric_bilinear(x, a, a), bb = sys.metric_bilinear(x, b, b), ab = sys.metric_bilinear(x, a, b);
            EXPECT_GT(aa, 0) << what;
            EXPECT_GT(bb, 0) << what;
            EXPECT_GT(sys.metric_bilinear(x, dS, dS), 0) << what;
            EXPECT_LT(std::abs(ab - sys.metric_bilinear(x, b, a)), 1e-13 * std::sqrt(aa * bb)) << what;
            EXPECT_LE(std::abs(ab), std::sqrt(aa * bb)) << what;
            EXPECT_LT(std::abs(sys.metric_bilinear(x, a, dH)), 1e-12 * aa) << what;
        }
}

TEST_F(ShallowWaterDissipation, EnergyWaterAndMassAreExactAndTheEntropyGrowsByTheProduction)
{
    for (const auto& m : models(kBoundaries))
        for (const char* metric : {kViscosity, kDiffusion}) {
            const std::string what = m.name + " " + metric;
            Simulation sim(PETSC_COMM_WORLD, config(m, metric));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = rough_state(sys);
            const std::string name = sys.metric_brackets().at(0)->name();
            State xdot = vars.make_state();
            sys.rhs_terms(0, x, xdot, sys.select_terms({name}, "test"));
            Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
            sys.energy_gradient(x, dH);
            sys.entropy_gradient(x, dS);
            Real size = 0;
            for (std::size_t i = 0; i < vars.size(); ++i) {
                declib::Form t = xdot[i].copy();
                VecPointwiseMult(t.global_vec(), xdot[i].global_vec(), dH[i].global_vec());
                size += l1(t);
            }
            EXPECT_GT(size, 0) << what;
            EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-13 * size) << what;
            EXPECT_EQ(vmax(xdot[vars.index("h")]), 0) << what;
            EXPECT_LE(std::abs(total(xdot[vars.index("Qv")])), 1e-13 * l1(xdot[vars.index("Qv")])) << what;
            const Real rate = sys.pair(xdot, dS);
            EXPECT_GT(rate, 0) << what;
            StatsRow row;
            sys.statistics(0, x, row);
            EXPECT_NEAR(row.get("entropy_production_" + name) / rate, 1, 1e-11) << what;
        }
}

TEST_F(ShallowWaterDissipation, TendenciesConvergeToTheContinuousOnesAtSecondOrder)
{
    for (const auto& m : models({"[true, true]", "[true, false]"})) {
        std::array<std::array<Real, 4>, 2> error{};
        for (int level = 0; level < 2; ++level) {
            Config c = config(m, std::string(kViscosity) + ", " + kDiffusion);
            c.set("mesh.cells", level == 0 ? "[32, 32]" : "[64, 64]");
            c.set("model.hamiltonian.topography", "0.0");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x = smooth_state(vars), xdot = vars.make_state();
            const bool curl = vars.contains("v");
            const std::string name = curl ? "v" : "m";
            sys.hamiltonian().constrain(x, {vars.index(name)});
            const auto relative = [](const declib::Form& a, const declib::Form& exact) {
                declib::Form d = a.copy();
                VecAXPY(d.global_vec(), -1, exact.global_vec());
                return d.norm2() / exact.norm2();
            };
            auto& e = error[static_cast<std::size_t>(level)];
            sys.rhs_terms(0, x, xdot, sys.select_terms({"shallow-water-viscosity"}, "test"));
            declib::Form exact = velocity(vars[vars.index(name)], vars.space(name), [curl](Real a, Real b) {
                auto f = Flow::force(a, b);
                if (curl)
                    for (Real& v : f) v /= Flow::h(a, b);
                return f;
            });
            if (curl) { // nothing accelerates through a wall
                State wall = vars.make_state();
                wall[vars.index(name)] = exact.copy();
                sys.hamiltonian().constrain(wall, {vars.index(name)});
                exact = wall[vars.index(name)].copy();
            }
            e[0] = relative(xdot[vars.index(name)], exact);
            e[1] = relative(xdot[vars.index("S")], density(vars.space("S"), Flow::heating));
            sys.rhs_terms(0, x, xdot, sys.select_terms({"moist-diffusion"}, "test"));
            e[2] = relative(xdot[vars.index("S")], density(vars.space("S"), [](Real a, Real b) {
                                return Flow::diffusion(Flow::temperature, kKappa, a, b) / (Flow::h(a, b) / 2);
                            }));
            e[3] = relative(xdot[vars.index("Qv")], density(vars.space("Qv"), [](Real a, Real b) {
                                return Flow::diffusion(Flow::qv, kD, a, b);
                            }));
        }
        const std::array<const char*, 4> names{"stress", "heating", "conduction", "vapour"};
        for (std::size_t i = 0; i < 4; ++i) {
            const Real order = std::log2(error[0][i] / error[1][i]);
            EXPECT_GT(order, 1.9) << m.name << " " << names[i] << " " << error[0][i] << " " << error[1][i];
            EXPECT_LT(error[1][i], 0.02) << m.name << " " << names[i];
        }
    }
}

TEST_F(ShallowWaterDissipation, BudgetsCloseWithTheFluxThroughOpenSides)
{
    for (const auto& m : open_models()) {
        Simulation sim(PETSC_COMM_WORLD, config(m, std::string(kViscosity) + ", " + kDiffusion));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = rough_state(sys);
        State xdot = vars.make_state(), part = vars.make_state();
        Gradient dH = vars.make_gradient();
        sys.rhs(0, x, xdot);
        sys.energy_gradient(x, dH);
        StatsRow row;
        sys.statistics(0, x, row);
        EXPECT_NEAR(sys.pair(xdot, dH) / row.get("boundary_energy_rate"), 1, 1e-10) << m.name;
        for (const char* q : {"h", "Qv"}) {
            EXPECT_LT(std::abs(total(xdot[vars.index(q)]) - row.get(std::string("boundary_mass_rate_") + q)), 1e-12 * l1(xdot[vars.index(q)])) << m.name << " " << q;
        }
        // The metric brackets have a part in it.
        sys.rhs_terms(0, x, part, sys.select_terms({"shallow-water-viscosity"}, "test"));
        EXPECT_GT(std::abs(sys.pair(part, dH)), 1e-4) << m.name;
        sys.rhs_terms(0, x, part, sys.select_terms({"moist-diffusion"}, "test"));
        EXPECT_GT(std::abs(total(part[vars.index("Qv")])), 1e-6) << m.name;
    }
}

TEST_F(ShallowWaterDissipation, OpenSidesExertNoStressOnAUniformFlow)
{
    for (const auto& m : open_models()) {
        if (m.boundaries.find("slip-wall") != std::string::npos) continue;
        Config c = config(m, std::string(kViscosity) + ", " + kDiffusion);
        c.set("model.hamiltonian.topography", "0.0");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        State x = vars.make_state(), xdot = vars.make_state();
        for (const char* q : {"h", "S", "Qv"}) x[vars.index(q)] = density(vars.space(q), [](Real, Real) { return 1.0; });
        const std::string name = vars.contains("v") ? "v" : "m";
        x[vars.index(name)] = velocity(vars[vars.index(name)], vars.space(name), [](Real, Real) { return std::array<Real, 2>{0.3, -0.2}; });
        sys.rhs_terms(0, x, xdot, sys.select_terms({"shallow-water-viscosity", "moist-diffusion"}, "test"));
        for (std::size_t i = 0; i < vars.size(); ++i) EXPECT_LT(vmax(xdot[i]), 1e-13) << m.name << " " << vars[i].name;
    }
}

TEST_F(ShallowWaterDissipation, StressesBesideOpenSidesAreThoseOfTheFlow)
{
    // With a uniform rate of strain the stress is uniform, so it exerts no force, also beside the sides.
    for (const auto& m : open_models()) {
        if (m.boundaries.find("slip-wall") != std::string::npos) continue;
        Config c = config(m, kViscosity);
        c.set("model.hamiltonian.topography", "0.0");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        State x = vars.make_state(), xdot = vars.make_state();
        for (const char* q : {"h", "S", "Qv"}) x[vars.index(q)] = density(vars.space(q), [](Real, Real) { return 1.0; });
        const std::string name = vars.contains("v") ? "v" : "m";
        const auto& variable = vars[vars.index(name)];
        x[vars.index(name)] = velocity(variable, vars.space(name), [](Real a, Real b) { return std::array<Real, 2>{0.3 * a + 0.1 * b, 0.2 * a - 0.5 * b}; });
        sys.rhs_terms(0, x, xdot, sys.select_terms({"shallow-water-viscosity"}, "test"));
        EXPECT_LT(vmax(xdot[vars.index(name)]), 1e-13) << m.name;
        EXPECT_GT(vmax(xdot[vars.index("S")]), 1e-5) << m.name;
    }
}

TEST_F(ShallowWaterDissipation, VelocityAlongTheWallsFollowsTheStressFreeFlow)
{
    // v_wall of the curl form on twisted-on-primal, against the exact acceleration along the walls y = 0 and y = 1.5.
    std::array<Real, 2> error{};
    for (int level = 0; level < 2; ++level) {
        Config c = config({"", "{type: curl-form, coriolis: 0.0}", "twisted-on-primal", "[true, false]"}, kViscosity);
        c.set("mesh.cells", level == 0 ? "[32, 32]" : "[64, 64]");
        c.set("model.hamiltonian.topography", "0.0");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        State x = smooth_state(vars), xdot = vars.make_state();
        sys.hamiltonian().constrain(x, {vars.index("v")});
        sys.rhs_terms(0, x, xdot, sys.select_terms({"shallow-water-viscosity"}, "test"));
        declib::Form exact = vars.space("v_wall")->from_function(
            [](std::span<const Real> p, std::span<Scalar> o) {
                const auto f = Flow::force(p[0], p[1]);
                o[0] = f[0] / Flow::h(p[0], p[1]);
                o[1] = 0;
            },
            declib::FieldKind::OneForm);
        const Real size = exact.norm2();
        EXPECT_GT(size, 0);
        exact.axpy(-1, xdot[vars.index("v_wall")]);
        error[static_cast<std::size_t>(level)] = exact.norm2() / size;
    }
    EXPECT_GT(std::log2(error[0] / error[1]), 1.8) << error[0] << " " << error[1];
    EXPECT_LT(error[1], 0.02);
}

TEST_F(ShallowWaterDissipation, TendencyHasItsDerivatives)
{
    for (const auto& m : with_open(models({"[true, false]"}))) {
        Simulation sim(PETSC_COMM_WORLD, config(m, std::string(kViscosity) + ", " + kDiffusion));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = rough_state(sys);
        EXPECT_EQ(sys.linearization_obstacle(), "") << m.name;
        // A direction of the size of the state.
        State d = x.copy();
        randomize(d, 5);
        for (std::size_t i = 0; i < vars.size(); ++i) d[i].scale(0.1 * vmax(x[i]));
        for (std::size_t i = 0; i < vars.size(); ++i)
            if (vars[i].name == "v") sys.hamiltonian().constrain(d, {i});
        State jd = vars.make_state(), fp = vars.make_state(), fm = vars.make_state();
        if (sys.linearization_quality() == LinearizationQuality::Approximate) {
            ADD_FAILURE() << m.name << ": approximate";
            continue;
        }
        sys.linearization(0, x)->apply(d, jd);
        const Real e = 1e-5;
        State xp = x.copy(), xm = x.copy();
        xp.axpy(e, d);
        xm.axpy(-e, d);
        sys.rhs(0, xp, fp);
        sys.rhs(0, xm, fm);
        fp.axpy(-1, fm);
        fp.scale(0.5 / e);
        fp.axpy(-1, jd);
        for (std::size_t i = 0; i < vars.size(); ++i)
            EXPECT_LE(fp[i].norm2(), 1e-6 * jd[i].norm2() + 1e-14) << m.name << " " << vars[i].name;
    }
}

TEST_F(ShallowWaterDissipation, ShearViscosityDampsEveryVelocityOfTwoGridLengths)
{
    // Checkerboards and stripes, which centered differences do not see.
    for (const auto& m : models({"[true, true]"}))
        for (int kind = 0; kind < 3; ++kind)
            for (int component = 0; component < 2; ++component) {
                Config c = config(m, "{type: shallow-water-viscosity, nu: 0.02, lambda: 0.0}");
                c.set("model.hamiltonian.topography", "0.0");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                State x = vars.make_state(), xdot = vars.make_state();
                for (const char* q : {"h", "S", "Qv"}) x[vars.index(q)] = density(vars.space(q), [](Real, Real) { return 1.0; });
                const std::string name = vars.contains("v") ? "v" : "m";
                x[vars.index(name)] = velocity(vars[vars.index(name)], vars.space(name), [kind, component](Real a, Real b) {
                    // The sign of the cell or edge, constant over each of them.
                    const Real p = std::cos(16 * pi * (a - 0.5 / 16)), q = std::cos(8 * pi * (b - 0.0625));
                    std::array<Real, 2> u{0, 0};
                    u[static_cast<std::size_t>(component)] = 0.1 * (kind == 0 ? p : kind == 1 ? q : p * q);
                    return u;
                });
                if (vmax(x[vars.index(name)]) < 1e-12) continue; // the mode vanishes on this grid's integrals
                sys.rhs_terms(0, x, xdot, sys.select_terms({"shallow-water-viscosity"}, "test"));
                // u . u_t = -r |u|^2 with r = 4 nu / dx^2 for the waves along the coarser direction. In Lie-Poisson form
                // the tangential differences do not see these waves, which leaves half of it for a shear wave.
                PetscScalar work, size;
                VecDot(xdot[vars.index(name)].global_vec(), x[vars.index(name)].global_vec(), &work);
                VecDot(x[vars.index(name)].global_vec(), x[vars.index(name)].global_vec(), &size);
                EXPECT_LT(PetscRealPart(work) / PetscRealPart(size), (vars.contains("v") ? -0.99 : -0.49) * 0.02 * 4 * 8 * 8) << m.name << " " << kind << " " << component;
            }
}

TEST_F(ShallowWaterDissipation, StepsKeepTheEnergyAndRaiseTheEntropyByTheProduction)
{
    // The energy-conserving method keeps the energy to the tolerance of its solver.
    for (const auto& m : models({"[true, false]"})) {
        Config c = config(m, std::string(kViscosity) + ", " + kDiffusion);
        c.set("timestepping", "{method: energy-conserving, energy-conserving: {quadrature_points: 4}, dt: 0.01, num_steps: 6}");
        c.set("initial-conditions.name", "shallow-water-gaussian");
        for (const char* key : {"g", "H0"}) c.set(std::string("initial-conditions.params.") + key, "1.0");
        c.set("initial-conditions.params.dh", "0.2");
        c.set("initial-conditions.params.sigma", "0.2");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto production = [&] {
            StatsRow row;
            sys.statistics(0, sim.state(), row);
            return row.get("entropy_production_shallow-water-viscosity") + row.get("entropy_production_moist-diffusion");
        };
        const Real E = sys.energy(sim.state()), S = sys.entropy(sim.state()), before = production();
        sim.run();
        // The brackets keep the entropy to the error of their edge values, far less than what the processes produce.
        const Real gain = sys.entropy(sim.state()) - S, expected = 0.06 * 0.5 * (before + production());
        EXPECT_GT(gain, 0) << m.name;
        EXPECT_NEAR(gain / expected, 1, 0.2) << m.name;
        EXPECT_LT(std::abs(sys.energy(sim.state()) / E - 1), 1e-11) << m.name;
    }
}

TEST_F(ShallowWaterDissipation, DryFlowsAndOneDimensionTakeTheViscosity)
{
    for (const auto& m : models({"[true, true]"})) {
        Config c = config(m, "{type: shallow-water-viscosity, nu: 0.02}");
        c.set("model.hamiltonian", "{type: thermal-shallow-water}");
        c.set("model.entropy", "{type: total-entropy, variable: S}");
        c.set("initial-conditions", "{name: density-wave}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const State x = rough_state(sys);
        State xdot = sys.variables().make_state();
        sys.rhs_terms(0, x, xdot, sys.select_terms({"shallow-water-viscosity"}, "test"));
        // The entropy is the total of S, which the heating raises.
        EXPECT_GT(total(xdot[sys.variables().index("S")]), 0) << m.name;
        Gradient dH = sys.variables().make_gradient();
        sys.energy_gradient(x, dH);
        EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-12 * total(xdot[sys.variables().index("S")])) << m.name;
    }
    for (const char* periodic : {"true", "false"}) {
        // One dimension: h u_t = ((2 nu + lambda) h u_x)_x.
        std::array<Real, 2> error{};
        for (int level = 0; level < 2; ++level) {
            Config c = config({"", "{type: lie-poisson}", "twisted-on-primal", periodic}, kViscosity);
            c.set("mesh", std::string("{dim: 1, cells: [") + (level == 0 ? "32" : "64") + "], lengths: [1.0], periodic: " + periodic +
                              ", grid_mapping: twisted-on-primal}");
            c.set("model.hamiltonian", "{type: thermal-shallow-water}");
            c.set("model.entropy", "{type: total-entropy, variable: S}");
            c.set("initial-conditions", "{name: shallow-water-gaussian, params: {g: 1.0, H0: 1.0, dh: 0.1, sigma: 0.1}}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const auto h = [](Real a) { return 1 + 0.2 * std::cos(2 * pi * a); };
            const auto u = [](Real a) { return 0.3 * std::sin(2 * pi * a); };
            const auto stress = [&h](Real a) { return (2 * kNu + kLambda) * h(a) * 0.6 * pi * std::cos(2 * pi * a); };
            const auto cells = [](const declib::SpacePtr& V, const std::function<Real(Real)>& f) {
                return V->from_function([&f](std::span<const Real> p, std::span<Scalar> o) { o[0] = f(p[0]); });
            };
            State x = vars.make_state(), xdot = vars.make_state();
            x[vars.index("h")] = cells(vars.space("h"), h);
            x[vars.index("S")] = cells(vars.space("S"), h);
            x[vars.index("m")] = cells(vars.space("m"), [&](Real a) { return h(a) * u(a); });
            sys.rhs_terms(0, x, xdot, sys.select_terms({"shallow-water-viscosity"}, "test"));
            declib::Form exact = cells(vars.space("m"), [&](Real a) { return (stress(a + 1e-4) - stress(a - 1e-4)) / 2e-4; });
            const Real size = exact.norm2();
            exact.axpy(-1, xdot[vars.index("m")]);
            error[static_cast<std::size_t>(level)] = exact.norm2() / size;
        }
        EXPECT_GT(std::log2(error[0] / error[1]), 1.9) << periodic << " " << error[0] << " " << error[1];
    }
}

TEST_F(ShallowWaterDissipation, BadConfigurationsAreRefused)
{
    const Model curl = models({"[true, true]"})[0];
    const auto error = [&curl](const std::string& metric) { return error_of(config(curl, metric)); };
    EXPECT_NE(error("{type: shallow-water-viscosity}").find("needs a positive nu"), std::string::npos);
    EXPECT_NE(error("{type: shallow-water-viscosity, nu: -1.0}").find("nu"), std::string::npos);
    EXPECT_NE(error("{type: shallow-water-viscosity, nu: 1.0, lambda: -1.0}").find("lambda"), std::string::npos);
    EXPECT_NE(error("{type: shallow-water-viscosity, nu: 1.0, kappa: 1.0}").find("kappa"), std::string::npos);
    EXPECT_NE(error("{type: moist-diffusion}").find("needs a positive conductivity"), std::string::npos);
    EXPECT_NE(error("{type: moist-diffusion, conductivity: -1.0}").find("conductivity"), std::string::npos);
    EXPECT_NE(error("{type: moist-diffusion, vapour_diffusivity: 1.0, soret: 1.0}").find("soret"), std::string::npos);

    Config dry = config(curl, kDiffusion);
    dry.set("model.hamiltonian", "{type: thermal-shallow-water}");
    dry.set("model.entropy", "{type: total-entropy, variable: S}");
    dry.set("initial-conditions", "{name: density-wave}");
    EXPECT_NE(error_of(dry).find("moist-thermal-shallow-water"), std::string::npos);
    Config other = config(curl, kViscosity);
    other.set("model.entropy", "{type: total-entropy, variable: Qv}");
    EXPECT_NE(error_of(other).find("depends on S"), std::string::npos);
    Config deep = config(curl, kViscosity);
    deep.set("model.hamiltonian.topography", "-2.0");
    EXPECT_NE(error_of(deep).find("h / 2 + b > 0"), std::string::npos);
}
