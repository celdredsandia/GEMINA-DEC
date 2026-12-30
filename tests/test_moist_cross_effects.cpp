// The cross effects of the metric brackets moist-diffusion and phase-change (Soret and Dufour effects, cross-diffusion,
// transport that depends on the sense of rotation, coupled reactions, reactions coupled to the divergence of the
// flow) and the entropy family ideal-gas-like, in curl form on both mappings and in Lie-Poisson form. CTest runs this
// file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <petscvec.h>

#include "curl_form_case.hpp"
#include "declib/declib.hpp"
#include "gemina/brackets/phase_change.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

constexpr Real pi_ = std::numbers::pi;
constexpr Real kL = 0.3, kalpha = 2;            // q0 = H0 = g = 1
constexpr Real kKappa = 0.03, kDv = 0.04, kDc = 0.02;
constexpr Real kSoret = 0.5, kHeatCloud = 0.3, kVapourCloud = -0.4, kOddSoret = 0.3, kOddCloud = 0.2;
constexpr Real kTau = 0.5, kTauRain = 0.8, kReactions = 0.6, kBulk = 0.1, kBulkRain = -0.05;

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

const std::string kTransport =
    "{type: moist-diffusion, conductivity: 0.03, vapour_diffusivity: 0.04, cloud_diffusivity: 0.02, "
    "correlations: {heat_vapour: 0.5, heat_cloud: 0.3, vapour_cloud: -0.4}, odd_correlations: {heat_vapour: 0.3, vapour_cloud: 0.2}}";
const std::string kReacting = "{type: phase-change, condensation: {tau: 0.5}, rain_evaporation: {tau: 0.8}, "
                              "coupling: {reactions: 0.6, condensation: 0.1, rain_evaporation: -0.05}}";

struct Model {
    std::string name, bracket, mapping, periodic;
    bool ideal = false;
};

std::vector<Model> models(const std::vector<std::string>& boundaries)
{
    std::vector<Model> out;
    for (const bool ideal : {false, true})
        for (const auto& p : boundaries) {
            const std::string what = " " + p + (ideal ? " ideal-gas-like" : "");
            for (const auto& m : kMappings) out.push_back({"curl-form " + m + what, "{type: curl-form, coriolis: 0.0}", m, p, ideal});
            out.push_back({"lie-poisson" + what, "{type: lie-poisson, coriolis: 0.0}", "twisted-on-primal", p, ideal});
        }
    return out;
}

const std::vector<std::string> kBoundaries{"[true, true]", "[true, false]", "[false, false]"};

Config config(const Model& m, const std::string& metric)
{
    Config c = Config::load_string(kModel);
    c.set("mesh.grid_mapping", m.mapping);
    c.set("mesh.periodic", m.periodic);
    c.set("model.poisson_brackets", "[" + m.bracket + "]");
    c.set("model.metric_brackets", "[" + metric + "]");
    if (m.ideal) c.set("model.entropy.family", "ideal-gas-like");
    return c;
}

using Field = std::function<Real(Real, Real)>;
using VectorField = std::function<std::array<Real, 2>(Real, Real)>;

/// The continuous processes for smooth fields that are even about the walls y = 0 and y = 1.5 (the y velocity odd).
/// All cells are below saturation with more condensed water than the deficit.
struct Continuum {
    bool ideal = false, odd = true;
    static constexpr Real kx = 2 * pi_, ky = 2 * pi_ / 1.5, e = 1e-4;

    static Real h(Real x, Real y) { return 1 + 0.1 * std::sin(kx * x) * std::cos(ky * y); }
    static Real s(Real x, Real y) { return 1 + 0.1 * std::cos(kx * x + 0.4) * std::cos(ky * y); }
    static Real qv(Real x, Real y) { return 0.3 + 0.1 * std::sin(kx * x + 1) * std::cos(2 * ky * y); }
    static Real qc(Real x, Real y) { return 2 + 0.5 * std::cos(kx * x) * std::cos(ky * y); }
    static Real qr(Real, Real) { return 3; }
    static std::array<Real, 2> u(Real x, Real y)
    {
        return {0.3 * std::sin(kx * x) * std::cos(ky * y) + 0.1, 0.2 * std::cos(kx * x + 0.7) * std::sin(ky * y)};
    }
    static Real div(Real x, Real y)
    {
        return 0.3 * kx * std::cos(kx * x) * std::cos(ky * y) + 0.2 * ky * std::cos(kx * x + 0.7) * std::cos(ky * y);
    }
    static std::array<Real, 2> grad(const Field& f, Real x, Real y)
    {
        return {(f(x + e, y) - f(x - e, y)) / (2 * e), (f(x, y + e) - f(x, y - e)) / (2 * e)};
    }

    [[nodiscard]] Real R() const { return 2 * kL / kalpha; }
    [[nodiscard]] Real temperature(Real x, Real y) const
    {
        return h(x, y) / 2 * (ideal ? s(x, y) : std::exp(-kalpha * (1 - s(x, y))));
    }
    [[nodiscard]] Real q_sat(Real x, Real y) const
    {
        return ideal ? std::exp(kalpha * (1 / (h(x, y) * s(x, y)) - 1)) : std::exp(kalpha * (1 - s(x, y))) / h(x, y);
    }

    [[nodiscard]] Real fade(std::size_t a, Real x, Real y) const
    {
        const Real q = a == 2 ? qc(x, y) : qv(x, y);
        return a == 2 || (a == 1 && ideal) ? std::sqrt(q / (q + 1e-3)) : 1;
    }
    /// J_a = sum_b sqrt(K_a K_b) f_a f_b (C_ab X_b + C'_ab z x X_b) of heat, vapour and cloud for a != b, f_a = sqrt(q_a / (q_a + trace)) of
    /// a water whose K_a goes with its content, with the default trace_ratio.
    [[nodiscard]] std::array<Real, 2> flux(std::size_t a, Real x, Real y) const
    {
        const Real T = temperature(x, y), H = h(x, y);
        const std::array<Real, 3> K{H * kKappa * T * T, H * kDv * (ideal ? qv(x, y) / R() : 1 / (2 * kL)),
                                    H * kDc * qc(x, y) * (ideal ? 1 / R() : 1 / (2 * kL))};
        const auto heat = grad([this](Real p, Real q) { return 1 / temperature(p, q); }, x, y);
        auto vapour = grad(qv, x, y);
        for (Real& v : vapour) v *= ideal ? -R() / qv(x, y) : -2 * kL;
        const std::array<std::array<Real, 2>, 3> X{heat, vapour, {0, 0}};
        const Real C[3][3] = {{1, kSoret, kHeatCloud}, {kSoret, 1, kVapourCloud}, {kHeatCloud, kVapourCloud, 1}};
        const Real O[3][3] = {{0, kOddSoret, 0}, {-kOddSoret, 0, kOddCloud}, {0, -kOddCloud, 0}};
        const Real turn = odd ? 1 : 0;
        std::array<Real, 2> J{};
        for (std::size_t b = 0; b < 3; ++b) {
            const Real k = a == b ? K[a] : std::sqrt(K[a] * K[b]) * fade(a, x, y) * fade(b, x, y);
            J[0] += k * (C[a][b] * X[b][0] - turn * O[a][b] * X[b][1]);
            J[1] += k * (C[a][b] * X[b][1] + turn * O[a][b] * X[b][0]);
        }
        return J;
    }
    /// -div J_a
    [[nodiscard]] Real transport(std::size_t a, Real x, Real y) const
    {
        return -(flux(a, x + e, y)[0] - flux(a, x - e, y)[0] + flux(a, x, y + e)[1] - flux(a, x, y - e)[1]) / (2 * e);
    }

    /// The rates of evaporation of cloud and rain per area.
    [[nodiscard]] std::array<Real, 2> rates(Real x, Real y) const
    {
        const Real T = temperature(x, y), qs = q_sat(x, y), q = qv(x, y), H = h(x, y);
        const Real A = ideal ? R() * std::log(qs / q) : 2 * kL * (qs - q), k = (qs - q) / A;
        const std::array<Real, 2> N{A + kL * kBulk * div(x, y) / T, A + kL * kBulkRain * div(x, y) / T};
        const std::array<Real, 2> L{H * k / kTau, H * k / kTauRain};
        // Rain takes no vapour: its coupling ends where it would. The coupling has a kink where the divergence is 0 and the two forces are equal.
        const Real c = kReactions * std::sqrt(L[0] * L[1]) * std::min(1.0, std::max(N[1], 0.0) / std::abs(N[0]));
        return {L[0] * N[0] + c * N[1], c * N[0] + L[1] * N[1]};
    }
    /// L sum_r t_r J_r, minus the viscous pressure of the reactions.
    [[nodiscard]] Real tension(Real x, Real y) const
    {
        const auto J = rates(x, y);
        return kL * (kBulk * J[0] + kBulkRain * J[1]);
    }
};

declib::Form density(const declib::SpacePtr& V, const Field& f)
{
    return V->from_function([&f](std::span<const Real> x, std::span<Scalar> o) { o[0] = f(x[0], x[1]); });
}

/// @p u as the momentum variable of a model: the circulations of u, or the integrals of u.
declib::Form velocity(bool curl, const declib::SpacePtr& V, const VectorField& u)
{
    const auto f = [&u](std::span<const Real> x, std::span<Scalar> o) {
        const auto w = u(x[0], x[1]);
        o[0] = w[0];
        o[1] = w[1];
    };
    return curl ? V->from_function(f, declib::FieldKind::OneForm) : V->from_function(f);
}

State smooth_state(const VariableSet& vars)
{
    using C = Continuum;
    State x = vars.make_state();
    const std::array<std::pair<const char*, Field>, 5> fields{{{"h", C::h},
                                                               {"S", [](Real a, Real b) { return C::h(a, b) * C::s(a, b); }},
                                                               {"Qv", [](Real a, Real b) { return C::h(a, b) * C::qv(a, b); }},
                                                               {"Qc", [](Real a, Real b) { return C::h(a, b) * C::qc(a, b); }},
                                                               {"Qr", [](Real a, Real b) { return C::h(a, b) * C::qr(a, b); }}}};
    for (const auto& [name, f] : fields) x[vars.index(name)] = density(vars.space(name), f);
    const bool curl = vars.contains("v");
    const std::string name = curl ? "v" : "m";
    x[vars.index(name)] = velocity(curl, vars.space(name), [curl](Real a, Real b) {
        auto u = C::u(a, b);
        if (!curl)
            for (Real& c : u) c *= C::h(a, b);
        return u;
    });
    return x;
}

/// Positive densities with 20% noise, half of the cells without cloud, and a random velocity.
State rough_state(const MetriplecticSystem& sys)
{
    const auto& vars = sys.variables();
    State x = smooth_state(vars), r = vars.make_state();
    const std::string name = vars.contains("v") ? "v" : "m";
    randomize(r, 7);
    // Little condensed water: evaporation is limited by it in some cells and not in others.
    x[vars.index("Qc")].scale(0.1);
    x[vars.index("Qr")].scale(0.1);
    x[vars.index("Qv")].scale(2.5);
    for (std::size_t i = 0; i < vars.size(); ++i) {
        const Real size = vmax(x[i]);
        if (vars[i].name == name) x[i].axpy(size, r[i]);
        else if (vars[i].name != "v_wall") {
            declib::Form noise = r[i].copy();
            VecPointwiseMult(noise.global_vec(), noise.global_vec(), x[i].global_vec());
            x[i].axpy(vars[i].name == "Qc" ? 2 : 0.2, noise);
        }
    }
    Vec c = x[vars.index("Qc")].global_vec(), zero;
    VecDuplicate(c, &zero);
    VecSet(zero, 0);
    VecPointwiseMax(c, c, zero);
    VecDestroy(&zero);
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

class MoistCrossEffects : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(MoistCrossEffects, BracketsAreSymmetricPositiveAndDegenerateOnTheEnergy)
{
    // Correlations inside the admissible set and on its boundary: 0.6^2 + 0.8^2 = 1 leaves a zero eigenvalue.
    const std::string edge = "{type: moist-diffusion, conductivity: 0.03, vapour_diffusivity: 0.04, "
                             "correlations: {heat_vapour: 0.6}, odd_correlations: {heat_vapour: 0.8}}",
                      odd = "{type: moist-diffusion, conductivity: 0.03, vapour_diffusivity: 0.04, odd_correlations: {heat_vapour: 1.0}}",
                      full = "{type: phase-change, condensation: {tau: 0.5}, rain_evaporation: {tau: 0.8}, "
                             "coupling: {reactions: -1.0, condensation: 0.3}}";
    for (const auto& m : models(kBoundaries))
        for (const auto& metric : {kTransport, edge, odd, kReacting, full}) {
            SCOPED_TRACE(m.name + " " + metric);
            Simulation sim(PETSC_COMM_WORLD, config(m, metric));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = rough_state(sys);
            Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
            sys.energy_gradient(x, dH);
            sys.entropy_gradient(x, dS);
            const Gradient a = random_gradient(vars, 1), b = random_gradient(vars, 2);
            const Real aa = sys.metric_bilinear(x, a, a), bb = sys.metric_bilinear(x, b, b), ab = sys.metric_bilinear(x, a, b);
            EXPECT_GT(aa, 0);
            EXPECT_GT(bb, 0);
            EXPECT_GT(sys.metric_bilinear(x, dS, dS), 0);
            EXPECT_LT(std::abs(ab - sys.metric_bilinear(x, b, a)), 1e-13 * std::sqrt(aa * bb));
            EXPECT_LE(std::abs(ab), std::sqrt(aa * bb));
            EXPECT_LT(std::abs(sys.metric_bilinear(x, a, dH)), 1e-12 * std::sqrt(aa) * std::max(std::sqrt(aa), 1.0));
        }
}

TEST_F(MoistCrossEffects, EnergyWaterAndMassAreExactAndTheEntropyGrowsByTheProduction)
{
    for (const auto& m : models(kBoundaries))
        for (const auto& metric : {kTransport, kReacting}) {
            SCOPED_TRACE(m.name + " " + metric);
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
            EXPECT_GT(size, 0);
            EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-13 * size);
            EXPECT_EQ(vmax(xdot[vars.index("h")]), 0);
            Real water = 0, water_size = 0;
            for (const char* q : {"Qv", "Qc", "Qr"}) {
                water += total(xdot[vars.index(q)]);
                water_size += l1(xdot[vars.index(q)]);
            }
            EXPECT_LE(std::abs(water), 1e-13 * water_size);
            const Real rate = sys.pair(xdot, dS);
            EXPECT_GT(rate, 0);
            StatsRow row;
            sys.statistics(0, x, row);
            EXPECT_NEAR(row.get("entropy_production_" + name) / rate, 1, 1e-11);
        }
}

TEST_F(MoistCrossEffects, TendenciesConvergeToTheContinuousOnesAtSecondOrder)
{
    for (const auto& m : models({"[true, true]", "[true, false]"})) {
        // At a wall these fields would carry an odd flux through it, which the bracket does not let pass.
        const bool walls = m.periodic != "[true, true]";
        const Continuum exact{m.ideal, !walls};
        const std::string transport = walls ? kTransport.substr(0, kTransport.find(", odd_correlations")) + "}" : kTransport;
        std::array<std::array<Real, 7>, 2> error{};
        for (int level = 0; level < 2; ++level) {
            Config c = config(m, transport + ", " + kReacting);
            c.set("mesh.cells", level == 0 ? "[32, 32]" : "[64, 64]");
            c.set("model.hamiltonian.topography", "0.0");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x = smooth_state(vars), xdot = vars.make_state();
            const bool curl = vars.contains("v");
            const std::string name = curl ? "v" : "m";
            sys.hamiltonian().constrain(x, {vars.index(name)});
            const auto relative = [](const declib::Form& a, const declib::Form& b, const declib::Form* weight = nullptr) {
                declib::Form d = a.copy(), size = b.copy();
                VecAXPY(d.global_vec(), -1, b.global_vec());
                if (weight)
                    for (declib::Form* f : {&d, &size}) VecPointwiseMult(f->global_vec(), f->global_vec(), weight->global_vec());
                return d.norm2() / size.norm2();
            };
            auto& e = error[static_cast<std::size_t>(level)];
            const auto compare = [&](const char* q, const Field& f) { return relative(xdot[vars.index(q)], density(vars.space(q), f)); };
            sys.rhs_terms(0, x, xdot, sys.select_terms({"moist-diffusion"}, "test"));
            e[0] = compare("S", [&](Real a, Real b) { return exact.transport(0, a, b) / (exact.h(a, b) / 2); });
            e[1] = compare("Qv", [&](Real a, Real b) { return exact.transport(1, a, b); });
            e[2] = compare("Qc", [&](Real a, Real b) { return exact.transport(2, a, b); });
            sys.rhs_terms(0, x, xdot, sys.select_terms({"phase-change"}, "test"));
            // The square of the divergence as a weight takes out the kink of the rates at a divergence of 0, where the order is lower.
            const Field smooth = [](Real a, Real b) { return Continuum::div(a, b) * Continuum::div(a, b); };
            const auto rate = [&](const char* q, const Field& f) {
                const declib::Form weight = density(vars.space(q), smooth);
                return relative(xdot[vars.index(q)], density(vars.space(q), f), &weight);
            };
            e[3] = rate("Qc", [&](Real a, Real b) { return -exact.rates(a, b)[0]; });
            e[4] = rate("Qr", [&](Real a, Real b) { return -exact.rates(a, b)[1]; });
            e[5] = rate("S", [&](Real a, Real b) {
                const auto J = exact.rates(a, b);
                return (kL * (J[0] + J[1]) + exact.tension(a, b) * exact.div(a, b)) / (exact.h(a, b) / 2);
            });
            State force = vars.make_state();
            force[vars.index(name)] = velocity(curl, vars.space(name), [&](Real a, Real b) {
                auto f = Continuum::grad([&](Real p, Real q) { return exact.tension(p, q); }, a, b);
                if (curl)
                    for (Real& v : f) v /= exact.h(a, b);
                return f;
            });
            if (curl) sys.hamiltonian().constrain(force, {vars.index(name)});
            const declib::Form weight =
                velocity(curl, vars.space(name), [&](Real a, Real b) { return std::array<Real, 2>{smooth(a, b), smooth(a, b)}; });
            e[6] = relative(xdot[vars.index(name)], force[vars.index(name)], &weight);
        }
        const std::array<const char*, 7> names{"heat flux", "vapour flux", "cloud flux", "cloud", "rain", "heating", "pressure"};
        for (std::size_t i = 0; i < names.size(); ++i) {
            const Real order = std::log2(error[0][i] / error[1][i]);
            EXPECT_GT(order, 1.9) << m.name << " " << names[i] << " " << error[0][i] << " " << error[1][i];
            EXPECT_LT(error[1][i], 0.02) << m.name << " " << names[i];
        }
    }
}

TEST_F(MoistCrossEffects, TendencyHasItsDerivatives)
{
    for (const auto& m : models({"[true, false]"})) {
        Simulation sim(PETSC_COMM_WORLD, config(m, kTransport + ", " + kReacting));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        // Smooth in every cell: the switches of the reactions have no derivative where they turn.
        State x = smooth_state(vars), r = vars.make_state();
        const std::string name = vars.contains("v") ? "v" : "m";
        randomize(r, 3); // nor have the upwinded fluxes where the velocity is zero
        x[vars.index(name)].axpy(0.1 * vmax(x[vars.index(name)]), r[vars.index(name)]);
        sys.hamiltonian().constrain(x, {vars.index(name)});
        ASSERT_EQ(sys.linearization_obstacle(), "") << m.name;
        ASSERT_NE(sys.linearization_quality(), LinearizationQuality::Approximate) << m.name;
        State d = x.copy();
        randomize(d, 5);
        for (std::size_t i = 0; i < vars.size(); ++i) d[i].scale(0.1 * vmax(x[i]));
        if (vars.contains("v")) sys.hamiltonian().constrain(d, {vars.index("v")});
        State jd = vars.make_state(), fp = vars.make_state(), fm = vars.make_state();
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

TEST_F(MoistCrossEffects, IdealGasLikeEntropyIsConservedByTheBracketsWithItsEdgeValues)
{
    // <dS, J dH> for the Poisson brackets with the two-point ratios of the entropy, against the size of its terms.
    const auto rate = [](Model m, const std::string& bracket) {
        m.bracket = bracket;
        Simulation sim(PETSC_COMM_WORLD, config(m, kReacting));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = rough_state(sys);
        State xdot = vars.make_state();
        sys.rhs_terms(0, x, xdot, sys.select_terms({"model"}, "test", {"phase-change"}));
        Gradient dS = vars.make_gradient();
        sys.entropy_gradient(x, dS);
        Real size = 0;
        for (std::size_t i = 0; i < vars.size(); ++i) {
            declib::Form t = xdot[i].copy();
            VecPointwiseMult(t.global_vec(), xdot[i].global_vec(), dS[i].global_vec());
            size += l1(t);
        }
        return std::abs(sys.pair(xdot, dS)) / size;
    };
    for (const auto& m : models({"[true, true]"})) {
        const bool curl = m.bracket.find("curl") != std::string::npos;
        EXPECT_LT(rate(m, curl ? "{type: curl-form, coriolis: 0.0, transport: {buoyancy: entropy-conserving}}"
                               : "{type: lie-poisson, coriolis: 0.0, mixing_ratios: entropy-conserving}"), 1e-13) << m.name;
        EXPECT_GT(rate(m, m.bracket), 1e-7) << m.name;
    }
}

TEST_F(MoistCrossEffects, IdealGasLikeAdjustmentReachesItsSaturation)
{
    const Model m{"", "{type: curl-form, coriolis: 0.0}", "twisted-on-primal", "[true, true]", true};
    Config c = config(m, "{type: phase-change, condensation: {tau: 0}}");
    c.set("timestepping", "{method: split, dt: 0.1, num_steps: 1, split: {scheme: lie, groups: "
                          "[{terms: [model], method: rk4}, {terms: [phase-change], method: saturation-adjustment}]}}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    State x = rough_state(sys);
    x[vars.index("Qc")].axpy(1, x[vars.index("h")]); // enough cloud everywhere
    const Real H = sys.energy(x), S = sys.entropy(x), W = total(x[vars.index("Qv")]) + total(x[vars.index("Qc")]);
    dynamic_cast<const PhaseChangeBracket&>(*sys.metric_brackets().at(0)).advance(x, 0.1, 8);
    EXPECT_NEAR(sys.energy(x) / H, 1, 1e-14);
    EXPECT_GT(sys.entropy(x), S);
    EXPECT_NEAR((total(x[vars.index("Qv")]) + total(x[vars.index("Qc")])) / W, 1, 1e-14);
    // Without a reaction left the affinity dS/dQv - dS/dQc + L (dS/dS) / pi is zero.
    Gradient dS = vars.make_gradient(), dH = vars.make_gradient();
    sys.entropy_gradient(x, dS);
    sys.energy_gradient(x, dH);
    declib::Form A = dS[vars.index("Qv")].copy(), t = dS[vars.index("S")].copy();
    VecPointwiseDivide(t.global_vec(), t.global_vec(), dH[vars.index("S")].global_vec());
    // The pairing signs of the densities agree, so the quotient has lost them.
    const Real sign = total(dH[vars.index("S")]) > 0 ? 1 : -1;
    VecAXPY(A.global_vec(), sign * kL, t.global_vec());
    EXPECT_LT(vmax(A), 1e-13);
}

TEST_F(MoistCrossEffects, StepsKeepTheEnergyAndRaiseTheEntropy)
{
    for (const auto& m : models({"[true, false]"})) {
        Config c = config(m, kTransport + ", " + kReacting);
        c.set("timestepping", "{method: energy-conserving, energy-conserving: {quadrature_points: 6}, dt: 0.01, num_steps: 6}");
        c.set("initial-conditions.name", "shallow-water-gaussian");
        for (const char* key : {"g", "H0"}) c.set(std::string("initial-conditions.params.") + key, "1.0");
        c.set("initial-conditions.params.dh", "0.2");
        c.set("initial-conditions.params.sigma", "0.2");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const Real E = sys.energy(sim.state()), S = sys.entropy(sim.state());
        sim.run();
        EXPECT_GT(sys.entropy(sim.state()), S) << m.name;
        EXPECT_LT(std::abs(sys.energy(sim.state()) / E - 1), 1e-11) << m.name;
    }
}

TEST_F(MoistCrossEffects, BadConfigurationsAreRefused)
{
    const Model m = models({"[true, true]"}).front();
    const auto refused = [&m](const std::string& metric, const std::string& expect) {
        const std::string e = error_of(config(m, metric));
        EXPECT_NE(e.find(expect), std::string::npos) << metric << ": " << e;
    };
    const std::string diffusion = "{type: moist-diffusion, conductivity: 0.03, vapour_diffusivity: 0.04, ";
    refused(diffusion + "correlations: {heat_vapour: 1.5}}", "correlations.heat_vapour");
    refused(diffusion + "correlations: {vapour_heat: 0.5}}", "vapour_heat");
    refused(diffusion + "trace_ratio: -0.1}", "trace_ratio");
    refused(diffusion + "correlations: {vapour_cloud: 0.5}}", "cloud_diffusivity");
    refused(diffusion + "cloud_diffusivity: 0.1}", "cloud_diffusivity");
    refused(diffusion + "odd_correlations: {heat_vapour: 0.8}, correlations: {heat_vapour: 0.7}}", "positive semidefinite");
    refused(diffusion + "cloud_diffusivity: 0.1, correlations: {heat_vapour: 0.9, heat_cloud: 0.9, vapour_cloud: -0.9}}", "positive semidefinite");
    const std::string reactions = "{type: phase-change, condensation: {tau: 1.0}, ";
    refused(reactions + "coupling: {reactions: 0.5}}", "coupling.reactions");
    refused(reactions + "rain_evaporation: {tau: 1.0}, coupling: {reactions: -1.1}}", "coupling.reactions");
    refused(reactions + "coupling: {rain_evaporation: 0.5}}", "coupling.rain_evaporation");
    refused("{type: phase-change, condensation: {tau: 0}, coupling: {condensation: 0.5}}", "condensation.tau");
    Config split = config(m, reactions + "coupling: {condensation: 0.5}}");
    split.set("timestepping", "{method: split, dt: 0.1, num_steps: 1, split: {scheme: lie, groups: "
                              "[{terms: [model], method: rk4}, {terms: [phase-change], method: saturation-adjustment}]}}");
    EXPECT_NE(error_of(split).find("coupling"), std::string::npos) << error_of(split);
    Config family = config(m, reactions + "}");
    family.set("model.entropy.family", "van-der-waals");
    EXPECT_NE(error_of(family).find("entropy.family"), std::string::npos) << error_of(family);
}
