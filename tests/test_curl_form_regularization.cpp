// The metric brackets fourth-order-regularization and second-order-regularization on thermal shallow water in the curl form,
// dry and moist, on both mappings, with and without walls. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <string>
#include <vector>

#include <petscvec.h>

#include "bracket_graph.hpp"
#include "curl_form_case.hpp"
#include "declib/declib.hpp"
#include "declib/operators/flux_limiter.hpp"
#include "fingerprints.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/linearizable.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

constexpr Real pi = std::numbers::pi;

struct Kind {
    int order;
    bool moist;
    const char *entropy, *variable;

    [[nodiscard]] std::string type() const { return order == 2 ? "second-order-regularization" : "fourth-order-regularization"; }
    [[nodiscard]] std::string what() const { return type() + " " + entropy + " " + variable; }
};
const char* kTotal = "{type: total-entropy, variable: S}";
const char* kDry = "{type: shallow-water, g: 1.0}";
const char* kZerroukat = "{type: moist-shallow-water, family: zerroukat-allen, g: 1.0, H0: 1.0, q0: 1.0, alpha: 2.0}";
const char* kIdeal = "{type: moist-shallow-water, family: ideal-gas-like, g: 1.0, H0: 1.0, q0: 1.0, alpha: 2.0}";
const std::vector<Kind> kKinds = {{4, false, kDry, "entropy"},     {4, false, kDry, "buoyancy"},  {4, false, kTotal, "entropy"},
                                  {4, true, kZerroukat, "buoyancy"}, {4, true, kIdeal, "entropy"}, {2, false, kDry, "entropy"},
                                  {2, false, kDry, "buoyancy"},    {2, true, kIdeal, "entropy"},  {2, true, kZerroukat, "buoyancy"}};

/// The boundaries and the map of a mesh.
struct Mesh {
    const char *mapping, *periodic, *geometry;
    [[nodiscard]] bool rectilinear() const { return std::string(geometry) == "rectilinear"; }
};
const char* kStretched = "{type: stretched, amplitude: [0.1, -0.08]}";
const std::vector<Mesh> kMeshes = {
    {"twisted-on-primal", "[true, true]", "rectilinear"},   {"straight-on-primal", "[true, true]", "rectilinear"},
    {"twisted-on-primal", "[true, false]", "rectilinear"},  {"straight-on-primal", "[false, true]", "rectilinear"},
    {"twisted-on-primal", "[false, false]", "rectilinear"}, {"straight-on-primal", "[false, false]", "rectilinear"},
    {"twisted-on-primal", "[false, true]", kStretched},     {"straight-on-primal", "[true, false]", kStretched}};

Config config(const Mesh& mesh, const Kind& kind, const std::string& more = "", bool mountain = true, const std::string& cells = "[16, 12]")
{
    Config c = Config::load_string(R"(
mesh: {dim: 2, lengths: [1.0, 1.5]}
model:
  poisson_brackets: [{type: curl-form, coriolis: 0.5}]
initial-conditions: {name: density-wave}
timestepping: {method: rk4, dt: 1.0e-3, num_steps: 1}
)");
    c.set("mesh.cells", cells);
    c.set("mesh.grid_mapping", mesh.mapping);
    c.set("mesh.periodic", mesh.periodic);
    if (!mesh.rectilinear()) c.set("mesh.geometry", mesh.geometry);
    c.set("model.metric_brackets", "[{type: " + kind.type() + ", variable: " + kind.variable + more + "}]");
    c.set("model.entropy", kind.entropy);
    c.set("model.hamiltonian", std::string("{type: ") + (kind.moist ? "moist-thermal-shallow-water, latent_energy: 0.3" : "thermal-shallow-water") +
                                   (mountain ? ", topography: {shape: gaussian, width: 0.2, amplitude: 0.1}}" : "}"));
    const std::string none = "{shape: constant, value: 0.1}";
    if (kind.moist) c.set("initial-conditions.params", "{tracers: {Qv: " + none + ", Qc: " + none + ", Qr: " + none + "}}");
    return c;
}

using Field = std::function<Real(Real, Real)>;
struct Flow {
    Field h, s, u, v;
};
/// Smooth, and with slip walls no symmetry about them: shear, and gradients of the buoyancy and the depth up to the walls.
const Flow kSmooth{[](Real x, Real y) { return 1 + 0.2 * std::sin(2 * pi * x + 0.3) * std::cos(2 * pi * y / 1.5 + 0.5); },
                   [](Real x, Real y) { return 1 + 0.1 * std::cos(2 * pi * x + 0.4) * std::sin(2 * pi * y / 1.5 + 0.9); },
                   [](Real x, Real y) { return 0.3 * std::sin(2 * pi * x) * std::cos(2 * pi * y / 1.5 + 0.8); },
                   [](Real x, Real y) { return 0.2 * std::cos(2 * pi * x + 0.7) * std::sin(2 * pi * y / 1.5); }};

State state(const MetriplecticSystem& sys, const Flow& f, const std::array<Real, 3>& q = {0.3, 0.1, 0.05})
{
    const auto& vars = sys.variables();
    State x = vars.make_state();
    const auto density = [&](const char* name, const Field& g) {
        x[vars.index(name)] = vars.space(name)->from_function([&](std::span<const Real> p, std::span<Scalar> o) { o[0] = g(p[0], p[1]); });
    };
    density("h", f.h);
    density("S", [&](Real a, Real b) { return f.h(a, b) * f.s(a, b); });
    if (vars.contains("Qv"))
        for (std::size_t w = 0; w < 3; ++w)
            density(std::array{"Qv", "Qc", "Qr"}[w], [&](Real a, Real b) { return f.h(a, b) * q[w] * (1 + 0.5 * std::sin(2 * pi * a + static_cast<Real>(w))); });
    x[vars.index("v")] = vars.space("v")->from_function(
        [&](std::span<const Real> p, std::span<Scalar> o) {
            o[0] = f.u(p[0], p[1]);
            o[1] = f.v(p[0], p[1]);
        },
        declib::FieldKind::OneForm);
    sys.hamiltonian().constrain(x, {vars.index("v")});
    return x;
}

/// The smooth state with noise of the size @p noise relative to it in the densities, and of the size 1 in the velocity.
State rough(const MetriplecticSystem& sys, Real noise = 0.3)
{
    const auto& vars = sys.variables();
    State x = state(sys, kSmooth), r = vars.make_state();
    randomize(r, 7);
    for (std::size_t i = 0; i < vars.size(); ++i) {
        if (vars[i].name == "v_wall") continue;
        if (vars[i].name != "v") {
            VecPointwiseMult(r[i].global_vec(), r[i].global_vec(), x[i].global_vec());
            x[i].axpy(noise, r[i]);
        } else x[i].axpy(vmax(x[i]), r[i]);
    }
    sys.hamiltonian().constrain(x, {vars.index("v")});
    return x;
}

State rate(const MetriplecticSystem& sys, const State& x)
{
    State y = sys.variables().make_state();
    sys.rhs_terms(0, x, y, sys.select_terms({sys.metric_brackets().at(0)->name()}, "test"));
    return y;
}

bool runs(const Kind& kind, const Mesh& mesh) { return kind.order == 4 || mesh.rectilinear(); }

class CurlFormRegularizationTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(CurlFormRegularizationTest, KeepsEnergyAndWaterAndProducesEntropy)
{
    const NodeByNode node_by_node;
    for (const auto& mesh : kMeshes)
        for (const auto& kind : kKinds) {
            if (!runs(kind, mesh)) continue;
            SCOPED_TRACE(kind.what() + " " + mesh.mapping + " " + mesh.periodic + " " + mesh.geometry);
            Simulation sim(PETSC_COMM_WORLD, config(mesh, kind));
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = rough(sys), y = rate(sys, x);
            Gradient dH = vars.make_gradient(), dS = vars.make_gradient(), a = vars.make_gradient(), b = vars.make_gradient();
            sys.energy_gradient(x, dH);
            sys.entropy_gradient(x, dS);
            Real size = 0;
            for (std::size_t i = 0; i < vars.size(); ++i) {
                declib::Form t = y[i].copy();
                VecPointwiseMult(t.global_vec(), y[i].global_vec(), dH[i].global_vec());
                size += l1(t);
            }
            EXPECT_GT(vmax(y[vars.index("v")]), 0);
            EXPECT_LT(std::abs(sys.pair(y, dH)), 1e-13 * size);
            EXPECT_EQ(vmax(y[vars.index("h")]), 0);
            if (kind.moist)
                for (const char* q : {"Qv", "Qc", "Qr"}) {
                    EXPECT_GT(l1(y[vars.index(q)]), 0);
                    EXPECT_LE(std::abs(total(y[vars.index(q)])), 1e-13 * l1(y[vars.index(q)]));
                }
            const Real production = sys.pair(y, dS);
            EXPECT_GT(production, 0);
            StatsRow row;
            sys.metric_brackets().at(0)->statistics(x, row);
            EXPECT_NEAR(row.get("entropy_production_" + kind.type()) / production, 1, 1e-11);

            randomize(a, 1);
            randomize(b, 2);
            if (vars.contains("v_wall")) // (no part of the metric form)
                for (Gradient* g : {&a, &b}) (*g)[vars.index("v_wall")].fill(0);
            const Real aa = sys.metric_bilinear(x, a, a), bb = sys.metric_bilinear(x, b, b), ab = sys.metric_bilinear(x, a, b);
            EXPECT_GT(aa, 0);
            EXPECT_GT(bb, 0);
            EXPECT_LT(std::abs(ab - sys.metric_bilinear(x, b, a)), 1e-13 * std::sqrt(aa * bb));
            EXPECT_LT(std::abs(sys.metric_bilinear(x, a, dH)), 1e-11 * aa);
        }
}

TEST_F(CurlFormRegularizationTest, KeepsALakeAtRestAndUniformFlow)
{
    // Over a mountain, with uniform buoyancy and mixing ratios: no change at rest and in a uniform flow.
    const NodeByNode node_by_node;
    for (const auto& mesh : kMeshes)
        for (const auto& kind : kKinds) {
            if (!runs(kind, mesh)) continue;
            SCOPED_TRACE(kind.what() + " " + mesh.mapping + " " + mesh.periodic + " " + mesh.geometry);
            Simulation sim(PETSC_COMM_WORLD, config(mesh, kind));
            const auto& sys = metriplectic(sim);
            const auto one = [](Real, Real) { return 1.1; };
            const auto depth = [](Real x, Real y) { return 1.3 - 0.1 * std::exp(-((x - 0.5) * (x - 0.5) + (y - 0.75) * (y - 0.75)) / 0.04); };
            const auto zero = [](Real, Real) { return 0.0; };
            const auto scale = rate(sys, rough(sys)).norm2();
            const auto flat = [&](const Field& u, const Field& v) {
                State x = state(sys, {depth, one, u, v});
                for (const char* q : {"Qv", "Qc", "Qr"})
                    if (sys.variables().contains(q)) {
                        x[sys.variables().index(q)] = x[sys.variables().index("h")].copy();
                        x[sys.variables().index(q)].scale(0.1);
                    }
                x[sys.variables().index("S")] = x[sys.variables().index("h")].copy();
                x[sys.variables().index("S")].scale(1.1);
                return x;
            };
            EXPECT_LT(rate(sys, flat(zero, zero)).norm2(), 1e-11 * scale);
            if (std::string(mesh.periodic) == "[true, true]")
                EXPECT_LT(rate(sys, flat([](Real, Real) { return 0.4; }, [](Real, Real) { return -0.3; })).norm2(), 1e-11 * scale);
        }
}

TEST_F(CurlFormRegularizationTest, DampsWavesOfTwoCells)
{
    // At the rate c / w for waves of the buoyancy and of the velocity (2 c / w for the divergence with order 2).
    const NodeByNode node_by_node;
    const Real size = 1e-6, h0 = 1.2, s0 = 0.9, w = 1.0 / 16, c = std::sqrt(h0 * s0);
    for (const char* mapping : {"twisted-on-primal", "straight-on-primal"})
        for (const auto& kind : kKinds)
            for (const int field : {0, 1, 2}) { // buoyancy, the velocity along the wave, the one across it
                // (The limiter of order 4 gives a wave along one axis two thirds of its room in two dimensions.)
                const std::string limiter = field == 0 && kind.order == 4 ? ", limiter: none" : "";
                SCOPED_TRACE(kind.what() + " " + mapping + " field " + std::to_string(field));
                Config cfg = config({mapping, "[true, true]", "rectilinear"}, kind, limiter, false, "[16, 16]");
                cfg.set("mesh.lengths", "[1.0, 1.0]");
                Simulation sim(PETSC_COMM_WORLD, cfg);
                const auto& sys = metriplectic(sim);
                // (Whatever the points of a field are: a wave that is 1 and -1 there.)
                const auto wave = [&](Real at) { return [=](Real x, Real y) { return at * (std::cos(pi * (field == 2 ? y : x) / w) + std::sin(pi * (field == 2 ? y : x) / w)); }; };
                const auto flow = [&](Real at) {
                    const auto f = wave(at);
                    return Flow{[=](Real, Real) { return h0; }, [=](Real x, Real y) { return s0 + (field == 0 ? f(x, y) : 0); },
                                [=](Real x, Real y) { return field > 0 ? f(x, y) : 0; }, [](Real, Real) { return 0.0; }};
                };
                const auto i = sys.variables().index(field == 0 ? "S" : "v");
                State x = state(sys, flow(size)), x0 = state(sys, flow(0));
                if (kind.moist)
                    for (const char* q : {"Qv", "Qc", "Qr"}) x[sys.variables().index(q)] = x0[sys.variables().index(q)].copy();
                // (The mixing ratios add a part of their own at first order.)
                if (kind.moist && field == 0) continue;
                State y = rate(sys, x), y0 = rate(sys, x0);
                declib::Form d = x[i].copy();
                d.axpy(-1, x0[i]);
                y[i].axpy(-1, y0[i]);
                const Real expected = field == 1 && kind.order == 2 ? 2 * c / w : c / w, all = expected * d.norm2();
                EXPECT_GT(all, 0);
                if (!(field == 0 && kind.entropy == kTotal)) y[i].axpy(expected, d);
                EXPECT_LT(y[i].norm2(), 2e-4 * all);
            }
}

TEST_F(CurlFormRegularizationTest, LimiterLetsNoiseDecay)
{
    // A wave of the buoyancy of two cells along either axis keeps at least 2/3 of the rate c / w.
    const NodeByNode node_by_node;
    for (const int axis : {0, 1}) {
        Config c = config(kMeshes[0], kKinds[0], "", false, "[16, 16]");
        c.set("mesh.lengths", "[1.0, 1.0]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const Field one = [](Real, Real) { return 1.0; }, zero = [](Real, Real) { return 0.0; };
        const auto wave = [axis](Real x, Real y) { return 1 + 1e-4 * (std::cos(16 * pi * (axis == 0 ? x : y)) + std::sin(16 * pi * (axis == 0 ? x : y))); };
        const auto i = sys.variables().index("S");
        const State x = state(sys, {one, wave, zero, zero}), y = rate(sys, x);
        declib::Form d = x[i].copy();
        d.axpy(-1, state(sys, {one, one, zero, zero})[i]);
        EXPECT_GT(y[i].norm2(), 0.66 * 16 * d.norm2());
        StatsRow row;
        sys.metric_brackets().at(0)->statistics(x, row);
        EXPECT_GT(row.get("min_fourth_order_factor"), 0.66);
    }
}

TEST_F(CurlFormRegularizationTest, LeavesSmoothFlowAlone)
{
    // Of the third (first) order, and near walls, where the stencils end, a row of cells has a lower order by two: the sum over
    // all cells has order 2 there.
    const NodeByNode node_by_node;
    for (const auto& mesh : kMeshes)
        for (const auto& kind : {kKinds[0], kKinds[1], kKinds[5]}) {
            if (!runs(kind, mesh)) continue;
            const bool walls = std::string(mesh.periodic) != "[true, true]";
            if (walls && kind.order == 2) continue;
            SCOPED_TRACE(kind.what() + " " + mesh.mapping + " " + mesh.periodic + " " + mesh.geometry);
            std::array<std::array<Real, 2>, 2> size{};
            for (const int level : {0, 1}) {
                Simulation sim(PETSC_COMM_WORLD, config(mesh, kind, ", limiter: none", false, level == 0 ? "[32, 48]" : "[64, 96]"));
                const auto& sys = metriplectic(sim);
                const State x = state(sys, kSmooth), y = rate(sys, x);
                int k = 0;
                for (const char* v : {"v", "S"}) {
                    const auto i = sys.variables().index(v);
                    size[static_cast<std::size_t>(k++)][static_cast<std::size_t>(level)] = l1(y[i]) / l1(x[i]);
                }
            }
            for (const auto& s : size) EXPECT_GT(std::log2(s[0] / s[1]), kind.order == 2 ? 0.95 : walls ? 1.6 : 2.3) << s[0] << " " << s[1];
        }
}

TEST_F(CurlFormRegularizationTest, LimiterCreatesNoExtremes)
{
    // A forward Euler step w / c of the bracket alone: the mixing ratios and the buoyancy from below stay in the range of a cell and its
    // neighbours. Without a limiter they do not.
    const NodeByNode node_by_node;
    for (const auto& mesh : kMeshes)
        for (const auto& kind : {kKinds[0], kKinds[1], kKinds[3], kKinds[5], kKinds[8]}) {
            if (!runs(kind, mesh)) continue;
            SCOPED_TRACE(kind.what() + " " + mesh.mapping + " " + mesh.periodic + " " + mesh.geometry);
            const auto violation = [&](const char* limiter, bool jump) {
                Simulation sim(PETSC_COMM_WORLD, config(mesh, kind, std::string(", velocity_strength: 0, limiter: ") + limiter, false));
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const Flow jumps{kSmooth.h, [](Real a, Real) { return std::abs(a - 0.5) < 0.25 ? 2.0 : 1.0; }, kSmooth.u, kSmooth.v};
                const State x = jump ? state(sys, jumps) : rough(sys, 0.4);
                StatsRow row;
                sys.metric_brackets().at(0)->statistics(x, row);
                State y = x.copy();
                const Real strength = kind.order == 2 ? 1.0 / 4 : 1.0 / 16;
                y.axpy((kind.order == 2 ? 0.25 : 1.0) * strength / row.get(kind.order == 2 ? "max_second_order_rate" : "max_fourth_order_rate"), rate(sys, x));
                const auto C = vars.space("h");
                Real worst = 0;
                for (const char* name : {"S", "Qv", "Qc"}) {
                    if (!vars.contains(name)) continue;
                    const auto ratio = [&](const State& z) {
                        declib::Form g = C->zeros();
                        VecPointwiseDivide(g.global_vec(), z[vars.index(name)].global_vec(), z[vars.index("h")].global_vec());
                        return g;
                    };
                    const declib::Form before = ratio(x), after = ratio(y);
                    declib::Form low = C->zeros(), high = C->zeros(), d = C->zeros();
                    declib::NeighbourExtremum::create(C, declib::Extremum::Minimum)->apply({&before}, low);
                    declib::NeighbourExtremum::create(C, declib::Extremum::Maximum)->apply({&before}, high);
                    PetscReal v = 0;
                    VecWAXPY(d.global_vec(), -1, after.global_vec(), low.global_vec());
                    VecMax(d.global_vec(), nullptr, &v);
                    worst = std::max(worst, v);
                    if (std::string(name) == "S") continue; // (the heating passes the upper bound)
                    VecWAXPY(d.global_vec(), -1, high.global_vec(), after.global_vec());
                    VecMax(d.global_vec(), nullptr, &v);
                    worst = std::max(worst, v);
                }
                return worst;
            };
            for (const bool jump : {false, true}) EXPECT_LT(violation(kind.order == 4 ? "local" : "none", jump), 1e-9) << jump;
            if (kind.order == 4) EXPECT_GT(violation("none", true), 1e-3);
        }
}

TEST_F(CurlFormRegularizationTest, GraphHasExactDerivatives)
{
    const NodeByNode node_by_node;
    for (const auto& kind : {kKinds[0], kKinds[1], kKinds[4], kKinds[5]}) {
        SCOPED_TRACE(kind.what());
        Simulation sim(PETSC_COMM_WORLD, config({"twisted-on-primal", "[false, true]", "rectilinear"}, kind, "", true, "[8, 8]"));
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const std::size_t m = vars.size();
        StateExprs xs, ps(m);
        GradientExprs hs, ss;
        for (std::size_t i = 0; i < m; ++i) {
            xs.push_back(declib::Expr::argument(vars.space(vars[i].name)));
            hs.push_back(declib::Expr::argument(vars.dual_space(vars[i].name)));
            ss.push_back(declib::Expr::argument(vars.dual_space(vars[i].name)));
        }
        auto e = sys.metric_brackets().at(0)->expression(xs, hs, ss, ps);
        std::vector<declib::Expr> args, out;
        std::vector<std::size_t> used; // (v_wall is no input, and h has no tendency)
        for (std::size_t i = 0; i < m; ++i)
            if (vars[i].name != "v_wall") used.push_back(i);
        for (const auto* v : {&xs, &hs, &ss})
            for (const std::size_t i : used)
                if (!(v == &hs && vars[i].name == "h")) args.push_back((*v)[i]);
        for (const auto& y : e)
            if (y) out.push_back(y);
        declib::ComposedOptions o;
        o.evaluation = declib::Evaluation::PerNode;
        const auto G = declib::ComposedOperator::create(out, args, "curl-form regularization", o);
        const auto how = declib::Linearization::Piecewise;
        EXPECT_EQ(G->derivative_quality(1), declib::DerivativeQuality::Piecewise);
        EXPECT_EQ(G->derivative_quality(2), declib::DerivativeQuality::Piecewise);
        const State x = rough(sys);
        Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
        sys.energy_gradient(x, dH);
        sys.entropy_gradient(x, dS);
        declib::MultiForm X(G->domains()), V(G->domains()), U(G->domains()), W(G->ranges());
        std::size_t j = 0;
        for (int which = 0; which < 3; ++which)
            for (const std::size_t i : used) {
                if (which == 1 && vars[i].name == "h") continue;
                const declib::Form& f = which == 0 ? x[i] : which == 1 ? dH[i] : dS[i];
                VecCopy(f.global_vec(), X[j].global_vec());
                for (auto [to, seed] : {std::pair{&V, 60U}, std::pair{&U, 80U}}) {
                    const auto r = generic_form((*to)[j].space(), seed + static_cast<unsigned>(j));
                    VecPointwiseMult((*to)[j].global_vec(), r.global_vec(), X[j].global_vec());
                    VecScale((*to)[j].global_vec(), 0.01);
                }
                ++j;
            }
        for (std::size_t i = 0; i < W.size(); ++i) VecCopy(generic_form(W[i].space(), 40 + static_cast<unsigned>(i)).global_vec(), W[i].global_vec());
        declib::MultiForm g0(G->ranges()), gh(G->ranges()), jv(G->ranges());
        G->apply(X, g0);
        G->apply_jacobian(X, V, jv, how);
        std::vector<Real> r;
        for (Real step = 2e-3; r.size() < 4; step /= 2) {
            declib::MultiForm xh = X.copy();
            xh.axpy(step, V);
            G->apply(xh, gh);
            gh.axpy(-1, g0);
            gh.axpy(-step, jv);
            r.push_back(gh.norm2());
        }
        for (std::size_t i = 1; i < r.size(); ++i) EXPECT_NEAR(r[i - 1] / r[i], 4.0, 0.3) << "halving " << i;
        EXPECT_LT(declib::check_adjoint(*G, X, V, W, how), 1e-11);
        const auto sd = declib::check_second_derivative(*G, X, V, U, W, 2e-3, 4, how);
        for (std::size_t i = 1; i < sd.remainders.size(); ++i) EXPECT_NEAR(sd.remainders[i - 1] / sd.remainders[i], 4.0, 0.3) << "second, halving " << i;
        EXPECT_LT(sd.symmetry, 1e-10);
    }
}

TEST_F(CurlFormRegularizationTest, StepsKeepTheEnergyAndNewtonConverges)
{
    for (const auto& kind : {kKinds[0], kKinds[5]})
        for (const bool implicit : {false, true}) {
            SCOPED_TRACE(kind.what() + (implicit ? " sdirk2" : " energy-conserving"));
            Config c = config({"twisted-on-primal", "[true, false]", "rectilinear"}, kind, "", false, "[12, 12]");
            c.set("output.stats_every", "1");
            c.set("timestepping", implicit ? "{method: sdirk2, dt: 0.02, num_steps: 3}"
                                           : "{method: energy-conserving, dt: 0.02, num_steps: 5, energy-conserving: {quadrature_points: 4}}");
            Simulation sim(PETSC_COMM_WORLD, c);
            EXPECT_EQ(as_linearizable(sim.system())->linearization_quality(), LinearizationQuality::Piecewise);
            ASSERT_NO_THROW(sim.run());
            const auto& first = sim.history().front();
            const auto& last = sim.history().back();
            EXPECT_GT(last.get("entropy"), first.get("entropy"));
            EXPECT_NEAR(last.get("mass_h"), first.get("mass_h"), 1e-12);
            EXPECT_NEAR(last.get("energy"), first.get("energy"), (implicit ? 1e-3 : 1e-12) * std::abs(first.get("energy")));
        }
}

TEST_F(CurlFormRegularizationTest, IsTheSameInScaledVariables)
{
    for (const auto& kind : {Kind{4, false, "{type: shallow-water}", "entropy"}, Kind{2, false, "{type: shallow-water}", "buoyancy"}}) {
        std::array<StatsRow, 2> last;
        for (const bool scaled : {false, true}) {
            Config c = config(kMeshes[0], kind, "", false);
            c.set("timestepping", "{method: ssprk3, dt: 1.0e-3, num_steps: 5}");
            if (scaled) c.set("scales", "{length: 2.0, depth: 500.0, buoyancy: 9.80616}");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            last[scaled ? 1 : 0] = sim.history().back();
        }
        for (const std::string& v : {std::string("energy"), std::string("entropy"), "entropy_production_" + kind.type(),
                                     std::string(kind.order == 2 ? "max_second_order_rate" : "max_fourth_order_rate")})
            EXPECT_NEAR(last[1].get(v) / last[0].get(v), 1, 1e-10) << v;
    }
}

TEST_F(CurlFormRegularizationTest, RefusesWhatItDoesNotSupport)
{
    const auto refused = [](const Mesh& mesh, const Kind& kind, const std::string& more) {
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, config(mesh, kind, more)), ConfigError) << kind.what() << more;
    };
    refused(kMeshes[6], kKinds[5], "");
    refused(kMeshes[0], kKinds[0], ", velocity_strength: -1");
    refused(kMeshes[0], {4, false, "{type: total-entropy, variable: h}", "entropy"}, "");
    Config c = config(kMeshes[0], kKinds[0], ", velocity_strength: 0.1");
    c.set("model.poisson_brackets", "[{type: lie-poisson}]");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
}
