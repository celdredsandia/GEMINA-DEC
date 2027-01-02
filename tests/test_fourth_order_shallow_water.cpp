// The metric bracket fourth-order-regularization on thermal shallow water in the Lie-Poisson form, dry and moist, acting
// on the buoyancy or on the entropy. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <string>
#include <vector>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "declib/operators/flux_limiter.hpp"
#include "bracket_graph.hpp"
#include "fingerprints.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/shallow_water.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/linearizable.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

const char* kLine = "{dim: 1, cells: [48], lengths: [1.0], periodic: true}";
const std::vector<std::string> kMeshes = {
    kLine,
    "{dim: 2, cells: [16, 12], lengths: [1.0, 1.5], periodic: true}",
    "{dim: 2, cells: [16, 12], lengths: [1.0, 1.5], periodic: [false, true]}",
    "{dim: 2, cells: [16, 12], lengths: [1.0, 1.5], periodic: [false, true], geometry: {type: stretched, amplitude: [0.1, -0.08]}}"};

/// An entropy and the variable of the bracket.
struct Kind {
    bool moist;
    const char *entropy, *variable;
    int order = 4;

    [[nodiscard]] std::string type() const { return order == 2 ? "second-order-regularization" : "fourth-order-regularization"; }
    [[nodiscard]] std::string label() const { return order == 2 ? "second_order" : "fourth_order"; }
    /// The default strength: a wave of two cells decays at the rate speed / h.
    [[nodiscard]] Real strength() const { return order == 2 ? 1.0 / 4 : 1.0 / 16; }
};
const char* kTotal = "{type: total-entropy, variable: S}";
const std::vector<Kind> kKinds = {
    {false, kTotal, "entropy"},
    {false, "{type: shallow-water, g: 1.0}", "entropy"},
    {false, "{type: shallow-water, g: 1.0}", "buoyancy"},
    {false, "{type: shallow-water, family: zerroukat-allen, g: 1.0, alpha: 3.0}", "entropy"},
    {false, "{type: shallow-water, family: zerroukat-allen, g: 1.0, alpha: 3.0}", "buoyancy"},
    {true, "{type: moist-shallow-water, family: ideal-gas-like, g: 1.0, H0: 1.0, q0: 0.1, alpha: 3.0}", "entropy"},
    {true, "{type: moist-shallow-water, family: zerroukat-allen, g: 1.0, H0: 1.0, q0: 0.1, alpha: 3.0}", "buoyancy"}};

/// kKinds, and some of them with the bracket of second order.
std::vector<Kind> all_kinds()
{
    std::vector<Kind> out = kKinds;
    for (const std::size_t i : {0U, 1U, 2U, 5U, 6U}) {
        out.push_back(kKinds[i]);
        out.back().order = 2;
    }
    return out;
}

Kind second_order(Kind kind)
{
    kind.order = 2;
    return kind;
}

Config config(const std::string& mesh, const Kind& kind, const std::string& limiter = "relaxed", bool mountain = false)
{
    Config c = Config::load_string(R"(
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
initial-conditions: {name: shallow-water-gaussian}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 1}
)");
    c.set("mesh", mesh);
    c.set("model.metric_brackets", "[{type: " + kind.type() + ", limiter: " + limiter + ", variable: " + kind.variable + "}]");
    c.set("model.hamiltonian", std::string("{type: ") + (kind.moist ? "moist-thermal-shallow-water, latent_energy: 0.5" : "thermal-shallow-water") +
                                   (mountain ? ", topography: {shape: gaussian, center: [0.5, 0.7], width: 0.15, amplitude: 0.4}}" : "}"));
    c.set("model.entropy", kind.entropy);
    const std::string none = "{shape: constant, value: 0}";
    if (kind.moist) c.set("initial-conditions.params", "{tracers: {Qv: " + none + ", Qc: " + none + ", Qr: " + none + "}}");
    return c;
}

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

/// Point values of the fluid in a cell: depth, buoyancy, mixing ratios (vapour, cloud, rain) and velocity.
struct Point {
    Real h = 1, s = 1;
    std::array<Real, 3> q{0, 0, 0};
    std::array<Real, 2> u{0, 0};
};

struct Cell {
    std::array<Real, 2> x;
    PetscInt index;
    Real bottom; ///< the height of the topography
};

/// A system, its state from point values, and the bracket alone.
struct Case {
    explicit Case(const Config& c) : sim(PETSC_COMM_WORLD, c), sys(metriplectic(sim)), vars(sys.variables()), n(sim.context().dim())
    {
        VecGetLocalSize(volumes(), &size);
        VecGetOwnershipRange(volumes(), &first, nullptr);
    }

    [[nodiscard]] Vec volumes() const { return sim.context().cell_volumes().global_vec(); }
    [[nodiscard]] std::vector<Real> values(Vec v) const
    {
        PetscInt k;
        const PetscScalar* a;
        VecGetLocalSize(v, &k);
        VecGetArrayRead(v, &a);
        std::vector<Real> out;
        for (PetscInt i = 0; i < k; ++i) out.push_back(PetscRealPart(a[i]));
        VecRestoreArrayRead(v, &a);
        return out;
    }
    [[nodiscard]] std::vector<Real> values(const State& x, const char* name) const { return values(x[vars.index(name)].global_vec()); }

    [[nodiscard]] State state(const std::function<Point(const Cell&)>& f) const
    {
        State x = vars.make_state();
        const auto volume = values(volumes());
        const auto bottom = values(dynamic_cast<const ThermalShallowWaterHamiltonian&>(sys.hamiltonian()).topography().global_vec());
        std::vector<std::vector<Real>> at;
        for (int a = 0; a < n; ++a) at.push_back(values(sim.context().cell_centroids()[static_cast<std::size_t>(a)].global_vec()));
        const auto fill = [&](const char* name, int stride, const std::function<Real(const Point&, int)>& value) {
            PetscScalar* v;
            VecGetArray(x[vars.index(name)].global_vec(), &v);
            for (PetscInt i = 0; i < size; ++i) {
                const auto j = static_cast<std::size_t>(i);
                const Point p = f(Cell{{at[0][j], n > 1 ? at[1][j] : 0}, first + i, bottom[j]});
                for (int a = 0; a < stride; ++a) v[i * stride + a] = p.h * value(p, a) * volume[j];
            }
            VecRestoreArray(x[vars.index(name)].global_vec(), &v);
        };
        fill("h", 1, [](const Point&, int) { return 1; });
        fill("S", 1, [](const Point& p, int) { return p.s; });
        fill("m", n, [](const Point& p, int a) { return p.u[static_cast<std::size_t>(a)]; });
        if (vars.contains("Qv"))
            for (std::size_t w = 0; w < 3; ++w)
                fill(std::array{"Qv", "Qc", "Qr"}[w], 1, [w](const Point& p, int) { return p.q[w]; });
        return x;
    }

    /// M(x; dH) dS with the given gradients.
    [[nodiscard]] State bracket(const State& x, const Gradient& dH, const Gradient& dS) const
    {
        State poisson = vars.make_state(), y = vars.make_state();
        poisson.fill(0);
        y.fill(0);
        test::apply_metric(*sys.metric_brackets().at(0), vars, x, dH, dS, poisson, y);
        return y;
    }
    [[nodiscard]] State bracket(const State& x) const
    {
        Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
        sys.energy_gradient(x, dH);
        sys.entropy_gradient(x, dS);
        return bracket(x, dH, dS);
    }
    /// The sum over the cells of @p v from @p offset on with the stride, and that of the absolute values.
    [[nodiscard]] std::array<Real, 2> sums(const std::vector<Real>& v, int stride = 1, int offset = 0) const
    {
        std::array<Real, 2> out{0, 0};
        for (std::size_t i = static_cast<std::size_t>(offset); i < v.size(); i += static_cast<std::size_t>(stride)) {
            out[0] += v[i];
            out[1] += std::abs(v[i]);
        }
        MPI_Allreduce(MPI_IN_PLACE, out.data(), 2, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD);
        return out;
    }

    Simulation sim;
    const MetriplecticSystem& sys;
    const VariableSet& vars;
    int n;
    PetscInt size = 0, first = 0;
};

/// A number in [-1, 1] that depends on the cell and @p k only.
Real noise(PetscInt cell, int k)
{
    const Real v = std::sin(12.9898 * static_cast<Real>(cell + 1) + 78.233 * k) * 43758.5453;
    return 2 * (v - std::floor(v)) - 1;
}

/// A rough state: depth and buoyancy vary by a factor of 3 from cell to cell.
Point rough(const Cell& c)
{
    const auto r = [&c](int k) { return noise(c.index, k); };
    return {1 + 0.5 * r(0), 1 + 0.5 * r(1), {0.05 + 0.04 * r(2), 0.02 + 0.02 * r(3), 0.01 + 0.01 * r(4)}, {0.5 * r(5), 0.5 * r(6)}};
}

void generic_gradient(Gradient& g, unsigned seed)
{
    for (std::size_t i = 0; i < g.size(); ++i)
        VecCopy(test::generic_form(g[i].space(), seed + 7 * static_cast<unsigned>(i)).global_vec(), g[i].global_vec());
}

Real global_max(Real v)
{
    MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
    return v;
}

class FourthOrderShallowWater : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(FourthOrderShallowWater, ConservesAndProducesEntropy)
{
    // On rough states, over a mountain too: water, momentum and energy to round-off and a positive entropy production;
    // with generic gradients: symmetric, positive, and degenerate on the energy gradient.
    const test::NodeByNode node_by_node;
    for (const auto& mesh : kMeshes)
        for (const auto& kind : all_kinds())
            for (const auto& [limiter, mountain] : {std::pair{"relaxed", false}, std::pair{"local", true}, std::pair{"none", true}}) {
                if (mountain && mesh == kLine) continue;
                SCOPED_TRACE(mesh + " " + kind.entropy + " " + kind.variable + " " + kind.label() + " limiter " + limiter + (mountain ? " mountain" : ""));
                const Case c(config(mesh, kind, limiter, mountain));
                const State x = c.state(rough);
                Gradient dH = c.vars.make_gradient(), dS = c.vars.make_gradient();
                c.sys.energy_gradient(x, dH);
                c.sys.entropy_gradient(x, dS);
                const State y = c.bracket(x, dH, dS);
                EXPECT_LT(std::abs(c.sys.pair(y, dH)), 1e-13 * y.norm2() * dH.norm2());
                const Real production = c.sys.pair(y, dS);
                EXPECT_GT(production, 0);
                std::vector<const char*> conserved{"h"};
                if (kind.moist) conserved.insert(conserved.end(), {"Qv", "Qc", "Qr"});
                for (const char* v : conserved) {
                    const auto [sum, size] = c.sums(c.values(y, v));
                    EXPECT_GT(size, 0) << v;
                    EXPECT_LT(std::abs(sum), 1e-13 * size) << v;
                }
                for (int a = 0; a < c.n; ++a) {
                    const auto [sum, size] = c.sums(c.values(y, "m"), c.n, a);
                    EXPECT_LT(std::abs(sum), 1e-13 * size) << a;
                }
                StatsRow row;
                c.sys.metric_brackets().at(0)->statistics(x, row);
                EXPECT_NEAR(row.get("entropy_production_" + kind.type()), production, 1e-11 * production);
                EXPECT_GT(row.get("max_" + kind.label() + "_rate"), 0);

                Gradient a = c.vars.make_gradient(), b = c.vars.make_gradient();
                generic_gradient(a, 3);
                generic_gradient(b, 5);
                const State Ma = c.bracket(x, dH, a), Mb = c.bracket(x, dH, b);
                const Real scale = Ma.norm2() * b.norm2() + Mb.norm2() * a.norm2();
                EXPECT_NEAR(c.sys.pair(Ma, b), c.sys.pair(Mb, a), 1e-13 * scale);
                EXPECT_GE(c.sys.pair(Ma, a), 0);
                EXPECT_LT(std::abs(c.sys.pair(Ma, dH)), 1e-13 * Ma.norm2() * dH.norm2());
                EXPECT_LT(c.bracket(x, dH, dH).norm2(), 1e-12 * y.norm2() * dH.norm2());
            }
}

TEST_F(FourthOrderShallowWater, IsTheSameInMovingFrames)
{
    const test::NodeByNode node_by_node;
    const std::array<Real, 2> V{7.3, -2.1};
    for (const auto& kind : all_kinds()) {
        SCOPED_TRACE(std::string(kind.entropy) + " " + kind.variable + " " + kind.label());
        const Case c(config(kMeshes[1], kind, "relaxed", true));
        const State y = c.bracket(c.state(rough)), z = c.bracket(c.state([&V](const Cell& at) {
            Point p = rough(at);
            for (std::size_t a = 0; a < 2; ++a) p.u[a] += V[a];
            return p;
        }));
        const auto ht = c.values(y, "h"), St = c.values(y, "S"), mt = c.values(y, "m");
        const auto hz = c.values(z, "h"), Sz = c.values(z, "S"), mz = c.values(z, "m");
        Real worst = 0, size = 0;
        for (std::size_t i = 0; i < ht.size(); ++i) {
            size = std::max({size, std::abs(ht[i]), std::abs(St[i])});
            worst = std::max({worst, std::abs(ht[i] - hz[i]), std::abs(St[i] - Sz[i])});
            for (std::size_t a = 0; a < 2; ++a) worst = std::max(worst, std::abs(mz[2 * i + a] - mt[2 * i + a] - V[a] * ht[i]) / 10);
        }
        EXPECT_LT(global_max(worst), 1e-10 * global_max(size));
    }
}

TEST_F(FourthOrderShallowWater, KeepsALakeAtRestAndUniformRatios)
{
    // Over a mountain a level surface with a uniform buoyancy is a fixed point; on any surface and flow, uniform mixing
    // ratios stay uniform, and so does a uniform velocity.
    const test::NodeByNode node_by_node;
    for (const auto& mesh : {kMeshes[1], kMeshes[2], kMeshes[3]})
        for (const auto& kind : all_kinds()) {
            SCOPED_TRACE(mesh + " " + kind.entropy + " " + kind.variable + " " + kind.label());
            const Case c(config(mesh, kind, "relaxed", true));
            const State lake = c.state([](const Cell& at) { return Point{1.3 - at.bottom, 1.1, {0.05, 0.02, 0}, {0, 0}}; });
            const State wavy = c.state([](const Cell& at) { return Point{1.3 - at.bottom + 0.1 * noise(at.index, 0), 1.1, {0.05, 0.02, 0}, {0.3, -0.2}}; });
            const State y = c.bracket(wavy);
            EXPECT_GT(y.norm2(), 0);
            EXPECT_LT(c.bracket(lake).norm2(), 1e-11 * y.norm2());
            const auto h = c.values(y, "h"), m = c.values(y, "m");
            Real size = 0, worst = 0;
            for (const Real v : h) size = std::max(size, std::abs(v));
            for (std::size_t i = 0; i < h.size(); ++i)
                worst = std::max({worst, std::abs(m[2 * i] - 0.3 * h[i]), std::abs(m[2 * i + 1] + 0.2 * h[i])});
            if (kind.moist) {
                const auto v = c.values(y, "Qv"), w = c.values(y, "Qc"), r = c.values(y, "Qr");
                for (std::size_t i = 0; i < h.size(); ++i)
                    worst = std::max({worst, std::abs(v[i] - 0.05 * h[i]), std::abs(w[i] - 0.02 * h[i]), std::abs(r[i])});
            }
            EXPECT_LT(global_max(worst), 1e-12 * global_max(size));
        }
}

TEST_F(FourthOrderShallowWater, DampsGridScaleWaves)
{
    // Small waves of two cells decay at the rate speed / h: of the depth always, and of the buoyancy at uniform depth where
    // the entropy is concave. The total of S as the entropy gives the latter no force: nothing that conserves the energy and lowers
    // no total of S can damp it.
    const test::NodeByNode node_by_node;
    const Real e = 1e-6, dx = 1.0 / 48, h0 = 1.2, s0 = 0.9, speed = std::sqrt(h0 * s0);
    for (const auto& kind : all_kinds())
        for (const bool buoyancy : {false, true}) {
            SCOPED_TRACE(std::string(kind.entropy) + " " + kind.variable + " " + kind.label() + (buoyancy ? " buoyancy" : " depth"));
            const Case c(config(kLine, kind));
            const auto point = [&](Real size) {
                return [=](const Cell& at) {
                    const Real w = at.index % 2 ? size : -size;
                    return Point{h0 + (buoyancy ? 0 : w), s0 + (buoyancy ? w : 0), {0.05, 0, 0}, {0.3, 0}};
                };
            };
            EXPECT_LT(c.bracket(c.state(point(0))).norm2(), 1e-20);
            const State x = c.state(point(e)), x0 = c.state(point(0));
            State y = c.bracket(x), d = x.copy();
            d.axpy(-1, x0);
            const auto i = c.vars.index(buoyancy ? "S" : "h");
            const Real size = speed / dx * d[i].norm2();
            if (!(buoyancy && kind.entropy == kTotal)) y[i].axpy(speed / dx, d[i]);
            EXPECT_LT(y[i].norm2(), 1e-4 * size);
        }
}

TEST_F(FourthOrderShallowWater, LeavesSmoothFlowAlone)
{
    // Third order in h (first order for the bracket of second order), and no limiting.
    const test::NodeByNode node_by_node;
    for (const auto& kind : {kKinds[1], kKinds[2], kKinds[5], kKinds[6], second_order(kKinds[1]), second_order(kKinds[6])}) {
        SCOPED_TRACE(std::string(kind.entropy) + " " + kind.variable + " " + kind.label());
        std::vector<Real> size, change;
        for (const char* cells : {"64", "128"}) {
            const std::string mesh = std::string("{dim: 1, cells: [") + cells + "], lengths: [1.0], periodic: true}";
            const Case f(config(mesh, kind, "none")), l(config(mesh, kind));
            const auto wave = [](const Cell& at) {
                const Real w = 2 * std::numbers::pi * at.x[0];
                return Point{1.5 + 0.4 * std::sin(w), 1 + 0.2 * std::cos(w), {0.05 + 0.02 * std::sin(w + 2), 0.02 + 0.01 * std::sin(w), 0.01},
                             {0.3 * std::sin(w + 1), 0}};
            };
            const State rate = f.bracket(f.state(wave));
            size.push_back(f.sums(f.values(rate, "h"))[1]);
            State d = l.bracket(l.state(wave));
            for (std::size_t i = 0; i < d.size(); ++i) VecAXPY(d[i].global_vec(), -1, rate[i].global_vec()); // (two meshes)
            change.push_back(d.norm2() / rate.norm2());
        }
        EXPECT_NEAR(std::log2(size[0] / size[1]), kind.order - 1.0, 0.15);
        EXPECT_LT(change[1], 1e-12) << change[0];
    }
}

TEST_F(FourthOrderShallowWater, LimiterCreatesNoExtremes)
{
    // A forward Euler step h / speed of the bracket alone on rough states and jumps: the surface, the mixing ratios and the
    // buoyancy from below (from above up to the heating) stay in the range of a cell and its face neighbours.
    const test::NodeByNode node_by_node;
    for (const auto& mesh : kMeshes)
        for (const auto& kind : {Kind{false, "{type: shallow-water, g: 1.0}", "entropy"}, kKinds[2], kKinds[6], second_order(kKinds[1]), second_order(kKinds[6])})
            for (const Real ratio : {0.0, 2.0, 20.0}) {
                SCOPED_TRACE(mesh + " " + kind.entropy + " " + kind.variable + " " + kind.label() + " ratio " + std::to_string(ratio));
                const auto violation = [&](const char* limiter) {
                    const Case c(config(mesh, kind, limiter));
                    const State x = c.state([ratio](const Cell& at) {
                        if (ratio == 0) return rough(at);
                        const bool in = std::abs(at.x[0] - 0.5) < 0.25;
                        const Real h = (in ? 1.0 : 1.0 / ratio) * (1 + 0.02 * noise(at.index, 0));
                        return Point{h, in ? 1.0 : 2.0, {in ? 0.05 : 0.0, 0, 0}, {0, 0}};
                    });
                    StatsRow row;
                    c.sys.metric_brackets().at(0)->statistics(x, row);
                    State y = x.copy();
                    y.axpy(kind.strength() / row.get("max_" + kind.label() + "_rate"), c.bracket(x)); // h / the largest speed
                    const auto C = c.vars.space("h");
                    const auto low = declib::NeighbourExtremum::create(C, declib::Extremum::Minimum);
                    const auto high = declib::NeighbourExtremum::create(C, declib::Extremum::Maximum);
                    Real worst = 0;
                    std::vector<const char*> names{"h", "S"};
                    if (kind.moist) names.insert(names.end(), {"Qv", "Qc"});
                    for (const char* v : names) {
                        const bool depth = v == names[0];
                        const auto value = [&](const State& z) { // the depth, or a density over it
                            declib::Form g = C->zeros();
                            VecPointwiseDivide(g.global_vec(), z[c.vars.index(v)].global_vec(),
                                               depth ? c.volumes() : z[c.vars.index("h")].global_vec());
                            return g;
                        };
                        const declib::Form before = value(x), after = value(y);
                        declib::Form lowest = C->zeros(), highest = C->zeros();
                        low->apply({&before}, lowest);
                        high->apply({&before}, highest);
                        const auto a = c.values(after.global_vec()), l = c.values(lowest.global_vec()), t = c.values(highest.global_vec());
                        for (std::size_t i = 0; i < a.size(); ++i) {
                            worst = std::max(worst, l[i] - a[i]);
                            if (v != names[1]) worst = std::max(worst, a[i] - t[i]);
                        }
                    }
                    return global_max(worst);
                };
                EXPECT_LT(violation("local"), 1e-9);
                if (ratio == 2 && kind.order == 4) EXPECT_GT(violation("none"), 1e-3);
                if (ratio == 2 && kind.order == 2) EXPECT_LT(violation("none"), 1e-12); // (diffusion needs no limiter here)
            }
}

TEST_F(FourthOrderShallowWater, GraphHasExactDerivatives)
{
    // The first and second derivatives in x, dH and dS are those of the active branch: Taylor tests, the dot-product test and
    // the symmetry of the second-order adjoint.
    const test::NodeByNode node_by_node;
    for (const auto& kind : {kKinds[1], kKinds[2], kKinds[5], second_order(kKinds[1]), second_order(kKinds[2])}) {
        SCOPED_TRACE(std::string(kind.entropy) + " " + kind.variable + " " + kind.label());
        const Case c(config("{dim: 2, cells: [8, 8], lengths: [1.0, 1.5], periodic: [false, true]}", kind, "relaxed", true));
        const std::size_t m = c.vars.size();
        StateExprs xs, ps(m);
        GradientExprs hs, ss;
        for (std::size_t i = 0; i < m; ++i) {
            xs.push_back(declib::Expr::argument(c.vars.space(c.vars[i].name)));
            hs.push_back(declib::Expr::argument(c.vars.dual_space(c.vars[i].name)));
            ss.push_back(declib::Expr::argument(c.vars.dual_space(c.vars[i].name)));
        }
        const auto e = c.sys.metric_brackets().at(0)->expression(xs, hs, ss, ps);
        std::vector<declib::Expr> args = xs;
        for (const auto* v : {&hs, &ss}) args.insert(args.end(), v->begin(), v->end());
        declib::ComposedOptions o;
        o.evaluation = declib::Evaluation::PerNode;
        const auto G = declib::ComposedOperator::create(e, args, "fourth-order bracket", o);
        const auto how = declib::Linearization::Piecewise;
        EXPECT_EQ(G->derivative_quality(1), declib::DerivativeQuality::Piecewise);
        EXPECT_EQ(G->derivative_quality(2), declib::DerivativeQuality::Piecewise);
        const State x = c.state(rough);
        Gradient dH = c.vars.make_gradient(), dS = c.vars.make_gradient();
        c.sys.energy_gradient(x, dH);
        generic_gradient(dS, 11);
        declib::MultiForm X(G->domains()), V(G->domains()), U(G->domains()), W(G->ranges());
        for (std::size_t i = 0; i < m; ++i) {
            VecCopy(x[i].global_vec(), X[i].global_vec());
            VecCopy(dH[i].global_vec(), X[m + i].global_vec());
            VecCopy(dS[i].global_vec(), X[2 * m + i].global_vec());
            VecCopy(test::generic_form(W[i].space(), 40 + static_cast<unsigned>(i)).global_vec(), W[i].global_vec());
        }
        for (std::size_t j = 0; j < 3 * m; ++j)
            for (auto [to, seed] : {std::pair{&V, 60U}, std::pair{&U, 80U}}) {
                const auto f = test::generic_form((*to)[j].space(), seed + static_cast<unsigned>(j));
                VecPointwiseMult((*to)[j].global_vec(), f.global_vec(), X[j].global_vec());
                VecScale((*to)[j].global_vec(), 0.01);
            }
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
        for (std::size_t i = 1; i < sd.remainders.size(); ++i)
            EXPECT_NEAR(sd.remainders[i - 1] / sd.remainders[i], 4.0, 0.3) << "second, halving " << i;
        EXPECT_LT(sd.symmetry, 1e-10);
    }
}

TEST_F(FourthOrderShallowWater, NewtonConvergesAndStepsKeepTheEnergy)
{
    // Implicit steps of a bump of depth and buoyancy between walls, with everything linearized; energy-conserving steps keep
    // the energy to round-off while the entropy grows.
    for (const auto& kind : {kKinds[1], kKinds[2], second_order(kKinds[1])}) {
        SCOPED_TRACE(std::string(kind.entropy) + " " + kind.variable + " " + kind.label());
        Config c = config("{dim: 1, cells: [48], lengths: [1.0], periodic: false}", kind);
        c.set("initial-conditions.params", "{g: 1.0, H0: 1.0, dh: 0.3, c: 0.3}");
        c.set("output.stats_every", "1");
        Config conserving = c;
        c.set("timestepping", "{method: sdirk2, cfl: 0.5, num_steps: 5}");
        Simulation sim(PETSC_COMM_WORLD, c);
        EXPECT_EQ(as_linearizable(sim.system())->linearization_quality(), LinearizationQuality::Piecewise);
        ASSERT_NO_THROW(sim.run());
        const auto& h = sim.history();
        ASSERT_EQ(h.size(), 6U);
        for (std::size_t i = 1; i < h.size(); ++i) {
            EXPECT_LE(h[i].get("nonlinear_iterations"), 12) << "step " << i;
            EXPECT_GT(h[i].get("entropy"), h[i - 1].get("entropy")) << "step " << i;
        }
        conserving.set("timestepping", "{method: energy-conserving, cfl: 0.3, num_steps: 5, energy-conserving: {quadrature_points: 4}}");
        Simulation ec(PETSC_COMM_WORLD, conserving);
        ASSERT_NO_THROW(ec.run());
        const Real E0 = ec.history().front().get("energy");
        EXPECT_NEAR(ec.history().back().get("energy"), E0, 1e-12 * std::abs(E0));
        EXPECT_GT(ec.history().back().get("entropy"), ec.history().front().get("entropy"));
        EXPECT_NEAR(ec.history().back().get("mass_h"), ec.history().front().get("mass_h"), 1e-12);
    }
}

TEST_F(FourthOrderShallowWater, IsTheSameInScaledVariables)
{
    // The same flow with and without the block `scales`: the statistics agree.
    std::array<StatsRow, 2> last;
    for (const bool scaled : {false, true}) {
        Config c = config(kLine, kKinds[2]);
        c.set("model.entropy", "{type: shallow-water}");
        c.set("timestepping", "{method: ssprk3, dt: 1.0e-4, num_steps: 5}");
        if (scaled) c.set("scales", "{length: 2.0, depth: 500.0, buoyancy: 9.80616}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        last[scaled ? 1 : 0] = sim.history().back();
    }
    for (const char* v : {"energy", "entropy", "max_h", "max_buoyancy", "entropy_production_fourth-order-regularization", "max_fourth_order_rate"})
        EXPECT_NEAR(last[1].get(v) / last[0].get(v), 1, 1e-10) << v;
}

TEST_F(FourthOrderShallowWater, RefusesWhatItDoesNotSupport)
{
    const auto refused = [](const std::string& key, const std::string& value) {
        Config c = config(kMeshes[1], kKinds[1]);
        c.set(key, value);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << key << " = " << value;
    };
    refused("model.metric_brackets", "[{type: fourth-order-regularization, variable: depth}]");
    refused("model.entropy", "{type: total-entropy, variable: h}");
    refused("model.entropy", "{type: shallow-water, alpha: 3.0}");
    refused("model.entropy", "{type: shallow-water, g: -1.0}");
}
