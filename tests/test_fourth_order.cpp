// The metric bracket fourth-order-regularization (hyperdiffusion of (rho, m, s) that keeps the energy) of the
// Lie-Poisson compressible Euler equations. CTest runs this file on 1, 2 and 4 ranks.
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
#include "gemina/brackets/fourth_order_regularization.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/linearizable.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

const std::vector<std::string> kMeshes = {
    "{dim: 1, cells: [48], lengths: [1.0], periodic: true}",
    "{dim: 2, cells: [16, 12], lengths: [1.0, 1.5], periodic: true}",
    "{dim: 3, cells: [8, 8, 6], lengths: [1.0, 1.0, 1.0], periodic: true}"};
const char* kIdealGas = "{type: ideal-gas, gamma: 1.4}";
const char* kVanDerWaals = "{type: van-der-waals, a: 0.1, b: 0.075, gamma: 1.4}";

Config config(const std::string& mesh, const std::string& eos = kIdealGas, const std::string& limiter = "relaxed")
{
    Config c = Config::load_string(R"(
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: fourth-order-regularization}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann
  params: {left: {rho: 1.0, u: 0.0, p: 1.0}, right: {rho: 0.5, u: 0.0, p: 0.5}}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 1}
)");
    c.set("mesh", mesh);
    c.set("model.metric_brackets", "[{type: fourth-order-regularization, limiter: " + limiter + "}]");
    c.set("model.hamiltonian", "{type: compressible-euler, eos: " + eos + "}");
    return c;
}

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

/// Point values of the fluid at x (3 coordinates, 0 past the mesh's dimension).
struct Point {
    Real rho = 1, sigma = 0;
    std::array<Real, 3> u{0, 0, 0};
};

/// A system, its state from point values, and the bracket alone.
struct Case {
    explicit Case(const Config& c) : sim(PETSC_COMM_WORLD, c), sys(metriplectic(sim)), vars(sys.variables()), n(sim.context().dim()) {}

    [[nodiscard]] State state(const std::function<Point(const std::array<Real, 3>&, PetscInt cell)>& f) const
    {
        State x = vars.make_state();
        const auto& centers = sim.context().cell_centroids();
        const Vec volumes = sim.context().cell_volumes().global_vec();
        std::array<const PetscScalar*, 3> xa{};
        const PetscScalar* va;
        PetscScalar *r, *s, *m;
        PetscInt lo, hi;
        VecGetOwnershipRange(volumes, &lo, &hi);
        VecGetArrayRead(volumes, &va);
        for (int a = 0; a < n; ++a) VecGetArrayRead(centers[static_cast<std::size_t>(a)].global_vec(), &xa[static_cast<std::size_t>(a)]);
        VecGetArray(x[vars.index("rho")].global_vec(), &r);
        VecGetArray(x[vars.index("s")].global_vec(), &s);
        VecGetArray(x[vars.index("m")].global_vec(), &m);
        for (PetscInt i = 0; i < hi - lo; ++i) {
            std::array<Real, 3> at{0, 0, 0};
            for (std::size_t a = 0; a < static_cast<std::size_t>(n); ++a) at[a] = PetscRealPart(xa[a][i]);
            const Point p = f(at, lo + i);
            r[i] = p.rho * va[i];
            s[i] = p.rho * p.sigma * va[i];
            for (int a = 0; a < n; ++a) m[i * n + a] = p.rho * p.u[static_cast<std::size_t>(a)] * va[i];
        }
        VecRestoreArray(x[vars.index("rho")].global_vec(), &r);
        VecRestoreArray(x[vars.index("s")].global_vec(), &s);
        VecRestoreArray(x[vars.index("m")].global_vec(), &m);
        for (int a = 0; a < n; ++a) VecRestoreArrayRead(centers[static_cast<std::size_t>(a)].global_vec(), &xa[static_cast<std::size_t>(a)]);
        VecRestoreArrayRead(volumes, &va);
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

    /// The sums over the cells of rate * weight(center), of the density `rho` or a component of m, and of absolute values.
    [[nodiscard]] std::array<Real, 2> moment(const State& y, int component, int coordinate) const
    {
        const bool mass = component < 0;
        const Vec v = y[vars.index(mass ? "rho" : "m")].global_vec();
        const int stride = mass ? 1 : n, offset = mass ? 0 : component;
        const PetscScalar *a, *w = nullptr;
        PetscInt size;
        VecGetLocalSize(sim.context().cell_volumes().global_vec(), &size);
        VecGetArrayRead(v, &a);
        const Vec c = coordinate < 0 ? nullptr : sim.context().cell_centroids()[static_cast<std::size_t>(coordinate)].global_vec();
        if (c) VecGetArrayRead(c, &w);
        std::array<Real, 2> out{0, 0};
        for (PetscInt i = 0; i < size; ++i) {
            const Real t = PetscRealPart(a[i * stride + offset]) * (w ? PetscRealPart(w[i]) : 1);
            out[0] += t;
            out[1] += std::abs(t);
        }
        if (c) VecRestoreArrayRead(c, &w);
        VecRestoreArrayRead(v, &a);
        MPI_Allreduce(MPI_IN_PLACE, out.data(), 2, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD);
        return out;
    }

    Simulation sim;
    const MetriplecticSystem& sys;
    const VariableSet& vars;
    int n;
};

/// A number in [-1, 1] that depends on the cell and @p k only.
Real noise(PetscInt cell, int k)
{
    const Real v = std::sin(12.9898 * static_cast<Real>(cell + 1) + 78.233 * k) * 43758.5453;
    return 2 * (v - std::floor(v)) - 1;
}

/// A rough state: density and temperature vary by factors of about 3 from cell to cell, |u| up to 0.8.
Point rough(PetscInt i)
{
    return {1 + 0.5 * noise(i, 0), 0.8 * noise(i, 1), {0.5 * noise(i, 2), 0.5 * noise(i, 3), 0.5 * noise(i, 4)}};
}

/// A gradient of no functional in particular.
void generic_gradient(Gradient& g, unsigned seed)
{
    for (std::size_t i = 0; i < g.size(); ++i)
        VecCopy(test::generic_form(g[i].space(), seed + 7 * static_cast<unsigned>(i)).global_vec(), g[i].global_vec());
}

class FourthOrder : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(FourthOrder, ConservesAndProducesEntropy)
{
    const test::NodeByNode node_by_node; // (the last tests run compiled kernels)
    // On rough states: mass, momentum and energy to round-off, positive entropy production (also by the statistic); with
    // generic gradients: symmetric, positive, and degenerate on the energy gradient.
    for (const auto& mesh : kMeshes)
        for (const auto& [eos, limiter] : {std::pair{kIdealGas, "relaxed"}, std::pair{kIdealGas, "local"}, std::pair{kIdealGas, "none"},
                                          std::pair{kVanDerWaals, "relaxed"}}) {
            SCOPED_TRACE(mesh + " " + eos + " limiter " + limiter);
            const Case c(config(mesh, eos, limiter));
            const State x = c.state([](const auto&, PetscInt i) { return rough(i); });
            Gradient dH = c.vars.make_gradient(), dS = c.vars.make_gradient();
            c.sys.energy_gradient(x, dH);
            c.sys.entropy_gradient(x, dS);
            const State y = c.bracket(x, dH, dS);
            EXPECT_LT(std::abs(c.sys.pair(y, dH)), 1e-13 * y.norm2() * dH.norm2());
            const Real production = c.sys.pair(y, dS);
            EXPECT_GT(production, 0);
            for (int k = -1; k < c.n; ++k) {
                const auto [sum, size] = c.moment(y, k, -1);
                EXPECT_GT(size, 0) << k;
                EXPECT_LT(std::abs(sum), 1e-13 * size) << k;
            }
            StatsRow row;
            c.sys.metric_brackets().at(0)->statistics(x, row);
            EXPECT_NEAR(row.get("entropy_production_fourth-order-regularization"), production, 1e-11 * production);
            EXPECT_GT(row.get("max_fourth_order_rate"), 0);
            if (std::string(limiter) != "none") {
                EXPECT_GE(row.get("min_fourth_order_factor"), 0);
                EXPECT_LT(row.get("min_fourth_order_factor"), 1);
                EXPECT_GT(row.get("mean_fourth_order_factor"), row.get("min_fourth_order_factor"));
                EXPECT_LT(row.get("mean_fourth_order_factor"), 1);
            }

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

TEST_F(FourthOrder, KeepsAngularMomentumAndTheCenterOfMass)
{
    const test::NodeByNode node_by_node; // (the last tests run compiled kernels)
    // A rough patch in a uniform fluid at rest, away from the ends of the periodic box: x-moments of the mass rate and
    // the moment x m_y - y m_x vanish, because second differences remove linear fields.
    const Case c(config("{dim: 2, cells: [20, 20], lengths: [1.0, 1.0], periodic: true}"));
    const State x = c.state([](const auto& at, PetscInt i) {
        return std::hypot(at[0] - 0.5, at[1] - 0.5) < 0.3 ? rough(i) : Point{};
    });
    const State y = c.bracket(x);
    for (int a = 0; a < 2; ++a) {
        const auto [sum, size] = c.moment(y, -1, a);
        EXPECT_GT(size, 0);
        EXPECT_LT(std::abs(sum), 1e-13 * size) << a;
    }
    const auto xmy = c.moment(y, 1, 0), ymx = c.moment(y, 0, 1);
    EXPECT_LT(std::abs(xmy[0] - ymx[0]), 1e-13 * (xmy[1] + ymx[1]));
}

TEST_F(FourthOrder, IsTheSameInMovingFrames)
{
    const test::NodeByNode node_by_node; // (the last tests run compiled kernels)
    // The rate of a boosted state is the boosted rate: the same for rho and s, and m_t + V rho_t for m.
    const std::array<Real, 3> V{7.3, -2.1, 3.7};
    for (const auto& mesh : kMeshes) {
        SCOPED_TRACE(mesh);
        const Case c(config(mesh));
        const State x = c.state([](const auto&, PetscInt i) { return rough(i); });
        const State boosted = c.state([&V](const auto&, PetscInt i) {
            Point p = rough(i);
            for (std::size_t a = 0; a < 3; ++a) p.u[a] += V[a];
            return p;
        });
        const State y = c.bracket(x);
        State z = c.bracket(boosted);
        const auto &rho = y[c.vars.index("rho")], &m = y[c.vars.index("m")];
        declib::Form expected = m.copy();
        const PetscScalar* r;
        PetscScalar* e;
        PetscInt size;
        VecGetLocalSize(rho.global_vec(), &size);
        VecGetArrayRead(rho.global_vec(), &r);
        VecGetArray(expected.global_vec(), &e);
        for (PetscInt i = 0; i < size; ++i)
            for (int a = 0; a < c.n; ++a) e[i * c.n + a] += V[static_cast<std::size_t>(a)] * r[i];
        VecRestoreArray(expected.global_vec(), &e);
        VecRestoreArrayRead(rho.global_vec(), &r);
        z[c.vars.index("m")].axpy(-1, expected);
        EXPECT_LT(z[c.vars.index("m")].norm2(), 1e-11 * expected.norm2());
        for (const char* v : {"rho", "s"}) {
            auto& f = z[c.vars.index(v)];
            f.axpy(-1, y[c.vars.index(v)]);
            EXPECT_LT(f.norm2(), 1e-11 * y[c.vars.index(v)].norm2()) << v;
        }
    }
}

TEST_F(FourthOrder, DampsGridScaleWavesAndLeavesSmoothFlowAlone)
{
    const test::NodeByNode node_by_node; // (the last tests run compiled kernels)
    // A small wave of two cells on a uniform fluid decays at the rate speed / h at the default strength, which the
    // limiter allows; on a smooth flow the bracket is of third order in h, and the limiter leaves it
    // alone. A uniform fluid is a fixed point.
    const Case c(config(kMeshes[0]));
    const Real h = 1.0 / 48, e = 1e-6;
    const auto uniform = [](const auto&, PetscInt) { return Point{1.2, 0.1, {0.3, 0, 0}}; };
    const State x0 = c.state(uniform);
    EXPECT_EQ(c.bracket(x0).norm2(), 0);
    const State x = c.state([e, h](const auto& at, PetscInt) {
        return Point{1.2 + (static_cast<long>(at[0] / h) % 2 ? e : -e), 0.1, {0.3, 0, 0}};
    });
    const Real T = std::pow(1.2, 0.4) * std::exp(0.1 * 0.4), speed = std::sqrt(1.4 * T);
    State y = c.bracket(x), d = x.copy();
    d.axpy(-1, x0);
    const auto ir = c.vars.index("rho");
    y[ir].axpy(speed / h, d[ir]);
    EXPECT_LT(y[ir].norm2(), 1e-5 * speed / h * d[ir].norm2());

    std::vector<Real> size, change;
    for (const char* cells : {"32", "64", "128"}) {
        const Case f(config(std::string("{dim: 1, cells: [") + cells + "], lengths: [1.0], periodic: true}", kIdealGas, "none"));
        const Case l(config(std::string("{dim: 1, cells: [") + cells + "], lengths: [1.0], periodic: true}"));
        const auto wave = [](const auto& at, PetscInt) {
            const Real w = 2 * std::numbers::pi * at[0];
            return Point{1.5 + 0.4 * std::sin(w), 0.2 * std::cos(w), {0.3 * std::sin(w + 1), 0, 0}};
        };
        const State rate = f.bracket(f.state(wave));
        size.push_back(f.moment(rate, -1, -1)[1]); // the L1 norm of the rate of rho
        State d = l.bracket(l.state(wave));
        for (std::size_t i = 0; i < d.size(); ++i) VecAXPY(d[i].global_vec(), -1, rate[i].global_vec()); // (two meshes)
        change.push_back(d.norm2() / rate.norm2());
    }
    EXPECT_NEAR(std::log2(size[1] / size[2]), 3.0, 0.15) << size[0] << " " << size[1] << " " << size[2];
    EXPECT_LT(change[2], 1e-12) << change[0] << " " << change[1];
}

TEST_F(FourthOrder, LimiterCreatesNoExtremes)
{
    // A forward Euler step h / speed of the bracket alone, on jumps of the density up to 1000 and on
    // rough states: rho stays in the range of the cell and its face neighbours and s / rho above their lowest value.
    // Without the limiter the same step leaves them at moderate jumps. The relaxed bounds are the same
    // ones beside a jump between uniform states; the strict ones also hold with noise around it.
    const test::NodeByNode node_by_node;
    const auto violation = [](const Case& c, const State& x) {
        StatsRow row;
        c.sys.metric_brackets().at(0)->statistics(x, row);
        State y = x.copy();
        y.axpy(1.0 / (16 * row.get("max_fourth_order_rate")), c.bracket(x)); // h / the largest speed
        const auto C = c.vars.space("rho");
        const auto low = declib::NeighbourExtremum::create(C, declib::Extremum::Minimum), high = declib::NeighbourExtremum::create(C, declib::Extremum::Maximum);
        const auto on_cells = [&C](const declib::Form& f) {
            declib::Form g = C->zeros();
            VecCopy(f.global_vec(), g.global_vec());
            return g;
        };
        const declib::Form r0 = on_cells(x[c.vars.index("rho")]), s0 = on_cells(x[c.vars.index("s")]);
        const declib::Form r1 = on_cells(y[c.vars.index("rho")]), s1 = on_cells(y[c.vars.index("s")]);
        declib::Form sigma0 = C->zeros(), sigma1 = C->zeros(), least = C->zeros(), most = C->zeros(), floor = C->zeros();
        VecPointwiseDivide(sigma0.global_vec(), s0.global_vec(), r0.global_vec());
        VecPointwiseDivide(sigma1.global_vec(), s1.global_vec(), r1.global_vec());
        low->apply({&r0}, least);
        high->apply({&r0}, most);
        low->apply({&sigma0}, floor);
        // The largest violation, relative to rho and absolute in sigma.
        PetscReal a, b, d;
        least.axpy(-1, r1);
        VecPointwiseDivide(least.global_vec(), least.global_vec(), r0.global_vec());
        most.scale(-1);
        most.axpy(1, r1);
        VecPointwiseDivide(most.global_vec(), most.global_vec(), r0.global_vec());
        floor.axpy(-1, sigma1);
        VecMax(least.global_vec(), nullptr, &a);
        VecMax(most.global_vec(), nullptr, &b);
        VecMax(floor.global_vec(), nullptr, &d);
        PetscReal lowest;
        VecMin(r1.global_vec(), nullptr, &lowest);
        return std::max({a, b, lowest > 0 ? d : PetscReal(1)});
    };
    for (const auto& mesh : kMeshes)
        for (const Real ratio : {0.0, 2.0, 8.0, 100.0, 1000.0}) {
            SCOPED_TRACE(mesh + " ratio " + std::to_string(ratio));
            const auto jump = [ratio](Real roughness) {
                return [=](const std::array<Real, 3>& at, PetscInt i) {
                    if (ratio == 0) return rough(i);
                    const Real rho = (std::abs(at[0] - 0.5) < 0.25 ? 1.0 : 1.0 / ratio) * (1 + roughness * noise(i, 0));
                    return Point{rho, -3.5 * std::log(rho), {0, 0, 0}}; // p = 1
                };
            };
            const auto point = jump(0.02);
            const Case limited(config(mesh, kIdealGas, "local")), relaxed(config(mesh));
            EXPECT_LT(violation(limited, limited.state(point)), 1e-9);
            if (ratio > 0) EXPECT_LT(violation(relaxed, relaxed.state(jump(0))), 1e-9);
            // (At larger ratios the speed of the light fluid makes the step too short for that; rough states are only smoothed.)
            if (ratio != 2 && ratio != 8) continue;
            const Case free(config(mesh, kIdealGas, "none"));
            EXPECT_GT(violation(free, free.state(point)), 1e-3);
        }
}

TEST_F(FourthOrder, GraphHasExactDerivatives)
{
    // Nothing is frozen: the first and second derivatives in x, dH and dS are those of the active branch (Taylor
    // tests, the dot-product test, the symmetry of the second-order adjoint). Node by node; the compiled tendency (and
    // the tangent in 1D) has the same numbers.
    for (std::size_t dim = 1; dim <= 2; ++dim)
        for (const auto& [mode, limiter] : {std::pair{"cached", "none"}, std::pair{"cached", "relaxed"}, std::pair{"on-the-fly", "local"}}) {
            if (dim == 2 && std::string(mode) == "on-the-fly") continue;
            SCOPED_TRACE(std::to_string(dim) + "D " + mode + " limiter " + limiter);
            Config cfg = config(dim == 1 ? kMeshes[0] : "{dim: 2, cells: [8, 8], lengths: [1.0, 1.0], periodic: true}", kVanDerWaals);
            cfg.set("model.metric_brackets", std::string("[{type: fourth-order-regularization, point_jacobians: ") + mode + ", limiter: " + limiter + "}]");
            const Case c(cfg);
            const std::size_t m = c.vars.size();
            const auto build = [&](declib::Evaluation how) {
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
                o.evaluation = how;
                return declib::ComposedOperator::create(e, args, "fourth-order bracket", o);
            };
            const auto G = build(declib::Evaluation::PerNode);
            const auto kind = declib::Linearization::Piecewise;
            EXPECT_EQ(G->derivative_quality(1), declib::DerivativeQuality::Piecewise);
            EXPECT_EQ(G->derivative_quality(2), declib::DerivativeQuality::Piecewise);
            const State x = c.state([](const auto&, PetscInt i) { return rough(i); });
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
            G->apply_jacobian(X, V, jv, kind);
            std::vector<Real> r;
            for (Real h = 1e-2; r.size() < 5; h /= 2) {
                declib::MultiForm xh = X.copy();
                xh.axpy(h, V);
                G->apply(xh, gh);
                gh.axpy(-1, g0);
                gh.axpy(-h, jv);
                r.push_back(gh.norm2());
            }
            for (std::size_t i = 1; i < r.size(); ++i) EXPECT_NEAR(r[i - 1] / r[i], 4.0, 0.3) << "halving " << i;
            EXPECT_LT(declib::check_adjoint(*G, X, V, W, kind), 1e-11);
            const auto sd = declib::check_second_derivative(*G, X, V, U, W, 1e-2, 5, kind);
            for (std::size_t i = 1; i < sd.remainders.size(); ++i)
                EXPECT_NEAR(sd.remainders[i - 1] / sd.remainders[i], 4.0, 0.3) << "second, halving " << i;
            EXPECT_LT(sd.symmetry, 1e-10);

            const auto K = build(declib::Evaluation::Compiled);
            declib::MultiForm k0(K->ranges()), kv(K->ranges());
            K->apply(X, k0);
            k0.axpy(-1, g0);
            EXPECT_LT(k0.norm2(), 1e-12 * g0.norm2());
            if (dim == 2) continue; // (its compiled tangent takes minutes to generate)
            K->apply_jacobian(X, V, kv, kind);
            kv.axpy(-1, jv);
            EXPECT_LT(kv.norm2(), 1e-11 * jv.norm2());
        }
}

TEST_F(FourthOrder, NewtonTakesExactSteps)
{
    // sdirk2 on a steepening wave: the linearization of the whole system is piecewise exact, and Newton converges
    // in a few iterations, because the relaxed limiter has no jumps at smooth extremes (with `limiter: local` it does not
    // converge here). The energy-conserving step keeps the energy.
    Config base = config(kMeshes[0]);
    base.set("initial-conditions", "{name: simple-wave, params: {amplitude: 0.1}}");
    base.set("output.stats_every", "1");
    Config implicit = base;
    implicit.set("timestepping", "{method: sdirk2, cfl: 0.5, num_steps: 3}");
    Simulation sim(PETSC_COMM_WORLD, implicit);
    EXPECT_EQ(as_linearizable(sim.system())->linearization_quality(), LinearizationQuality::Piecewise);
    ASSERT_NO_THROW(sim.run());
    const auto& h = sim.history();
    ASSERT_EQ(h.size(), 4U);
    for (std::size_t i = 1; i < h.size(); ++i) {
        EXPECT_LE(h[i].get("nonlinear_iterations"), 9) << "step " << i;
        EXPECT_GT(h[i].get("entropy"), h[i - 1].get("entropy")) << "step " << i;
    }
    Config conserving = base;
    conserving.set("timestepping", "{method: energy-conserving, cfl: 0.3, num_steps: 5, energy-conserving: {quadrature_points: 6}}");
    Simulation ec(PETSC_COMM_WORLD, conserving);
    ASSERT_NO_THROW(ec.run());
    const Real E0 = ec.history().front().get("energy");
    EXPECT_NEAR(ec.history().back().get("energy"), E0, 1e-12 * std::abs(E0));
    EXPECT_GT(ec.history().back().get("entropy"), ec.history().front().get("entropy"));
}

TEST_F(FourthOrder, TheExampleIsPiecewiseExact)
{
    Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/compressible-euler/isentropic-vortex-fourth-order.yaml");
    c.set("mesh.cells", "[16, 16]");
    const Simulation sim(PETSC_COMM_WORLD, c);
    EXPECT_EQ(metriplectic(sim).linearization_quality(), LinearizationQuality::Piecewise);
}

TEST_F(FourthOrder, RefusesWhatItDoesNotSupport)
{
    const auto refused = [](const std::string& key, const std::string& value) {
        Config c = config(kMeshes[1]);
        c.set(key, value);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << key << " = " << value;
    };
    refused("model.metric_brackets", "[{type: fourth-order-regularization, strength: -1}]");
    refused("model.metric_brackets", "[{type: fourth-order-regularization, limiter: minmod}]");
    refused("mesh.periodic", "[true, false]");
    refused("mesh.geometry", "{type: perturbed-line, axis: 1, position: 0.5, amplitude: 0.2}");
}
