// The expression graphs of MetriplecticSystem: the same numbers as the
// hand-written sequence of the components on every example configuration,
// hand-written components as graph nodes, the native graphs of the Maxwell
// family (energy with walls and internal energy, wall constraint,
// Born-Infeld and dissipative electrodynamics brackets, current forcing)
// and linearizations from the graph.
// CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <span>
#include <map>
#include <set>
#include <petscvec.h>

#include <declib/declib.hpp>
#include <yaml-cpp/yaml.h>

#include "hand_written_forcing.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/functionals/compressible_euler.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/time/integrator.hpp"

using namespace gemina;

namespace {

const char* kPlaneWave = R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: true, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian: {type: maxwell, epsilon: 1.0, mu: 1.0}
initial-conditions:
  name: plane-wave
  params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1]}
timestepping: {method: rk4, dt: 0.01, num_steps: 10}
)";

const char* kCavity = R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: false, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian: {type: maxwell, epsilon: 1.0, mu: 1.0}
initial-conditions:
  name: cavity-mode
  params: {modes: [1, 1, 1], polarization: [1, -2, 1]}
timestepping: {method: rk4, dt: 0.01, num_steps: 10}
)";

const MetriplecticSystem& metriplectic(const Simulation& sim)
{
    return dynamic_cast<const MetriplecticSystem&>(sim.system());
}

void randomize(declib::MultiForm& f, unsigned seed, Real lo = -1, Real hi = 1)
{
    PetscRandom r;
    PetscRandomCreate(PETSC_COMM_WORLD, &r);
    PetscRandomSetSeed(r, seed);
    PetscRandomSeed(r);
    PetscRandomSetInterval(r, lo, hi);
    VecSetRandom(f.global_vec(), r);
    PetscRandomDestroy(&r);
}

/// Multiply every entry of @p x by a random factor in [1 - e, 1 + e]: a generic state of the same signs.
void perturb(State& x, unsigned seed, Real e = 1e-3)
{
    State f = x.copy();
    randomize(f, seed, 1 - e, 1 + e);
    VecPointwiseMult(x.global_vec(), x.global_vec(), f.global_vec());
}

/// A smooth generic function of the position, the same on any number of ranks (unlike randomize()).
Real generic_value(std::span<const Real> x, unsigned seed)
{
    const Real s = 0.37 * seed;
    Real a = std::sin(7.3 * x[0] + 1.1 + s), b = 0.5 * std::sin(13.1 * x[0] + 0.3 - s);
    if (x.size() > 1) {
        a *= std::sin(5.9 * x[1] + 2.3 + s);
        b *= std::cos(11.7 * x[1] + 0.9 + 2 * s);
    }
    if (x.size() > 2) {
        a *= std::sin(4.7 * x[2] + 0.7 - s);
        b *= std::cos(9.1 * x[2] + 1.9 + s);
    }
    return a + b;
}

/// Per component the de Rham map of generic_value() divided by that of 1: a generic value per element of
/// order one, independent of the decomposition.
declib::Form generic_form(const declib::FormSpace& V, unsigned seed)
{
    declib::Form f = V.from_function([seed](std::span<const Real> x, std::span<Scalar> o) {
        for (std::size_t c = 0; c < o.size(); ++c) o[c] = generic_value(x, seed + 101 * static_cast<unsigned>(c));
    });
    const declib::Form one = V.from_function([](std::span<const Real>, std::span<Scalar> o) {
        for (auto& c : o) c = 1;
    });
    VecPointwiseDivide(f.global_vec(), f.global_vec(), one.global_vec());
    return f;
}

/// Multiply every entry of @p x by 1 + e g with g = generic_form(): perturb() independent of the decomposition.
void perturb_generic(State& x, unsigned seed, Real e = 1e-3)
{
    for (std::size_t i = 0; i < x.size(); ++i) {
        declib::Form g = generic_form(x[i].space(), seed + 7 * static_cast<unsigned>(i));
        VecScale(g.global_vec(), e);
        VecShift(g.global_vec(), 1);
        VecPointwiseMult(x[i].global_vec(), x[i].global_vec(), g.global_vec());
    }
}

/// Largest difference of a component, relative to the largest entry of that component of @p ref (or 1 if zero).
Real component_distance(const State& a, const State& ref)
{
    Real worst = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        declib::Form d = a[i].copy();
        d.axpy(-1, ref[i]);
        const Real scale = std::max<Real>(ref[i].norm_max(), 1e-300);
        worst = std::max(worst, d.norm_max() / (ref[i].norm_max() > 0 ? scale : 1));
    }
    return worst;
}

/// The kinds of components and of mesh a configuration uses: the types of
/// its brackets, energy, entropy and forcings, its tracers, and the mesh's
/// boundaries, geometry and dimension. Options inside a component change its
/// numbers, not how the system wires it into the graphs.
std::string signature(const Config& c)
{
    std::string key;
    const Config model = c.child_or_empty("model");
    for (const char* k : {"poisson_brackets", "metric_brackets", "hamiltonian", "entropy", "forcings", "variables"})
        if (model.has(k)) {
            const Config b = model.child(k);
            if (b.is_sequence())
                for (std::size_t i = 0; i < b.size(); ++i)
                    key += std::string(k) + ":" + (b.at(i).has("type") ? b.at(i).child("type").dump() : b.at(i).dump());
            else key += std::string(k) + ":" + (b.has("type") ? b.child("type").dump() : b.dump());
        }
    if (model.child_or_empty("hamiltonian").has("internal_energy")) key += "internal_energy";
    const Config mesh = c.child("mesh");
    for (const char* k : {"dim", "periodic", "boundaries", "geometry", "grid_mapping"})
        if (mesh.has(k)) key += std::string(k) + ":" + mesh.child(k).dump();
    return key;
}

Real cells(const Config& c)
{
    Real n = 1;
    const Config m = c.child("mesh").child("cells");
    for (std::size_t i = 0; i < m.size(); ++i) n *= m.at(i).as<Real>();
    return n;
}

/// One example configuration per signature() (the one with the fewest cells): every kind of
/// component and boundary that the examples use, at the cost of the smallest of them.
std::vector<std::filesystem::path> metriplectic_configs()
{
    std::map<std::string, std::pair<Real, std::filesystem::path>> best;
    for (const char* dir : {"maxwell", "shallow-water", "compressible-euler"})
        for (const auto& e : std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / dir)) {
            if (e.path().extension() != ".yaml") continue;
            const Config c = Config::load_file(e.path().string());
            const std::string key = signature(c);
            const Real n = cells(c);
            auto it = best.find(key);
            if (it == best.end() || n < it->second.first ||
                (n == it->second.first && e.path() < it->second.second))
                best[key] = {n, e.path()};
        }
    std::vector<std::filesystem::path> out;
    for (const auto& [key, v] : best) out.push_back(v.second);
    std::sort(out.begin(), out.end());
    return out;
}

class Graph : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

// ---------------------------------------------------------------- hand-written nodes

TEST_F(Graph, HandWrittenNodesComputeOncePerEvaluation)
{
    auto ctx_cfg = Config::load_string(kPlaneWave);
    Simulation sim(PETSC_COMM_WORLD, ctx_cfg);
    const auto& vars = metriplectic(sim).variables();
    const auto V = vars.space("B");
    auto epoch = std::make_shared<GraphEpoch>();
    declib::Form o0 = V->zeros(), o1 = V->zeros(), o2 = V->zeros();
    int calls = 0;
    auto a = declib::Expr::argument(V, "a");
    auto nodes = hand_written_nodes(
        "three outputs", {a}, {&o0, &o1, &o2},
        [&calls](const std::vector<const declib::Form*>& in, const std::vector<declib::Form*>& out) {
            ++calls;
            for (std::size_t k = 0; k < out.size(); ++k) {
                out[k]->fill(0);
                out[k]->axpy(static_cast<Real>(k + 1), *in[0]);
            }
        },
        epoch);
    auto G = declib::ComposedOperator::create({nodes[0] + nodes[1], nodes[2]}, {a}, "test");
    declib::Form x = V->zeros(), y0 = V->zeros(), y1 = V->zeros();
    x.fill(2);
    epoch->next();
    G->apply(std::vector<const declib::Form*>{&x}, std::vector<declib::Form*>{&y0, &y1});
    EXPECT_EQ(calls, 1);
    EXPECT_DOUBLE_EQ(y0.norm_max(), 6);
    EXPECT_DOUBLE_EQ(y1.norm_max(), 6);
    // The same count: the cached outputs; a new count: computed again.
    G->apply(std::vector<const declib::Form*>{&x}, std::vector<declib::Form*>{&y0, &y1});
    EXPECT_EQ(calls, 1);
    epoch->next();
    x.fill(1);
    G->apply(std::vector<const declib::Form*>{&x}, std::vector<declib::Form*>{&y0, &y1});
    EXPECT_EQ(calls, 2);
    EXPECT_DOUBLE_EQ(y1.norm_max(), 3);
    // No derivative: an exact Jacobian names the node.
    EXPECT_FALSE(G->has_exact_jacobian());
    const auto one = declib::ComposedOperator::create(nodes[2], {a}, "one output");
    try {
        (void)one->jacobian(x);
        ADD_FAILURE() << "expected an exception";
    } catch (const std::exception& e) {
        EXPECT_NE(std::string(e.what()).find("three outputs"), std::string::npos) << e.what();
    }
}

TEST_F(Graph, FrozenLinearNodesAreExactInTheirArgumentsAndFrozenInTheirCoefficients)
{
    // y0 = c a and y1 = 2 c a with c = u^2 computed by hand: the metric brackets' pattern.
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kPlaneWave));
    const auto V = metriplectic(sim).variables().space("B");
    declib::Form c = V->zeros(), o0 = V->zeros(), o1 = V->zeros();
    int prepared = 0, applied = 0;
    auto u = declib::Expr::argument(V, "u"), a = declib::Expr::argument(V, "a");
    auto nodes = frozen_linear_nodes(
        "scaled", {u}, {a}, {&o0, &o1},
        [&](const std::vector<const declib::Form*>& coef) {
            ++prepared;
            VecPointwiseMult(c.global_vec(), coef[0]->global_vec(), coef[0]->global_vec());
        },
        [&](const std::vector<const declib::Form*>& args, const std::vector<declib::Form*>& out) {
            ++applied;
            VecPointwiseMult(out[0]->global_vec(), c.global_vec(), args[0]->global_vec());
            VecPointwiseMult(out[1]->global_vec(), c.global_vec(), args[0]->global_vec());
            VecScale(out[1]->global_vec(), 2);
        });
    auto G = declib::ComposedOperator::create(nodes[0] + nodes[1], {u, a}, "test");
    declib::Form x = V->zeros(), v = V->zeros(), y = V->zeros();
    x.fill(2);
    v.fill(5);
    G->apply(std::vector<const declib::Form*>{&x, &v}, y);
    EXPECT_EQ(prepared, 1);
    EXPECT_EQ(applied, 1);
    EXPECT_DOUBLE_EQ(y.norm_max(), 60);
    // Unchanged inputs: nothing again; a new argument: applied again with the same coefficients.
    G->apply(std::vector<const declib::Form*>{&x, &v}, y);
    EXPECT_EQ(applied, 1);
    v.fill(1);
    G->apply(std::vector<const declib::Form*>{&x, &v}, y);
    EXPECT_EQ(prepared, 1);
    EXPECT_EQ(applied, 2);
    EXPECT_DOUBLE_EQ(y.norm_max(), 12);
    // Exact in the argument (3 c), frozen in the coefficient (zero in approximate Jacobians, none exact).
    EXPECT_FALSE(G->has_exact_jacobian());
    const std::vector<const declib::Form*> at{&x, &v};
    declib::Form w = V->zeros(), z = V->zeros();
    w.fill(1);
    G->jacobian(at, 1, declib::Linearization::Approximate)->apply(w, z);
    EXPECT_DOUBLE_EQ(z.norm_max(), 12);
    G->jacobian(at, 0, declib::Linearization::Approximate)->apply(w, z);
    EXPECT_DOUBLE_EQ(z.norm_max(), 0);
    EXPECT_THROW((void)G->jacobian(at, 0), std::exception);
    // A new coefficient state: prepared again.
    x.fill(1);
    G->apply(std::vector<const declib::Form*>{&x, &v}, y);
    EXPECT_EQ(prepared, 2);
    EXPECT_DOUBLE_EQ(y.norm_max(), 3);
}

// ---------------------------------------------------------------- same numbers

TEST_F(Graph, SameNumbersAsTheHandWrittenSequenceOnEveryKindOfExample)
{
    int checked = 0;
    for (const auto& path : metriplectic_configs()) {
        SCOPED_TRACE(path.filename().string());
        std::unique_ptr<Simulation> owned;
        try {
            owned = std::make_unique<Simulation>(PETSC_COMM_WORLD, Config::load_file(path.string()), path.string());
        } catch (const std::exception& e) {
            // Some small examples cannot be split over this many ranks (the
            // run on one rank checks them).
            int size = 1;
            MPI_Comm_size(PETSC_COMM_WORLD, &size);
            if (size > 1 && std::string(e.what()).rfind("mesh:", 0) == 0) continue;
            throw;
        }
        Simulation& sim = *owned;
        const auto* sys = dynamic_cast<const MetriplecticSystem*>(&sim.system());
        if (!sys) continue;
        // Every component is a graph (or a graph node with frozen coefficients): implicit methods accept it.
        EXPECT_TRUE(sys->hand_written_components(sys->all_terms()).empty());
        EXPECT_EQ(sys->linearization_obstacle(), "");
        const auto& vars = sys->variables();
        State x = sim.state().copy();
        perturb(x, 7);
        State graph = vars.make_state(), ref = vars.make_state();
        // Every term together, and each term alone.
        std::vector<std::vector<bool>> sets{sys->all_terms()};
        if (sys->has_forcings())
            for (std::size_t k = 0; k < sys->term_names().size(); ++k) {
                std::vector<bool> one(sys->term_names().size(), false);
                one[k] = true;
                sets.push_back(one);
            }
        // Round-off as the hand-written sequence amplifies it: its own change under a relative perturbation
        // of the state of 1e-14. Limiters, sensors and the Gibbs-Duhem inversions make that up to 1e-8 on
        // shock problems, where the graph's energy gradient (equal to 1e-13) moves the tendency as much.
        Real slack = 0;
        {
            State y = x.copy(), a = vars.make_state(), b = vars.make_state();
            perturb(y, 9, 1e-14);
            sys->rhs_terms_reference(0.05, x, a, sys->all_terms());
            sys->rhs_terms_reference(0.05, y, b, sys->all_terms());
            slack = component_distance(b, a);
        }
        const Real tol = std::max<Real>(1e-12, 100 * slack);
        for (const auto& terms : sets) {
            sys->rhs_terms(0.05, x, graph, terms);
            sys->rhs_terms_reference(0.05, x, ref, terms);
            EXPECT_LE(component_distance(graph, ref), tol);
        }
        // The bracket part at the state's own gradients is the `model` term.
        std::vector<bool> model(sys->term_names().size(), false);
        model[0] = true;
        sys->rhs_terms_reference(0.05, x, ref, model);
        Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
        sys->energy_gradient(x, dH);
        sys->entropy_gradient(x, dS);
        sys->rhs_frozen(x, dH, sys->has_metric() ? &dS : nullptr, graph);
        EXPECT_LE(component_distance(graph, ref), tol);
        // The groups of a partitioned bracket add up to it.
        if (sys->brackets_partitioned()) {
            graph.fill(0);
            sys->group_tendency(0, x, graph);
            sys->group_tendency(1, x, graph);
            EXPECT_LE(component_distance(graph, ref), tol);
        }
        ++checked;
    }
    EXPECT_GT(checked, 15);
    if (checked) std::printf("  %d example configurations, one of each kind\n", checked);
}

TEST_F(Graph, TendenciesKeepTheirFingerprints)
{
    // The numbers of every kind of example, recorded: per configuration, term set and state variable the
    // norm of the tendency at a generic state and its product with a generic form, independent of the
    // decomposition. They were recorded when the graphs still had the hand-written sequence of the
    // components to agree with (to round-off, on the same examples); GEMINA_WRITE_FINGERPRINTS=1 records
    // them again, for a change that is meant to change the numbers.
    const auto file = std::filesystem::path(GEMINA_SOURCE_DIR) / "tests" / "data" / "graph-fingerprints.yaml";
    const bool write = std::getenv("GEMINA_WRITE_FINGERPRINTS") != nullptr;
    YAML::Node recorded = write || !std::filesystem::exists(file) ? YAML::Node() : YAML::LoadFile(file.string());
    YAML::Node out;
    int checked = 0;
    for (const auto& path : metriplectic_configs()) {
        const std::string name = path.parent_path().filename().string() + "/" + path.filename().string();
        SCOPED_TRACE(name);
        std::unique_ptr<Simulation> owned;
        try {
            owned = std::make_unique<Simulation>(PETSC_COMM_WORLD, Config::load_file(path.string()), path.string());
        } catch (const std::exception& e) {
            int size = 1;
            MPI_Comm_size(PETSC_COMM_WORLD, &size);
            if (size > 1 && std::string(e.what()).rfind("mesh:", 0) == 0) continue;
            throw;
        }
        const auto* sys = dynamic_cast<const MetriplecticSystem*>(&owned->system());
        if (!sys) continue;
        const auto& vars = sys->variables();
        State x = owned->state().copy();
        perturb_generic(x, 7);
        std::vector<std::vector<bool>> sets{sys->all_terms()};
        if (sys->has_forcings())
            for (std::size_t k = 0; k < sys->term_names().size(); ++k) {
                std::vector<bool> one(sys->term_names().size(), false);
                one[k] = true;
                sets.push_back(one);
            }
        // Round-off as the tendency amplifies it: its change under a relative perturbation of 1e-14, per
        // variable (limiters, sensors and the Gibbs-Duhem inversions make it up to 1e-8 on shock problems).
        State y = vars.make_state(), a = vars.make_state(), b = vars.make_state();
        {
            State xp = x.copy();
            perturb(xp, 9, 1e-14);
            sys->rhs_terms(0.05, x, a, sys->all_terms());
            sys->rhs_terms(0.05, xp, b, sys->all_terms());
            b.axpy(-1, a);
        }
        for (const auto& terms : sets) {
            std::string key;
            for (std::size_t k = 0; k < terms.size(); ++k)
                if (terms[k]) key += (key.empty() ? "" : "+") + sys->term_names()[k];
            SCOPED_TRACE(key);
            sys->rhs_terms(0.05, x, y, terms);
            for (std::size_t i = 0; i < vars.size(); ++i) {
                const declib::Form r = generic_form(y[i].space(), 31 + static_cast<unsigned>(i));
                PetscScalar dot = 0;
                VecDot(y[i].global_vec(), r.global_vec(), &dot);
                const Real n = y[i].norm2(), p = PetscRealPart(dot);
                out[name][key][vars[i].name] = std::vector<Real>{n, p};
                if (write) continue;
                const YAML::Node want = recorded[name][key][vars[i].name];
                if (!want) {
                    ADD_FAILURE() << "no fingerprint recorded for " << vars[i].name << " (GEMINA_WRITE_FINGERPRINTS=1)";
                    continue;
                }
                const Real tol = std::max<Real>(1e-11 * std::max(n, Real(1e-300)), 100 * b[i].norm2());
                EXPECT_NEAR(n, want[0].as<Real>(), tol) << vars[i].name << " norm";
                EXPECT_NEAR(p, want[1].as<Real>(), tol * r.norm2()) << vars[i].name << " product";
            }
        }
        ++checked;
    }
    EXPECT_GT(checked, 15);
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (write && rank == 0) {
        std::filesystem::create_directories(file.parent_path());
        YAML::Emitter e;
        e.SetDoublePrecision(17);
        e << out;
        std::ofstream(file) << "# Recorded by Graph.TendenciesKeepTheirFingerprints (GEMINA_WRITE_FINGERPRINTS=1).\n"
                            << e.c_str() << "\n";
    }
}

TEST_F(Graph, BoundaryRatesAreScalarNodesOfTheBoundaryTerm)
{
    int checked = 0;
    for (const auto& path : metriplectic_configs()) {
        Simulation sim(PETSC_COMM_WORLD, Config::load_file(path.string()), path.string());
        const auto* sys = dynamic_cast<const MetriplecticSystem*>(&sim.system());
        if (!sys) continue;
        const auto& vars = sys->variables();
        State beta = vars.make_state();
        if (!sys->boundary_term(sim.state(), beta)) continue;
        SCOPED_TRACE(path.filename().string());
        Gradient dH = vars.make_gradient();
        sys->energy_gradient(sim.state(), dH);
        StatsRow row;
        sys->statistics(0, sim.state(), row);
        const Real rate = sys->pair(beta, dH);
        bool found = false;
        for (const auto& [name, value] : row.entries())
            if (name == "boundary_energy_rate") {
                found = true;
                EXPECT_NEAR(value, rate, 1e-12 * (std::abs(rate) + beta.norm2() * dH.norm2()));
            }
        EXPECT_TRUE(found);
        if (++checked == 3) break;
    }
    EXPECT_GT(checked, 0);
}

// ---------------------------------------------------------------- native graphs: Maxwell

TEST_F(Graph, MaxwellEnergyIsAFunctionalGraphInPeriodicBoxes)
{
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kPlaneWave));
    const auto& sys = metriplectic(sim);
    ASSERT_TRUE(sys.energy_functional());
    const auto& vars = sys.variables();
    State x = vars.make_state(), v = vars.make_state();
    randomize(x, 1);
    randomize(v, 2);
    // The graph's value and reverse-sweep gradient are the hand-written ones.
    EXPECT_NEAR(sys.energy(x), sys.hamiltonian().value(x), 1e-13 * std::abs(sys.energy(x)));
    Gradient g = vars.make_gradient(), h = vars.make_gradient();
    sys.energy_gradient(x, g);
    sys.hamiltonian().gradient(x, h);
    EXPECT_LE(component_distance(g, h), 1e-14);
    // Taylor remainders of a quadratic: h^2 times a constant, falling by 4 per halving.
    const auto r = sys.energy_functional()->check_gradient(x, v, 1e-1, 3);
    EXPECT_NEAR(r[0] / r[1], 4.0, 1e-6);
    EXPECT_NEAR(r[1] / r[2], 4.0, 1e-6);
    // With walls the energy and the wall constraint are graphs too.
    Simulation cavity(PETSC_COMM_WORLD, Config::load_string(kCavity));
    const auto& cs = metriplectic(cavity);
    ASSERT_TRUE(cs.energy_functional());
    EXPECT_EQ(cs.linearization_obstacle(), "");
    State xc = cs.variables().make_state();
    randomize(xc, 5);
    EXPECT_NEAR(cs.energy(xc), cs.hamiltonian().value(xc), 1e-13 * std::abs(cs.energy(xc)));
    Gradient gc = cs.variables().make_gradient(), hc = cs.variables().make_gradient();
    cs.energy_gradient(xc, gc);
    cs.hamiltonian().gradient(xc, hc);
    EXPECT_LE(component_distance(gc, hc), 1e-14);
}

namespace {

// Dissipative electrodynamics with every process, both coefficient forms,
// walls or a periodic box, and a current forcing.
std::string dissipative_config(bool ottinger, bool periodic)
{
    return std::string(R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: )") +
           (periodic ? "true" : "false") + R"(, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  metric_brackets:
    - {type: dissipative-em, coefficients: )" +
           (ottinger ? "ottinger" : "hat") + R"(, heat_conduction: 0.3, thermoelectric: 0.1, conductivity: 0.5,
       magnetization_relaxation: 0.2, polarization_relaxation: 0.15}
  hamiltonian:
    type: maxwell
    internal_energy: {heat_capacity: 1.5, reference_temperature: 0.8}
  entropy: {type: total-entropy}
  forcings:
    - type: current
      amplitude: 1.0
      direction: [0, 0, 1]
      profile: {shape: sine, wavenumbers: )" + (periodic ? "[1, 1, 0]" : "[0.5, 0.5, 0]") + R"(}
      time: {shape: sine, frequency: 0.7}
initial-conditions:
)" + (periodic ? "  name: plane-wave\n  params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1]}\n"
               : "  name: cavity-mode\n  params: {modes: [1, 1, 0], polarization: [0, 0, 1], amplitude: 1.0}\n") +
           "timestepping: {method: rk4, dt: 0.01, num_steps: 1}\n";
}

} // namespace

TEST_F(Graph, MaxwellFamilyIsNative)
{
    // Every example of the Maxwell family has no hand-written component left.
    for (const auto& e : std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / "maxwell")) {
        if (e.path().extension() != ".yaml") continue;
        SCOPED_TRACE(e.path().filename().string());
        Config c = Config::load_file(e.path().string());
        c.set("mesh.cells", "[8, 8, 8]");
        std::unique_ptr<Simulation> sim;
        try {
            sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, c, e.path().string());
        } catch (const ConfigError& err) {
            // A configuration that needs its own mesh (refined, graded) is checked by the same-numbers test.
            continue;
        }
        const auto& sys = metriplectic(*sim);
        EXPECT_TRUE(sys.hand_written_components(sys.all_terms()).empty());
        EXPECT_EQ(sys.linearization_obstacle(), "");
    }
}

TEST_F(Graph, ShallowWaterIsNative)
{
    // Every shallow water example (dry, moist with three-way-physics, Coriolis, topography, walls) has no
    // hand-written component left; its linearization is the graph's approximate one (frozen transport).
    int checked = 0;
    for (const auto& e :
         std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / "shallow-water")) {
        if (e.path().extension() != ".yaml") continue;
        SCOPED_TRACE(e.path().filename().string());
        Config c = Config::load_file(e.path().string());
        c.set("mesh.cells", c.get<int>("mesh.dim", 2) == 1 ? "[32]" : "[16, 16]");
        std::unique_ptr<Simulation> sim;
        try {
            sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, c, e.path().string());
        } catch (const ConfigError& err) {
            continue; // a configuration that needs its own mesh is checked by the same-numbers test
        }
        const auto& sys = metriplectic(*sim);
        ++checked;
        EXPECT_TRUE(sys.hand_written_components(sys.all_terms()).empty());
        EXPECT_EQ(sys.linearization_obstacle(), "");
        EXPECT_EQ(sys.linearization_quality(), LinearizationQuality::Approximate);
        // The energy graph's value and gradient are the hand-written ones at the initial state.
        ASSERT_TRUE(sys.energy_functional());
        const State& x = sim->state();
        EXPECT_NEAR(sys.energy(x), sys.hamiltonian().value(x), 1e-13 * std::abs(sys.energy(x)));
        Gradient g = sys.variables().make_gradient(), h = sys.variables().make_gradient();
        sys.energy_gradient(x, g);
        sys.hamiltonian().gradient(x, h);
        EXPECT_LE(component_distance(g, h), 1e-13);
    }
    EXPECT_GE(checked, 15);
}

TEST_F(Graph, EulerEnergyIsAGraphForEveryEquationOfState)
{
    // The compressible Euler energy of every example (every equation of state, 1D to 3D) is an expression
    // graph whose value and gradient (mu - |u|^2 / 2, T and u) are the hand-written ones.
    std::set<std::string> types;
    int checked = 0;
    for (const auto& e :
         std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / "compressible-euler")) {
        if (e.path().extension() != ".yaml") continue;
        SCOPED_TRACE(e.path().filename().string());
        Config c = Config::load_file(e.path().string());
        const int dim = c.get<int>("mesh.dim", 1);
        c.set("mesh.cells", dim == 1 ? "[32]" : dim == 2 ? "[16, 16]" : "[8, 8, 8]");
        std::unique_ptr<Simulation> sim;
        try {
            sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, c, e.path().string());
        } catch (const std::exception&) {
            continue; // needs its own mesh (the same-numbers test runs those)
        }
        const auto* sys = dynamic_cast<const MetriplecticSystem*>(&sim->system());
        if (!sys) continue;
        const auto* H = dynamic_cast<const CompressibleEulerHamiltonian*>(&sys->hamiltonian());
        if (!H) continue;
        ASSERT_TRUE(sys->energy_functional());
        types.insert(H->eos().type());
        ++checked;
        State x = sim->state().copy();
        perturb(x, 3);
        EXPECT_NEAR(sys->energy(x), sys->hamiltonian().value(x), 1e-13 * std::abs(sys->energy(x)));
        Gradient g = sys->variables().make_gradient(), h = sys->variables().make_gradient();
        sys->energy_gradient(x, g);
        sys->hamiltonian().gradient(x, h);
        EXPECT_LE(component_distance(g, h), 1e-12);
    }
    EXPECT_EQ(types.size(), EquationOfState::types().size());
    EXPECT_GE(checked, 45);
}

TEST_F(Graph, DissipativeElectrodynamicsGraphsGiveTheHandWrittenNumbers)
{
    for (bool ottinger : {false, true})
        for (bool periodic : {false, true}) {
            SCOPED_TRACE(std::string(ottinger ? "ottinger" : "hat") + (periodic ? " periodic" : " walls"));
            Simulation sim(PETSC_COMM_WORLD, Config::load_string(dissipative_config(ottinger, periodic)));
            const auto& sys = metriplectic(sim);
            ASSERT_TRUE(sys.energy_functional());
            EXPECT_TRUE(sys.hand_written_components(sys.all_terms()).empty());
            const auto& vars = sys.variables();
            State x = sim.state().copy();
            // A temperature field that varies (s away from 0) and fields of order one.
            {
                State noise = vars.make_state();
                randomize(noise, 11, -0.5, 0.5);
                noise[vars.index("s")].scale(1.0 / 512); // s integrates over the 8^3 dual cells: T in [0.6, 1.1]
                x.axpy(1, noise);
            }
            // Energy, internal energy and gradients.
            EXPECT_NEAR(sys.energy(x), sys.hamiltonian().value(x), 1e-13 * std::abs(sys.energy(x)));
            Gradient g = vars.make_gradient(), h = vars.make_gradient();
            sys.energy_gradient(x, g);
            sys.hamiltonian().gradient(x, h);
            EXPECT_LE(component_distance(g, h), 1e-13);
            State v = vars.make_state();
            randomize(v, 12);
            const auto r = sys.energy_functional()->check_gradient(x, v, 1e-2, 3);
            EXPECT_GT(r[0] / r[1], 3.5);
            // Each term and all together, at a time where the current is on.
            State graph = vars.make_state(), ref = vars.make_state();
            std::vector<std::vector<bool>> sets{sys.all_terms(), {true, false}, {false, true}};
            for (const auto& terms : sets) {
                sys.rhs_terms(0.3, x, graph, terms);
                sys.rhs_terms_reference(0.3, x, ref, terms);
                EXPECT_LE(component_distance(graph, ref), 1e-12);
            }
            // The linearization from the graph against central differences of the tendency.
            ASSERT_EQ(sys.linearization_obstacle(), "");
            State Jv = vars.make_state(), fp = vars.make_state(), fm = vars.make_state();
            sys.linearization(0.3, x)->apply(v, Jv);
            const Real eps = 1e-6;
            State xp = x.copy(), xm = x.copy();
            xp.axpy(eps, v);
            xm.axpy(-eps, v);
            sys.rhs(0.3, xp, fp);
            sys.rhs(0.3, xm, fm);
            fp.axpy(-1, fm);
            fp.scale(0.5 / eps);
            EXPECT_LE(component_distance(Jv, fp), 1e-6);
        }
}

TEST_F(Graph, MaxwellLinearizationIsTheTendency)
{
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kPlaneWave));
    const auto& sys = metriplectic(sim);
    EXPECT_EQ(sys.linearization_obstacle(), "");
    EXPECT_TRUE(sys.hand_written_components(sys.all_terms()).empty());
    EXPECT_TRUE(sys.linear());
    EXPECT_TRUE(sys.autonomous());
    ASSERT_NE(as_linearizable(sys), nullptr);
    const auto& vars = sys.variables();
    State x = vars.make_state(), v = vars.make_state(), Jv = vars.make_state(), fv = vars.make_state();
    randomize(x, 3);
    randomize(v, 4);
    // A linear tendency: J(x) v = f(v) for any x.
    auto J = sys.linearization(0, x);
    J->apply(v, Jv);
    sys.rhs(0, v, fv);
    EXPECT_LE(component_distance(Jv, fv), 1e-13);
}

TEST_F(Graph, ImplicitMidpointConservesTheMaxwellEnergy)
{
    // Implicit midpoint on the graph's linearization: energy to round-off, second order in time.
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kPlaneWave));
    const auto& sys = metriplectic(sim);
    auto run = [&](const std::string& method, Real dt, int n) {
        auto I = IntegratorRegistry::instance().create(method, "timestepping.method",
                                                       Config::load_string("{rtol: 1e-12, atol: 1e-14}"));
        I->check(sim.system(), "timestepping");
        State x = sim.state().copy();
        for (int k = 0; k < n; ++k) I->step(sim.system(), x, dt * k, dt);
        return x;
    };
    const Real H0 = sys.energy(sim.state());
    const State a = run("implicit-midpoint", 0.02, 10), b = run("implicit-midpoint", 0.01, 20);
    EXPECT_NEAR(sys.energy(a), H0, 1e-11 * H0);
    EXPECT_NEAR(sys.energy(b), H0, 1e-11 * H0);
    State ref = sim.state().copy();
    auto R = IntegratorRegistry::instance().create("rk4", "timestepping.method", Config::load_string("{}"));
    for (int k = 0; k < 200; ++k) R->step(sim.system(), ref, 0.001 * k, 0.001);
    State da = a.copy(), db = b.copy();
    da.axpy(-1, ref);
    db.axpy(-1, ref);
    EXPECT_GT(da.norm2() / db.norm2(), 3.8);
}

TEST_F(Graph, ImplicitMethodsNameTheHandWrittenComponents)
{
    // No component of the examples is hand-written any more (SameNumbersAsTheHandWrittenSequence...); a forcing
    // without an expression is named when an implicit method is asked for.
    test::register_hand_written_forcing();
    try {
        Simulation sim(PETSC_COMM_WORLD, Config::load_string(test::hand_written_plane_wave()));
        ADD_FAILURE() << "expected a ConfigError";
    } catch (const ConfigError& e) {
        const std::string what = e.what();
        EXPECT_NE(what.find("'test-hand-written'"), std::string::npos) << what;
        EXPECT_EQ(what.find("'born-infeld'"), std::string::npos) << what;
        EXPECT_EQ(what.find("the Hamiltonian"), std::string::npos) << what;
        EXPECT_NE(what.find("no expression graph"), std::string::npos) << what;
    }
}

TEST_F(Graph, TendencySpeedIsReported)
{
    // Times rhs() through the graph against the hand-written sequence; the
    // ratio is printed (the pull request records the measured ratios).
    for (const char* name : {"maxwell/plane-wave.yaml", "maxwell/cavity.yaml", "shallow-water/double-vortex.yaml", "compressible-euler/isentropic-vortex.yaml", "maxwell/dissipative-plane-wave.yaml",
                             "compressible-euler/lax-liu-1.yaml", "compressible-euler/riemann-sod-entropy-dissipation.yaml"}) {
        const auto path = std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / name;
        if (!std::filesystem::exists(path)) continue;
        Simulation sim(PETSC_COMM_WORLD, Config::load_file(path.string()), path.string());
        const auto& sys = metriplectic(sim);
        State y = sys.variables().make_state();
        auto time = [&](bool graph) {
            const auto t0 = std::chrono::steady_clock::now();
            for (int k = 0; k < 10; ++k) {
                if (graph) sys.rhs(0, sim.state(), y);
                else sys.rhs_terms_reference(0, sim.state(), y, sys.all_terms());
            }
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        };
        (void)time(true);
        (void)time(false);
        const double g = time(true), r = time(false);
        std::printf("  rhs %-45s graph %.4f s  hand-written %.4f s  ratio %.3f\n", name, g / 10, r / 10, g / r);
    }
}
