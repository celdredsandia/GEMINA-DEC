// The expression graphs of MetriplecticSystem: every kind of example keeps the
// numbers recorded when the graphs agreed with the hand-written components
// (tests/fingerprints.hpp), the bracket parts and groups add up, hand-written
// and frozen components as graph nodes, the native graphs of the Maxwell family
// (energy with walls and internal energy, wall constraint, Born-Infeld and
// dissipative electrodynamics brackets, current forcing), the Euler energy for
// every equation of state, and linearizations from the graph.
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
#include <regex>
#include <set>
#include <petscvec.h>

#include <declib/declib.hpp>
#include <yaml-cpp/yaml.h>

#include "fingerprints.hpp"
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
using test::perturb_generic;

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

/// Every component of @p x set to generic_form(): a generic state of order one, the same on any number of ranks.
void generic_state(declib::MultiForm& x, unsigned seed)
{
    for (std::size_t i = 0; i < x.size(); ++i) {
        const declib::Form g = test::generic_form(x[i].space(), seed + 7 * static_cast<unsigned>(i));
        VecCopy(g.global_vec(), x[i].global_vec());
    }
}

/// The energy (and entropy) of @p sys at @p x and their gradients, as fingerprints under @p key.
void energy_fingerprints(test::Fingerprints& fp, const std::string& key, const MetriplecticSystem& sys, const State& x)
{
    const auto& vars = sys.variables();
    Gradient g = vars.make_gradient();
    fp.scalar(key + "/energy", sys.energy(x), 1e-10); // a difference of large terms for some equations of state
    sys.energy_gradient(x, g);
    fp.state(key + "/energy gradient", g, vars);
    if (sys.entropy_functional()) {
        fp.scalar(key + "/entropy", sys.entropy(x), 1e-10);
        sys.entropy_gradient(x, g);
        fp.state(key + "/entropy gradient", g, vars);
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
/// numbers, not how the system wires it into the graphs; the edge values of the
/// curl form's vorticity count, because they choose the nodes of its graph.
std::string signature(const Config& c)
{
    std::string key;
    const Config model = c.child_or_empty("model");
    for (const char* k : {"poisson_brackets", "metric_brackets", "hamiltonian", "entropy", "forcings", "variables"})
        if (model.has(k)) {
            const Config b = model.child(k);
            if (b.is_sequence())
                for (std::size_t i = 0; i < b.size(); ++i) {
                    if (b.at(i).child_or_empty("vorticity").has("edge")) key += b.at(i).child("vorticity").child("edge").dump();
                    key += std::string(k) + ":" + (b.at(i).has("type") ? b.at(i).child("type").dump() : b.at(i).dump());
                }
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

TEST_F(Graph, FrozenNodesAreComputedOncePerChangeAndHeldInJacobians)
{
    // y = 3 c a with c = u^2, once by hand (frozen_nodes()) and once as an expression (frozen_values()): the metric
    // brackets' pattern.
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kPlaneWave));
    const auto V = metriplectic(sim).variables().space("B");
    for (const bool expression : {false, true}) {
        SCOPED_TRACE(expression ? "frozen_values" : "frozen_nodes");
        declib::Form c = V->zeros();
        int computed = 0;
        auto epoch = std::make_shared<GraphEpoch>();
        auto u = declib::Expr::argument(V, "u"), a = declib::Expr::argument(V, "a");
        const auto nodes =
            expression ? frozen_values("scale", {declib::valuewise::multiply(u, u)},
                                       [&](const std::vector<const declib::Form*>& values) {
                                           ++computed;
                                           EXPECT_EQ(values.size(), 1U);
                                       })
                       : frozen_nodes("scale", {u}, {&c},
                                      [&](const std::vector<const declib::Form*>& in, const std::vector<declib::Form*>& out) {
                                          ++computed;
                                          VecPointwiseMult(out[0]->global_vec(), in[0]->global_vec(), in[0]->global_vec());
                                      },
                                      epoch);
        auto G = declib::ComposedOperator::create(3.0 * declib::valuewise::multiply(nodes[0], a), {u, a}, "test");
        declib::Form x = V->zeros(), v = V->zeros(), y = V->zeros();
        x.fill(2);
        v.fill(5);
        const std::vector<const declib::Form*> at{&x, &v};
        G->apply(at, y);
        EXPECT_EQ(computed, 1);
        EXPECT_DOUBLE_EQ(y.norm_max(), 60);
        // Unchanged inputs and a new argument: the same coefficients. (The input of frozen_values() is an expression,
        // which every evaluation computes again.)
        G->apply(at, y);
        v.fill(1);
        G->apply(at, y);
        if (!expression) EXPECT_EQ(computed, 1);
        EXPECT_DOUBLE_EQ(y.norm_max(), 12);
        // Exact in the argument (3 c), frozen in the coefficient (zero in approximate Jacobians, none exact).
        EXPECT_FALSE(G->has_exact_jacobian());
        declib::Form w = V->zeros(), z = V->zeros();
        w.fill(1);
        G->jacobian(at, 1, declib::Linearization::Approximate)->apply(w, z);
        EXPECT_DOUBLE_EQ(z.norm_max(), 12);
        G->jacobian(at, 0, declib::Linearization::Approximate)->apply(w, z);
        EXPECT_DOUBLE_EQ(z.norm_max(), 0);
        EXPECT_THROW((void)G->jacobian(at, 0), std::exception);
        // A new coefficient state: computed again.
        x.fill(1);
        G->apply(at, y);
        const int before = computed;
        EXPECT_GE(before, 2);
        EXPECT_DOUBLE_EQ(y.norm_max(), 3);
        if (expression) continue;
        // The epoch moved: computed again at the same state.
        epoch->next();
        G->apply(at, y);
        EXPECT_EQ(computed, before + 1);
    }
}

// ---------------------------------------------------------------- same numbers

TEST_F(Graph, BracketPartsAndGroupsAddUpOnEveryKindOfExample)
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
        // Round-off as the tendency amplifies it: its own change under a relative perturbation of the state
        // of 1e-14 (limiters, sensors and the Gibbs-Duhem inversions make that up to 1e-8 on shock problems).
        Real slack = 0;
        {
            State y = x.copy(), a = vars.make_state(), b = vars.make_state();
            perturb(y, 9, 1e-14);
            sys->rhs_terms(0.05, x, a, sys->all_terms());
            sys->rhs_terms(0.05, y, b, sys->all_terms());
            slack = component_distance(b, a);
        }
        const Real tol = std::max<Real>(1e-12, 100 * slack);
        // The bracket part at the state's own gradients is the `model` term.
        std::vector<bool> model(sys->term_names().size(), false);
        model[0] = true;
        sys->rhs_terms(0.05, x, ref, model);
        Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
        sys->energy_gradient(x, dH);
        sys->entropy_gradient(x, dS);
        sys->rhs_frozen(x, dH, sys->has_metric() ? &dS : nullptr, graph);
        EXPECT_LE(component_distance(graph, ref), tol);
        // The groups of a partitioned Poisson bracket add up to it (`model` without the metric brackets). They are the
        // bracket in the domain: what leaves and enters through open faces is the boundary term beside them.
        if (sys->brackets_partitioned()) {
            std::vector<bool> poisson = sys->expand_terms(model);
            std::fill(poisson.begin() + static_cast<std::ptrdiff_t>(model.size()), poisson.end(), false);
            sys->rhs_terms(0.05, x, ref, poisson);
            graph.fill(0);
            sys->group_tendency(0, x, graph);
            sys->group_tendency(1, x, graph);
            State faces = vars.make_state();
            EXPECT_EQ(sys->boundary_term(x, faces), !sys->open_obstacle().empty());
            graph.axpy(1, faces);
            EXPECT_LE(component_distance(graph, ref), tol);
        }
        ++checked;
    }
    EXPECT_GT(checked, 15);
    if (checked) std::printf("  %d example configurations, one of each kind\n", checked);
}

TEST_F(Graph, TendenciesKeepTheirFingerprints)
{
    // The numbers of every kind of example (tests/fingerprints.hpp): per configuration the energy, the
    // entropy and their gradients at a generic state, and the tendency of every term set.
    test::Fingerprints fp("graph-tendencies");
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
        energy_fingerprints(fp, name, *sys, x);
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
            sys->rhs_terms(0.05, x, y, terms);
            fp.state(name + "/" + key, y, vars, &b);
        }
        ++checked;
    }
    EXPECT_GT(checked, 15);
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
    generic_state(x, 1);
    randomize(v, 2);
    test::Fingerprints fp("graph-maxwell-energy");
    energy_fingerprints(fp, "periodic", sys, x);
    // The graph's value and reverse-sweep gradient keep their recorded numbers (tests/fingerprints.hpp).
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
    generic_state(xc, 5);
    energy_fingerprints(fp, "walls", cs, xc);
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
    // Every shallow water example (dry, moist with phase changes, Coriolis, topography, walls) has no
    // hand-written component left; its linearization is the graph's (approximate where it freezes a part).
    int checked = 0;
    test::Fingerprints fp("graph-shallow-water-energy");
    for (const auto& e :
         std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / "shallow-water")) {
        if (e.path().extension() != ".yaml") continue;
        SCOPED_TRACE(e.path().filename().string());
        Config c = Config::load_file(e.path().string());
        c.set("mesh.cells", c.child("mesh").get<int>("dim", 2) == 1 ? "[32]" : "[16, 16]");
        const auto sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, c, e.path().string());
        const auto& sys = metriplectic(*sim);
        ++checked;
        EXPECT_TRUE(sys.hand_written_components(sys.all_terms()).empty());
        EXPECT_EQ(sys.linearization_obstacle(), "");
        // Piecewise: the upwind switches of the energy-conserving example. Exact: the WENO3 and WENO5 presets,
        // whose domain-mean epsilon has its chain rule and whose upwind switch is smooth. Mixing ratios with
        // bounds: the same with a DecLib++ that differentiates their epsilon, approximate and sparse with one that
        // holds it fixed. The chain rule couples every cell, so those linearizations
        // are dense once assembled; the Picard ones (approximate_linearization()) stay sparse. Centred
        // values are smooth and sparse: the curl form is exact, piecewise with its WENO edge values (its moist example takes the phase changes by
        // saturation adjustment, outside the tendency), and with relaxed phase changes only their max(0, .) is
        // piecewise. The logarithmic means of the entropy ideal-gas-like have a floor for vanishing ratios, and open
        // faces switch between the values inside and outside. The fourth-order bracket has its switch and its limiter.
        std::ifstream in(e.path());
        const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        const auto has = [&](const char* s) { return text.find(s) != std::string::npos; };
        const bool curl = has("type: curl-form"), bounded = has("carrier:");
        const bool centred = curl || has("reconstruction: centered");
        const bool upwind = e.path().filename() == "double-vortex-ec.yaml";
        // The Lie-Poisson WENO presets have a smooth upwind switch by default; rain forms above a threshold, piecewise.
        const bool smooth = !curl && has("reconstruction: weno") && !bounded && !has("rain-formation");
        const auto quality = smooth || (curl && !has("weno5") && !has("ideal-gas-like") && !has("boundaries: {") && !has("fourth-order-regularization")) ? LinearizationQuality::Exact
                                     : LinearizationQuality::Piecewise;
        if (bounded && sys.linearization_quality() == LinearizationQuality::Approximate) {
            EXPECT_FALSE(sys.dense_linearization());
        } else {
            EXPECT_EQ(sys.linearization_quality(), quality);
            EXPECT_EQ(sys.dense_linearization(), !upwind && !centred);
        }
        // The energy graph's value and gradient keep their recorded numbers at the initial state.
        ASSERT_TRUE(sys.energy_functional());
        const State& x = sim->state();
        energy_fingerprints(fp, e.path().filename().string(), sys, x);
    }
    EXPECT_GE(checked, 37);
}

TEST_F(Graph, EulerEnergyIsAGraphForEveryEquationOfState)
{
    // The compressible Euler energy of every example (every equation of state, 1D to 3D) is an expression
    // graph whose value and gradient (mu - |u|^2 / 2, T and u) keep their recorded numbers (recorded when they
    // were the hand-written ones to round-off), and whose gradient passes the Taylor test.
    std::set<std::string> types;
    int checked = 0;
    test::Fingerprints fp("graph-euler-energy");
    for (const auto& e :
         std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / "compressible-euler")) {
        if (e.path().extension() != ".yaml") continue;
        SCOPED_TRACE(e.path().filename().string());
        Config c = Config::load_file(e.path().string());
        const int dim = c.child("mesh").get<int>("dim", 1);
        c.set("mesh.cells", dim == 1 ? "[32]" : dim == 2 ? "[16, 16]" : "[8, 8, 8]");
        const auto sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, c, e.path().string());
        const auto* sys = dynamic_cast<const MetriplecticSystem*>(&sim->system());
        if (!sys) continue;
        const auto* H = dynamic_cast<const CompressibleEulerHamiltonian*>(&sys->hamiltonian());
        if (!H) continue;
        ASSERT_TRUE(sys->energy_functional());
        types.insert(H->eos().type());
        ++checked;
        State x = sim->state().copy();
        perturb_generic(x, 3);
        energy_fingerprints(fp, e.path().filename().string(), *sys, x);
        // A relative direction: x times generic factors of order one.
        State v = x.copy();
        perturb_generic(v, 5, 1.0);
        v.axpy(-1, x);
        const auto r = sys->energy_functional()->check_gradient(x, v, 1e-3, 3);
        EXPECT_NEAR(r[1] / r[2], 4.0, 0.2);
    }
    EXPECT_EQ(types.size(), EquationOfState::types().size());
    EXPECT_GE(checked, 82);
}

TEST_F(Graph, EulerLinearizationsAreExactUpToTheFrozenViscosity)
{
    // Every compressible Euler example: without a metric bracket the linearization is exact (piecewise with
    // the upwind or WENO sides of the transport). viscous-regularization differentiates the viscosities that are formulas of
    // a few cells (wavespeed without a limiter or with jameson or second-difference) and freezes the others, so the
    // linearization is approximate; with the viscosity made constant (no limiter) it is piecewise again. The
    // whole-flux limiters (Guermond-Popov target, convex limiter), the entropy-dissipation coefficients and
    // the expanding Gibbs-Duhem faces stay frozen and are left out of the second check.
    int checked = 0, constant = 0;
    for (const auto& e :
         std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / "compressible-euler")) {
        if (e.path().extension() != ".yaml") continue;
        SCOPED_TRACE(e.path().filename().string());
        std::ifstream in(e.path());
        std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        auto build = [&](const std::string& yaml) {
            Config c = Config::load_string(yaml);
            const int dim = c.child("mesh").get<int>("dim", 1);
            c.set("mesh.cells", dim == 1 ? "[32]" : dim == 2 ? "[16, 16]" : "[8, 8, 8]");
            return std::make_unique<Simulation>(PETSC_COMM_WORLD, c, e.path().string());
        };
        const auto sim = build(text);
        const auto* sys = dynamic_cast<const MetriplecticSystem*>(&sim->system());
        if (!sys) continue;
        ++checked;
        const bool metric = text.find("metric_brackets:") != std::string::npos;
        const auto q = sys->linearization_quality();
        if (!metric) {
            EXPECT_NE(q, LinearizationQuality::Approximate);
            continue;
        }
        if (text.find("viscous-regularization") == std::string::npos && text.find("entropy-dissipation") == std::string::npos) {
            EXPECT_EQ(q, LinearizationQuality::Piecewise); // fourth-order-regularization alone freezes nothing
            continue;
        }
        const bool frozen_by_design = text.find("target:") != std::string::npos ||
                                      text.find("convex_limiter:") != std::string::npos ||
                                      text.find("entropy-dissipation") != std::string::npos ||
                                      text.find("expanding_faces:") != std::string::npos;
        const auto has = [&text](const char* pattern) { return std::regex_search(text, std::regex(pattern)); };
        const bool frozen = frozen_by_design || has(R"(coefficient: \{type: entropy-viscosity)") ||
                            has(R"(limiter: (minbee|van-leer|van-albada|compression))");
        EXPECT_EQ(q, frozen ? LinearizationQuality::Approximate : LinearizationQuality::Piecewise);
        if (frozen_by_design) continue;
        const std::regex coefficient(R"(coefficient: \{type: (entropy-viscosity|wavespeed)[^}]*\})");
        ASSERT_TRUE(std::regex_search(text, coefficient));
        text = std::regex_replace(text, coefficient, "coefficient: {type: constant, value: 0.001}");
        const auto fixed = build(text);
        ++constant;
        EXPECT_EQ(metriplectic(*fixed).linearization_quality(), LinearizationQuality::Piecewise);
    }
    EXPECT_GE(checked, 82);
    EXPECT_GE(constant, 69);
}

TEST_F(Graph, DissipativeElectrodynamicsGraphsKeepTheirNumbers)
{
    test::Fingerprints fp("graph-dissipative-em");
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
                generic_state(noise, 11);
                noise.scale(0.5);
                noise[vars.index("s")].scale(1.0 / 512); // s integrates over the 8^3 dual cells: T in [0.6, 1.1]
                x.axpy(1, noise);
            }
            // Energy, internal energy and gradients.
            const std::string key = std::string(ottinger ? "ottinger" : "hat") + (periodic ? " periodic" : " walls");
            energy_fingerprints(fp, key, sys, x);
            State v = vars.make_state();
            randomize(v, 12);
            const auto r = sys.energy_functional()->check_gradient(x, v, 1e-2, 3);
            EXPECT_GT(r[0] / r[1], 3.5);
            // Each term and all together, at a time where the current is on.
            State graph = vars.make_state();
            std::vector<std::vector<bool>> sets{sys.all_terms(), {true, false}, {false, true}};
            for (const auto& terms : sets) {
                sys.rhs_terms(0.3, x, graph, terms);
                std::string name = key;
                for (std::size_t k = 0; k < terms.size(); ++k)
                    if (terms[k]) name += " " + sys.term_names()[k];
                fp.state(name, graph, vars);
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
    // Times rhs() through the graphs; the time per call is printed (the pull requests record them, and
    // G3 to G6 the ratios to the hand-written sequence, which is gone).
    for (const char* name : {"maxwell/plane-wave.yaml", "maxwell/cavity.yaml", "shallow-water/double-vortex.yaml",
                             "compressible-euler/isentropic-vortex.yaml", "maxwell/dissipative-plane-wave.yaml",
                             "compressible-euler/lax-liu-1.yaml", "compressible-euler/riemann-sod-entropy-dissipation.yaml"}) {
        const auto path = std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / name;
        if (!std::filesystem::exists(path)) continue;
        Simulation sim(PETSC_COMM_WORLD, Config::load_file(path.string()), path.string());
        const auto& sys = metriplectic(sim);
        State y = sys.variables().make_state();
        sys.rhs(0, sim.state(), y);
        const auto t0 = std::chrono::steady_clock::now();
        for (int k = 0; k < 10; ++k) sys.rhs(0, sim.state(), y);
        const double g = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("  rhs %-55s %.4f s\n", name, g / 10);
    }
}
