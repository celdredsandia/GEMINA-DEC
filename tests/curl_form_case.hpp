/**
 * @file curl_form_case.hpp
 * @brief Configurations and small helpers of the curl-form tests.
 */
#pragma once

#include <cmath>
#include <string>
#include <vector>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/config.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

namespace gemina::test {

inline const char* const kUnitBox = R"(
mesh: {dim: 2, cells: [16, 12], lengths: [1.0, 1.5], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: curl-form, coriolis: 5.0}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: density-wave}
timestepping: {method: ssprk3, cfl: 0.4, num_steps: 2}
)";

inline const char* const kDoubleVortex = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [5.0e6, 5.0e6], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: curl-form, coriolis: 6.147e-5}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: double-vortex, params: {f: 6.147e-5}}
timestepping: {method: ssprk3, cfl: 0.4, num_steps: 5}
)";

inline const std::vector<std::string> kMappings{"twisted-on-primal", "straight-on-primal"};
inline const std::vector<std::string>& kWallMappings = kMappings;
inline const std::vector<std::string> kBuoyancy{"ratio-of-means", "mean-of-ratios"};

inline const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

inline Config config(const char* text, const std::string& mapping, const std::string& buoyancy = "ratio-of-means")
{
    Config c = Config::load_string(text);
    c.set("mesh.grid_mapping", mapping);
    const auto f = c.child("model").child("poisson_brackets").at(0).get<std::string>("coriolis");
    c.set("model.poisson_brackets", "[{type: curl-form, coriolis: " + f + ", transport: {buoyancy: " + buoyancy + "}}]");
    return c;
}

/// The moist Hamiltonian and a tracer: four passive densities.
inline void add_passive_densities(Config& c)
{
    c.set("model.hamiltonian.type", "moist-thermal-shallow-water");
    c.set("model.variables", "{tracers: [{name: q}]}");
    c.set("initial-conditions", "{name: density-wave, params: {tracers: {Qv: {shape: constant, value: 1}, Qc: {shape: constant, "
                                "value: 0}, Qr: {shape: constant, value: 0}, q: {shape: gaussian}}}}");
}

inline void randomize(declib::MultiForm& f, unsigned seed)
{
    PetscRandom r;
    PetscRandomCreate(PETSC_COMM_WORLD, &r);
    PetscRandomSetSeed(r, seed);
    PetscRandomSeed(r);
    PetscRandomSetInterval(r, -1.0, 1.0);
    VecSetRandom(f.global_vec(), r);
    PetscRandomDestroy(&r);
}

/// Random velocities in [-1, 1] and densities in [1, 3] per cell.
inline State random_state(const MetriplecticSystem& sys, unsigned seed)
{
    const auto& vars = sys.variables();
    State x = vars.make_state();
    randomize(x, seed);
    for (std::size_t i = 0; i < vars.size(); ++i)
        if (vars[i].name != "v") VecShift(x[i].global_vec(), 2.0);
    return x;
}

inline Real total(const declib::Form& f)
{
    PetscScalar s;
    VecSum(f.global_vec(), &s);
    return PetscRealPart(s);
}

inline Real vmax(const declib::Form& f)
{
    PetscReal v;
    VecNorm(f.global_vec(), NORM_INFINITY, &v);
    return v;
}

inline Real l1(const declib::Form& f)
{
    PetscReal v;
    VecNorm(f.global_vec(), NORM_1, &v);
    return v;
}

/// max |a - b| for forms whose values are laid out alike.
inline Real difference(const declib::Form& a, const declib::Form& b)
{
    declib::Form d = a.copy();
    VecAXPY(d.global_vec(), -1.0, b.global_vec());
    return vmax(d);
}

inline StatsRow bracket_statistics(const MetriplecticSystem& sys, const State& x)
{
    StatsRow row;
    sys.poisson_brackets().at(0)->statistics(x, row);
    return row;
}

} // namespace gemina::test
