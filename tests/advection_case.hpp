// Helpers of the prescribed-advection tests: one run written as YAML, its L2 error and the rate between two grids.
#pragma once

#include <gtest/gtest.h>

#include <cmath>
#include <iomanip>
#include <memory>
#include <sstream>
#include <string>
#include <tuple>

#include <petscsys.h>

#include "gemina/core/config.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/simulation.hpp"

namespace gemina::advection_test {

/// @p v with every digit, so that a final time lands on a period.
inline std::string exact(Real v)
{
    std::ostringstream s;
    s << std::setprecision(17) << v;
    return s.str();
}

/// One advection run, written as YAML.
struct Case {
    int dim = 1;
    int cells = 32;
    int degree = 0;
    std::string orientation = "straight";
    std::string bundle;            // empty: scalar
    std::string mapping = "twisted-on-primal";
    std::string velocity;          // empty: uniform (1, 0.5, 0.5)
    std::string representation = "flux";
    std::string reconstruction = "upwind"; // empty: the default of the model
    std::string transport_extra;   // more transport keys, ", key: value"
    std::string profile = "{shape: sine}";
    std::string boundaries;        // empty: periodic; else the mesh.boundaries block (every axis bounded)
    std::string velocity_extra;    // more keys of the default velocity block, ", key: value"
    std::string mesh_extra;        // more mesh keys, ", key: value"
    std::string ic_extra;          // more initial-conditions params, ", name: block"
    std::string method = "ssprk3";
    Real cfl = 0.4;
    Real final_time = 0.25;

    [[nodiscard]] std::string describe() const
    {
        return std::to_string(dim) + "D " + std::to_string(degree) + "-form " + orientation + " " +
               (bundle.empty() ? "" : bundle + " ") + representation + " " + reconstruction + " " + mapping;
    }

    [[nodiscard]] Config config(int n) const
    {
        std::string cells_list, lengths;
        for (int a = 0; a < dim; ++a) {
            cells_list += (a ? ", " : "") + std::to_string(n);
            lengths += a ? ", 1.0" : "1.0";
        }
        std::string vel = velocity;
        if (vel.empty()) {
            vel = "{type: uniform, value: [1.0";
            for (int a = 1; a < dim; ++a) vel += ", 0.5";
            vel += "]" + velocity_extra + "}";
        }
        const std::string yaml = "mesh: {dim: " + std::to_string(dim) + ", cells: [" + cells_list + "], lengths: [" +
                                 lengths + "], periodic: " + (boundaries.empty() ? "true" : "false, boundaries: " + boundaries) +
                                 ", grid_mapping: " + mapping + mesh_extra +
                                 "}\n"
                                 "model:\n"
                                 "  type: prescribed-advection\n"
                                 "  velocity: " + vel + "\n"
                                 "  transport: {" + (reconstruction.empty() ? "stencil: pencil" : "reconstruction: " + reconstruction) +
                                 transport_extra +
                                 "}\n"
                                 "  variables:\n"
                                 "    tracers: [{name: q, degree: " + std::to_string(degree) +
                                 ", orientation: " + orientation + (bundle.empty() ? "" : ", " + bundle) +
                                 "}]\n"
                                 "initial-conditions: {name: form-fields, params: {q: " + profile + ic_extra +
                                 "}}\n"
                                 "timestepping: {method: " + method + ", cfl: " + exact(cfl) +
                                 ", final_time: " + exact(final_time) + "}\n";
        Config c = Config::load_string(yaml);
        c.set("model.velocity.representation", representation);
        return c;
    }
};

inline const StatsRow& run(const Case& c, int n, std::unique_ptr<Simulation>& sim)
{
    sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, c.config(n));
    sim->run();
    return sim->history().back();
}

inline Real l2_error(const Case& c, int n)
{
    std::unique_ptr<Simulation> sim;
    const StatsRow& last = run(c, n, sim);
    EXPECT_TRUE(last.contains("error_l2_q")) << c.describe();
    return last.contains("error_l2_q") ? last.get("error_l2_q") : 1.0;
}

inline Real rate(const Case& c)
{
    const Real e1 = l2_error(c, c.cells), e2 = l2_error(c, 2 * c.cells);
    const Real r = std::log2(e1 / e2);
    PetscPrintf(PETSC_COMM_WORLD, "  rate %-70s %.2f\n", c.describe().c_str(), r);
    return r;
}

class Advection : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};


} // namespace gemina::advection_test
