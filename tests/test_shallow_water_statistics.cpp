// The statistics that both forms of shallow water report: total momentum, circulation, potential vorticity, buoyancy
// variance, the smallest kinetic energy, and the share of the variance at the scale of the grid.
#include <gtest/gtest.h>

#include <cmath>
#include <functional>
#include <map>
#include <numbers>
#include <string>
#include <vector>

#include "curl_form_case.hpp"
#include "gemina/system/components.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

constexpr Real pi = std::numbers::pi;

class ShallowWaterStatistics : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

using Point = std::span<const Real>;
using Scalars = std::function<Real(Point)>;
using Vectors = std::function<void(Point, std::span<Scalar>)>;

/// The statistics of a flow given by its fields, in the form @p type on the mesh @p mesh.
StatsRow measured(const std::string& type, const std::string& mesh, const Scalars& h, const Scalars& s, const Vectors& u)
{
    Config c = Config::load_string(kUnitBox);
    c.set("mesh", mesh);
    c.set("model.poisson_brackets", "[{type: " + type + ", coriolis: 5.0}]");
    c.set("initial-conditions", "{name: shallow-water-gaussian}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = dynamic_cast<const MetriplecticSystem&>(sim.system());
    const auto& vars = sys.variables();
    State x = sim.state().copy();
    x[vars.index("h")] = vars.space("h")->from_function([&](auto p, auto v) { v[0] = h(p); });
    x[vars.index("S")] = vars.space("S")->from_function([&](auto p, auto v) { v[0] = h(p) * s(p); });
    if (vars.contains("v")) x[vars.index("v")] = vars.space("v")->from_function([&](auto p, auto v) { u(p, v); }, declib::FieldKind::OneForm);
    else
        x[vars.index("m")] = vars.space("m")->from_function([&](auto p, auto v) {
            u(p, v);
            for (auto& a : v) a *= h(p);
        });
    StatsRow row;
    sys.statistics(0, x, row);
    return row;
}

std::string box(int n, const std::string& more = "periodic: true, grid_mapping: twisted-on-primal")
{
    return "{dim: 2, cells: [" + std::to_string(n) + ", " + std::to_string(n) + "], " + more + "}";
}

const Scalars kDepth = [](Point p) { return 2 + std::sin(2 * pi * p[0]) * std::cos(2 * pi * p[1]); };
const Scalars kWarmth = [](Point p) { return 10 + std::cos(2 * pi * p[0]); };
const Vectors kSwirl = [](Point p, std::span<Scalar> u) {
    u[0] = 1 + std::sin(2 * pi * p[1]);
    u[1] = std::cos(2 * pi * (p[0] - p[1]));
};

} // namespace

TEST_F(ShallowWaterStatistics, AUniformVelocityHasItsMomentumExactly)
{
    const Vectors uniform = [](Point, std::span<Scalar> u) { u[0] = 3, u[1] = -2; };
    for (const char* type : {"lie-poisson", "curl-form"})
        for (const char* mapping : {"twisted-on-primal", "straight-on-primal"})
            for (const char* geometry : {"", "geometry: {type: stretched, amplitude: 0.1}, "}) {
                if (std::string(type) == "lie-poisson" && *geometry) continue; // its cells' m is exact by definition
                const auto row = measured(type, box(12, std::string(geometry) + "periodic: true, grid_mapping: " + mapping), kDepth, kWarmth, uniform);
                const Real mass = row.get("mass_h");
                // On a stretched mesh the depth at an edge is a mean of two cells of different widths.
                const Real tol = *geometry ? 1e-2 : 1e-13;
                EXPECT_NEAR(row.get("momentum_x"), 3 * mass, tol * mass) << type << " " << mapping << " " << geometry;
                EXPECT_NEAR(row.get("momentum_y"), -2 * mass, tol * mass) << type << " " << mapping << " " << geometry;
                EXPECT_LT(row.get("noise_vorticity"), 1.1);
            }
}

TEST_F(ShallowWaterStatistics, BothFormsAgreeToSecondOrder)
{
    const std::vector<const char*> names{"momentum_x", "momentum_y", "potential_enstrophy", "buoyancy_variance", "min_potential_vorticity",
                                         "max_potential_vorticity", "kinetic_energy", "noise_h", "noise_buoyancy"};
    std::map<std::string, std::vector<Real>> gap;
    for (const int n : {16, 32}) {
        const auto a = measured("lie-poisson", box(n), kDepth, kWarmth, kSwirl), b = measured("curl-form", box(n), kDepth, kWarmth, kSwirl);
        // The curl of a periodic flow has the sum 0 in both, on top of f times the area.
        EXPECT_NEAR(a.get("total_vorticity"), 5, 1e-12);
        EXPECT_NEAR(b.get("total_vorticity"), 5, 1e-12);
        EXPECT_GT(b.get("min_specific_kinetic_energy"), 0);
        for (const char* k : names) gap[k].push_back(std::abs(a.get(k) - b.get(k)) / (1 + std::abs(b.get(k))));
    }
    for (const auto& [name, e] : gap) EXPECT_TRUE(e[1] < 1e-11 || e[0] / e[1] > 3) << name << " " << e[0] << " " << e[1];
}

TEST_F(ShallowWaterStatistics, NoiseIsTheShareThatShapirosFilterRemoves)
{
    const int n = 24;
    const Vectors rest = [](Point, std::span<Scalar> u) { u[0] = u[1] = 0; };
    const Scalars one = [](Point) { return 1; };
    for (const char* type : {"lie-poisson", "curl-form"}) {
        for (const int waves : {2, 6, 8, 12}) {
            const auto wave = [&](Point p) { return 2 + std::cos(2 * pi * waves * (p[0] - 0.5 / n)); }; // a crest in the first cell
            const auto row = measured(type, box(n), wave, one, rest);
            EXPECT_NEAR(row.get("noise_h"), std::pow(std::sin(pi * waves / n), 8), 1e-10) << type << " " << waves;
            EXPECT_EQ(row.get("noise_buoyancy"), 0) << type;
            EXPECT_EQ(row.get("noise_vorticity"), 0) << type;
        }
        // Waves of two cells along both axes are removed once, not twice.
        const auto both = [&](Point p) { return 2 + std::cos(pi * n * p[0]) * std::cos(pi * n * p[1]); };
        const auto row = measured(type, "{dim: 2, cells: [24, 24], origin: [0.0208333333333333, 0.0208333333333333], periodic: true, grid_mapping: twisted-on-primal}",
                                  both, one, rest);
        EXPECT_NEAR(row.get("noise_h"), 1, 1e-10) << type;
        // A slope that ends at walls has no noise.
        const auto slope = measured(type, box(n, "periodic: false, grid_mapping: twisted-on-primal"),
                                    [](Point p) { return 2 + p[0] - 0.5 * p[1]; }, one, rest);
        EXPECT_LT(slope.get("noise_h"), 1e-20) << type;
    }
}

TEST_F(ShallowWaterStatistics, PotentialVorticityOfARotatingLake)
{
    // At rest with uniform depth q = f / h everywhere, up to the walls, in both forms.
    const Vectors rest = [](Point, std::span<Scalar> u) { u[0] = u[1] = 0; };
    for (const char* type : {"lie-poisson", "curl-form"})
        for (const char* periodic : {"true", "[true, false]", "false"}) {
            const auto row = measured(type, box(12, std::string("periodic: ") + periodic + ", grid_mapping: twisted-on-primal"),
                                      [](Point) { return 2; }, [](Point) { return 10; }, rest);
            EXPECT_NEAR(row.get("min_potential_vorticity"), 2.5, 1e-13) << type << periodic;
            EXPECT_NEAR(row.get("max_potential_vorticity"), 2.5, 1e-13) << type << periodic;
            EXPECT_NEAR(row.get("total_vorticity"), 5, 1e-12) << type << periodic;
            EXPECT_NEAR(row.get("potential_enstrophy"), 0.5 * 2.5 * 2.5 * 2, 1e-12) << type << periodic;
            EXPECT_NEAR(row.get("buoyancy_variance"), 200, 1e-10) << type << periodic;
        }
}
