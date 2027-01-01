// The measures of prescribed-advection on every mesh and degree: error norms on mapped grids and away from the
// walls, closedness, the mass balance of open boxes, and initial forms from potentials.
// CTest runs this file on 1, 2 and 4 ranks.
#include "advection_case.hpp"

#include "gemina/discrete/form_measures.hpp"

using namespace gemina;
using namespace gemina::advection_test;

namespace {

/// Every face an inflow face with zero data.
const char* const zero_inflow =
    "{default: {type: inflow, state: {name: form-fields, params: {q: {shape: constant, value: 0}}}}}";

std::unique_ptr<Simulation> simulate(const Config& c)
{
    auto sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, c);
    sim->run();
    return sim;
}

/// A Gaussian (@p extra: more keys of its field) turning with a full annulus, whose circles are slip walls.
Config annulus(int degree, const std::string& orientation, const std::string& representation, int n,
               const std::string& field)
{
    return Config::load_string(
        "mesh: {dim: 2, cells: [" + std::to_string(n) + ", " + std::to_string(4 * n) +
        "], lengths: [1.0, 1.0], periodic: [false, true], geometry: {type: annulus, radii: [0.5, 1.5], angles: [0, 360]}}\n"
        "model:\n"
        "  type: prescribed-advection\n"
        "  velocity: {type: solid-body, angular_velocity: 1.0, representation: " + representation + "}\n"
        "  transport: {reconstruction: centered}\n"
        "  variables: {tracers: [{name: q, degree: " + std::to_string(degree) + ", orientation: " + orientation + "}]}\n"
        "initial-conditions: {name: form-fields, params: {q: " + field + "}}\n"
        "timestepping: {method: ssprk3, cfl: 0.4, final_time: 0.4}\noutput: {wall_layer: 0.1}\n");
}

class AdvectionMeasures : public Advection {};

} // namespace

TEST_F(AdvectionMeasures, ErrorsConvergeOnAnAnnulus)
{
    for (int k : {0, 1, 2})
        for (const char* o : {"straight", "twisted"}) {
            Real e[2][3];
            for (int i : {0, 1}) {
                const auto sim = simulate(annulus(k, o, "flux", 16 << i, "{shape: gaussian, center: [1.0, 0.0], width: 0.25}"));
                const StatsRow& last = sim->history().back();
                // Straight 1-forms are hosted on the dual complex, whose cut cells at the two circles do not converge.
                const std::string in = k == 1 && std::string(o) == "straight" ? "interior_" : "";
                e[i][0] = last.get("error_l1_" + in + "q"), e[i][1] = last.get("error_l2_" + in + "q");
                e[i][2] = last.get("error_linf_" + in + "q");
            }
            PetscPrintf(PETSC_COMM_WORLD, "  annulus %d-form %-8s rates %.2f %.2f %.2f\n", k, o, std::log2(e[0][0] / e[1][0]),
                        std::log2(e[0][1] / e[1][1]), std::log2(e[0][2] / e[1][2]));
            for (int m : {0, 1, 2}) EXPECT_GT(std::log2(e[0][m] / e[1][m]), 1.6) << k << " " << o << " " << m;
        }
}

TEST_F(AdvectionMeasures, FlatMapGivesTheNumbersOfTheBox)
{
    // A grid line moved by nothing is a box whose measures come from the map (as do the integrals of the
    // initial form, with a quadrature of its own).
    for (int k : {0, 1, 2}) {
        Case c;
        c.dim = 2;
        c.degree = k;
        c.reconstruction = "weno3";
        c.profile = "{shape: gaussian, width: 0.15}";
        const auto box = simulate(c.config(16));
        c.mesh_extra = ", geometry: {type: perturbed-line, amplitude: 0.0}";
        const auto map = simulate(c.config(16));
        const StatsRow &a = box->history().back(), &b = map->history().back();
        for (const char* name : {"error_l1_q", "error_l2_q", "error_linf_q", "energy_q", "l1_q", "linf_q"})
            EXPECT_NEAR(b.get(name), a.get(name), (k == 0 ? 1e-10 : 1e-6) * a.get(name)) << k << " " << name;
        if (k == 0) {
            EXPECT_NEAR(b.get("undershoot_q"), a.get("undershoot_q"), 1e-12);
        }
    }
}

TEST_F(AdvectionMeasures, InteriorLeavesOutTheLayerAtTheWalls)
{
    const auto ctx = DecContext::create(
        PETSC_COMM_WORLD, Config::load_string("{dim: 2, cells: [10, 6], lengths: [1.0, 1.0], periodic: [false, true]}"));
    for (int k : {0, 1, 2}) {
        const auto space = ctx->space(declib::FormType{k, declib::Orientation::Straight, declib::Bundle::scalar()});
        PetscScalar kept = 0;
        VecSum(interior_mask(space, *ctx, 0.2).global_vec(), &kept);
        // Six of ten cells along x, all six along y, and two families of edges.
        EXPECT_EQ(PetscRealPart(kept), k == 1 ? 72 : 36) << k;
    }

    Case c;
    c.degree = 0;
    c.boundaries = "{default: {type: inflow, moving: true}}";
    c.reconstruction = "upwind";
    Config config = c.config(32);
    config.set("output.wall_layer", "0.25");
    const auto sim = simulate(config);
    const StatsRow& last = sim->history().back();
    for (const char* norm : {"l1", "l2", "linf"}) {
        const Real all = last.get(std::string("error_") + norm + "_q"), in = last.get(std::string("error_") + norm + "_interior_q");
        EXPECT_GT(in, 0) << norm;
        EXPECT_LE(in, all) << norm;
    }
    Case p;
    Config periodic = p.config(32);
    periodic.set("output.wall_layer", "0.25");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, periodic), ConfigError); // no walls
    config.set("output.wall_layer", "0.5");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, config), ConfigError); // nothing left
}

TEST_F(AdvectionMeasures, NormsOfEachFiberComponent)
{
    // Constant components: the norms over a box of volume 2 are known, also where the values are integrals over
    // cells, and signs matter for the extremes only.
    const std::array<Real, 3> value{-2.0, 0.5, 3.0};
    for (const std::string geometry : {"", ", geometry: {type: rough, amplitude: 0.1}"}) {
        const auto ctx = DecContext::create(
            PETSC_COMM_WORLD, Config::load_string("{dim: 2, cells: [10, 6], lengths: [2.0, 1.0], periodic: true" + geometry + "}"));
        for (int k : {0, 2})
            for (const int r : {1, 3}) {
                const auto space = ctx->space(declib::FormType{k, declib::Orientation::Straight,
                                                               r == 1 ? declib::Bundle::scalar() : declib::Bundle::trivial(r)});
                const FormMeasures m(space);
                ASSERT_EQ(m.rank(), r);
                const declib::Form f = space->from_function([&](std::span<const Real>, std::span<Scalar> v) {
                    for (int c = 0; c < r; ++c) v[c] = value[c];
                });
                const auto l1 = m.fiber_l1(f), l2 = m.fiber_l2(f), linf = m.fiber_linf(f);
                const auto density = m.density(f);
                const auto low = m.component_min(density), high = m.component_max(density);
                Real sum = 0, squares = 0;
                for (int c = 0; c < r; ++c) {
                    const std::string at = geometry + " " + std::to_string(k) + " " + std::to_string(c);
                    const Real a = std::abs(value[c]);
                    // The dual cells of moved vertices are not half as large as the cells, but add up.
                    if (k == 0 || geometry.empty()) {
                        EXPECT_NEAR(l1[c], 2 * a, 1e-12) << at;
                        EXPECT_NEAR(l2[c], std::sqrt(2.0) * a, 1e-12) << at;
                    }
                    EXPECT_NEAR(linf[c], a, 1e-12) << at;
                    EXPECT_NEAR(low[c], value[c], 1e-12) << at;
                    EXPECT_NEAR(high[c], value[c], 1e-12) << at;
                    sum += l1[c];
                    squares += l2[c] * l2[c];
                }
                EXPECT_NEAR(m.l1(f), sum, 1e-12);
                EXPECT_NEAR(m.l2(f), std::sqrt(squares), 1e-12);
                EXPECT_NEAR(m.linf(f), *std::max_element(linf.begin(), linf.end()), 1e-12);
            }
    }
}

TEST_F(AdvectionMeasures, MassChangesByTheFlowThroughTheBoundary)
{
    Case c;
    c.dim = 2;
    c.degree = 2;
    c.boundaries = zero_inflow;
    c.method = "euler";
    c.cfl = 0.2;
    for (const auto& [o, grid] : {std::tuple{"straight", ""}, {"twisted", ""}, {"twisted", ", geometry: {type: wavy, amplitude: 0.05}"},
                                  {"straight", ", geometry: {type: annulus, radii: [0.5, 1.5], center: [0, 0], angles: [0, 90]}"}}) {
        c.orientation = o;
        c.mesh_extra = grid;
        const auto sim = simulate(c.config(16));
        const auto& h = sim->history();
        ASSERT_GT(h.size(), 3u);
        Real largest = 0;
        for (std::size_t s = 1; s < h.size(); ++s) {
            const Real dt = h[s].get("time") - h[s - 1].get("time");
            EXPECT_NEAR(h[s].get("mass_q") - h[s - 1].get("mass_q"), dt * h[s - 1].get("mass_rate_q"), 1e-13) << o;
            largest = std::max(largest, std::abs(h[s - 1].get("mass_rate_q")));
        }
        EXPECT_GT(largest, 1e-3) << o; // something leaves
    }
}

TEST_F(AdvectionMeasures, ConstantDensitiesStayConstantInDivergenceFreeFlows)
{
    // The flux of a divergence-free velocity is d of its stream function on every grid, so it has no divergence but round-off.
    Case c;
    c.dim = 2;
    c.degree = 2;
    c.orientation = "twisted";
    c.velocity = "{type: vortex}";
    c.profile = "{shape: constant, value: 1}";
    c.reconstruction = "weno5";
    c.transport_extra = ", geometric_carrier: true";
    c.final_time = 0.1;
    for (const char* grid : {"{type: wavy, amplitude: 0.05}", "{type: rough, amplitude: 0.25}"})
        for (const char* mapping : {"twisted-on-primal", "straight-on-primal"})
            for (const char* walls : {"", "{default: slip-wall}"}) {
                c.mesh_extra = std::string(", stencil_width: 5, geometry: ") + grid;
                c.mapping = mapping;
                c.boundaries = walls;
                const auto sim = simulate(c.config(24));
                EXPECT_LT(sim->history().back().get("error_linf_q"), 1e-8) << grid << " " << mapping << " " << walls;
            }
}

TEST_F(AdvectionMeasures, PotentialsGiveTheExteriorDerivative)
{
    // d of sin(2 pi x) is 2 pi cos(2 pi x) dx.
    for (const char* mapping : {"twisted-on-primal", "straight-on-primal"})
        for (const char* walls : {"", zero_inflow}) {
            Case c;
            c.dim = 2;
            c.degree = 1;
            c.mapping = mapping;
            c.boundaries = walls;
            c.final_time = 0;
            c.profile = "{potential: {shape: sine, wavenumbers: [1, 0]}}";
            Simulation a(PETSC_COMM_WORLD, c.config(32));
            c.profile = "{shape: sine, wavenumbers: [1, 0], amplitude: " + exact(2 * M_PI) + ", phase: " + exact(M_PI / 2) +
                        ", components: [1, 0]}";
            Simulation b(PETSC_COMM_WORLD, c.config(32));
            declib::Form diff = a.state()[0].copy();
            VecAXPY(diff.global_vec(), -1, b.state()[0].global_vec()); // the forms of two runs
            EXPECT_LT(FormMeasures(diff.space_ptr()).linf(diff), 1e-7) << mapping << " " << walls;
        }
}

TEST_F(AdvectionMeasures, ClosedFormsStayClosedAndConverge)
{
    // L_X d = d L_X holds for the scheme too, so a closed form stays closed to round-off.
    Case c;
    c.dim = 2;
    c.cells = 32;
    c.degree = 1;
    c.reconstruction = "centered";
    c.velocity = "{type: solid-body}";
    c.profile = "{potential: {shape: gaussian, center: [0.5, 0.65], width: 0.12}}";
    for (const char* o : {"straight", "twisted"}) {
        c.orientation = o;
        EXPECT_GT(rate(c), 1.7) << o;
        const auto sim = simulate(c.config(16));
        for (const auto& row : sim->history()) EXPECT_LT(row.get("linf_d_q"), 1e-10 * row.get("linf_q") * 16) << o;
    }
    const auto sim = simulate(
        annulus(1, "twisted", "flux", 16, "{potential: {shape: gaussian, center: [1.0, 0.0], width: 0.25}}"));
    EXPECT_LT(sim->history().back().get("linf_d_q"), 1e-9);
    EXPECT_LT(sim->history().back().get("error_l2_q"), 0.5 * sim->history().front().get("linf_q"));
}

TEST_F(AdvectionMeasures, PotentialsAreRefusedWhereTheyGiveNothing)
{
    Case c;
    c.profile = "{potential: {shape: gaussian}}";
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c.config(16)), ConfigError); // a 0-form
    c.degree = 1;
    c.boundaries = "{default: {type: inflow, moving: true}}";
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c.config(16)), ConfigError); // inflow data need values
    c.boundaries = zero_inflow;
    EXPECT_NO_THROW(Simulation(PETSC_COMM_WORLD, c.config(16)));
    c.profile = "{potential: {shape: gaussian}, width: 0.1}";
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c.config(16)), ConfigError);
}
