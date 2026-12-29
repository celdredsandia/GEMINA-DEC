// The run kinds steady and eigen (SteadyRun, EigenRun, make_run), the boundary types essential and natural, and the
// first hodge-laplacian model (0-forms): Poisson convergence, box spectra, the heat flow of a discrete mode.
// CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <numbers>
#include <string>

#include <declib/solvers/eigen_solver.hpp>
#include <petscvec.h>

#include "gemina/core/config.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/models/hodge_laplacian.hpp"
#include "gemina/system/eigen_run.hpp"
#include "gemina/system/run.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/system/steady_run.hpp"

using namespace gemina;

namespace {

// A hodge-laplacian configuration: @p dim axes of @p cells cells, @p boundaries a mesh.boundaries map (or "null"
// for a periodic box), @p run the run block ("steady: {}", "eigen: {count: 6}", ...).
std::string poisson(int dim, int cells, const std::string& boundaries, const std::string& run,
                    const std::string& params = "{}", const std::string& mapping = "straight-on-primal",
                    const std::string& source = "manufactured")
{
    std::string c = "[" + std::to_string(cells);
    for (int a = 1; a < dim; ++a) c += ", " + std::to_string(cells);
    c += "]";
    const bool periodic = boundaries == "null";
    return "mesh: {dim: " + std::to_string(dim) + ", cells: " + c + ", periodic: " + (periodic ? "true" : "false") +
           ", grid_mapping: " + mapping + (periodic ? std::string() : ", boundaries: " + boundaries) +
           "}\n"
           "model: {type: hodge-laplacian, source: " +
           source +
           "}\n"
           "initial-conditions: {name: hodge-manufactured, params: " +
           params + "}\n" + run + "\n";
}

const char* const mixed2d = "{x-low: essential, x-high: essential, y-low: natural, y-high: natural}";

Real steady_error(const std::string& config)
{
    SteadyRun run(PETSC_COMM_WORLD, Config::load_string(config));
    run.run();
    EXPECT_EQ(run.history().back().get("converged"), 1.0);
    return run.history().back().get("error_u");
}

// The observed order of a sequence of errors at cell counts doubling each time (the last pair).
Real order(Real coarse, Real fine) { return std::log2(coarse / fine); }

} // namespace

TEST(RunKinds, ExactlyOneRunBlock)
{
    const std::string base = poisson(2, 8, mixed2d, "");
    EXPECT_THROW((void)make_run(PETSC_COMM_WORLD, Config::load_string(base)), ConfigError);
    EXPECT_THROW((void)make_run(PETSC_COMM_WORLD, Config::load_string(base + "steady: {}\neigen: {}\n")), ConfigError);
    EXPECT_NE(dynamic_cast<SteadyRun*>(make_run(PETSC_COMM_WORLD, Config::load_string(base + "steady: {}\n")).get()),
              nullptr);
    EXPECT_NE(dynamic_cast<Simulation*>(
                  make_run(PETSC_COMM_WORLD,
                           Config::load_string(base + "timestepping: {method: implicit-midpoint, dt: 0.01, num_steps: 1}\n"))
                      .get()),
              nullptr);
    // A run class reads its own block only.
    EXPECT_THROW((Simulation(PETSC_COMM_WORLD, Config::load_string(base + "steady: {}\n"))), ConfigError);
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, Config::load_string(base + "eigen: {}\n"))), ConfigError);
    // The blocks' keys are checked.
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, Config::load_string(base + "steady: {tolerance: 1}\n"))), ConfigError);
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, Config::load_string(base + "steady: {rtol: 0}\n"))), ConfigError);
    if (declib::EigenSolver::available()) {
        EXPECT_NE(dynamic_cast<EigenRun*>(make_run(PETSC_COMM_WORLD, Config::load_string(base + "eigen: {}\n")).get()),
                  nullptr);
        EXPECT_THROW((EigenRun(PETSC_COMM_WORLD, Config::load_string(base + "eigen: {count: 0}\n"))), ConfigError);
        EXPECT_THROW((EigenRun(PETSC_COMM_WORLD, Config::load_string(base + "eigen: {shift: 1}\n"))), ConfigError);
    } else {
        EXPECT_THROW((void)make_run(PETSC_COMM_WORLD, Config::load_string(base + "eigen: {}\n")), ConfigError);
    }
}

TEST(RunKinds, BoundaryTypesBelongToTheirModels)
{
    // hodge-laplacian: essential and natural only, one type per face.
    auto config = [](const std::string& boundaries, const std::string& mapping = "straight-on-primal") {
        return Config::load_string(poisson(2, 8, boundaries, "steady: {}", "{}", mapping));
    };
    EXPECT_NO_THROW((SteadyRun(PETSC_COMM_WORLD, config(mixed2d))));
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, config("{default: slip-wall}"))), ConfigError);
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, config("{x-low: inflow, default: essential}"))), ConfigError);
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD,
                            config("{x-low: [{type: essential, y: [0, 0.5]}, {type: natural, y: [0.5, 1]}], "
                                   "default: essential}"))),
                 ConfigError);
    EXPECT_NO_THROW((SteadyRun(PETSC_COMM_WORLD, config("{default: essential}", "twisted-on-primal"))));
    // A dual-hosted 0-form with natural faces is solved for its Hodge dual (test_hodge_laplacian.cpp).
    EXPECT_NO_THROW((SteadyRun(PETSC_COMM_WORLD, config(mixed2d, "twisted-on-primal"))));
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, config("{x-low: essentiall, default: essential}"))), ConfigError);
    // The hyperbolic models refuse the elliptic types.
    const std::string advection =
        "mesh: {dim: 2, cells: [8, 8], periodic: false, boundaries: {default: essential}}\n"
        "model: {type: prescribed-advection, velocity: {type: uniform, value: [1, 0]}, variables: {tracers: [{name: q, "
        "degree: 2}]}}\n"
        "initial-conditions: {name: form-fields, params: {q: {shape: constant, value: 1}}}\n"
        "timestepping: {method: ssprk3, dt: 0.01, num_steps: 1}\n";
    try {
        Simulation sim(PETSC_COMM_WORLD, Config::load_string(advection));
        ADD_FAILURE() << "expected a ConfigError";
    } catch (const ConfigError& e) {
        EXPECT_NE(std::string(e.what()).find("does not take 'essential'"), std::string::npos) << e.what();
    }
    const std::string cavity = std::string(GEMINA_SOURCE_DIR) + "/configs/maxwell/cavity.yaml";
    Config c = Config::load_file(cavity);
    c.set("mesh.boundaries", "{default: natural}");
    EXPECT_THROW((Simulation(PETSC_COMM_WORLD, c)), ConfigError);
}

TEST(HodgeLaplacian, SteadyPoissonIsSecondOrder)
{
    struct Case {
        int dim;
        std::string boundaries, params, mapping;
        int coarse;
    };
    const std::vector<Case> cases{
        {2, mixed2d, "{modes: [1, 2], phases: [0.3, 0]}", "straight-on-primal", 8},
        {2, "{default: natural}", "{modes: [1, 2]}", "straight-on-primal", 8},  // the constants are the kernel
        {2, "null", "{modes: [2, 4]}", "straight-on-primal", 8},                // periodic
        {2, "{default: essential}", "{modes: [1, 1], phases: [0.2, 0.4]}", "twisted-on-primal", 8}, // dual-hosted
        {1, "{x-low: essential, x-high: natural}", "{modes: [1.5], phases: [0.1]}", "straight-on-primal", 16},
        {3, "{default: essential, z-low: natural}", "{modes: [1, 1, 1], phases: [0.1, 0.2, 0]}", "straight-on-primal", 12},
    };
    for (const auto& c : cases) {
        SCOPED_TRACE(std::to_string(c.dim) + "D " + c.boundaries + " " + c.mapping);
        const Real e1 = steady_error(poisson(c.dim, c.coarse, c.boundaries, "steady: {}", c.params, c.mapping));
        const Real e2 = steady_error(poisson(c.dim, 2 * c.coarse, c.boundaries, "steady: {}", c.params, c.mapping));
        EXPECT_LT(e2, 0.05);
        EXPECT_GT(order(e1, e2), 1.8) << e1 << " " << e2;
    }
}

TEST(HodgeLaplacian, SteadyStateOfTheHeatFlow)
{
    // The steady run's solution is the fixed point of the time run: its tendency vanishes there, and the time run
    // started from it stays.
    const std::string base = poisson(2, 8, mixed2d, "", "{modes: [1, 2], phases: [0.3, 0]}");
    SteadyRun steady(PETSC_COMM_WORLD, Config::load_string(base + "steady: {rtol: 1e-12}"));
    steady.run();
    const State& x = steady.state();
    State f = steady.system().variables().make_state();
    steady.system().rhs(0, x, f);
    EXPECT_LT(f.norm2(), 1e-8 * std::max<Real>(1, x.norm2()));
    EXPECT_EQ(steady.nonlinear_iterations(), 1);
}

TEST(HodgeLaplacian, ImplicitHeatFlowOnBothHosts)
{
    // The time run of the manufactured problem moves its start (the interpolated u) towards the steady run's
    // solution, through the implicit integrators' Jacobian, for a primal (straight) and a dual (twisted) host.
    for (const std::string mapping : {"straight-on-primal", "twisted-on-primal"}) {
        SCOPED_TRACE(mapping);
        const std::string base = poisson(2, 8, "{default: essential}", "", "{modes: [1, 1], phases: [0.2, 0.4]}",
                                         mapping);
        SteadyRun steady(PETSC_COMM_WORLD, Config::load_string(base + "steady: {rtol: 1e-12}"));
        steady.run();
        Simulation sim(PETSC_COMM_WORLD,
                       Config::load_string(base + "timestepping: {method: sdirk2, dt: 0.05, final_time: 1}"));
        State start = sim.state().copy();
        sim.run();
        // The two runs build their own spaces: compare the coefficient vectors.
        State d0 = start.copy(), d1 = sim.state().copy();
        VecAXPY(d0.global_vec(), -1.0, steady.state().global_vec());
        VecAXPY(d1.global_vec(), -1.0, steady.state().global_vec());
        EXPECT_GT(d0.norm2(), 1e-4);
        EXPECT_LT(d1.norm2(), 1e-3 * d0.norm2());
    }
}

TEST(SteadyRun, GenericPathSolvesAdvectionWithInflow)
{
    // Without a steady problem of its own, the model's tendency and linearization give a nonlinear problem: the
    // steady transport of constant inflow data through a box is that constant.
    const std::string config =
        "mesh: {dim: 2, cells: [8, 8], periodic: false, boundaries: {x-low: {type: inflow, state: {name: form-fields, "
        "params: {q: {shape: constant, value: 1.0}}}}, x-high: transmissive, y-low: slip-wall, y-high: slip-wall}}\n"
        "model: {type: prescribed-advection, velocity: {type: uniform, value: [1.0, 0.0]}, transport: {reconstruction: "
        "upwind}, variables: {tracers: [{name: q, degree: 2}]}}\n"
        "initial-conditions: {name: form-fields, params: {q: {shape: constant, value: 0.2}}}\n"
        "steady: {}\n";
    SteadyRun run(PETSC_COMM_WORLD, Config::load_string(config));
    run.run();
    const StatsRow& row = run.history().back();
    EXPECT_EQ(row.get("converged"), 1.0);
    EXPECT_NEAR(row.get("mass_q"), 1.0, 1e-10);
    EXPECT_LT(row.get("residual"), 1e-10);
    EXPECT_GE(run.nonlinear_iterations(), 1);
}

TEST(EigenRun, BoxSpectraOfTheLaplacian)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    struct Case {
        int dim;
        std::string boundaries, mapping;
        int coarse;
    };
    const std::vector<Case> cases{
        {2, mixed2d, "straight-on-primal", 8},
        {2, "{default: natural}", "straight-on-primal", 8}, // a zero eigenvalue
        {2, "null", "straight-on-primal", 8},               // periodic: pairs
        {2, "{default: essential}", "twisted-on-primal", 8},
        {1, "{x-low: essential, x-high: natural}", "straight-on-primal", 16},
        {3, "{default: essential}", "straight-on-primal", 8},
    };
    for (const auto& c : cases) {
        SCOPED_TRACE(std::to_string(c.dim) + "D " + c.boundaries + " " + c.mapping);
        Real errors[2] = {0, 0};
        for (int level = 0; level < 2; ++level) {
            EigenRun run(PETSC_COMM_WORLD,
                         Config::load_string(poisson(c.dim, c.coarse << level, c.boundaries, "eigen: {count: 5}", "{}",
                                                     c.mapping, "none")));
            run.run();
            const auto& lambda = run.eigenvalues();
            const auto& exact = run.exact_eigenvalues();
            ASSERT_GE(lambda.size(), 5u);
            ASSERT_GE(exact.size(), lambda.size());
            for (std::size_t i = 0; i < lambda.size(); ++i) {
                EXPECT_EQ(run.imaginary()[i], 0);
                EXPECT_LT(run.residuals()[i], 1e-9) << i;
                errors[level] = std::max(errors[level], std::abs(lambda[i] - exact[i]) / std::max<Real>(1, exact[i]));
            }
            EXPECT_EQ(run.history().back().get("max_eigenvalue_error"), errors[level]);
        }
        EXPECT_LT(errors[1], 0.05);
        EXPECT_GT(order(errors[0], errors[1]), 1.8) << errors[0] << " " << errors[1];
    }
}

TEST(EigenRun, ModesAreNormalizedAndWrittenWithTheSpectrum)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    int size = 1;
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    const auto dir = std::filesystem::temp_directory_path() / ("gemina-eigen-run-np" + std::to_string(size));
    Config c = Config::load_string(poisson(2, 8, mixed2d, "eigen: {count: 4}", "{}", "straight-on-primal", "none"));
    c.set("output.directory", dir.string());
    EigenRun run(PETSC_COMM_WORLD, c);
    run.run();
    const auto& model = dynamic_cast<const HodgeLaplacian&>(run.system());
    const auto K = model.stiffness(0), W = model.mass(0);
    for (std::size_t i = 0; i < run.eigenvalues().size(); ++i) {
        const State& v = run.mode(i);
        State Kv = v.space_ptr()->zeros(), Wv = v.space_ptr()->zeros();
        K->apply(v, Kv);
        W->apply(v, Wv);
        PetscScalar vWv;
        VecDot(Wv.global_vec(), v.global_vec(), &vWv);
        EXPECT_NEAR(PetscRealPart(vWv), 1.0, 1e-10) << i; // W-normalized
    }
    int rank = 0;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    if (rank == 0) {
        const auto spectrum = read_statistics((dir / "statistics.h5").string(), "spectrum");
        std::vector<std::string> names;
        for (const auto& [name, values] : spectrum) {
            names.push_back(name);
            EXPECT_EQ(values.size(), run.eigenvalues().size()) << name;
        }
        EXPECT_EQ(names, (std::vector<std::string>{"index", "eigenvalue", "imaginary", "residual", "exact", "error"}));
        EXPECT_EQ(spectrum[1].second.front(), run.eigenvalues().front());
        EXPECT_TRUE(std::filesystem::exists(dir / "fields.h5"));
        EXPECT_TRUE(std::filesystem::exists(dir / "run-metadata.yaml"));
    }
}

TEST(EigenRun, NonHermitianProblemFromTheLinearization)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    // Upwind transport on a periodic line: -f_x has the eigenvalues (c/h)(1 - exp(-i theta_j)), complex pairs.
    const int n = 16;
    const std::string config =
        "mesh: {dim: 1, cells: [" + std::to_string(n) +
        "], periodic: true}\n"
        "model: {type: prescribed-advection, velocity: {type: uniform, value: [1.0]}, transport: {reconstruction: "
        "upwind}, variables: {tracers: [{name: q, degree: 1}]}}\n"
        "initial-conditions: {name: form-fields, params: {q: {shape: sine}}}\n"
        "eigen: {count: 3, target: -0.5}\n";
    EigenRun run(PETSC_COMM_WORLD, Config::load_string(config));
    run.run();
    const Real ch = static_cast<Real>(n); // c / h
    const Real theta = 2 * std::numbers::pi / n;
    ASSERT_GE(run.eigenvalues().size(), 3u);
    EXPECT_NEAR(run.eigenvalues()[0], 0, 1e-10);
    for (std::size_t i = 1; i < 3; ++i) {
        EXPECT_NEAR(run.eigenvalues()[i], ch * (1 - std::cos(theta)), 1e-8) << i;
        EXPECT_NEAR(std::abs(run.imaginary()[i]), ch * std::sin(theta), 1e-8) << i;
        EXPECT_LT(run.residuals()[i], 1e-9) << i;
    }
    EXPECT_NEAR(run.imaginary()[1], -run.imaginary()[2], 1e-8);
    EXPECT_TRUE(run.exact_eigenvalues().empty());
}

namespace {

// Curl form, centred, about u = U0 or sin(2 pi y) on the unit square with depth 1, wave speed 0.1 and f = 10; the topography
// balances the jet, so the depth is uniform.
std::string thin_layer(const std::string& flow, const std::string& run)
{
    const bool jet = flow == "sine";
    const std::string b = "{shape: sine, wavenumbers: [0, 1], phase: [1.5707963267948966, 1.5707963267948966], amplitude: 159.15494309189535}";
    return "mesh: {dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: true, grid_mapping: twisted-on-primal}\n"
           "model:\n"
           "  poisson_brackets: [{type: curl-form, coriolis: " + std::string(jet ? "10.0" : "0.0") +
           ", transport: {depth: centered, buoyancy: ratio-of-means}, vorticity: {edge: centered}}]\n"
           "  hamiltonian: {type: thermal-shallow-water" + (jet ? ", topography: " + b : "") + "}\n"
           "initial-conditions: {name: zonal-flow, params: {profile: " + flow + ", U0: 1.0, H0: 1.0, g: 0.01, f0: " +
           (jet ? "10.0, topography: " + b : "0.0") + "}}\n" + run;
}

} // namespace

TEST(EigenRun, GrowthRateOfAThinJet)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    // The rate is that of an independent program of the same scheme (its linearization by complex steps).
    EigenRun jet(PETSC_COMM_WORLD, Config::load_string(thin_layer("sine", "eigen: {count: 2, which: fastest-growing, write_modes: false}\n")));
    jet.run();
    ASSERT_EQ(jet.eigenvalues().size(), 2u);
    EXPECT_NEAR(jet.history().back().get("growth_rate"), 8.122133754891932, 1e-7);
    EXPECT_EQ(jet.history().back().get("growth_rate"), -jet.eigenvalues()[0]);
    EXPECT_LE(jet.eigenvalues()[0], jet.eigenvalues()[1]);
    EXPECT_LT(jet.residuals()[0], 1e-9);
    // A uniform flow is neutral.
    EigenRun uniform(PETSC_COMM_WORLD, Config::load_string(thin_layer("uniform", "eigen: {count: 1, which: fastest-growing, write_modes: false}\n")));
    uniform.run();
    EXPECT_LT(uniform.history().back().get("growth_rate"), 1e-6);
}

TEST(EigenRun, WritesTheMatrixOfTheLinearization)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    int size = 1;
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    const auto dir = std::filesystem::temp_directory_path() / ("gemina-eigen-matrix-np" + std::to_string(size));
    EigenRun run(PETSC_COMM_WORLD, Config::load_string(thin_layer("sine", "eigen: {count: 0, write_matrix: true}\noutput: {directory: " +
                                                                              dir.string() + "}\n")));
    run.run();
    EXPECT_TRUE(run.eigenvalues().empty());
    PetscViewer viewer;
    Mat M;
    ASSERT_EQ(PetscViewerBinaryOpen(PETSC_COMM_WORLD, (dir / "matrix.petsc").c_str(), FILE_MODE_READ, &viewer), PETSC_SUCCESS);
    ASSERT_EQ(MatCreate(PETSC_COMM_WORLD, &M), PETSC_SUCCESS);
    ASSERT_EQ(MatSetType(M, MATAIJ), PETSC_SUCCESS);
    ASSERT_EQ(MatLoad(M, viewer), PETSC_SUCCESS);
    ASSERT_EQ(PetscViewerDestroy(&viewer), PETSC_SUCCESS);
    PetscInt rows = 0, columns = 0;
    ASSERT_EQ(MatGetSize(M, &rows, &columns), PETSC_SUCCESS);
    EXPECT_EQ(rows, 4 * 16 * 16);
    EXPECT_EQ(columns, rows);
    // Two velocities on each cell's edges, then h and S: the mass of any disturbance stays, so the rows of h add up to zero.
    Vec ones, sum;
    ASSERT_EQ(MatCreateVecs(M, &sum, &ones), PETSC_SUCCESS);
    ASSERT_EQ(VecSet(ones, 0), PETSC_SUCCESS);
    PetscInt lo, hi;
    ASSERT_EQ(VecGetOwnershipRange(ones, &lo, &hi), PETSC_SUCCESS);
    if (size == 1) {
        for (PetscInt i = 2 * 256; i < 3 * 256; ++i) ASSERT_EQ(VecSetValue(ones, i, 1, INSERT_VALUES), PETSC_SUCCESS);
        ASSERT_EQ(VecAssemblyBegin(ones), PETSC_SUCCESS);
        ASSERT_EQ(VecAssemblyEnd(ones), PETSC_SUCCESS);
        ASSERT_EQ(MatMultTranspose(M, ones, sum), PETSC_SUCCESS);
        PetscReal worst = 1, scale = 0;
        ASSERT_EQ(VecNorm(sum, NORM_INFINITY, &worst), PETSC_SUCCESS);
        ASSERT_EQ(MatNorm(M, NORM_INFINITY, &scale), PETSC_SUCCESS);
        EXPECT_GT(scale, 1);
        EXPECT_LT(worst, 1e-12 * scale);
    }
    ASSERT_EQ(VecDestroy(&ones), PETSC_SUCCESS);
    ASSERT_EQ(VecDestroy(&sum), PETSC_SUCCESS);
    ASSERT_EQ(MatDestroy(&M), PETSC_SUCCESS);
}

TEST(EigenRun, RefusesOptionsThatDoNotFit)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    for (const char* eigen : {"{which: slowest}", "{which: fastest-growing, target: 1}", "{which: fastest-growing, count: all}",
                              "{dense_size: 10}", "{count: 0}", "{count: 0, write_matrix: true}"})
        EXPECT_THROW((EigenRun(PETSC_COMM_WORLD, Config::load_string(thin_layer("uniform", std::string("eigen: ") + eigen + "\n")))), ConfigError) << eigen;
    // A symmetric model has no growing modes and no matrix of its own.
    for (const char* eigen : {"{which: fastest-growing}", "{write_matrix: true}"})
        EXPECT_THROW((EigenRun(PETSC_COMM_WORLD, Config::load_string(poisson(2, 8, "{default: essential}", std::string("eigen: ") + eigen, "{}",
                                                                              "straight-on-primal", "none")))), ConfigError) << eigen;
}

TEST(HodgeLaplacian, HeatFlowOfADiscreteMode)
{
    // On a uniform grid the sampled sine modes are eigenvectors of the discrete Laplacian, so implicit midpoint
    // multiplies one by R(-lambda dt) = (1 - lambda dt / 2) / (1 + lambda dt / 2) per step, lambda the discrete
    // eigenvalue (from the eigen run of the same model).
    const std::string params = "{modes: [1, 2], phases: [-1.5707963267948966, -1.5707963267948966]}";
    const std::string bounds = "{default: essential}";
    Real lambda = 0;
    const Real h = 1.0 / 16;
    lambda = 4 / (h * h) * (std::pow(std::sin(std::numbers::pi * 1 * h / 2), 2) + std::pow(std::sin(std::numbers::pi * 2 * h / 2), 2));
    if (declib::EigenSolver::available()) {
        EigenRun eig(PETSC_COMM_WORLD, Config::load_string(poisson(2, 16, bounds, "eigen: {count: 2}", params,
                                                                   "straight-on-primal", "none")));
        eig.run();
        // Modes (1, 2) and (2, 1) share the eigenvalue: the first two.
        EXPECT_NEAR(eig.eigenvalues()[0], 4 / (h * h) * std::pow(std::sin(std::numbers::pi * h / 2), 2) * 2, 1e-8);
        EXPECT_NEAR(eig.eigenvalues()[1], lambda, 1e-8);
    }
    const Real dt = 0.002;
    const int steps = 10;
    Simulation sim(PETSC_COMM_WORLD,
                   Config::load_string(poisson(2, 16, bounds,
                                               "timestepping: {method: implicit-midpoint, dt: " + std::to_string(dt) +
                                                   ", num_steps: " + std::to_string(steps) + "}",
                                               params, "straight-on-primal", "none")));
    sim.run();
    const Real r = (1 - lambda * dt / 2) / (1 + lambda * dt / 2);
    const Real ratio = sim.history().back().get("u_norm") / sim.history().front().get("u_norm");
    EXPECT_NEAR(ratio, std::pow(r, steps), 1e-9);
}
