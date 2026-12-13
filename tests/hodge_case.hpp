// Shared helpers of the hodge-laplacian tests (test_hodge_laplacian.cpp, test_hodge_eigen.cpp): problem cases,
// their configurations, steady errors and spectra.
#pragma once

#include <gtest/gtest.h>

#include <bit>
#include <cstdlib>
#include <cmath>
#include <numbers>
#include <random>
#include <string>
#include <vector>

#include <declib/operators/derived.hpp>
#include <declib/operators/essential.hpp>
#include <declib/operators/exterior_derivative.hpp>
#include <declib/operators/hodge_star.hpp>
#include <declib/solvers/eigen_solver.hpp>
#include <petscmat.h>
#include <petscvec.h>

#include "gemina/core/config.hpp"
#include "gemina/ic/manufactured_form.hpp"
#include "gemina/models/hodge_laplacian.hpp"
#include "gemina/models/hodge_problem.hpp"
#include "gemina/system/eigen_run.hpp"
#include "gemina/system/run.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/system/steady_run.hpp"


namespace gemina::test::hodge {


constexpr BoundaryType E = BoundaryType::Essential, N = BoundaryType::Natural, Per = BoundaryType::Periodic;

// The conditions of one axis: periodic, or the types of its low and high faces.
struct Axis {
    BoundaryType low = Per, high = Per;
};
const Axis P{}, EE{E, E}, NN{N, N}, EN{E, N}, NE{N, E};

// One problem: dimension, degree, orientation, grid mapping, the axes' conditions.
struct Case {
    int n = 2, k = 0;
    std::string orientation = "straight", mapping = "straight-on-primal";
    std::vector<Axis> axes;
    std::string formulation = "primal", op = "declib";
    int cells = 16;
    std::string coefficients = {}; // the body of model.coefficients ({...}), empty for none
    std::string source = "manufactured";

    [[nodiscard]] std::string label() const
    {
        std::string s = "n=" + std::to_string(n) + " k=" + std::to_string(k) + " " + orientation + " " + mapping + " ";
        for (const auto& a : axes)
            s += a.low == Per ? "P" : std::string(a.low == E ? "E" : "N") + (a.high == E ? "E" : "N"), s += " ";
        return s + formulation + (op == "composed" ? " composed" : "") + " cells " + std::to_string(cells) +
               (coefficients.empty() ? "" : " coefficients " + coefficients);
    }
};

inline const char* name_of(BoundaryType t) { return t == E ? "essential" : "natural"; }

// The configuration of @p c with the run block @p run.
inline std::string config(const Case& c, const std::string& run, const std::string& data = "inhomogeneous")
{
    std::string cells = "[", periodic = "[", boundaries;
    const char* axis_names = "xyz";
    for (int a = 0; a < c.n; ++a) {
        const Axis& ax = c.axes[static_cast<std::size_t>(a)];
        cells += (a ? ", " : "") + std::to_string(c.cells);
        periodic += std::string(a ? ", " : "") + (ax.low == Per ? "true" : "false");
        if (ax.low == Per) continue;
        boundaries += std::string(boundaries.empty() ? "" : ", ") + axis_names[a] + "-low: " + name_of(ax.low) + ", " +
                      axis_names[a] + "-high: " + name_of(ax.high);
    }
    cells += "]", periodic += "]";
    std::string mesh = "mesh: {dim: " + std::to_string(c.n) + ", cells: " + cells + ", periodic: " + periodic +
                       ", grid_mapping: " + c.mapping;
    if (!boundaries.empty()) mesh += ", boundaries: {" + boundaries + "}";
    mesh += "}\n";
    std::string model = "model: {type: hodge-laplacian, source: " + c.source + ", formulation: " + c.formulation +
                        ", variables: {u: {degree: " + std::to_string(c.k) + ", orientation: " + c.orientation + "}}";
    if (c.formulation == "primal") model += ", primal_operator: " + c.op;
    if (!c.coefficients.empty()) model += ", coefficients: " + c.coefficients;
    model += "}\n";
    return mesh + model + "initial-conditions: {name: hodge-manufactured, params: {family: trig, boundary_data: " + data +
           "}}\n" + run + "\n";
}

// The model of @p c, initialized from its manufactured solution.
struct Built {
    std::unique_ptr<SteadyRun> run;
    const HodgeLaplacian* model = nullptr;
};

inline Built build(const Case& c)
{
    Built b;
    b.run = std::make_unique<SteadyRun>(PETSC_COMM_WORLD, Config::load_string(config(c, "steady: {rtol: 1e-12}")));
    b.model = dynamic_cast<const HodgeLaplacian*>(&b.run->system());
    return b;
}

// The errors of a steady solve.
struct Errors {
    Real u = 0, max = 0, du = 0, delta = 0;
    bool converged = false;
    int harmonic = 0;
};

inline Errors steady(const Case& c)
{
    Built b = build(c);
    b.run->run();
    const StatsRow& r = b.run->history().back();
    const std::string u = b.model->plan().hodge_dual ? "star_u" : "u";
    Errors e;
    e.u = r.get("error_weighted_" + u);
    e.max = r.get("error_max_" + u);
    e.du = r.contains("error_du") ? r.get("error_du") : 0;
    e.delta = r.contains("error_delta_u") ? r.get("error_delta_u") : 0;
    e.converged = r.get("converged") == 1.0;
    e.harmonic = static_cast<int>(b.model->problem().harmonic().size());
    return e;
}

// The observed order; relative errors at round-off on both grids (a quantity the scheme gets exactly) count as 2.
inline Real rate(Real coarse, Real fine) { return coarse < 1e-9 && fine < 1e-9 ? 2 : std::log2(coarse / fine); }

// Boundary sets: periodic, essential, natural and one per-face mix.
inline std::vector<std::vector<Axis>> boundary_sets(int n)
{
    auto all = [n](Axis a) { return std::vector<Axis>(static_cast<std::size_t>(n), a); };
    std::vector<std::vector<Axis>> s{all(P), all(EE), all(NN)};
    if (n == 1) s.push_back({EN});
    if (n == 2) s.push_back({EN, NE});
    if (n == 3) s.push_back({EN, P, NE});
    return s;
}

// Boundary cells of the dual complex are half cells (quarter cells at corners), and the diagonal star places each
// at its primal partner on the boundary. With nonzero data: a dual-hosted form with data on its extended dual
// boundary cells converges at 3/2 in L2 and 1 in the max norm (half_cells); a primal-hosted k-form (k >= 1) with
// natural data on two or more axes has a first-order max-norm error at the corners, L2 stays 2 (corners).
struct RateClass {
    bool half_cells = false, corners = false;
};

inline RateClass classify(const HodgePlan& plan)
{
    RateClass c;
    unsigned natural_axes = 0;
    for (const auto& f : plan.faces) {
        c.half_cells = c.half_cells || f.mechanism == HodgeMechanism::DualBoundaryCells;
        if (f.mechanism == HodgeMechanism::ImplicitNatural) natural_axes |= 1u << f.axis;
    }
    c.corners = plan.solve_type.degree >= 1 && std::popcount(natural_axes) >= 2;
    return c;
}

// Second order on two grids, with the boundary-cell exceptions of RateClass.
inline void expect_convergence(Case c)
{
    SCOPED_TRACE(c.label());
    const Built probe = build(c);
    const RateClass cls = classify(probe.model->plan());
    const Errors coarse = steady(c);
    c.cells *= 2;
    const Errors fine = steady(c);
    EXPECT_TRUE(coarse.converged && fine.converged);
    if (std::getenv("GEMINA_HODGE_VERBOSE"))
        PetscPrintf(PETSC_COMM_WORLD, "  %-70s harm %d err %.2e rates max %.2f l2 %.2f d %.2f delta %.2f%s\n",
                    c.label().c_str(), fine.harmonic, (double)fine.u, (double)rate(coarse.max, fine.max),
                    (double)rate(coarse.u, fine.u), (double)rate(coarse.du, fine.du),
                    (double)rate(coarse.delta, fine.delta), cls.half_cells ? " half-cells" : (cls.corners ? " corners" : ""));
    const Real l2_min = cls.half_cells ? 1.4 : 1.7, max_min = cls.half_cells || cls.corners ? 0.9 : 1.7;
    EXPECT_GT(rate(coarse.u, fine.u), l2_min) << coarse.u << " " << fine.u;
    EXPECT_GT(rate(coarse.du, fine.du), l2_min) << coarse.du << " " << fine.du;
    EXPECT_GT(rate(coarse.delta, fine.delta), l2_min) << coarse.delta << " " << fine.delta;
    EXPECT_GT(rate(coarse.max, fine.max), max_min) << coarse.max << " " << fine.max;
    EXPECT_LT(fine.max, 0.1);
}

// The DecLib++ context of @p c's mesh.
inline std::shared_ptr<const DecContext> context(const Case& c)
{
    return DecContext::create(PETSC_COMM_WORLD, Config::load_string(config(c, "steady: {}")).child("mesh"));
}

inline declib::FormType form_type(const Case& c)
{
    return declib::FormType{c.k, c.orientation == "twisted" ? declib::Orientation::Twisted : declib::Orientation::Straight,
                            declib::Bundle::scalar()};
}

// The discrete problem of @p c with its manufactured solution (and its coefficients).
inline std::unique_ptr<HodgeProblem> discrete(const Case& c)
{
    const auto ctx = context(c);
    HodgeCoefficients coefficients;
    if (!c.coefficients.empty())
        coefficients = HodgeCoefficients::read(Config::load_string("c: " + c.coefficients).child("c"), *ctx);
    return std::make_unique<HodgeProblem>(ctx, form_type(c),
                                          ManufacturedForm::exact_solution(BoxDomain::of(*ctx), c.k, true), coefficients);
}

// The lowest eigenvalues of @p c (count 8), the exact ones, and the discrete harmonic count.
struct Spectrum {
    std::vector<Real> computed, exact;
    int harmonic = 0;
    Real residual = 0;
};

inline Spectrum spectrum(Case c, int count = 8)
{
    c.source = "none"; // the spectrum has no source; coefficients that are not smooth allow no manufactured one
    EigenRun run(PETSC_COMM_WORLD,
                 Config::load_string(config(c, "eigen: {count: " + std::to_string(count) + ", target: -1}", "homogeneous")));
    run.run();
    Spectrum s;
    s.computed = run.eigenvalues();
    s.exact = run.exact_eigenvalues();
    s.harmonic = static_cast<int>(dynamic_cast<const HodgeLaplacian&>(run.system()).problem().harmonic().size());
    for (Real r : run.residuals()) s.residual = std::max(s.residual, r);
    return s;
}

inline std::vector<Case> all_types(int n, const std::vector<Axis>& axes, int cells)
{
    std::vector<Case> out;
    for (int k = 0; k <= n; ++k)
        for (const char* o : {"straight", "twisted"})
            for (const char* m : {"straight-on-primal", "twisted-on-primal"}) out.push_back(Case{n, k, o, m, axes, "primal", "declib", cells});
    return out;
}

// The largest |a - b| over the free values of two forms of one space.
inline Real diff_max(const declib::Form& a, const declib::Form& b)
{
    declib::Form e = a.copy();
    e.axpy(-1, b);
    return e.norm_max();
}

inline Real max_abs(const ManufacturedForm& f, const std::vector<Real>& lengths, unsigned seed = 7)
{
    std::mt19937 gen(seed);
    const int n = f.dimension();
    std::vector<Scalar> v(static_cast<std::size_t>(binomial(n, f.degree())));
    Real m = 0;
    for (int s = 0; s < 20; ++s) {
        Real x[3] = {0, 0, 0};
        for (int a = 0; a < n; ++a) x[a] = std::uniform_real_distribution<Real>(0, lengths[static_cast<std::size_t>(a)])(gen);
        f.evaluate(x, v.data());
        for (auto c : v) m = std::max(m, std::abs(c));
    }
    return m;
}

inline BoxDomain box(int n, int which)
{
    // A few boundary configurations exercising every face type.
    BoxDomain b;
    b.dim = n;
    for (int a = 0; a < n; ++a) {
        b.lengths.push_back(1 + 0.25 * a);
        b.origin.push_back(0.5 * a);
        switch ((which + a) % 4) {
        case 0: b.boundary.push_back({E, N}); break;
        case 1: b.boundary.push_back({E, E}); break;
        case 2: b.boundary.push_back({N, N}); break;
        default: b.boundary.push_back({}); break;
        }
    }
    return b;
}

} // namespace gemina::test::hodge
