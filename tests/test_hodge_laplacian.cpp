// The hodge-laplacian model on k-forms, ported from HodgeLaplacianDEC: the form basis and manufactured forms,
// the boundary-condition plan and the Hodge-dual route, harmonic forms, the primal (DecLib++ and composed) and
// mixed formulations, convergence of source problems and box spectra.
// CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <bit>
#include <cstdlib>
#include <cmath>
#include <numbers>
#include <random>
#include <string>
#include <vector>

#include <declib/operators/derived.hpp>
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

using namespace gemina;

namespace {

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

    [[nodiscard]] std::string label() const
    {
        std::string s = "n=" + std::to_string(n) + " k=" + std::to_string(k) + " " + orientation + " " + mapping + " ";
        for (const auto& a : axes)
            s += a.low == Per ? "P" : std::string(a.low == E ? "E" : "N") + (a.high == E ? "E" : "N"), s += " ";
        return s + formulation + (op == "composed" ? " composed" : "") + " cells " + std::to_string(cells);
    }
};

const char* name_of(BoundaryType t) { return t == E ? "essential" : "natural"; }

// The configuration of @p c with the run block @p run.
std::string config(const Case& c, const std::string& run, const std::string& data = "inhomogeneous")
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
    std::string model = "model: {type: hodge-laplacian, source: manufactured, formulation: " + c.formulation +
                        ", variables: {u: {degree: " + std::to_string(c.k) + ", orientation: " + c.orientation + "}}";
    if (c.formulation == "primal") model += ", primal_operator: " + c.op;
    model += "}\n";
    return mesh + model + "initial-conditions: {name: hodge-manufactured, params: {family: box, boundary_data: " + data +
           "}}\n" + run + "\n";
}

// The model of @p c, initialized from its manufactured solution.
struct Built {
    std::unique_ptr<SteadyRun> run;
    const HodgeLaplacian* model = nullptr;
};

Built build(const Case& c)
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

Errors steady(const Case& c)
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

Real rate(Real coarse, Real fine) { return coarse == 0 && fine == 0 ? 2 : std::log2(coarse / fine); }

// Boundary sets: periodic, essential, natural and one per-face mix.
std::vector<std::vector<Axis>> boundary_sets(int n)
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

RateClass classify(const HodgePlan& plan)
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
void expect_convergence(Case c)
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
std::shared_ptr<const DecContext> context(const Case& c)
{
    return DecContext::create(PETSC_COMM_WORLD, Config::load_string(config(c, "steady: {}")).child("mesh"));
}

declib::FormType form_type(const Case& c)
{
    return declib::FormType{c.k, c.orientation == "twisted" ? declib::Orientation::Twisted : declib::Orientation::Straight,
                            declib::Bundle::scalar()};
}

// The discrete problem of @p c with its manufactured solution.
std::unique_ptr<HodgeProblem> discrete(const Case& c)
{
    const auto ctx = context(c);
    return std::make_unique<HodgeProblem>(ctx, form_type(c),
                                          ManufacturedForm::exact_solution(BoxDomain::of(*ctx), c.k, true));
}

// The lowest eigenvalues of @p c (count 8), the exact ones, and the discrete harmonic count.
struct Spectrum {
    std::vector<Real> computed, exact;
    int harmonic = 0;
    Real residual = 0;
};

Spectrum spectrum(const Case& c, int count = 8)
{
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

std::vector<Case> all_types(int n, const std::vector<Axis>& axes, int cells)
{
    std::vector<Case> out;
    for (int k = 0; k <= n; ++k)
        for (const char* o : {"straight", "twisted"})
            for (const char* m : {"straight-on-primal", "twisted-on-primal"}) out.push_back(Case{n, k, o, m, axes, "primal", "declib", cells});
    return out;
}

// The largest |a - b| over the free values of two forms of one space.
Real diff_max(const declib::Form& a, const declib::Form& b)
{
    declib::Form e = a.copy();
    e.axpy(-1, b);
    return e.norm_max();
}

Real max_abs(const ManufacturedForm& f, const std::vector<Real>& lengths, unsigned seed = 7)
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

BoxDomain box(int n, int which)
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

} // namespace

TEST(HodgeKForms, ConvergenceMatrix2D)
{
    for (const auto& axes : boundary_sets(2))
        for (int k = 0; k <= 2; ++k)
            for (const char* o : {"straight", "twisted"})
                for (const char* m : {"straight-on-primal", "twisted-on-primal"})
                    for (const char* f : {"primal", "mixed"}) {
                        Case c{2, k, o, m, axes, f};
                        if (std::string(f) == "mixed") {
                            const Built b = build(Case{2, k, o, m, axes});
                            if (b.model->plan().solve_type.degree == 0) continue;
                        }
                        expect_convergence(c);
                    }
}

TEST(HodgeKForms, ConvergenceMatrix1D)
{
    for (const auto& axes : boundary_sets(1))
        for (Case c : all_types(1, axes, 16)) {
            expect_convergence(c);
            if (build(c).model->plan().solve_type.degree == 0) continue;
            c.formulation = "mixed";
            expect_convergence(c);
        }
}

// 3D: the per-face mix and the fully essential box, for each degree on both hosts.
TEST(HodgeKForms, ConvergenceMatrix3D)
{
    for (const auto& axes : {std::vector<Axis>{EN, P, NE}, std::vector<Axis>{EE, EE, EE}})
        for (int k = 0; k <= 3; ++k)
            for (const char* o : {"straight", "twisted"}) {
                Case c{3, k, o, "straight-on-primal", axes, "primal", "declib", 8};
                expect_convergence(c);
            }
    expect_convergence(Case{3, 1, "straight", "straight-on-primal", {EN, P, NE}, "mixed", "declib", 8});
    expect_convergence(Case{3, 2, "twisted", "twisted-on-primal", {NN, P, EE}, "mixed", "declib", 8});
}

// Every cell of the boundary-condition table with essential and natural faces on one domain (a mixed axis, so no
// harmonic forms).
TEST(HodgeKForms, EveryMechanismConvergesAtSecondOrder)
{
    for (const auto& axes : {std::vector<Axis>{EN, EE}, std::vector<Axis>{NE, NN}, std::vector<Axis>{EN, P}})
        for (const Case& c : all_types(2, axes, 16)) expect_convergence(c);
    for (const char* m : {"straight-on-primal", "twisted-on-primal"})
        expect_convergence(Case{3, 1, "straight", m, {EN, EE, NN}, "primal", "declib", 8});
}

// Primal (DecLib++ and composed operators) and mixed formulations solve the same discrete problem.
TEST(HodgeKForms, FormulationsAgree)
{
    for (const auto& axes : boundary_sets(2))
        for (int k = 1; k <= 2; ++k)
            for (const char* m : {"straight-on-primal", "twisted-on-primal"}) {
                Case c{2, k, "straight", m, axes};
                SCOPED_TRACE(c.label());
                if (build(c).model->plan().solve_type.degree == 0) continue;
                const Errors primal = steady(c);
                c.op = "composed";
                const Errors composed = steady(c);
                c.op = "declib";
                c.formulation = "mixed";
                const Errors mixed = steady(c);
                EXPECT_TRUE(primal.converged && composed.converged && mixed.converged);
                EXPECT_NEAR(primal.u, composed.u, 1e-8 * primal.u + 1e-12);
                EXPECT_NEAR(primal.u, mixed.u, 1e-8 * primal.u + 1e-12);
                EXPECT_NEAR(primal.delta, mixed.delta, 1e-7 * primal.delta + 1e-10);
                EXPECT_NEAR(primal.du, mixed.du, 1e-7 * primal.du + 1e-10);
            }
}

// A straight form under one grid mapping and a twisted form under the other live on the same cells with the same
// operators.
TEST(HodgeKForms, MappingsAgree)
{
    for (const auto& axes : boundary_sets(2))
        for (int k = 0; k <= 2; ++k) {
            const Case a{2, k, "straight", "straight-on-primal", axes};
            const Case b{2, k, "twisted", "twisted-on-primal", axes};
            SCOPED_TRACE(a.label());
            const Errors ea = steady(a), eb = steady(b);
            EXPECT_EQ(ea.harmonic, eb.harmonic);
            EXPECT_NEAR(ea.u, eb.u, 1e-8 * ea.u + 1e-12);
            EXPECT_NEAR(ea.max, eb.max, 1e-8 * ea.max + 1e-12);
        }
}

// The harmonic basis has the dimension of the cohomology (the coefficient of t^k in the product of the per-axis
// Poincare polynomials) and lies in the kernel of the operator.
TEST(HodgeKForms, HarmonicFormsSpanTheKernel)
{
    for (int n = 1; n <= 3; ++n)
        for (const auto& axes : boundary_sets(n))
            for (const Case& c : all_types(n, axes, n == 1 ? 16 : 8)) {
                SCOPED_TRACE(c.label());
                const auto Pb = discrete(c);
                std::vector<int> poly{1};
                for (const auto& b : Pb->solve_boundary()) {
                    std::vector<int> next(poly.size() + 1, 0);
                    for (std::size_t i = 0; i < poly.size(); ++i) {
                        if (b.periodic()) next[i] += poly[i], next[i + 1] += poly[i];
                        else if (b.low != b.high) continue;
                        else if (b.low == N) next[i] += poly[i];
                        else next[i + 1] += poly[i];
                    }
                    poly = next;
                }
                EXPECT_EQ(static_cast<int>(Pb->harmonic().size()), poly[static_cast<std::size_t>(Pb->degree())]);
                const auto K = Pb->primal_operator(HodgePrimalOperator::DecLib, Pb->homogeneous_space());
                declib::Form ones = Pb->plain_space()->zeros();
                ones.fill(1);
                const Real scale = (*K)(ones).norm_max() + 1;
                for (const auto& h : Pb->harmonic()) {
                    declib::Form x = Pb->homogeneous_space()->zeros();
                    VecCopy(h.global_vec(), x.global_vec());
                    declib::Form y = (*K)(x);
                    for (const auto& cond : Pb->homogeneous_space()->essential_conditions()) {
                        IS is = Pb->homogeneous_space()->boundary_indices(cond.region);
                        // The harmonic forms vanish on the essential values.
                        declib::Form hv = h.copy();
                        VecISSet(y.global_vec(), is, 0);
                        declib::Form mask = Pb->plain_space()->zeros();
                        VecISSet(mask.global_vec(), is, 1);
                        VecPointwiseMult(hv.global_vec(), hv.global_vec(), mask.global_vec());
                        EXPECT_LT(hv.norm_max(), 1e-12 * h.norm_max());
                        ISDestroy(&is);
                    }
                    EXPECT_LT(y.norm_max(), 1e-11 * scale * h.norm_max());
                }
            }
}

// The composed K = W d P W^-1 d^T W + d^T W d equals W times DecLib++'s Hodge Laplacian: DecLib++'s
// codifferential is the exact adjoint of d.
TEST(HodgeKForms, ComposedOperatorMatchesDecLib)
{
    for (int n = 1; n <= 3; ++n)
        for (const auto& axes : boundary_sets(n))
            for (const Case& c : all_types(n, axes, n == 1 ? 16 : 8)) {
                SCOPED_TRACE(c.label());
                const auto Pb = discrete(c);
                Mat A = Pb->primal_operator(HodgePrimalOperator::DecLib)->assemble(MATAIJ);
                Mat B = Pb->primal_operator(HodgePrimalOperator::Composed)->assemble(MATAIJ);
                PetscReal a, d;
                MatNorm(A, NORM_FROBENIUS, &a);
                MatAXPY(B, -1, A, DIFFERENT_NONZERO_PATTERN);
                MatNorm(B, NORM_FROBENIUS, &d);
                EXPECT_LT(d, 1e-13 * a);
                MatDestroy(&A);
                MatDestroy(&B);
            }
}

// Solving for *u is exact: the discrete Hodge Laplacians of a dual-hosted form and of its primal-hosted Hodge dual
// are conjugate by the diagonal star, L_v * = * L_u, on bounded grids.
TEST(HodgeKForms, HodgeDualConjugatesTheLaplacian)
{
    for (int n = 1; n <= 3; ++n)
        for (const Case& c : all_types(n, std::vector<Axis>(static_cast<std::size_t>(n), EE), n == 1 ? 16 : 8)) {
            const auto ctx = context(c);
            const auto type = form_type(c);
            const auto Vu = ctx->space(type);
            if (Vu->cells().complex != declib::Complex::Dual) continue;
            SCOPED_TRACE(c.label());
            declib::FormType vt = type;
            vt.degree = n - c.k;
            vt.orientation = c.orientation == "twisted" ? declib::Orientation::Straight : declib::Orientation::Twisted;
            const auto Vv = ctx->space(vt);
            const auto star = declib::HodgeStar::create(Vu);
            const auto u = ManufacturedForm::for_box(BoxDomain::of(*ctx), c.k, 1);
            const declib::Form x = Vu->from_function(u.function(), u.field_kind());
            declib::Form lhs = (*declib::hodge_laplacian(Vv))((*star)(x));
            const declib::Form rhs = (*star)((*declib::hodge_laplacian(Vu))(x));
            EXPECT_LT(diff_max(lhs, rhs), 1e-10 * (rhs.norm_max() + 1));
        }
}

TEST(HodgeKForms, Plan)
{
    // Primal-hosted forms: essential dofs and implicit natural conditions.
    const Case primal{2, 1, "straight", "straight-on-primal", {EN, NE}};
    HodgePlan p = HodgePlan::make(*context(primal), form_type(primal));
    EXPECT_FALSE(p.hodge_dual);
    ASSERT_EQ(p.faces.size(), 4u);
    EXPECT_EQ(p.faces[0].mechanism, HodgeMechanism::EssentialDofs);
    EXPECT_EQ(p.faces[1].mechanism, HodgeMechanism::ImplicitNatural);
    // Dual-hosted forms with essential faces: their extended dual boundary cells.
    const Case dual{2, 1, "twisted", "straight-on-primal", {EE, EE}};
    p = HodgePlan::make(*context(dual), form_type(dual));
    EXPECT_FALSE(p.hodge_dual);
    EXPECT_FALSE(p.primal);
    for (const auto& f : p.faces) EXPECT_EQ(f.mechanism, HodgeMechanism::DualBoundaryCells);
    // A natural face on a dual-hosted form: solve for *u, a straight (n-k)-form on the primal complex, types swapped.
    const Case via{2, 0, "twisted", "straight-on-primal", {EN, EE}};
    p = HodgePlan::make(*context(via), form_type(via));
    EXPECT_TRUE(p.hodge_dual);
    EXPECT_TRUE(p.primal);
    EXPECT_EQ(p.solve_type.degree, 2);
    EXPECT_EQ(p.solve_type.orientation, declib::Orientation::Straight);
    EXPECT_EQ(p.faces[0].imposed, N);
    EXPECT_EQ(p.faces[0].mechanism, HodgeMechanism::ImplicitNatural);
    EXPECT_EQ(p.faces[1].imposed, E);
    EXPECT_EQ(p.faces[1].mechanism, HodgeMechanism::EssentialDofs);
    EXPECT_NE(p.describe().find("solved for *u"), std::string::npos);
    // Periodic: no faces.
    const Case periodic{3, 2, "twisted", "twisted-on-primal", {P, P, P}, "primal", "declib", 8};
    EXPECT_TRUE(HodgePlan::make(*context(periodic), form_type(periodic)).faces.empty());
}

TEST(FormBasis, CountsOrderAndSigns)
{
    for (int n = 1; n <= 3; ++n)
        for (int k = 0; k <= n; ++k) {
            EXPECT_EQ(static_cast<int>(basis_masks(n, k).size()), binomial(n, k));
            // star star = (-1)^{k(n-k)} on k-forms in flat space.
            for (unsigned A : basis_masks(n, k)) {
                const unsigned C = ((1u << n) - 1u) & ~A;
                EXPECT_EQ(star_sign(n, A) * star_sign(n, C), (k * (n - k)) % 2 ? -1 : 1);
            }
        }
    // DecLib++'s order in 3D: xy, xz, yz.
    EXPECT_EQ(basis_masks(3, 2), (std::vector<unsigned>{0b011, 0b101, 0b110}));
    EXPECT_EQ(component_index(3, 0b101), 1);
    EXPECT_EQ(wedge_sign(0, 0b110), 1);  // dx ^ dy^dz = dx^dy^dz
    EXPECT_EQ(wedge_sign(1, 0b101), -1); // dy ^ dx^dz = -dx^dy^dz
    EXPECT_EQ(wedge_sign(2, 0b011), 1);
    EXPECT_EQ(wedge_sign(1, 0b010), 0);
}

TEST(ManufacturedForm, ExteriorCalculusIdentities)
{
    for (int n = 1; n <= 3; ++n)
        for (int k = 0; k <= n; ++k)
            for (int which = 0; which < 4; ++which) {
                const BoxDomain b = box(n, which);
                const auto u = ManufacturedForm::exact_solution(b, k, true);
                const Real scale = max_abs(u.laplacian(), b.lengths) + 1;
                SCOPED_TRACE("n=" + std::to_string(n) + " k=" + std::to_string(k) + " set " + std::to_string(which));
                EXPECT_LT(max_abs(u.d().d(), b.lengths), 1e-10 * scale);
                EXPECT_LT(max_abs(u.codifferential().codifferential(), b.lengths), 1e-10 * scale);
                // Delta = -nabla^2 componentwise.
                ManufacturedForm minus_lap(n, k, b.origin);
                for (int i = 0; i < binomial(n, k); ++i)
                    for (auto t : u.terms(i)) {
                        Real w2 = 0;
                        for (int a = 0; a < n; ++a) w2 += t.omega[static_cast<std::size_t>(a)] * t.omega[static_cast<std::size_t>(a)];
                        t.amplitude *= w2;
                        minus_lap.add(i, t);
                    }
                EXPECT_LT(max_abs(u.laplacian().combine(1, minus_lap, -1), b.lengths), 1e-10 * scale);
                // star Delta = Delta star, and delta = (-1)^{n(k+1)+1} * d * on k-forms.
                EXPECT_LT(max_abs(u.laplacian().star().combine(1, u.star().laplacian(), -1), b.lengths), 1e-10 * scale);
                if (k > 0) {
                    const Real sgn = (n * (k + 1) + 1) % 2 ? -1 : 1;
                    EXPECT_LT(max_abs(u.codifferential().combine(1, u.star().d().star(), -sgn), b.lengths), 1e-10 * scale);
                }
            }
}

TEST(ManufacturedForm, SatisfiesHomogeneousBoundaryConditions)
{
    std::mt19937 gen(11);
    for (int n = 1; n <= 3; ++n)
        for (int k = 0; k <= n; ++k)
            for (int which = 0; which < 4; ++which) {
                const BoxDomain b = box(n, which);
                SCOPED_TRACE("n=" + std::to_string(n) + " k=" + std::to_string(k) + " set " + std::to_string(which));
                const auto u = ManufacturedForm::for_box(b, k);
                const ManufacturedForm du = u.d(), deltau = u.codifferential();
                auto check_face = [&](int a, Real xa, BoundaryType kind) {
                    // Essential: tangential components (a not in A) of u and delta u vanish.
                    // Natural: normal components (a in A) of u and du vanish.
                    auto check = [&](const ManufacturedForm& f, bool tangential) {
                        const auto masks = basis_masks(n, f.degree());
                        std::vector<Scalar> v(masks.size());
                        for (int s = 0; s < 10; ++s) {
                            Real x[3] = {0, 0, 0};
                            for (int c = 0; c < n; ++c)
                                x[c] = b.origin[static_cast<std::size_t>(c)] +
                                       std::uniform_real_distribution<Real>(0, b.lengths[static_cast<std::size_t>(c)])(gen);
                            x[a] = xa;
                            f.evaluate(x, v.data());
                            for (std::size_t i = 0; i < masks.size(); ++i)
                                if (has_axis(masks[i], a) != tangential) EXPECT_NEAR(v[i], 0, 1e-10);
                        }
                    };
                    if (kind == E) {
                        check(u, true);
                        if (k > 0) check(deltau, true);
                    } else {
                        check(u, false);
                        if (k < n) check(du, false);
                    }
                };
                for (int a = 0; a < n; ++a) {
                    const auto ia = static_cast<std::size_t>(a);
                    if (b.boundary[ia].periodic()) continue;
                    check_face(a, b.origin[ia], b.boundary[ia].low);
                    check_face(a, b.origin[ia] + b.lengths[ia], b.boundary[ia].high);
                }
            }
}

// The manufactured Laplacian has DecLib++'s sign convention: on periodic grids the consistency error converges at
// second order.
TEST(ManufacturedForm, MatchesDecLibLaplacianOnPeriodicGrids)
{
    for (int n = 1; n <= 3; ++n)
        for (Case c : all_types(n, std::vector<Axis>(static_cast<std::size_t>(n), P), n == 3 ? 8 : 16)) {
            SCOPED_TRACE(c.label());
            Real err[2];
            for (int lev = 0; lev < 2; ++lev) {
                const auto ctx = context(c);
                const auto V = ctx->space(form_type(c));
                const auto u = ManufacturedForm::for_box(BoxDomain::of(*ctx), c.k, 1);
                const declib::Form x = V->from_function(u.function(), u.field_kind());
                const declib::Form exact = V->from_function(u.laplacian().function(), u.field_kind());
                const declib::Form y = (*declib::hodge_laplacian(V))(x);
                err[lev] = diff_max(y, exact) / exact.norm_max();
                c.cells *= 2;
            }
            EXPECT_LT(err[0], 0.2);
            EXPECT_GT(std::log2(err[0] / err[1]), 1.8);
        }
}

TEST(HodgeEigen, ExactSpectra)
{
    const Real pi2 = std::numbers::pi * std::numbers::pi;
    auto make = [](std::vector<AxisBoundary> b) {
        BoxDomain d;
        d.dim = static_cast<int>(b.size());
        d.lengths.assign(b.size(), 1.0);
        d.origin.assign(b.size(), 0.0);
        d.boundary = std::move(b);
        return d;
    };
    // 1D Dirichlet 0-forms: (m pi)^2, m >= 1.
    auto d = exact_modes(make({{E, E}}), 0, 3);
    ASSERT_EQ(d.size(), 3u);
    EXPECT_NEAR(d[0].lambda, pi2, 1e-12);
    EXPECT_NEAR(d[2].lambda, 9 * pi2, 1e-12);
    // 1D periodic 0-forms: 0, then pairs (2 m pi)^2.
    auto p = exact_modes(make({{}}), 0, 3);
    ASSERT_EQ(p.size(), 3u);
    EXPECT_EQ(p[0].lambda, 0);
    EXPECT_NEAR(p[1].lambda, 4 * pi2, 1e-12);
    EXPECT_NEAR(p[2].lambda, 4 * pi2, 1e-12);
    // The 3-torus has C(3, k) harmonic k-forms, and no eigenspace is cut.
    for (int k = 0; k <= 3; ++k) {
        const auto t = exact_modes(make({{}, {}, {}}), k, 5);
        int zeros = 0;
        std::vector<Real> l;
        for (const auto& m : t) zeros += m.lambda == 0, l.push_back(m.lambda);
        EXPECT_EQ(zeros, binomial(3, k));
        EXPECT_GE(t.size(), 5u);
        EXPECT_EQ(eigenspaces(l).back().second, static_cast<int>(l.size()));
    }
    // Mixed ends: ((m + 1/2) pi)^2.
    auto mx = exact_modes(make({{E, N}}), 0, 2);
    EXPECT_NEAR(mx[0].lambda, 0.25 * pi2, 1e-12);
    EXPECT_NEAR(mx[1].lambda, 2.25 * pi2, 1e-12);
}

// Primal and mixed are the same discrete eigenproblem (the mixed one eliminates sigma = delta u exactly).
TEST(HodgeEigen, FormulationsAgree)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    const std::vector<Case> cases{
        {1, 1, "twisted", "twisted-on-primal", {EN}, "primal", "declib", 16},
        {2, 1, "straight", "twisted-on-primal", {EN, NE}, "primal", "declib", 16},
        {2, 2, "straight", "straight-on-primal", {P, P}, "primal", "declib", 16},
        {3, 2, "twisted", "straight-on-primal", {EE, P, NN}, "primal", "declib", 8},
    };
    for (Case c : cases) {
        SCOPED_TRACE(c.label());
        const Spectrum primal = spectrum(c);
        c.formulation = "mixed";
        const Spectrum mixed = spectrum(c);
        ASSERT_EQ(primal.computed.size(), mixed.computed.size());
        for (std::size_t i = 0; i < primal.computed.size(); ++i)
            EXPECT_NEAR(primal.computed[i], mixed.computed[i], 1e-8 * (1 + primal.computed[i]));
        EXPECT_LT(mixed.residual, 1e-8);
    }
}

// The spectra of every degree, orientation, mapping and boundary set in 1D and 2D: the zero modes are the harmonic
// forms, every exact eigenvalue appears once (no spurious or missing modes), and the eigenvalues converge at second
// order.
TEST(HodgeEigen, ConvergenceMatrix)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    for (int n = 1; n <= 2; ++n)
        for (const auto& axes : boundary_sets(n))
            for (Case c : all_types(n, axes, 16)) {
                for (const char* f : {"primal", "mixed"}) {
                    c.formulation = f;
                    if (c.formulation == "mixed" && build(Case{c.n, c.k, c.orientation, c.mapping, c.axes}).model->plan().solve_type.degree == 0)
                        continue;
                    SCOPED_TRACE(c.label());
                    Case fine = c;
                    fine.cells *= 2;
                    const Spectrum a = spectrum(c), b = spectrum(fine);
                    ASSERT_GE(a.exact.size(), a.computed.size());
                    ASSERT_GE(b.exact.size(), b.computed.size());
                    int zeros = 0;
                    Real worst_rate = 10, worst_err = 0;
                    for (std::size_t i = 0; i < a.computed.size() && i < b.computed.size(); ++i) {
                        if (a.exact[i] == 0) {
                            ++zeros;
                            EXPECT_LT(std::abs(a.computed[i]), 1e-8);
                            continue;
                        }
                        const Real ea = std::abs(a.computed[i] - a.exact[i]) / a.exact[i];
                        const Real eb = std::abs(b.computed[i] - b.exact[i]) / b.exact[i];
                        worst_err = std::max(worst_err, eb);
                        worst_rate = std::min(worst_rate, std::log2(ea / eb));
                    }
                    EXPECT_EQ(zeros, a.harmonic);
                    EXPECT_GT(worst_rate, 1.8);
                    EXPECT_LT(worst_err, 0.1);
                    EXPECT_LT(a.residual, 1e-8);
                }
            }
}

TEST(HodgeKForms, ConfigErrors)
{
    const Case c{2, 1, "straight", "straight-on-primal", {EN, NE}};
    auto with = [&](const std::string& from, const std::string& to, const std::string& run = "steady: {}") {
        std::string s = config(c, run);
        const auto at = s.find(from);
        EXPECT_NE(at, std::string::npos) << from;
        s.replace(at, from.size(), to);
        return Config::load_string(s);
    };
    EXPECT_NO_THROW((SteadyRun(PETSC_COMM_WORLD, Config::load_string(config(c, "steady: {}")))));
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, with("degree: 1", "degree: 3"))), ConfigError);
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, with("formulation: primal", "formulation: dual"))), ConfigError);
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, with("primal_operator: declib", "primal_operator: dense"))), ConfigError);
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, with("source: manufactured", "source: 1"))), ConfigError);
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, with("family: box", "family: product"))), ConfigError);
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, with("boundary_data: inhomogeneous", "boundary_data: some"))), ConfigError);
    // The mixed formulation: k >= 1 for the solved form, no time stepping, no primal_operator.
    {
        std::string m = config(c, "steady: {}");
        m.replace(m.find("formulation: primal"), 19, "formulation: mixed");
        EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, Config::load_string(m))), ConfigError); // primal_operator given
        m.replace(m.find(", primal_operator: declib"), 25, "");
        EXPECT_NO_THROW((SteadyRun(PETSC_COMM_WORLD, Config::load_string(m))));
        m.replace(m.find("degree: 1"), 9, "degree: 0");
        EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, Config::load_string(m))), ConfigError);
    }
    EXPECT_THROW((Simulation(PETSC_COMM_WORLD,
                             with("formulation: primal, ", "formulation: mixed, ",
                                  "timestepping: {method: implicit-midpoint, dt: 0.01, num_steps: 1}"))),
                 ConfigError);
}

// The heat flow of a 1-form keeps the manufactured steady state, with its boundary data on both hosts.
TEST(HodgeKForms, HeatFlowKeepsTheSteadyState)
{
    for (const char* m : {"straight-on-primal", "twisted-on-primal"}) {
        const Case c{2, 1, "straight", m, {EN, NE}};
        SCOPED_TRACE(c.label());
        const std::string u = build(c).model->plan().hodge_dual ? "star_u" : "u";
        Simulation sim(PETSC_COMM_WORLD,
                       Config::load_string(config(c, "timestepping: {method: sdirk2, dt: 0.01, num_steps: 20}")));
        sim.run();
        // The flow starts at the projected solution and relaxes towards the discrete steady state.
        EXPECT_EQ(sim.history().front().get("error_weighted_" + u), 0);
        EXPECT_LT(sim.history().back().get("error_weighted_" + u), 1.5 * steady(c).u);
    }
}
