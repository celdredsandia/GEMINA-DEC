// The hodge-laplacian model on k-forms, ported from HodgeLaplacianDEC: the form basis and manufactured forms,
// the boundary-condition plan and the Hodge-dual route, harmonic forms, the primal (DecLib++ and composed) and
// mixed formulations and the convergence of source problems. Spectra: test_hodge_eigen.cpp.
// CTest runs this file on 1, 2 and 4 ranks.
#include "hodge_case.hpp"

using namespace gemina;
using namespace gemina::test::hodge;

namespace {

// The boundary data written out by hand: the data of *u and *du on the boundary cells of the intermediate forms
// (a_sigma, a_delta), tr delta u on the essential (k-1)-values (g_sigma) and on the dual boundary cells of sigma
// (a_dsigma).
struct HandBuiltParts {
    std::optional<declib::Form> a_sigma, a_delta, g_sigma, a_dsigma;
};

// On the (k-1)-forms: 0 on the values of essential faces, 1 elsewhere.
declib::Form low_mask(const HodgeProblem& P)
{
    declib::Form m = P.low_space()->zeros();
    m.fill(1);
    for (const auto& f : P.plan().faces)
        if (f.mechanism == HodgeMechanism::EssentialDofs) {
            IS is = P.low_space()->boundary_indices(f.region);
            VecISSet(m.global_vec(), is, 0);
            ISDestroy(&is);
        }
    return m;
}

HandBuiltParts hand_built_parts(const HodgeProblem& P)
{
    HandBuiltParts out;
    const int n = P.dimension(), k = P.degree();
    const ManufacturedForm& u = *P.exact();
    const ManufacturedForm su = u.star(), sdu = u.d().star(), delta = u.codifferential();
    std::vector<declib::BoundaryRegion> natural, dual;
    for (const auto& f : P.plan().faces) {
        if (f.mechanism == HodgeMechanism::ImplicitNatural) natural.push_back(f.region);
        if (f.mechanism == HodgeMechanism::DualBoundaryCells) dual.push_back(f.region);
    }
    // Minus the boundary integrals of the basis over the diagonal weights.
    const auto data = [&](const declib::SpacePtr& space, const ManufacturedForm& omega, const declib::Form& w) {
        declib::Form r = space->zeros();
        for (const auto& f : natural) r.axpy(-1, declib::natural_load(space, f, omega.function(), omega.field_kind()));
        VecPointwiseDivide(r.global_vec(), r.global_vec(), w.global_vec());
        return r;
    };
    if (!natural.empty() && k > 0) out.a_sigma.emplace(data(P.low_space(), su, *P.low_weights()));
    if (!natural.empty() && k < n) out.a_delta.emplace(data(P.plain_space(), sdu, P.weights()));
    if (k > 0 && P.plan().uses(HodgeMechanism::EssentialDofs)) {
        declib::Form g = P.low_space()->from_function(delta.function(), delta.field_kind());
        declib::Form t = low_mask(P);
        VecPointwiseMult(t.global_vec(), t.global_vec(), g.global_vec());
        g.axpy(-1, t); // (1 - P) g
        out.g_sigma.emplace(std::move(g));
    }
    if (k > 0 && !dual.empty()) {
        declib::Form lift = P.low_space()->zeros();
        for (const auto& r : dual) lift.set_boundary_values(r, delta.function(), delta.field_kind());
        out.a_dsigma.emplace((*declib::ExteriorDerivative::create(P.low_space()))(lift));
    }
    return out;
}

// Solve K x = W b (primal, DecLib++ operator) with the harmonic forms as the null space, and remove their part.
declib::Form solve_primal(const HodgeProblem& P, const declib::Form& b)
{
    declib::Form rhs = b.copy();
    VecPointwiseMult(rhs.global_vec(), rhs.global_vec(), P.weights().global_vec());
    auto problem = declib::LinearProblem::create(P.primal_affine_operator(HodgePrimalOperator::DecLib), rhs);
    if (!P.harmonic().empty()) problem->set_null_space(P.harmonic_null_space(), P.harmonic_null_space());
    declib::LinearSolver solver(PETSC_COMM_WORLD, {.prefix = "hodge_test_",
                                                   .rtol = 1e-12,
                                                   .atol = 1e-50,
                                                   .max_it = 20000,
                                                   .throw_on_divergence = true,
                                                   .mat_type = MATAIJ,
                                                   .pc_type = PCGAMG,
                                                   .ksp_type = KSPCG,
                                                   .field_splits = {}});
    solver.set_problem(problem);
    declib::Form x = P.space()->zeros();
    solver.solve(x);
    declib::Form u = P.plain_space()->zeros();
    VecCopy(x.global_vec(), u.global_vec());
    for (const auto& h : P.harmonic()) u.axpy(-weighted_dot(P.weights(), h, u), h);
    return u;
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
    EXPECT_THROW((SteadyRun(PETSC_COMM_WORLD, with("family: trig", "family: product"))), ConfigError);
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

// The affine operators built from the conditions declared on the spaces reproduce the hand-built affine parts:
// G(x0) = K x0 + W_k a_L for the primal formulation, with a_L = d(P a_sigma + g_sigma) + a_dsigma + a_delta, and
// G(x0) = A x0 + (W_{k-1} a_sigma, W_k a_delta) for the mixed one, on the lift x0 that the solver builds (essential
// values and declared natural values written in).
TEST(HodgeKForms, DeclaredTracesMatchTheHandBuiltAffineParts)
{
    int cases = 0;
    for (int n = 1; n <= 3; ++n)
        for (const auto& axes : boundary_sets(n))
            for (const Case& c : all_types(n, axes, n == 1 ? 16 : 8)) {
                SCOPED_TRACE(c.label());
                const auto Pb = discrete(c);
                const HodgeProblem& P = *Pb;
                const HandBuiltParts h = hand_built_parts(P);
                if (h.a_sigma || h.a_delta || h.g_sigma || h.a_dsigma) ++cases;
                // Primal.
                declib::Form lap = P.plain_space()->zeros();
                if (h.a_sigma || h.g_sigma) {
                    declib::Form s = P.low_space()->zeros();
                    if (h.a_sigma) {
                        s.axpy(1, *h.a_sigma);
                        const declib::Form m = low_mask(P);
                        VecPointwiseMult(s.global_vec(), s.global_vec(), m.global_vec());
                    }
                    if (h.g_sigma) s.axpy(1, *h.g_sigma);
                    lap.axpy(1, (*declib::ExteriorDerivative::create(P.low_space()))(s));
                }
                if (h.a_dsigma) lap.axpy(1, *h.a_dsigma);
                if (h.a_delta) lap.axpy(1, *h.a_delta);
                VecPointwiseMult(lap.global_vec(), lap.global_vec(), P.weights().global_vec());
                declib::Form x0 = P.space()->zeros();
                declib::set_essential_values(*P.space(), x0);
                declib::set_natural_values(*P.space(), x0);
                for (auto op : {HodgePrimalOperator::DecLib, HodgePrimalOperator::Composed}) {
                    declib::Form want = (*P.primal_operator(op))(x0);
                    want.axpy(1, lap);
                    const declib::Form got = (*P.primal_affine_operator(op))(x0);
                    EXPECT_LT(diff_max(got, want), 1e-11 * std::max<Real>(want.norm_max(), 1))
                        << (op == HodgePrimalOperator::DecLib ? "declib" : "composed");
                }
                if (!P.low_space()) continue; // k = 0 has no mixed form
                // Mixed.
                const auto A = P.mixed_operator();
                declib::MultiForm y0 = A->domains()->zeros();
                declib::set_essential_values(*A->domains(), y0);
                declib::set_natural_values(*A->domains(), y0);
                declib::MultiForm want = A->ranges()->zeros();
                A->apply(y0, want);
                if (h.a_sigma) {
                    declib::Form t = h.a_sigma->copy();
                    VecPointwiseMult(t.global_vec(), t.global_vec(), P.low_weights()->global_vec());
                    want[0].axpy(1, t);
                }
                if (h.a_delta) {
                    declib::Form t = h.a_delta->copy();
                    VecPointwiseMult(t.global_vec(), t.global_vec(), P.weights().global_vec());
                    want[1].axpy(1, t);
                }
                const auto G = P.mixed_affine_operator();
                declib::MultiForm got = G->ranges()->zeros();
                G->apply(y0, got);
                for (int i = 0; i < 2; ++i)
                    EXPECT_LT(diff_max(got[i], want[i]), 1e-11 * std::max<Real>(want[i].norm_max(), 1)) << "mixed row " << i;
            }
    EXPECT_GT(cases, 0);
}

// Under the Hodge star the twisted k-form problem is the straight (n-k)-form problem with the dual conditions: the
// operators and harmonic forms correspond exactly. Given the starred source, the starred solution is the conjugate
// solution to solver tolerance; when both are solved for the same form the problems coincide. Boundary data other than
// zero agree to the discretization error only where one problem is hosted on the primal complex and has natural data
// (integrals with the basis of the star) and the other on the dual one (integrals over dual boundary cells); in 1D the
// two are the same point values.
TEST(HodgeKForms, TwistedIsStarOfStraight)
{
    for (int n = 1; n <= 3; ++n)
        for (const auto& axes : boundary_sets(n))
            for (int k = 0; k <= n; ++k)
                for (const auto& [m, inhomogeneous] :
                     {std::pair{"straight-on-primal", false}, {"straight-on-primal", true},
                      {"twisted-on-primal", false}, {"twisted-on-primal", true}}) {
                    const int cells = n == 1 ? 16 : 8;
                    const Case tw{n, k, "twisted", m, axes, "primal", "declib", cells};
                    std::vector<Axis> dual_axes;
                    for (const auto& a : axes)
                        dual_axes.push_back(a.low == Per ? a : Axis{hodge_dual(a.low), hodge_dual(a.high)});
                    const Case st{n, n - k, "straight", m, dual_axes, "primal", "declib", cells};
                    SCOPED_TRACE(tw.label() + (inhomogeneous ? " with data" : ""));
                    const auto ct = context(tw), cs = context(st);
                    const ManufacturedForm u = ManufacturedForm::exact_solution(BoxDomain::of(*ct), k, inhomogeneous);
                    const HodgeProblem Pt(ct, form_type(tw), u);
                    const HodgeProblem Ps(cs, form_type(st), u.star());
                    const bool same = Pt.plan().solve_type == Ps.plan().solve_type;
                    declib::Form fs = Ps.source().copy();
                    std::optional<declib::Form> star_sol;
                    if (!same) {
                        // The source of the straight problem: the star of the twisted one.
                        const auto star = declib::HodgeStar::create(Pt.plain_space());
                        const declib::Form f = (*star)(Pt.source());
                        VecCopy(f.global_vec(), fs.global_vec());
                        star_sol.emplace((*star)(Pt.solution()));
                    }
                    const declib::Form& ref = same ? Pt.solution() : *star_sol;
                    // The two exact forms agree up to the sign of the double star.
                    const Real sign = weighted_dot(Ps.weights(), ref, Ps.solution()) > 0 ? 1 : -1;
                    EXPECT_EQ(Pt.harmonic().size(), Ps.harmonic().size());
                    const declib::Form xt = solve_primal(Pt, Pt.source());
                    const declib::Form xs = solve_primal(Ps, fs);
                    declib::Form y = same ? xt.copy() : (*declib::HodgeStar::create(Pt.plain_space()))(xt);
                    declib::Form d = xs.copy();
                    VecAXPY(d.global_vec(), -sign, y.global_vec());
                    const bool natural = Pt.load() || Pt.low_load() || Ps.load() || Ps.low_load();
                    const bool exact = same || !inhomogeneous || n == 1 || !natural;
                    EXPECT_LT(d.norm_max(), (exact ? 1e-8 : 0.1) * xs.norm_max()) << (same ? "same solved form" : "starred");
                }
}
