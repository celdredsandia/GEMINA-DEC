// The eigen runs of the hodge-laplacian model on k-forms, ported from HodgeLaplacianDEC: exact box spectra,
// primal and mixed formulations, and the convergence of the spectra in 1D and 2D.
// CTest runs this file on 1, 2 and 4 ranks.
#include "hodge_case.hpp"

using namespace gemina;
using namespace gemina::test::hodge;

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

