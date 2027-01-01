// Runs of the Hodge Laplacian study with every Hodge star of DecLib++, separate from GEMINA-DEC's model (model_runs.py).
//
// The discrete problem on straight k-forms of the primal complex is the mixed form
//   [-M_{k-1}, D^T M_k; M_k D, D^T M_{k+1} D] (sigma, u) = (0, M_k R f)      (source)
//                                                       = lambda (0, M_k u)   (eigenvalues)
// with M_j the mass matrix of the star on j-forms. Prints one CSV row per result:
//   problem,dim,grid,boundary,degree,star,cells,quantity,value
//
// Usage: hodge_study <eigen|source|asymmetric|harmonic|apply|smooth|checkerboard|map-tensor|dual-side|dual-star> <dim> <grid> <boundary> <degree> <star,star,...|all> <N,N,...>
//   grid:      uniform | uniform-dual | stretched | wavy | annulus | ring (the full circle, 6 N cells around)
//   boundary:  periodic | essential | natural
//   eigen        first 8 eigenvalues with unit weights
//   source       2D, manufactured solution with homogeneous conditions: errors of u, du and delta u
//   asymmetric   source with essential walls and a solution that does not continue as an odd or even function across them
//   harmonic     2D ring, 1-forms: error of the harmonic form, dr / r (essential) or d theta (natural)
//   apply        mass matrix on k-forms: seconds to build and to apply it, assembled and, for whitney and mgd, matrix free
//   smooth       eigen with the weight 1 + sin(2 pi x) cos(2 pi y) / 2 in every slot
//   checkerboard eigen with w_1 = eps in two opposite quarters of the unit square (EPS1 in the environment), 1 elsewhere
//   map-tensor   eigen on the uniform grid with the weights det J, det J J^-1 J^-T and 1 / det J of the wavy grid's map
//   dual-side, dual-star  source problem of a twisted form of degree 0 or 1, which lives on the dual complex, essential walls
//                with nonzero data: the metric on the dual side, and *u solved on the primal complex (see dual_hosted())
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#include <declib/declib.hpp>
#include <declib/solvers/eigen_solver.hpp>

using namespace declib;

namespace {

constexpr Real pi = M_PI;
constexpr Real wavy_amplitude = 0.06;

struct Case {
    std::string problem, grid, boundary;
    int degree;
};

std::vector<std::string> split(const std::string& s)
{
    std::vector<std::string> v;
    std::stringstream in(s);
    for (std::string w; std::getline(in, w, ',');) v.push_back(w);
    return v;
}

const std::vector<std::string> all_stars{"diagonal", "metric-averaged", "discrete-geometric", "whitney",
                                         "pam-4",    "pam-6",           "full-4",             "full-6",
                                         "sbp-4",    "sbp-6",           "collocation-4",      "collocation-6",
                                         "split-4",  "split-6",         "mgd-4",              "mgd-6"};

HodgeOptions star_options(const std::string& name)
{
    if (name == "diagonal") return {};
    if (name == "metric-averaged") return HodgeOptions(HodgeScheme::MetricAveraged);
    if (name == "discrete-geometric") return HodgeOptions(HodgeScheme::DiscreteGeometric);
    if (name == "whitney") return HodgeOptions::galerkin();
    const auto dash = name.find('-');
    const std::string family = name.substr(0, dash);
    const int order = std::atoi(name.substr(dash + 1).c_str());
    if (family == "mgd") return HodgeOptions::mgd(order);
    if (family == "collocation" || family == "split") {
        HodgeOptions o(HodgeScheme::Collocation);
        o.order = order;
        if (family == "split") o.metric_stencil = MetricStencil::Split;
        return o;
    }
    const auto variant = family == "pam"    ? HighOrderVariant::Pam
                         : family == "full" ? HighOrderVariant::Full
                                            : HighOrderVariant::Sbp;
    HodgeOptions o = HodgeOptions::high_order(order, variant);
    o.sparse_from.fill(Complex::Primal); // every star is then used as the sparse matrix from the primal side
    return o;
}

template <int Dim>
std::shared_ptr<const DiscreteManifold> manifold(const Case& c, PetscInt N)
{
    typename stag::Topology<Dim>::Options t;
    t.stencil_width = Dim == 3 && c.problem != "apply" ? 3 : 7; // a matrix-free MGD 6 needs 7
    const bool periodic = c.boundary == "periodic";
    for (int a = 0; a < Dim; ++a)
        t.cells[a] = N, t.boundary[a] = periodic ? stag::Boundary::Periodic : stag::Boundary::Ghosted;
    if (c.grid == "ring") t.cells[1] = 6 * N, t.boundary[1] = stag::Boundary::Periodic;
    auto topo = stag::Topology<Dim>::create(PETSC_COMM_WORLD, t);
    if (c.grid == "uniform" || c.grid == "uniform-dual") {
        typename stag::RectilinearGeometry<Dim>::Options o;
        o.lengths.fill(1);
        if (c.grid == "uniform-dual") o.layout.fill(stag::AxisLayout::UniformDual);
        return DiscreteManifold::create(topo, stag::RectilinearGeometry<Dim>::create(topo, o));
    }
    typename stag::AnalyticGeometry<Dim>::Options o;
    if (c.grid == "stretched") {
        o.orthogonal = true;
        o.map = [](std::span<const Real> xi, std::span<Real> x) {
            for (std::size_t i = 0; i < xi.size(); ++i) x[i] = xi[i] + 0.1 * std::sin(2 * pi * xi[i]);
        };
    } else if (c.grid == "wavy") {
        o.map = [](std::span<const Real> xi, std::span<Real> x) {
            for (std::size_t p = 0; p < xi.size(); p += Dim) {
                Real s = wavy_amplitude;
                for (int a = 0; a < Dim; ++a) s *= std::sin(2 * pi * xi[p + a]);
                for (int a = 0; a < Dim; ++a) x[p + a] = xi[p + a] + s;
            }
        };
    } else { // the annulus 1 < r < 2 or a quarter of it
        o.orthogonal = true;
        o.origin[0] = 1;
        o.lengths.fill(1);
        o.lengths[1] = c.grid == "ring" ? 2 * pi : pi / 2;
        o.map = [](std::span<const Real> xi, std::span<Real> x) {
            for (std::size_t p = 0; p < xi.size(); p += Dim) {
                x[p] = xi[p] * std::cos(xi[p + 1]);
                x[p + 1] = xi[p] * std::sin(xi[p + 1]);
                if constexpr (Dim == 3) x[p + 2] = xi[p + 2];
            }
        };
    }
    return DiscreteManifold::create(topo, stag::AnalyticGeometry<Dim>::create(topo, o));
}

// Weight of the slot of j-forms, null for 1.
MaterialPtr weight(const DiscreteManifold& M, const Case& c, int j)
{
    if (c.problem == "smooth")
        return Material::from_function(M.geometry_ptr(), [](std::span<const Real> x, std::span<Real> v) {
            v[0] = 1 + 0.5 * std::sin(2 * pi * x[0]) * std::cos(2 * pi * x[1]);
        });
    if (c.problem == "checkerboard" && j == 1) {
        const Real eps = std::atof(std::getenv("EPS1"));
        return Material::from_function(M.geometry_ptr(), [eps](std::span<const Real> x, std::span<Real> v) {
            // side = -1, 0, 1; points on an interface take the mean of the two sides
            const auto side = [](Real s) { return std::abs(s) < 1e-12 ? 0. : s > 0 ? 1. : -1.; };
            const Real q = side(x[0] - 0.5) * side(x[1] - 0.5);
            v[0] = 0.5 * (1 + eps) + 0.5 * (eps - 1) * q;
        });
    }
    if (c.problem == "map-tensor") {
        const Real a = wavy_amplitude;
        return Material::from_function(M.geometry_ptr(), [a, j](std::span<const Real> x, std::span<Real> v) {
            // J = I + (1, 1)^T g with g the gradient of the displacement
            const Real p = 2 * pi * a * std::cos(2 * pi * x[0]) * std::sin(2 * pi * x[1]);
            const Real q = 2 * pi * a * std::sin(2 * pi * x[0]) * std::cos(2 * pi * x[1]);
            const Real det = 1 + p + q;
            if (j != 1) {
                v[0] = j == 0 ? det : 1 / det;
                return;
            }
            v[0] = ((1 + q) * (1 + q) + q * q) / det; // adj(J) adj(J)^T / det J
            v[1] = -((1 + q) * p + q * (1 + p)) / det;
            v[2] = ((1 + p) * (1 + p) + p * p) / det;
        }, j == 1 ? 3 : 1);
    }
    return nullptr;
}

// The symmetric mass matrix of a star, as a map from V to its own coefficients (pairing signs removed).
OpPtr mass_matrix(const SpacePtr& V, const HodgeOptions& h, MaterialPtr w)
{
    auto s = std::dynamic_pointer_cast<const HodgeStar>(HodgeStar::create(V, h, std::move(w)));
    const bool is_mass = h.scheme == HodgeScheme::Diagonal || h.scheme == HodgeScheme::HighOrder;
    const OpPtr m = is_mass ? OpPtr(s) : s->mass();
    Vec signs = TopologicalPairing::signs(*V);
    Form d = V->zeros();
    VecCopy(signs, d.global_vec());
    VecDestroy(&signs);
    return diagonal(std::move(d)) * layout_identity(m->range(), V) * m;
}

template <int Dim>
SpacePtr space(const DiscreteManifold& M, const Case& c, int j)
{
    SpacePtr V = M.space(j, Orientation::Straight);
    return c.boundary == "essential" && j < Dim ? V->with_essential({EssentialCondition{}}) : V;
}

struct Operators {
    SpacePtr U, V, W; // (k-1)-, k- and (k+1)-forms; U or W is null at the ends of the complex
    OpPtr Mu, Mv, Mw, K, A;
    MultiSpacePtr X;
};

template <int Dim>
Operators operators(const DiscreteManifold& M, const Case& c, const HodgeOptions& h)
{
    Operators o;
    const int k = c.degree;
    o.V = space<Dim>(M, c, k);
    o.Mv = mass_matrix(o.V, h, weight(M, c, k));
    if (k < Dim) {
        const OpPtr D = ExteriorDerivative::create(o.V);
        o.W = D->range();
        o.Mw = mass_matrix(o.W, h, weight(M, c, k + 1));
        o.K = transpose(D) * o.Mw * D;
    }
    if (k > 0) {
        o.U = space<Dim>(M, c, k - 1);
        const OpPtr D = ExteriorDerivative::create(o.U);
        o.Mu = mass_matrix(o.U, h, weight(M, c, k - 1));
        o.X = MultiFormSpace::create({o.U, o.V}, {"sigma", "u"});
        o.A = MultiOperator::create({{-1.0 * o.Mu, transpose(D) * o.Mv}, {o.Mv * D, o.K}}, o.X);
    }
    return o;
}

Form product(const OpPtr& A, const Form& x)
{
    Form y = A->range()->zeros();
    A->apply(x, y);
    return y;
}

Real dot(const Form& a, const Form& b)
{
    Scalar v;
    VecDot(a.global_vec(), b.global_vec(), &v);
    return v;
}

struct Output {
    const Case& c;
    int dim;
    std::string star;
    PetscInt N;
    void operator()(const std::string& quantity, Real v) const
    {
        PetscPrintf(PETSC_COMM_WORLD, "%s,%d,%s,%s,%d,%s,%d,%s,%.14e\n", c.problem.c_str(), dim, c.grid.c_str(),
                    c.boundary.c_str(), c.degree, star.c_str(), int(N), quantity.c_str(), double(v));
    }
};

template <int Dim>
void eigen(const Case& c, const Output& out)
{
    const auto M = manifold<Dim>(c, out.N);
    const auto t0 = std::chrono::steady_clock::now();
    const Operators o = operators<Dim>(*M, c, star_options(out.star));
    // The symmetry check of the solver refuses split-6 on some grids although its matrices are symmetric.
    EigenSolver S(PETSC_COMM_WORLD,
                  {.count = 8, .target = -1, .tol = 1e-12, .check_symmetry = false, .throw_if_not_converged = false});
    if (c.degree == 0) S.set_problem(EigenProblem::create(o.K, o.Mv));
    else
        S.set_problem(
            EigenProblem::create(o.A, MultiOperator::create({{nullptr, nullptr}, {nullptr, o.Mv}}, o.X, o.X)));
    S.solve();
    const Real t = std::chrono::duration<Real>(std::chrono::steady_clock::now() - t0).count();
    const auto& l = S.result().eigenvalues;
    for (std::size_t i = 0; i < std::min<std::size_t>(8, l.size()); ++i) out("lambda" + std::to_string(i + 1), l[i]);
    out("seconds", t);
    Mat A = o.Mv->assemble(MATAIJ);
    MatInfo info;
    PetscInt rows;
    MatGetInfo(A, MAT_GLOBAL_SUM, &info), MatGetSize(A, &rows, nullptr), MatDestroy(&A);
    out("nonzeros_per_row", info.nz_used / Real(rows));
}

// One factor of a product function and its derivatives: f(t, d) is the d-th one.
using Factor = std::function<Real(Real, int)>;

Factor sine(int n) { return [n](Real t, int d) { return std::pow(n * pi, d) * std::sin(n * pi * t + d * pi / 2); }; }
Factor cosine(int n) { return [n](Real t, int d) { return std::pow(n * pi, d) * std::cos(n * pi * t + d * pi / 2); }; }
Factor polynomial(std::vector<Real> c) // c[i] t^i
{
    return [c = std::move(c)](Real t, int d) {
        Real r = 0;
        for (int i = int(c.size()) - 1; i >= d; --i) {
            Real a = c[std::size_t(i)];
            for (int j = 0; j < d; ++j) a *= i - j;
            r = r * t + a;
        }
        return r;
    };
}

// g = f(x) h(y), or minus its Laplacian.
struct Scalar2 {
    Factor f, h;
    bool laplacian = false;
    Real d(Real x, Real y, int a, int b) const
    {
        return laplacian ? -f(x, a + 2) * h(y, b) - f(x, a) * h(y, b + 2) : f(x, a) * h(y, b);
    }
    Real value(Real x, Real y) const { return d(x, y, 0, 0); }
    Real dx(Real x, Real y) const { return d(x, y, 1, 0); }
    Real dy(Real x, Real y) const { return d(x, y, 0, 1); }
    Scalar2 minus_laplacian() const { return {f, h, true}; }
};

void source(const Case& c, const Output& out)
{
    const auto M = manifold<2>(c, out.N);
    const Operators o = operators<2>(*M, c, star_options(out.star));
    const bool essential = c.boundary == "essential";
    const int k = c.degree;
    const bool periodic = c.boundary == "periodic";
    if (periodic && k != 1) throw std::runtime_error("source: periodic runs are for 1-forms");
    if (k == 0 && !essential) throw std::runtime_error("source: natural 0-forms have a kernel");
    if (k == 2 && essential) throw std::runtime_error("source: essential 2-forms have a kernel");
    // u = d phi + delta(g dx dy). phi and g satisfy the conditions that make u homogeneous at the walls.
    Scalar2 phi = periodic ? Scalar2{sine(2), sine(2)} : essential ? Scalar2{sine(1), sine(1)} : Scalar2{cosine(2), cosine(1)};
    Scalar2 g = periodic ? Scalar2{cosine(4), cosine(2)} : essential ? Scalar2{cosine(2), cosine(1)} : Scalar2{sine(1), sine(1)};
    if (c.problem == "asymmetric") {
        if (!essential) throw std::runtime_error("asymmetric: for essential walls");
        // p = p'' = 0 and r' = 0 at t = 0 and 1, but not the fourth derivative of p and the third one of r
        const Factor p = polynomial({0, 31. / 30, 0, -2, 1, 0, 0, 0, 0, -1. / 6, 2. / 15});
        const Factor r = polynomial({0.3, 0, 1. / 2, -1. / 3, 0, 0, 0, 0, 1. / 8, -1. / 9});
        phi = {p, p}, g = {r, r};
    }
    const Scalar2 lphi = phi.minus_laplacian(), lg = g.minus_laplacian();
    const Quadrature q{12};
    const auto scalar = [&](const SpacePtr& V, const Scalar2& s) {
        return V->from_function([=](std::span<const Real> x, std::span<Scalar> v) { v[0] = s.value(x[0], x[1]); },
                                FieldKind::Components, q);
    };
    // ca da + cb delta(b dx dy)
    const auto one_form = [&](const SpacePtr& V, const Scalar2& a, const Scalar2& b, Real ca = 1, Real cb = 1) {
        return V->from_function(
            [=](std::span<const Real> x, std::span<Scalar> v) {
                v[0] = ca * a.dx(x[0], x[1]) + cb * b.dy(x[0], x[1]);
                v[1] = ca * a.dy(x[0], x[1]) - cb * b.dx(x[0], x[1]);
            },
            FieldKind::OneForm, q);
    };
    const Form ue = k == 0 ? scalar(o.V, phi) : k == 1 ? one_form(o.V, phi, g) : scalar(o.V, g);
    const Form f = k == 0 ? scalar(o.V, lphi) : k == 1 ? one_form(o.V, lphi, lg) : scalar(o.V, lg);

    LinearSolverOptions so;
    so.prefix = "study_";
    so.mat_type = MATAIJ;
    so.ksp_type = KSPPREONLY;
    LinearSolver solver(PETSC_COMM_WORLD, so);
    Form u = o.V->zeros();
    std::optional<Form> sigma;
    if (k == 0) {
        const Form b = product(o.Mv, f);
        solver.set_problem(LinearProblem::create(o.K, b));
        (void)solver.solve(u);
    } else {
        MultiForm b = o.X->zeros(), x = o.X->zeros();
        b[1].axpy(1, product(o.Mv, f));
        solver.set_problem(LinearProblem::create(o.A, b));
        (void)solver.solve(x);
        u = x[1].copy();
        sigma = x[0].copy();
    }
    if (periodic) // remove the harmonic part; dx and dy are harmonic for every star on the uniform grid only
        for (int a = 0; a < 2; ++a) {
            const Form dx = o.V->from_function(
                [a](std::span<const Real>, std::span<Scalar> v) { v[0] = a == 0, v[1] = a == 1; }, FieldKind::OneForm, q);
            const Form m = product(o.Mv, dx);
            u.axpy(-dot(m, u) / dot(m, dx), dx);
        }
    // One norm for every star: the mass matrix of the MGD star of order 6.
    const auto report = [&](const std::string& name, const Form& uh, const Form& exact) {
        const OpPtr R = mass_matrix(exact.space_ptr(), HodgeOptions::mgd(6), nullptr);
        Form e = exact.copy();
        e.scale(-1);
        e.axpy(1, uh);
        out("error_" + name, std::sqrt(dot(e, product(R, e)) / dot(exact, product(R, exact))));
        out("max_" + name, e.norm_max() / exact.norm_max());
    };
    if (!periodic || c.grid == "uniform") report("u", u, ue);
    if (o.W) {
        const OpPtr D = ExteriorDerivative::create(o.V);
        const Form due = k == 0 ? one_form(o.W, phi, g, 1, 0) : scalar(o.W, lg);
        report("du", product(D, u), due);
    }
    if (sigma) report("sigma", *sigma, k == 1 ? scalar(o.U, lphi) : one_form(o.U, phi, g, 0, 1));
}

// A twisted k-form hosted on the dual complex with essential walls and nonzero data (degree 0 or 1), two ways:
//   dual-side  on the dual complex, with the mass matrices of the star whose sparse direction starts there. This is what
//              GEMINA-DEC's model does.
//   dual-star  v = star^-1 u on the primal complex, with natural walls, and then u = star v with the cross-paired star.
// Both are measured with the same norm: the mass matrix of MGD 6 on the dual complex.
void dual_hosted(const Case& c, const Output& out)
{
    const auto M = manifold<2>(c, out.N);
    const int k = c.degree;
    if (k > 1 || c.boundary != "essential") throw std::runtime_error("dual: for 0- and 1-forms with essential walls");
    const auto wave = [](Real a, Real b) { return Factor([a, b](Real t, int d) { return std::pow(a, d) * std::cos(a * t + b + d * pi / 2); }); };
    const Scalar2 phi{wave(3.1, 0.4), wave(2.3, 1.1)}, g{wave(2.7, 0.9), wave(3.3, 0.2)};
    const Scalar2 lphi = phi.minus_laplacian(), lg = g.minus_laplacian();
    const auto scalar = [](Scalar2 a) { return FormFunction([a](std::span<const Real> x, std::span<Scalar> v) { v[0] = a.value(x[0], x[1]); }); };
    const auto one_form = [](Scalar2 a, Scalar2 b, Real ca, Real cb) { // ca da + cb delta(b dx dy)
        return FormFunction([=](std::span<const Real> x, std::span<Scalar> v) {
            v[0] = ca * a.dx(x[0], x[1]) + cb * b.dy(x[0], x[1]);
            v[1] = ca * a.dy(x[0], x[1]) - cb * b.dx(x[0], x[1]);
        });
    };
    const Quadrature q{12};
    const auto all = BoundaryRegion::all();
    const auto kind = [](int j) { return j == 1 ? FieldKind::OneForm : FieldKind::Components; };
    // u, f = Laplacian of u, du and delta u with its derivative
    const FormFunction uf = k == 0 ? scalar(phi) : one_form(phi, g, 1, 1), ff = k == 0 ? scalar(lphi) : one_form(lphi, lg, 1, 1);
    const FormFunction duf = k == 0 ? one_form(phi, g, 1, 0) : scalar(lg), deltaf = scalar(lphi), ddeltaf = one_form(lphi, lg, 1, 0);

    const SpacePtr Vd = M->space(k, Orientation::Twisted), Wd = M->space(k + 1, Orientation::Twisted);
    const auto on_dual = [&](const SpacePtr& V, const FormFunction& a, const HodgeOptions& h) {
        Form x = V->from_function(a, kind(V->type().degree), q);
        x.set_boundary_values(all, a, kind(V->type().degree), h);
        return x;
    };
    const auto lift = [&](const SpacePtr& V, const FormFunction& a, const HodgeOptions& h) {
        Form x = V->zeros();
        x.set_boundary_values(all, a, kind(V->type().degree), h);
        return x;
    };
    LinearSolverOptions so;
    so.prefix = "study_", so.mat_type = MATAIJ, so.ksp_type = KSPPREONLY;
    LinearSolver solver(PETSC_COMM_WORLD, so);
    HodgeOptions h = star_options(out.star);
    std::optional<Form> u, delta;
    const auto D = ExteriorDerivative::create(Vd);
    if (c.problem == "dual-side") {
        h.sparse_from.fill(Complex::Dual);
        const OpPtr Mv = mass_matrix(Vd, h, nullptr), Mw = mass_matrix(Wd, h, nullptr);
        const auto derivative = [&](const OpPtr& d, const Form& x, const FormFunction& data) { // with the wall data of the result
            Form y = product(d, x);
            y.set_boundary_values(all, data, kind(y.space().type().degree), h);
            return y;
        };
        const Form lu = lift(Vd, uf, h);
        Form b = product(Mv, on_dual(Vd, ff, h));
        b.axpy(-1, product(transpose(D), product(Mw, derivative(D, lu, duf))));
        const OpPtr K = transpose(D) * Mw * D;
        u = Vd->zeros();
        if (k == 0) {
            solver.set_problem(LinearProblem::create(K, b));
            (void)solver.solve(*u);
        } else {
            const SpacePtr Ud = M->space(k - 1, Orientation::Twisted);
            const OpPtr Du = ExteriorDerivative::create(Ud), Mu = mass_matrix(Ud, h, nullptr);
            const Form ls = lift(Ud, deltaf, h);
            b.axpy(-1, product(Mv, derivative(Du, ls, ddeltaf)));
            auto X = MultiFormSpace::create({Ud, Vd}, {"sigma", "u"});
            MultiForm rhs = X->zeros(), x = X->zeros();
            rhs[0].axpy(1, product(Mu, ls));
            rhs[0].axpy(-1, product(transpose(Du), product(Mv, lu)));
            rhs[1].axpy(1, b);
            solver.set_problem(LinearProblem::create(MultiOperator::create({{-1.0 * Mu, transpose(Du) * Mv}, {Mv * Du, K}}, X), rhs));
            (void)solver.solve(x);
            VecCopy(x[1].global_vec(), u->global_vec());
            delta = Ud->zeros();
            VecCopy(x[0].global_vec(), delta->global_vec());
        }
        u->set_boundary_values(all, uf, kind(k), h);
    } else {
        Case n = c;
        n.boundary = "natural", n.degree = 2 - k;
        const Operators o = operators<2>(*M, n, h);
        // v = star^-1 u, its Laplacian star^-1 f
        const Form f = o.V->from_function(k == 0 ? scalar(lphi) : one_form(lg, lphi, -1, 1), kind(n.degree), q);
        MultiForm rhs = o.X->zeros(), x = o.X->zeros();
        rhs[0].axpy(1, natural_load(o.U, all, uf, kind(k), h));
        rhs[1].axpy(1, product(o.Mv, f));
        if (k == 1) rhs[1].axpy(1, natural_load(o.V, all, deltaf, kind(0), h));
        solver.set_problem(LinearProblem::create(o.A, rhs));
        (void)solver.solve(x);
        const Form v = x[1].copy();
        if (h.scheme == HodgeScheme::Galerkin) h.galerkin_variant = GalerkinVariant::CrossPaired;
        const auto back = [&](const Form& a, const FormFunction& data) {
            const OpPtr S = HodgeStar::create(a.space_ptr(), h, nullptr);
            Form y = S->range()->zeros();
            y.set_boundary_values(all, data, kind(y.space().type().degree), h);
            S->apply(a, y);
            return y;
        };
        u = back(v, uf);
        if (k == 1) delta = back(product(ExteriorDerivative::create(o.V), v), deltaf);
    }
    const auto report = [&](const std::string& name, const Form& a, const FormFunction& f) {
        const SpacePtr V = a.space_ptr();
        HodgeOptions norm = HodgeOptions::mgd(6);
        norm.sparse_from.fill(Complex::Dual);
        const OpPtr R = mass_matrix(V, norm, nullptr);
        const Form exact = V->from_function(f, kind(V->type().degree), q);
        Form e = exact.copy();
        VecAXPY(e.global_vec(), -1, a.global_vec());
        out("error_" + name, std::sqrt(dot(e, product(R, e)) / dot(exact, product(R, exact))));
        out("max_" + name, e.norm_max() / exact.norm_max());
    };
    report("u", *u, uf);
    Form du = product(D, *u);
    report("du", du, duf);
    if (delta) report("sigma", *delta, deltaf);
}

// The discrete harmonic form is the exact one, H, less its projection on the range of d: H - d s with
// d^T M d s = d^T M H. (H is closed, so R H is closed as well.)
void harmonic(const Case& c, const Output& out)
{
    if (c.grid != "ring" || c.degree != 1) throw std::runtime_error("harmonic: for 1-forms on the ring");
    const auto M = manifold<2>(c, out.N);
    const Operators o = operators<2>(*M, c, star_options(out.star));
    const bool radial = c.boundary == "essential";
    const Form H = o.V->from_function(
        [=](std::span<const Real> x, std::span<Scalar> v) {
            const Real r2 = x[0] * x[0] + x[1] * x[1];
            v[0] = (radial ? x[0] : -x[1]) / r2, v[1] = (radial ? x[1] : x[0]) / r2;
        },
        FieldKind::OneForm, Quadrature{12});
    const OpPtr D = ExteriorDerivative::create(o.U);
    const OpPtr T = transpose(D) * o.Mv;
    LinearSolverOptions so;
    so.prefix = "study_"; // MUMPS drops the null pivot of the constants with natural walls
    so.mat_type = MATAIJ;
    so.ksp_type = KSPPREONLY;
    LinearSolver solver(PETSC_COMM_WORLD, so);
    const Form b = product(T, H);
    Form s = o.U->zeros();
    solver.set_problem(LinearProblem::create(T * D, b));
    (void)solver.solve(s);
    const Form e = product(D, s);
    const OpPtr R = mass_matrix(o.V, HodgeOptions::mgd(6), nullptr);
    out("error_harmonic", std::sqrt(dot(e, product(R, e)) / dot(H, product(R, H))));
}

// Seconds to build the mass matrix and for one product with it, assembled and matrix free (Galerkin stars). The least of
// three builds and of ten batches of products; the first build, which loads the kernels, does not count.
template <int Dim>
void apply(const Case& c, const Output& out)
{
    const auto M = manifold<Dim>(c, out.N);
    const SpacePtr V = space<Dim>(*M, c, c.degree);
    HodgeOptions h = star_options(out.star);
    const auto seconds = [](const auto& f) {
        const auto t0 = std::chrono::steady_clock::now();
        f();
        return std::chrono::duration<Real>(std::chrono::steady_clock::now() - t0).count();
    };
    const Form x = V->from_function(
        [](std::span<const Real> p, std::span<Scalar> v) { std::fill(v.begin(), v.end(), std::sin(3 * p[0] + p[1])); },
        c.degree == 1 ? FieldKind::OneForm : FieldKind::Components, Quadrature{1});
    Form dense = V->zeros();
    for (const bool free : {false, true}) {
        if (free && h.scheme != HodgeScheme::Galerkin) continue;
        h.matrix_free = free;
        const std::string name = free ? "free" : "assembled";
        OpPtr A;
        Form y = V->zeros();
        const auto build = [&] { A = mass_matrix(V, h, nullptr), A->apply(x, y); }; // built by the first product at the latest
        build();
        Real t = INFINITY, s = INFINITY;
        for (int i = 0; i < 3; ++i) t = std::min(t, seconds(build));
        const int n = std::max(1, int(0.02 / seconds([&] { A->apply(x, y); })));
        for (int i = 0; i < 10; ++i) s = std::min(s, seconds([&] { for (int j = 0; j < n; ++j) A->apply(x, y); }) / n);
        out(name + "_build", t - s), out(name + "_apply", s);
        if (!free) {
            Mat B = A->assemble(MATAIJ);
            MatInfo info;
            MatGetInfo(B, MAT_GLOBAL_SUM, &info), MatDestroy(&B);
            out("nonzeros", info.nz_used);
            dense = y.copy();
        } else {
            y.axpy(-1, dense);
            out("free_difference", y.norm_max() / dense.norm_max());
        }
    }
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 8) {
        std::fprintf(stderr, "usage: hodge_study <problem> <dim> <grid> <boundary> <degree> <stars|all> <cells>\n");
        return 2;
    }
    const Case c{argv[1], argv[3], argv[4], std::atoi(argv[5])};
    const int dim = std::atoi(argv[2]);
    const auto stars = std::string(argv[6]) == "all" ? all_stars : split(argv[6]);
    const auto cells = split(argv[7]);
    PetscCall(PetscInitialize(&argc, &argv, nullptr, nullptr));
    PetscCall(PetscOptionsSetValue(nullptr, "-study_pc_type", "lu"));
    PetscCall(PetscOptionsSetValue(nullptr, "-study_pc_factor_mat_solver_type", "mumps"));
    PetscCall(PetscOptionsSetValue(nullptr, "-study_mat_mumps_icntl_10", "3")); // steps of iterative refinement
    PetscCall(PetscOptionsSetValue(nullptr, "-study_mat_mumps_icntl_14", "3000")); // work space for pivoting
    PetscCall(PetscOptionsSetValue(nullptr, "-study_mat_mumps_icntl_24", "1")); // null pivots: harmonic forms
    PetscCall(PetscOptionsSetValue(nullptr, "-options_left", "no"));
    for (const auto& star : stars)
        for (const auto& n : cells) {
            const Output out{c, dim, star, std::atoi(n.c_str())};
            PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
            try {
                if (c.problem == "source" || c.problem == "asymmetric") source(c, out);
                else if (c.problem == "harmonic") harmonic(c, out);
                else if (c.problem == "dual-side" || c.problem == "dual-star") dual_hosted(c, out);
                else if (c.problem == "apply" && dim == 2) apply<2>(c, out);
                else if (c.problem == "apply") apply<3>(c, out);
                else if (dim == 2) eigen<2>(c, out);
                else eigen<3>(c, out);
            } catch (const std::exception& e) {
                std::string w = e.what();
                std::replace(w.begin(), w.end(), '\n', ' ');
                std::fprintf(stderr, "%s %s %s %d %s %s: %s\n", c.problem.c_str(), c.grid.c_str(), c.boundary.c_str(),
                             c.degree, star.c_str(), n.c_str(), w.c_str());
            }
            PetscPopErrorHandler();
            std::fflush(stdout);
        }
    PetscCall(PetscFinalize());
    return 0;
}
