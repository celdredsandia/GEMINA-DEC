// Which DecLib++ Hodge stars give a usable 3D Maxwell system  B' = -dE, D' = d~H, E = star~ D, H = star B  on the
// Yee layout, on which grid. For every star pair and grid it prints
//   rate   |dH/dt| / (|E||D'| + |H||B'|) at a random state (0: the semi-discrete energy is conserved),
//   lam    relative error of the Rayleigh quotient of one exact mode on N1 and N2 cells, and the observed order
//          (close to the discrete eigenvalue of a symmetric scheme),
//   cfl    largest c dt / h_ref of leapfrog, 2 / sqrt(lambda_max) / h_ref (power iteration; h_ref = 1 / N),
//   ksp    Krylov solves per evaluation of both stars, and ms per evaluation of both stars on N2^3 cells.
// Usage: maxwell_star_probe N1 N2 [case ...]   cases: up uw sp sw wp ww aw (grid u/s/w/a, periodic or walls)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include <declib/declib.hpp>

using namespace declib;
namespace {
const Real pi = M_PI;

struct Pair { std::string name; HodgeOptions o; };

PetscInt ksp_solves()
{
    PetscLogEvent ev;
    PetscLogEventGetId("KSPSolve", &ev);
    PetscEventPerfInfo i;
    PetscLogEventGetPerfInfo(PETSC_DETERMINE, ev, &i);
    return i.count;
}

std::shared_ptr<const DiscreteManifold> grid(char g, PetscInt N, bool walls)
{
    typename stag::Topology<3>::Options t;
    t.stencil_width = 7;
    for (int a = 0; a < 3; ++a) t.cells[a] = N, t.boundary[a] = walls ? stag::Boundary::Ghosted : stag::Boundary::Periodic;
    auto topo = stag::Topology<3>::create(PETSC_COMM_WORLD, t);
    if (g == 'u') {
        typename stag::RectilinearGeometry<3>::Options o;
        o.lengths.fill(1);
        return DiscreteManifold::create(topo, stag::RectilinearGeometry<3>::create(topo, o));
    }
    typename stag::AnalyticGeometry<3>::Options o;
    if (g == 's') {
        o.orthogonal = true;
        o.map = [](std::span<const Real> xi, std::span<Real> x) {
            for (std::size_t i = 0; i < xi.size(); ++i) x[i] = xi[i] + 0.1 * std::sin(2 * pi * xi[i]);
        };
    } else if (g == 'w') {
        o.map = [](std::span<const Real> xi, std::span<Real> x) {
            for (std::size_t p = 0; p < xi.size(); p += 3) {
                const Real s = 0.04 * std::sin(2 * pi * xi[p]) * std::sin(2 * pi * xi[p + 1]) * std::sin(2 * pi * xi[p + 2]);
                for (std::size_t a = 0; a < 3; ++a) x[p + a] = xi[p + a] + s;
            }
        };
    } else {
        o.orthogonal = true;
        o.origin[0] = 1;
        o.lengths.fill(1);
        o.lengths[1] = pi / 2;
        o.map = [](std::span<const Real> xi, std::span<Real> x) {
            for (std::size_t p = 0; p < xi.size(); p += 3)
                x[p] = xi[p] * std::cos(xi[p + 1]), x[p + 1] = xi[p] * std::sin(xi[p + 1]), x[p + 2] = xi[p + 2];
        };
    }
    return DiscreteManifold::create(topo, stag::AnalyticGeometry<3>::create(topo, o));
}

// Annulus 1 < r < 2, quarter turn, TM mode E_z = R(r) sin(2 theta).
Real cross(Real k, Real r) { return std::cyl_bessel_j(2, k * r) * std::cyl_neumann(2, k) - std::cyl_neumann(2, k * r) * std::cyl_bessel_j(2, k); }
Real annulus_k()
{
    Real a = 2, b = 2.01;
    while (cross(a, 2) * cross(b, 2) > 0) a = b, b += 0.01;
    for (int i = 0; i < 80; ++i) { const Real c = (a + b) / 2; (cross(a, 2) * cross(c, 2) <= 0 ? b : a) = c; }
    return (a + b) / 2;
}

struct Out { Real rate, lam, cfl, ms; double ksp; };

Out measure(char g, PetscInt N, bool walls, const HodgeOptions& h)
{
    auto M = grid(g, N, walls);
    const auto V1 = M->space(1, Orientation::Straight), VD = V1->dual_space(), V2 = M->space(2, Orientation::Straight);
    const auto starE = HodgeStar::create(VD, h), starB = HodgeStar::create(V2, h), starD = HodgeStar::create(V1, h);
    const auto d = ExteriorDerivative::create(V1), dt = ExteriorDerivative::create(starB->range());
    std::function<Real(const Form&, const Form&)> P1, P2;
    if (h.is_cross_paired()) {
        P1 = [p = CrossPairing::create(VD, h)](const Form& a, const Form& b) { return PetscRealPart((*p)(a, b)); };
        P2 = [p = CrossPairing::create(V2, h)](const Form& a, const Form& b) { return PetscRealPart((*p)(a, b)); };
    } else {
        P1 = [p = TopologicalPairing::create(VD)](const Form& a, const Form& b) { return PetscRealPart((*p)(a, b)); };
        P2 = [p = TopologicalPairing::create(V2)](const Form& a, const Form& b) { return PetscRealPart((*p)(a, b)); };
    }
    IS wall = nullptr;
    if (walls) wall = V1->boundary_indices(BoundaryRegion::all());
    auto pec = [&](Form& f) { if (wall) VecISSet(f.global_vec(), wall, 0); };
    auto E_of = [&](const Form& D) { Form E = (*starE)(D); pec(E); return E; };
    auto rhsD = [&](const Form& H) { Form r = (*dt)(H); pec(r); return r; };

    PetscRandom rnd;
    PetscRandomCreate(PETSC_COMM_WORLD, &rnd);
    PetscRandomSetInterval(rnd, -1, 1);
    Form D = VD->zeros(), B = V2->zeros();
    VecSetRandom(D.global_vec(), rnd), VecSetRandom(B.global_vec(), rnd);
    PetscRandomDestroy(&rnd);
    pec(D);
    Out r{};
    {
        const Form E = E_of(D), H = (*starB)(B);
        const Form dD = rhsD(H), dE = (*d)(E);
        const Real a = P1(dD, E), b = -P2(dE, H);
        r.rate = std::abs(a + b) / (std::abs(a) + std::abs(b));
    }
    // lambda_max of D -> d~ star d star~ D up to sign.
    Real lam = 0;
    for (int i = 0; i < (std::getenv("ITS") ? std::atoi(std::getenv("ITS")) : 150); ++i) {
        D.scale(1 / D.norm2());
        Form y = rhsD((*starB)((*d)(E_of(D))));
        lam = y.norm2();
        D = std::move(y);
    }
    r.cfl = 2 / std::sqrt(lam) * static_cast<Real>(N);

    const Real ka = annulus_k();
    auto mode = [&](std::span<const Real> x, std::span<Scalar> v) {
        if (g == 'a') {
            const Real rr = std::hypot(x[0], x[1]);
            v[0] = v[1] = 0, v[2] = cross(ka, rr) * std::sin(2 * std::atan2(x[1], x[0]));
        } else if (walls) {
            const Real sx = std::sin(pi * x[0]), sy = std::sin(pi * x[1]), sz = std::sin(pi * x[2]);
            const Real cx = std::cos(pi * x[0]), cy = std::cos(pi * x[1]), cz = std::cos(pi * x[2]);
            v[0] = cx * sy * sz, v[1] = -2 * sx * cy * sz, v[2] = sx * sy * cz;
        } else {
            const Real c = std::cos(2 * pi * (x[0] + x[1]));
            v[0] = c, v[1] = -c, v[2] = c;
        }
    };
    const Real exact = g == 'a' ? ka * ka : walls ? 3 * pi * pi : 8 * pi * pi;
    {
        Form E = V1->from_function(mode, FieldKind::OneForm, Quadrature{6});
        pec(E);
        const Form D0 = (*starD)(E);
        const Form dE = (*d)(E);
        r.lam = std::abs(std::abs(P2(dE, (*starB)(dE)) / P1(D0, E)) / exact - 1);
        { Form a = (*starE)(D0); }
        const PetscInt k0 = ksp_solves();
        const auto t0 = std::chrono::steady_clock::now();
        const int reps = 5;
        for (int i = 0; i < reps; ++i) { Form a = (*starE)(D0); Form b = (*starB)(dE); }
        r.ms = 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() / reps;
        r.ksp = double(ksp_solves() - k0) / reps;
    }
    if (wall) ISDestroy(&wall);
    return r;
}
} // namespace

int main(int argc, char** argv)
{
    std::vector<std::string> cases;
    const PetscInt N1 = std::atoi(argv[1]), N2 = std::atoi(argv[2]);
    for (int i = 3; i < argc; ++i) cases.push_back(argv[i]);
    int one = 1;
    if (PetscInitialize(&one, &argv, nullptr, nullptr)) return 1;
    PetscLogDefaultBegin();
    if (cases.empty()) cases = {"up", "uw", "sp", "sw", "wp", "ww", "aw"};
    std::vector<Pair> p;
    auto add = [&](std::string n, HodgeOptions o, bool dual = false) {
        if (dual) o.sparse_from[1] = Complex::Dual;
        p.push_back({n + (dual ? " E-dual" : ""), o});
    };
    add("diagonal", {});
    for (bool dual : {false, true}) {
        add("whitney", HodgeOptions::galerkin(), dual);
        add("disc-geometric", HodgeOptions::discrete_geometric(), dual);
        add("metric-averaged", HodgeOptions::metric_averaged(), dual);
    }
    for (int o : {4, 6}) {
        const std::string n = std::to_string(o);
        add("pam" + n, HodgeOptions::high_order(o, HighOrderVariant::Pam));
        add("full" + n, HodgeOptions::high_order(o, HighOrderVariant::Full));
        add("sbp" + n, HodgeOptions::high_order(o, HighOrderVariant::Sbp));
        add("mgd" + n, HodgeOptions::mgd(o));
        add("mgd" + n, HodgeOptions::mgd(o), true);
        add("mgd-cross" + n, HodgeOptions::mgd(o, GalerkinVariant::CrossPaired), true);
        add("mgd-cross" + n, HodgeOptions::mgd(o, GalerkinVariant::CrossPaired));
        add("colloc-cross" + n, HodgeOptions::collocation(o));
        add("colloc-mass" + n, HodgeOptions::collocation(o, CollocationVariant::Mass));
        add("colloc-split" + n, HodgeOptions::collocation(o, CollocationVariant::Mass, MetricStencil::Split));
        add("colloc-cross" + n, HodgeOptions::collocation(o), true);
    }
    for (const auto& c : cases) {
        std::printf("\n%s: N = %d, %d\n%-24s %9s %9s %9s %6s %6s %5s %8s\n", c.c_str(), int(N1), int(N2), "star", "rate", "lam N1", "lam N2", "order", "cfl", "ksp", "ms");
        for (const auto& s : p) {
            if (const char* f = std::getenv("STARS"); f && (std::string(",") + f + ",").find("," + s.name + ",") == std::string::npos) continue;
            std::printf("%-24s ", s.name.c_str()), std::fflush(stdout);
            PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
            try {
                const Out a = measure(c[0], N1, c[1] == 'w', s.o), b = measure(c[0], N2, c[1] == 'w', s.o);
                std::printf("%9.1e %9.2e %9.2e %6.2f %6.3f %5.1f %8.2f\n", b.rate, a.lam, b.lam,
                            std::log(a.lam / b.lam) / std::log(double(N2) / double(N1)), b.cfl, b.ksp, b.ms);
            } catch (const std::exception& e) {
                std::string w = e.what();
                std::replace(w.begin(), w.end(), '\n', ' ');
                std::printf("- %.170s\n", w.c_str());
            }
            std::fflush(stdout);
            PetscPopErrorHandler();
        }
    }
    PetscFinalize();
    return 0;
}
