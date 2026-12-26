// Time-domain runs of  B' = -dE, D' = d~H  with DecLib++'s Hodge stars and GEMINA's staggered splittings, on the Yee
// layout. Companion of maxwell_star_probe.cpp (same grids and modes); see main() for the usage.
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


using Steps = std::vector<std::pair<int, Real>>; // (0: kick B, 1: drift D)
Steps compose(const std::vector<Real>& w)
{
    Steps s;
    Real carry = 0;
    for (Real x : w) s.push_back({0, carry + x / 2}), s.push_back({1, x}), carry = x / 2;
    s.push_back({0, carry});
    return s;
}
Steps scheme(const std::string& n) // the coefficients of GEMINA's src/time/staggered.cpp
{
    if (n == "sv") return compose({1});
    if (n == "yoshida4") { const Real w = 1 / (2 - std::cbrt(2.)); return compose({w, 1 - 2 * w, w}); }
    if (n == "kahan-li6") {
        const std::vector<Real> h{.39216144400731413928, .33259913678935943860, -.70624617255763935981, .082213596293550800230, .79854399093482996340};
        std::vector<Real> w(h);
        for (int i = 3; i >= 0; --i) w.push_back(h[i]);
        return compose(w);
    }
    auto splitting = [](std::vector<Real> k, Real mid, std::vector<Real> d) {
        const std::size_t m = k.size();
        k.push_back(mid);
        for (std::size_t i = m; i-- > 0;) k.push_back(k[i]);
        const std::size_t l = d.size();
        for (std::size_t i = l; i-- > 0;) d.push_back(d[i]);
        Steps s;
        for (std::size_t i = 0; i < k.size(); ++i) { s.push_back({0, k[i]}); if (i < d.size()) s.push_back({1, d[i]}); }
        return s;
    };
    if (n == "blanes-moan4") return splitting({0.0792036964311957, 0.353172906049774, -0.0420650803577195}, 0.2193769557534996, {0.209515106613362, -0.143851773179818, 0.434336666566456});
    if (n == "blanes-moan6") return splitting({0.0502627644003922, 0.413514300428344, 0.0450798897943977, -0.188054853819569, 0.54196067845078}, -0.7255255585086897, {0.148816447901042, -0.132385865767784, 0.067307604692185, 0.432666402578175, -0.016404589403618});
    throw std::runtime_error("scheme " + n);
}

HodgeOptions star_options(std::string n)
{
    HodgeOptions o;
    const bool dual = n.size() > 5 && n.substr(n.size() - 5) == "-dual";
    if (dual) n.resize(n.size() - 5);
    const int p = std::isdigit(static_cast<unsigned char>(n.back())) ? n.back() - '0' : 0;
    if (n == "diagonal") o = {};
    else if (n == "whitney") o = HodgeOptions::galerkin();
    else if (n == "geometric") o = HodgeOptions::discrete_geometric();
    else if (n == "averaged") o = HodgeOptions::metric_averaged();
    else if (n.rfind("pam", 0) == 0) o = HodgeOptions::high_order(p, HighOrderVariant::Pam);
    else if (n.rfind("full", 0) == 0) o = HodgeOptions::high_order(p, HighOrderVariant::Full);
    else if (n.rfind("sbp", 0) == 0) o = HodgeOptions::high_order(p, HighOrderVariant::Sbp);
    else if (n.rfind("mgd", 0) == 0) o = HodgeOptions::mgd(p);
    else if (n.rfind("colloc", 0) == 0) o = HodgeOptions::collocation(p, CollocationVariant::Mass);
    else if (n.rfind("crosscol", 0) == 0) o = HodgeOptions::collocation(p);
    else throw std::runtime_error("star " + n);
    if (dual) o.sparse_from[1] = Complex::Dual;
    return o;
}

struct Maxwell {
    char g; PetscInt N; bool walls; HodgeOptions h;
    std::shared_ptr<const DiscreteManifold> M;
    SpacePtr V1, VD, V2;
    std::shared_ptr<const HodgeStar> starE, starB, starD;
    std::shared_ptr<const ExteriorDerivative> d, dt;
    std::function<Real(const Form&, const Form&)> P1, P2;
    IS wall = nullptr;
    Real sD = 1; // sign of D' = sD d~ H
    Maxwell(char g_, PetscInt N_, bool w, HodgeOptions h_, Real rtol) : g(g_), N(N_), walls(w), h(h_)
    {
        if (rtol > 0) h.inverse_solver.rtol = rtol;
        M = grid(g, N, walls);
        V1 = M->space(1, Orientation::Straight), VD = V1->dual_space(), V2 = M->space(2, Orientation::Straight);
        starE = HodgeStar::create(VD, h), starB = HodgeStar::create(V2, h), starD = HodgeStar::create(V1, h);
        d = ExteriorDerivative::create(V1), dt = ExteriorDerivative::create(starB->range());
        if (h.is_cross_paired()) {
            P1 = [p = CrossPairing::create(VD, h)](const Form& a, const Form& b) { return PetscRealPart((*p)(a, b)); };
            P2 = [p = CrossPairing::create(V2, h)](const Form& a, const Form& b) { return PetscRealPart((*p)(a, b)); };
        } else {
            P1 = [p = TopologicalPairing::create(VD)](const Form& a, const Form& b) { return PetscRealPart((*p)(a, b)); };
            P2 = [p = TopologicalPairing::create(V2)](const Form& a, const Form& b) { return PetscRealPart((*p)(a, b)); };
        }
        if (walls) wall = V1->boundary_indices(BoundaryRegion::all());
    }
    ~Maxwell() { if (wall) ISDestroy(&wall); }
    void pec(Form& f) const { if (wall) VecISSet(f.global_vec(), wall, 0); }
    // E from D. Without walls: the star. With walls, 'projected' is E = P M^-1 P D (the formula that GEMINA uses with the
    // diagonal star) and 'essential' solves (P M P) E = P D, the Galerkin treatment of tangential E = 0. They agree
    // when M does not couple wall edges to interior ones.
    bool essential = true, coupled = true;
    Vec sg = nullptr, dg = nullptr, dgw = nullptr;
    mutable long solves = 0, iterations = 0;
    Form E(const Form& D) const
    {
        if (!walls || !essential || !coupled) { Form e = (*starE)(D); pec(e); return e; }
        return dual_sparse() ? E_schur(D) : E_cg(D);
    }
    bool dual_sparse() const
    {
        if (h.scheme == HodgeScheme::HighOrder && h.variant != HighOrderVariant::Sbp) return true;
        return h.sparse_from[1] && *h.sparse_from[1] == Complex::Dual;
    }
    Form precond(const Form& r) const
    {
        if (g == 'u' && h.scheme == HodgeScheme::Galerkin) { Form z = (*starE)(r); pec(z); return z; } // exact tensor solve
        Form z = V1->zeros();
        VecPointwiseMult(z.global_vec(), r.global_vec(), sg);
        VecPointwiseDivide(z.global_vec(), z.global_vec(), dg);
        return z;
    }
    Form E_cg(const Form& D) const
    {
        Form e = V1->zeros(), r0 = VD->zeros();
        r0.axpy(1, D), pec(r0);
        Form z = precond(r0), p = V1->zeros();
        p.axpy(1, z);
        Real rho = P1(r0, z);
        const Real stop = rho * tol * tol;
        ++solves;
        for (int i = 0; i < 500 && std::abs(rho) > std::abs(stop) && rho != 0; ++i) {
            Form q = (*starD)(p);
            pec(q);
            const Real al = rho / P1(q, p);
            e.axpy(al, p), r0.axpy(-al, q);
            z = precond(r0);
            const Real n = P1(r0, z);
            p.scale(n / rho), p.axpy(1, z);
            rho = n, ++iterations;
        }
        return e;
    }
    Form E_schur(const Form& D) const // the wall values of D that make the wall values of E vanish
    {
        Form Dt = VD->zeros();
        Dt.axpy(1, D), pec(Dt);
        Form e = (*starE)(Dt);
        auto wall_part = [&](const Form& f, const SpacePtr& V) { Form i = V->zeros(), w = V->zeros(); i.axpy(1, f), pec(i); w.axpy(1, f), w.axpy(-1, i); return w; };
        auto pre = [&](const Form& f) { Form z = VD->zeros(); VecPointwiseMult(z.global_vec(), f.global_vec(), sg); VecPointwiseDivide(z.global_vec(), z.global_vec(), dgw); return z; };
        Form r0 = wall_part(e, V1);
        r0.scale(-1);
        Form z = pre(r0), p = VD->zeros(), x = VD->zeros();
        p.axpy(1, z);
        Real rho = P1(z, r0);
        const Real ref = std::abs(P1(Dt, e)) * tol * tol;
        ++solves;
        for (int i = 0; i < 500 && std::abs(rho) > ref && rho != 0; ++i) {
            Form q = wall_part((*starE)(p), V1);
            const Real al = rho / P1(p, q);
            x.axpy(al, p), r0.axpy(-al, q);
            z = pre(r0);
            const Real n = P1(z, r0);
            p.scale(n / rho), p.axpy(1, z);
            rho = n, ++iterations;
        }
        Dt.axpy(1, x);
        e = (*starE)(Dt);
        pec(e);
        return e;
    }
    Real tol = 1e-12;
    void prepare() // is the wall coupled to the interior? diagonals for Jacobi
    {
        if (!walls) return;
        VecDuplicate(V1->zeros().global_vec(), &sg), VecCopy(TopologicalPairing::signs(*VD), sg);
        VecDuplicate(sg, &dg), VecSet(dg, 1), VecDuplicate(sg, &dgw), VecSet(dgw, 1);
        auto diag = [](const LinearOperator& op, Vec d) { Mat A = op.assemble(); MatGetDiagonal(A, d); VecAbs(d); MatDestroy(&A); };
        const bool ds = dual_sparse();
        if (ds) diag(*starE, dgw); else if (h.scheme != HodgeScheme::Diagonal && !(g == 'u' && h.scheme == HodgeScheme::Galerkin)) diag(*starD, dg);
        Form a = V1->zeros(), b = VD->zeros();
        random(a), random(b), pec(a), pec(b);
        Form x = ds ? (*starE)(b) : V1->zeros(), y = ds ? VD->zeros() : (*starD)(a);
        Form xi = V1->zeros(), yi = VD->zeros();
        xi.axpy(1, x), yi.axpy(1, y), pec(xi), pec(yi);
        xi.axpy(-1, x), yi.axpy(-1, y);
        coupled = ds ? xi.norm2() > 1e-12 * x.norm2() : yi.norm2() > 1e-12 * y.norm2();
    }
    Form H(const Form& B) const { return (*starB)(B); }
    Form Bdot(const Form& D) const { Form r = (*d)(E(D)); r.scale(-1); return r; }
    Form Ddot(const Form& B) const { Form r = (*dt)(H(B)); pec(r); r.scale(sD); return r; }
    Real energy(const Form& D, const Form& B) const { return (std::abs(P1(D, E(D))) + std::abs(P2(B, H(B)))) / 2; }
    void random(Form& f) const
    {
        PetscRandom r;
        PetscRandomCreate(PETSC_COMM_WORLD, &r), PetscRandomSetInterval(r, -1, 1), VecSetRandom(f.global_vec(), r), PetscRandomDestroy(&r);
    }
    Real omega_max(int its) const // power iteration, about 1 % low after 60 steps
    {
        Form D = VD->zeros();
        random(D), pec(D);
        D = Ddot(Bdot(D));
        Real lam = 0;
        for (int i = 0; i < its; ++i) { D.scale(1 / D.norm2()); Form y = Ddot(Bdot(D)); lam = y.norm2(); D = std::move(y); }
        return std::sqrt(lam);
    }
};

void set_sign(Maxwell& m)
{
    // D' = +- d~ H by the orientation conventions: the sign for which D -> Ddot(Bdot(D)) is negative.
    Form D = m.VD->zeros();
    m.random(D), m.pec(D);
    m.sD = 1;
    const Form y = m.Ddot(m.Bdot(D));
    const Real a = m.P1(y, m.E(D)), b = m.P1(D, m.E(D));
    if (a * b > 0) m.sD = -1;
}

void step(const Maxwell& m, const Steps& s, Real dt, Form& D, Form& B)
{
    for (const auto& [g, c] : s) {
        if (g == 0) B.axpy(c * dt, m.Bdot(D));
        else D.axpy(c * dt, m.Ddot(B));
    }
}
} // namespace

// td run    grid walls N star scheme frac periods [rtol]   errors of E and B of one exact standing mode
// td random grid walls N star scheme frac steps            random fields: energy over time
// frac: dt as a fraction of 2 / omega_max (the limit of Stoermer-Verlet) times the number of drifts of the scheme
int main(int argc, char** argv)
{
    std::vector<std::string> a(argv, argv + argc);
    int one = 1;
    if (PetscInitialize(&one, &argv, nullptr, nullptr)) return 1;
    PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
    try {
        const char g = a[2][0];
        const bool walls = a[3] == "w";
        const PetscInt N = std::stoi(a[4]);
        const Steps s = scheme(a[6]);
        const Real frac = std::stod(a[7]);
        const Real rtol = argc > 9 ? std::stod(a[9]) : 0;
        Maxwell m(g, N, walls, star_options(a[5]), rtol);
        if (rtol > 0) m.tol = rtol;
        if (const char* w = std::getenv("WALL")) m.essential = std::string(w) != "projected";
        if (!m.h.is_cross_paired()) m.prepare(); else m.coupled = false;
        set_sign(m);
        const Real wmax = m.omega_max(60);
        int drifts = 0;
        for (auto& x : s) drifts += x.first == 1;
        Real dt = frac * 2 / wmax * drifts;
        if (a[1] == "random") {
            const int steps = std::stoi(a[8]);
            Form D = m.VD->zeros(), B = m.V2->zeros(), z = m.VD->zeros();
            m.random(z), m.pec(z);
            B = m.Bdot(z);           // dB = 0
            { Form b = m.V2->zeros(); b.axpy(1, B); D = m.Ddot(b); } // dD = 0
            { const Real q = std::sqrt(std::abs(m.P2(B, m.H(B))) / std::abs(m.P1(D, m.E(D)))); D.scale(q); }
            const Real e0 = m.energy(D, B);
            auto shadow = [&] { const Form bd = m.Bdot(D); return m.energy(D, B) - dt * dt / 8 * std::abs(m.P2(bd, m.H(bd))); };
            const Real s0 = shadow();
            for (int n = 0; n <= steps; ++n) {
                if (n % std::max(1, steps / 50) == 0) {
                    const Real e = m.energy(D, B);
                    std::printf("random %s %d %s %s %.3f %d %.8e %.8e %.3e\n", (a[2] + a[3]).c_str(), int(N), a[5].c_str(), a[6].c_str(), frac, n, e / e0, shadow() / s0 - 1, (*ExteriorDerivative::create(m.V2))(B).norm2());
                    std::fflush(stdout);
                    if (!(e / e0 < 1e12)) break;
                }
                step(m, s, dt, D, B);
            }
        } else {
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
            const Real w = g == 'a' ? ka : walls ? std::sqrt(3.) * pi : std::sqrt(8.) * pi;
            Form E0 = m.V1->from_function(mode, FieldKind::OneForm, Quadrature{8});
            m.pec(E0);
            Form B1 = (*m.d)(E0); // B(t) = -B1 sin(w t) / w exactly (Stokes)
            Form D = (*m.starD)(E0), B = m.V2->zeros();
            m.pec(D);
            Form e00 = m.E(D);
            e00.axpy(-1, E0);
            const Real init = e00.norm2() / E0.norm2(); // 0 unless the wall treatment is inconsistent
            const Real T = std::stod(a[8]) * 2 * pi / w;
            const int steps = static_cast<int>(std::ceil(T / dt));
            dt = T / steps;
            const Real e0 = m.energy(D, B);
            Real drift = 0;
            const int every = std::max(1, steps / 16);
            Real tm = 0;
            for (int n = 0; n < steps; ++n) {
                const auto t0 = std::chrono::steady_clock::now();
                step(m, s, dt, D, B);
                tm += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (n % every == 0) drift = std::max(drift, std::abs(m.energy(D, B) / e0 - 1));
            }
            Form e = m.E(D);
            e.axpy(-std::cos(w * T), E0);
            const Real eE = e.norm2() / E0.norm2();
            Form b = m.V2->zeros();
            b.axpy(1, B), b.axpy(std::sin(w * T) / w, B1);
            const Real eB = b.norm2() / (B1.norm2() / w);
            const Real divB = (*ExteriorDerivative::create(m.V2))(B).norm2() / B.norm2();
            std::printf("run %s %d %s %s %.3f %d %.4e %.4e %.4e %.2e %.4f %.4f %.2e %.1e %d %.1f\n", (a[2] + a[3]).c_str(), int(N), a[5].c_str(), a[6].c_str(), frac, steps, eE, eB, std::sqrt((eE * eE + eB * eB) / 2), drift, wmax / N, tm, divB, init, m.walls && m.essential && m.coupled, m.solves ? double(m.iterations) / m.solves : 0.);
        }
    } catch (const std::exception& e) {
        std::string w = e.what();
        std::replace(w.begin(), w.end(), '\n', ' ');
        std::printf("refused %s %s %s %s %.200s\n", (a[2] + a[3]).c_str(), a[4].c_str(), a[5].c_str(), a[6].c_str(), w.c_str());
    }
    PetscPopErrorHandler();
    PetscFinalize();
    return 0;
}
