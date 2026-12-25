// Measurements of L_X on k-forms in 2D for the advection report (one rank).
//
//   kform_study operator  <schemes> <grids> <N,N,...>   errors of L_X on a smooth and on a constant form
//   kform_study transport <schemes> <grids> <N,N,...>   loop, patch, disc (0-form and density), moved one period
//   kform_study swirl     <schemes> <grids> <N,N,...>   the same forms in LeVeque's reversing swirl, T = 1.5
//   kform_study through   <schemes> <grids> <N,N,...>   the same forms entering and leaving an open box
//   kform_study annulus   <schemes> annulus <N,N,...>   the same forms, one turn in a full annulus with walls
//   kform_study cost      <schemes> <grids> <N,N,...>   seconds per application of L_X
//   kform_study line      <schemes> line    <N>         1D: the Jiang-Shu profile and a square wave, 0- and 1-forms
//   kform_study wave      <schemes> <grids> <N,N,...>   a smooth form in an open box, inflow data from the exact solution
//   kform_study wall      <schemes> wall    <N>         a channel: a constant form with inflow data zero, what is left at t = 2
//
// Schemes are DecLib++'s study specs (tests/recon_spec.hpp) with "/<token>": u4, u6 (velocity order), block,
// pos (positive bound), local, star, wide, relaxed, global (bounds of a density against the volume form), geo
// (geometric carrier), ownwall and stage (inflow data, see Problem::inflow() and run_wave()), vec (velocity as a vector at points; mode operator), mono, monosmooth (local bounds of 0-forms,
// strict and with smooth extrema), smooth (bounds of a density that keep smooth extrema), fct (the flux limiter of a
// density for the step, with fctsmooth its smooth extrema). Output: comma-separated values with a header. With KFORM_FIELDS=<prefix>, transport and
// line also write the final values. KFORM_EXPLAIN=1 makes cost print how DecLib++ evaluates the operator. KFORM_COURANT=<number> changes the step (default 0.8, on mapped grids 0.5).
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

#include "mapped_common.hpp"
#include "recon_spec.hpp"

using namespace declib;
namespace mp = test::mapped;
using In = std::span<const Real>;
using Out = std::span<Scalar>;

namespace {

constexpr Real pi = test::pi;

struct Scheme {
    std::string name;
    ExtrusionScheme::Options options;
    bool volume = false, vector = false, step_limited = false;
    bool stage_data = false; // see run_wave()
    bool own_wall = false; // see Problem::inflow()
    RatioBounds step_bounds = RatioBounds::Local;
    Real lower = -std::numeric_limits<Real>::infinity(), upper = std::numeric_limits<Real>::infinity();
};

Scheme parse(const std::string& spec)
{
    Scheme s{spec, {}};
    std::stringstream in(spec);
    std::string token;
    std::getline(in, token, '/');
    test::apply_recon_spec(token, s.options);
    while (std::getline(in, token, '/')) {
        auto& o = s.options;
        if (token == "u4") o.velocity_order = 4;
        else if (token == "u6") o.velocity_order = 6;
        else if (token == "block") o.stencil = ExtrusionStencil::Block;
        else if (token == "vec") s.vector = true;
        else if (token == "geo") o.geometric_carrier = true;
        else if (token == "pos") o.bound = FaceBound::Positive;
        else if (token == "stage") s.stage_data = true;
        else if (token == "ownwall") s.own_wall = true;
        else if (token == "mono") o.bound = FaceBound::Monotone;
        else if (token == "monosmooth") o.bound = FaceBound::SmoothExtrema;
        else if (token == "fct" || token == "fctsmooth") {
            s.step_limited = true;
            if (token == "fctsmooth") s.step_bounds = RatioBounds::SmoothExtrema;
        }
        else if (token == "smooth" || token == "local" || token == "star" || token == "wide" || token == "relaxed" || token == "global") {
            s.volume = true;
            if (token == "star") o.ratio_neighbourhood = RatioNeighbourhood::Star;
            if (token == "wide") o.ratio_neighbourhood = RatioNeighbourhood::Block;
            if (token == "smooth") o.ratio_bounds = RatioBounds::SmoothExtrema;
            if (token == "relaxed") o.ratio_bounds = RatioBounds::Relaxed;
            if (token == "global") o.ratio_bounds = RatioBounds::Global;
            s.lower = 0;
            s.upper = 1;
        }
        else throw std::invalid_argument("unknown token " + token);
    }
    return s;
}

// Where a form lives: its orientation, and the complex its cells belong to.
struct Case {
    const char* name;
    Orientation orientation;
    GridMapping mapping;
};
const std::vector<Case>& cases()
{
    static const std::vector<Case> c{{"straight-primal", Orientation::Straight, GridMapping::straight_on_primal()},
                                     {"straight-dual", Orientation::Straight, GridMapping::twisted_on_primal()},
                                     {"twisted-primal", Orientation::Twisted, GridMapping::twisted_on_primal()},
                                     {"twisted-dual", Orientation::Twisted, GridMapping::straight_on_primal()}};
    return c;
}

// The step: dt times the largest |u| + |v| over the reference cell width.
Real courant(const std::string& g)
{
    if (const char* c = std::getenv("KFORM_COURANT")) return std::atof(c);
    return g == "box" || g == "box-open" ? 0.8 : 0.5;
}

bool is_open(const std::string& g) { return g.find("open") != std::string::npos || g == "quarter" || g == "annulus"; }

std::shared_ptr<const DiscreteManifold> make_grid(const std::string& g, PetscInt N, const GridMapping& m, int w)
{
    const auto wavy = mp::per_point(2, [](const Real* xi, Real* x) {
        x[0] = xi[0] + 0.05 * std::sin(2 * pi * xi[1]);
        x[1] = xi[1] + 0.05 * std::sin(2 * pi * xi[0]);
    }, 2);
    const std::array<PetscInt, 3> cells{N, N, 1};
    if (g == "line") return test::make_box_manifold(1, {N, 1, 1}, {1, 1, 1}, {true, true, true}, m, w);
    if (g == "channel") return test::make_box_manifold(2, {N, 8, 1}, {1, 1, 1}, {false, true, true}, m, w);
    if (g == "box") return test::make_box_manifold(2, cells, {1, 1, 1}, {true, true, true}, m, w);
    if (g == "box-open") return test::make_box_manifold(2, cells, {1, 1, 1}, {false, false, true}, m, w);
    if (g == "wavy") return mp::analytic_manifold(2, {true, true, true}, [&](auto& o) { o.map = wavy; }, cells, m, w);
    if (g == "wavy-open") return mp::analytic_manifold(2, {false, false, true}, [&](auto& o) { o.map = wavy; }, cells, m, w);
    if (g == "quarter") // r in [1, 2], a quarter turn, all four sides open
        return mp::analytic_manifold(2, {false, false, true}, [](auto& o) { o.map = mp::polar(2); mp::annulus(2, o); }, cells, m, w);
    if (g == "annulus") // the whole turn; cells of aspect ratio about one at r = 1.5 would need 9.4 N in angle
        return mp::analytic_manifold(2, {false, true, true}, [](auto& o) {
            o.map = mp::polar(2);
            mp::annulus(2, o);
            o.lengths[1] = 2 * pi;
        }, {N, 8 * N, 1}, m, w);
    if (g == "jitter")
        return mp::polynomial_manifold(2, {true, true, true}, mp::per_point(2, [N](const Real* xi, Real* x) {
            const long i = ((std::lround(xi[0] * N) % N) + N) % N, j = ((std::lround(xi[1] * N) % N) + N) % N;
            const auto h = [&](long c) {
                const double s = std::sin(12.9898 * i + 78.233 * j + 37.7 * c) * 43758.5453;
                return 2 * (s - std::floor(s)) - 1;
            };
            x[0] = xi[0] + 0.25 / N * h(0);
            x[1] = xi[1] + 0.25 / N * h(1);
        }, 2), [](auto& o) { o.degree = 1; }, cells, m, w);
    throw std::invalid_argument("unknown grid " + g);
}

std::vector<Real> values(const Form& q)
{
    const PetscScalar* p;
    PetscInt n;
    VecGetLocalSize(q.global_vec(), &n);
    VecGetArrayRead(q.global_vec(), &p);
    std::vector<Real> v(p, p + n);
    VecRestoreArrayRead(q.global_vec(), &p);
    return v;
}

// A form g(x) (1, 1/2) dx^I: g for 0-forms and densities, g dx + g/2 dy for 1-forms.
FormFunction with_components(int k, std::function<Real(Real, Real)> g)
{
    return [=](In x, Out v) {
        v[0] = g(x[0], x.size() > 1 ? x[1] : 0);
        if (k == 1 && v.size() > 1) v[1] = 0.5 * v[0];
    };
}

struct Problem { // X is held by reference by the operators: a Problem is not moved.
    std::shared_ptr<const ExtrusionScheme> scheme;
    std::shared_ptr<const DiscreteManifold> M;
    SpacePtr velocities, V;
    std::shared_ptr<const Form> step;
    int k;
    Problem(const Scheme& s, const std::string& g, PetscInt N, int degree, const Case& c)
        : scheme(ExtrusionScheme::create(s.options)),
          M(make_grid(g, N, c.mapping, std::max(scheme->stencil_width() + 1, 3))),
          velocities(s.vector ? M->space(0, Orientation::Straight, Bundle::tangent(2)) : M->space(M->dimension() - 1, Orientation::Twisted)),
          V(M->space(degree, c.orientation)), k(degree)
    {
    }
    Problem(const Problem&) = delete;
    Form form(const FormFunction& f, int points) const { return test::from_components(V, f, {points}); }
    // Inflow data f. A primal-hosted form with k < n has cells in the wall, and the data have values there too.
    // d alpha on the first cells outside is taken from the data alone; with own_wall it uses the form's own wall
    // values, so a wall value that differs from the data is transported away.
    void inflow(Form& a, const FormFunction& f, int points, bool own_wall = false) const
    {
        a.set_exterior_values(f, test::components_kind(*V), {points});
        if (own_wall && k < M->dimension() && V->cells().complex == Complex::Primal) {
            Vec e = a.exterior_vec_mut();
            DMGlobalToLocal(V->dm(), a.global_vec(), INSERT_VALUES, e); // leaves the cells outside alone
        }
    }
    // dt: the size of the Euler steps, for the flux limiter (densities; other forms are not limited by it).
    std::shared_ptr<const LieDerivative> lie(const Scheme& s, const Form& X, Real dt = 0)
    {
        LieOptions o;
        if (s.step_limited && k == M->dimension()) {
            LimitedFluxOptions f;
            f.bounds = s.step_bounds;
            f.lower = 0;
            f.upper = 1;
            o.flux_limiter = LimitedFlux::create(V, f);
            step = std::make_shared<const Form>(o.flux_limiter->steps()->form(std::vector<Scalar>{dt}));
            o.time_step = step.get();
        }
        if (s.volume) o.mixing_ratio = MixingRatio::volume(s.lower, s.upper);
        return LieDerivative::create(X, V, scheme, o);
    }
};

Form flux(const Problem& p, const FormFunction& u, bool open)
{
    const bool points = p.velocities->type().degree == 0 && p.M->dimension() > 1;
    const FieldKind kind = points ? FieldKind::Components : FieldKind::NMinusOneForm;
    Form X = points ? p.velocities->from_function(u, kind, {6}) : p.velocities->from_vector_field(u, kind, {6});
    if (open) X.set_exterior_values(u, kind, {6});
    return X;
}

// ---- L_X on a smooth and on a constant form --------------------------------------------------------------------

constexpr Real U0 = 1, U1 = 0.6;
Real smooth(Real x, Real y) { return 1.5 + std::sin(2 * pi * x) * std::cos(2 * pi * y); }
Real lie_smooth(Real x, Real y)
{
    return 2 * pi * (U0 * std::cos(2 * pi * x) * std::cos(2 * pi * y) - U1 * std::sin(2 * pi * x) * std::sin(2 * pi * y));
}

// Farther than 1/8 from every open side.
bool inside(const std::string& g, Real x, Real y)
{
    Real a = x, b = y;
    if (g == "quarter") {
        a = std::hypot(x, y) - 1;
        b = std::atan2(y, x) / (pi / 2);
    }
    // The wavy box moves its sides by up to 0.05.
    const Real d = g == "wavy-open" ? 0.175 : 0.125;
    return !is_open(g) || (a > d && a < 1 - d && b > d && b < 1 - d);
}

void run_operator(const Scheme& s, const std::string& g, const std::vector<int>& Ns)
{
    const FormFunction u = [](In, Out v) { v[0] = U0; v[1] = U1; };
    for (int k = 0; k <= 2; ++k)
        for (const Case& c : cases())
            for (const int N : Ns) try {
                Problem p(s, g, N, k, c);
                const bool open = is_open(g);
                const Form X = flux(p, u, open);
                const auto L = p.lie(s, X);
                Form a = p.form(with_components(k, smooth), 6), one = p.form(with_components(k, [](Real, Real) { return 1; }), 6);
                if (open) {
                    p.inflow(a, with_components(k, smooth), 6);
                    p.inflow(one, with_components(k, [](Real, Real) { return 1; }), 6);
                }
                const Form exact = p.form(with_components(k, lie_smooth), 6);
                // Marks the cells of the interior; irrational slope, so that no edge has a zero value by accident.
                const Form mark = test::from_components(p.V, [&](In x, Out v) {
                    v[0] = inside(g, x[0], x[1]) ? 0 : 1;
                    if (k == 1) v[1] = v[0] * std::sqrt(7.0) * 0.3;
                }, {6});
                const auto r = values((*L)(a)), e = values(exact), w = values(mark), r1 = values((*L)(one)), v1 = values(one);
                Real max_all = 0, max_in = 0, l1_all = 0, l1_in = 0, ref = 0, ref1 = 0, steady = 0, size = 0;
                for (std::size_t i = 0; i < r.size(); ++i) {
                    const Real d = std::abs(r[i] - e[i]);
                    max_all = std::max(max_all, d);
                    l1_all += d;
                    if (std::abs(w[i]) < 1e-14) {
                        max_in = std::max(max_in, d);
                        l1_in += d;
                    }
                    ref = std::max(ref, std::abs(e[i]));
                    ref1 += std::abs(e[i]);
                    steady = std::max(steady, std::abs(r1[i]));
                    size = std::max(size, std::abs(v1[i]));
                }
                std::printf("%s,%s,%d,%s,%d,%.3e,%.3e,%.3e,%.3e,%.3e\n", g.c_str(), s.name.c_str(), k, c.name, N, max_all / ref,
                            l1_all / ref1, max_in / ref, l1_in / ref1, steady / size / N);
            }
            catch (const std::exception&) {
                std::printf("%s,%s,%d,%s,%d,refused,,,,\n", g.c_str(), s.name.c_str(), k, c.name, N);
                break;
            }
}

// ---- Transport ---------------------------------------------------------------------------------------------------

struct Datum {
    const char* name;
    int k;
    const Case* where;
};
const std::vector<Datum>& data()
{
    static const std::vector<Datum> d{{"loop", 1, &cases()[0]},
                                      {"patch", 1, &cases()[0]},
                                      {"disc", 0, &cases()[0]},
                                      {"density", 2, &cases()[2]}};
    return d;
}

constexpr Real radius = 0.3;

// The form named by `name`, centred at (x0, y0), at a point.
FormFunction shape(const std::string& name, Real x0, Real y0)
{
    return [=](In x, Out v) {
        const Real a = x[0] - x0, b = x[1] - y0, r = std::hypot(a, b);
        if (name == "loop") {
            v[0] = r < radius && r > 0 ? -a / r : 0;
            v[1] = r < radius && r > 0 ? -b / r : 0;
            return;
        }
        v[0] = r < radius ? 1 : 0;
        if (name == "patch") v[1] = 0.5 * v[0];
    };
}

Form initial(const Problem& p, const std::string& name, Real x0, Real y0)
{
    if (name != "loop") return p.form(shape(name, x0, y0), 8);
    const auto P = p.M->space(0, Orientation::Straight); // exact: differences of the potential
    return (*ExteriorDerivative::create(P))(P->from_function([=](In x, Out v) {
        v[0] = std::max<Real>(radius - std::hypot(x[0] - x0, x[1] - y0), 0);
    }));
}

// SSP-RK3 for q' = -rhs(q, t).
template <class Rhs>
void ssprk3(Form& q, Real t, Real dt, Rhs&& rhs)
{
    Form a = q.copy(), b = q.copy();
    a.axpy(-dt, rhs(q, t));
    VecCopy(a.global_vec(), b.global_vec());
    b.axpy(-dt, rhs(a, t + dt));
    b.scale(0.25).axpy(0.75, q);
    VecCopy(b.global_vec(), a.global_vec());
    a.axpy(-dt, rhs(b, t + dt / 2));
    q.scale(1. / 3).axpy(2. / 3, a);
}

void report(const char* mode, const std::string& g, const Scheme& s, const Datum& d, int N, const Problem& p, const Form& q,
            const Form& exact, const char* note = "")
{
    // For densities the cell means, so that ranges read as densities on every grid; cochains otherwise.
    std::vector<Real> v = values(q), e = values(exact), size(v.size(), 1);
    if (d.k == 2) size = values(p.form([](In, Out o) { o[0] = 1; }, 6));
    Real l1 = 0, n1 = 0, E = 0, E0 = 0, hi = -1e300, lo = 1e300, hi0 = -1e300, m = 0, m0 = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
        l1 += std::abs(v[i] - e[i]);
        n1 += std::abs(e[i]);
        E += v[i] * v[i] / size[i];
        E0 += e[i] * e[i] / size[i];
        const Real a = d.k == 1 ? std::abs(v[i]) : v[i] / size[i], b = d.k == 1 ? std::abs(e[i]) : e[i] / size[i];
        hi = std::max(hi, a);
        lo = std::min(lo, a);
        hi0 = std::max(hi0, b);
        m += v[i];
        m0 += e[i];
    }
    Real closed = 0;
    if (d.k == 1) closed = (*ExteriorDerivative::create(p.V))(q).norm_max();
    std::printf("%s,%s,%s,%s%s,%d,%.4e,%.4f,%.4f,%.3e,%.2e,%.2e\n", mode, g.c_str(), s.name.c_str(), d.name, note, N, l1 / n1,
                E / E0, hi / hi0, lo, closed, m0 != 0 ? std::abs(m - m0) / std::abs(m0) : 0);
    std::fflush(stdout);
    if (const char* prefix = std::getenv("KFORM_FIELDS")) {
        std::string file = s.name;
        for (char& ch : file)
            if (ch == '/' || ch == ':') ch = '_';
        std::ofstream out(std::string(prefix) + "-" + mode + "-" + g + "-" + d.name + note + "-" + file + ".txt");
        for (std::size_t i = 0; i < v.size(); ++i) out << v[i] << ' ' << e[i] << '\n';
    }
}

void refused(const char* mode, const std::string& g, const Scheme& s, const Datum& d, int N)
{
    std::printf("%s,%s,%s,%s,%d,refused,,,,,\n", mode, g.c_str(), s.name.c_str(), d.name, N);
}

void run_transport(const Scheme& s, const std::string& g, const std::vector<int>& Ns)
{
    for (const Datum& d : data())
        for (const int N : Ns) try {
            if ((s.volume || s.step_limited) && d.k != 2) continue;
            Problem p(s, g, N, d.k, *d.where);
            const Form X = flux(p, [](In, Out v) { v[0] = 1; v[1] = 1; }, false);
            const int steps = static_cast<int>(std::ceil(2 * N / courant(g)));
            const auto L = p.lie(s, X, 1. / steps);
            const Form q0 = initial(p, d.name, 0.5, 0.5);
            Form q = q0.copy();
            for (int n = 0; n < steps; ++n) ssprk3(q, 0, 1. / steps, [&](const Form& a, Real) { return (*L)(a); });
            report("transport", g, s, d, N, p, q, q0);
        }
        catch (const std::exception&) { refused("transport", g, s, d, N); }
}

void run_swirl(const Scheme& s, const std::string& g, const std::vector<int>& Ns)
{
    const Real T = 1.5;
    for (const Datum& d : data())
        for (const int N : Ns) try {
            if ((s.volume || s.step_limited) && d.k != 2) continue;
            Problem p(s, g, N, d.k, *d.where);
            // The flux is the difference of the stream function, so it is divergence-free to round-off. It scales
            // with cos(pi t / T): one operator for each sign.
            const auto P = p.M->space(0, Orientation::Twisted);
            const Form psi = P->from_function([](In x, Out v) {
                v[0] = std::pow(std::sin(pi * x[0]) * std::sin(pi * x[1]), 2) / pi;
            });
            const Form X = (*ExteriorDerivative::create(P))(psi);
            Form Y = X.copy();
            Y.scale(-1);
            const int steps = static_cast<int>(std::ceil(T * N * 2 / courant(g)));
            const auto Lp = p.lie(s, X, T / steps), Lm = p.lie(s, Y, T / steps);
            const Form q0 = initial(p, d.name, 0.5, 0.65);
            Form q = q0.copy();
            for (int n = 0; n < steps; ++n)
                ssprk3(q, n * T / steps, T / steps, [&](const Form& a, Real t) {
                    const Real c = std::cos(pi * t / T);
                    Form r = (*(c >= 0 ? Lp : Lm))(a);
                    r.scale(std::abs(c));
                    return r;
                });
            report("swirl", g, s, d, N, p, q, q0);
        }
        catch (const std::exception&) { refused("swirl", g, s, d, N); }
}

// The form starts outside the lower left corner, is centred in the box at t = 0.9 and has left at t = 1.8.
void run_through(const Scheme& s, const std::string& g, const std::vector<int>& Ns)
{
    for (const Datum& d : data())
        for (const int N : Ns) try {
            Problem p(s, g, N, d.k, *d.where);
            const Form X = flux(p, [](In, Out v) { v[0] = 1; v[1] = 1; }, true);
            const auto L = p.lie(s, X);
            const auto at = [&](Real t) { return shape(d.name, t - 0.4, t - 0.4); };
            Form q = initial(p, d.name, -0.4, -0.4);
            const Form centred = initial(p, d.name, 0.5, 0.5);
            const int half = static_cast<int>(std::ceil(0.9 * 2 * N / courant(g)));
            const Real dt = 0.9 / half;
            for (int n = 0; n < 2 * half; ++n) {
                ssprk3(q, n * dt, dt, [&](Form& a, Real t) {
                    p.inflow(a, at(t), 8, s.own_wall);
                    return (*L)(a);
                });
                if (n + 1 == half) report("through", g, s, d, N, p, q, centred, "-centred");
            }
            // What is left once the form has gone, relative to the size of the form.
            Real left = 0, whole = 0;
            for (const Real x : values(q)) left += std::abs(x);
            for (const Real x : values(centred)) whole += std::abs(x);
            std::printf("through,%s,%s,%s-gone,%d,%.4e,,,,,\n", g.c_str(), s.name.c_str(), d.name, N, left / whole);
            std::fflush(stdout);
        }
        catch (const std::exception&) { refused("through", g, s, d, N); }
}

// Solid rotation between two walls; the form starts at (1.5, 0).
void run_annulus(const Scheme& s, const std::string& g, const std::vector<int>& Ns)
{
    for (const Datum& d : data())
        for (const int N : Ns) try {
            Problem p(s, g, N, d.k, *d.where);
            const Form X = flux(p, [](In x, Out v) { v[0] = -2 * pi * x[1]; v[1] = 2 * pi * x[0]; }, false);
            const auto L = p.lie(s, X);
            const Form q0 = initial(p, d.name, 1.5, 0);
            Form q = q0.copy();
            const int steps = static_cast<int>(std::ceil(8 * N / 0.5));
            for (int n = 0; n < steps; ++n) ssprk3(q, 0, 1. / steps, [&](const Form& a, Real) { return (*L)(a); });
            report("annulus", g, s, d, N, p, q, q0);
        }
        catch (const std::exception&) { refused("annulus", g, s, d, N); }
}

void run_cost(const Scheme& s, const std::string& g, const std::vector<int>& Ns)
{
    for (const Datum& d : data())
        for (const int N : Ns) try {
            if (std::string(d.name) == "patch" || ((s.volume || s.step_limited) && d.k != 2)) continue;
            Problem p(s, g, N, d.k, *d.where);
            const Form X = flux(p, [](In x, Out v) { v[0] = 1 + 0.5 * std::sin(2 * pi * x[1]); v[1] = 1 + 0.5 * std::sin(2 * pi * x[0]); }, false);
            const auto L = p.lie(s, X, 0.4 / N);
            const Form q = p.form(with_components(d.k, smooth), 4);
            (void)(*L)(q);
            if (std::getenv("KFORM_EXPLAIN")) {
                const Expr arg = Expr::argument(p.V);
                std::puts(ComposedOperator::create((*L)(arg), {arg})->explain().c_str());
            }
            double best = 1e9;
            for (int rep = 0; rep < 10; ++rep) {
                const auto t0 = std::chrono::steady_clock::now();
                (void)(*L)(q);
                best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
            }
            std::printf("cost,%s,%s,%d,%d,%.4e\n", g.c_str(), s.name.c_str(), d.k, N, best);
            std::fflush(stdout);
        }
        catch (const std::exception&) { refused("cost", g, s, d, N); }
}

// ---- 1D ------------------------------------------------------------------------------------------------------------

// Jiang and Shu's Gaussians, square, triangle and ellipse on [0, 1].
Real jiang_shu(Real x)
{
    x = 2 * (x - std::floor(x)) - 1;
    const Real z = -0.7, delta = 0.005, beta = std::log(2.0) / (36 * delta * delta), a = 0.5, alpha = 10;
    const auto G = [&](Real c) { return std::exp(-beta * (x - c) * (x - c)); };
    const auto F = [&](Real c) { return std::sqrt(std::max<Real>(1 - alpha * alpha * (x - c) * (x - c), 0)); };
    if (x >= -0.8 && x <= -0.6) return (G(z - delta) + G(z + delta) + 4 * G(z)) / 6;
    if (x >= -0.4 && x <= -0.2) return 1;
    if (x >= 0 && x <= 0.2) return 1 - std::abs(10 * (x - 0.1));
    if (x >= 0.4 && x <= 0.6) return (F(a - delta) + F(a + delta) + 4 * F(a)) / 6;
    return 0;
}

void run_line(const Scheme& s, const std::string& g, const std::vector<int>& Ns)
{
    for (int k = 0; k <= 1; ++k)
        for (const int N : Ns) {
            const Datum d{k ? "jiangshu1" : "jiangshu0", k, &cases()[0]};
            Problem p(s, g, N, k, *d.where);
            const Form X = p.velocities->from_function([](In, Out v) { v[0] = 1; });
            const auto L = p.lie(s, X);
            const Form q0 = p.V->from_function([](In x, Out v) { v[0] = jiang_shu(x[0]); }, {8});
            Form q = q0.copy();
            const int steps = static_cast<int>(std::ceil(4 * N / 0.4));
            for (int n = 0; n < steps; ++n) ssprk3(q, 0, 4. / steps, [&](const Form& a, Real) { return (*L)(a); });
            const auto v = values(q), e = values(q0);
            Real l1 = 0, n1 = 0, hi = -1e9, lo = 1e9, tv = 0, tv0 = 0;
            const Real size = k ? 1. / N : 1;
            for (std::size_t i = 0; i < v.size(); ++i) {
                const std::size_t j = (i + 1) % v.size();
                l1 += std::abs(v[i] - e[i]);
                n1 += std::abs(e[i]);
                hi = std::max(hi, v[i] / size);
                lo = std::min(lo, v[i] / size);
                tv += std::abs(v[j] - v[i]);
                tv0 += std::abs(e[j] - e[i]);
            }
            std::printf("line,%s,%d,%d,%.4e,%.4f,%.3e,%.4f\n", s.name.c_str(), k, N, l1 / n1, hi, lo, tv / tv0);
            if (const char* prefix = std::getenv("KFORM_FIELDS")) {
                std::string file = s.name;
                for (char& ch : file)
                    if (ch == '/' || ch == ':') ch = '_';
                std::ofstream out(std::string(prefix) + "-line-" + d.name + "-" + file + ".txt");
                for (std::size_t i = 0; i < v.size(); ++i) out << v[i] / size << ' ' << e[i] / size << '\n';
            }
        }
}

// The initial form is constant and the data at the inflow wall x = 0 are 0: the exact solution is 0 after t = 1.
// In 2D (periodic in y) the forms are 1, dy and dx dy: those with cells of primal-hosted forms in the wall, and a density.
void run_wall(const Scheme& s, const std::vector<int>& Ns)
{
    for (int k = 0; k <= 2; ++k)
        for (int c = 0; c < 2; ++c)
            for (const int N : Ns) {
                Problem p(s, "channel", N, k, cases()[c]);
                const FormFunction one = [k](In, Out v) {
                    v[0] = k == 1 ? 0 : 1;
                    if (k == 1) v[1] = 1;
                };
                const FormFunction zero = [](In, Out v) { std::fill(v.begin(), v.end(), 0); };
                const Form X = flux(p, [](In, Out v) { v[0] = 1; v[1] = 0; }, true);
                const auto L = p.lie(s, X);
                Form q = p.form(one, 4);
                const Real start = q.norm_max();
                const int steps = static_cast<int>(std::ceil(2 * N / 0.4));
                for (int n = 0; n < steps; ++n)
                    ssprk3(q, 0, 2. / steps, [&](Form& a, Real) {
                        p.inflow(a, zero, 4, s.own_wall);
                        return (*L)(a);
                    });
                std::printf("wall,%s,%d,%s,%d,%.3e\n", s.name.c_str(), k, cases()[c].name, N, q.norm_max() / start);
            }
}

// A smooth form in an open box up to t = 1, inflow data from the exact solution: the largest error over all cells and
// the L^1 error. The step falls faster than the cells, so that the errors are those of the discretization in space; with
// KFORM_COURANT it is proportional to them. With the token "stage" the data at the stages are those that SSP-RK3 itself
// would reach from g and its derivatives in time (Carpenter et al. 1995), not g at the time of the stage.
void run_wave(const Scheme& s, const std::string& g, const std::vector<int>& Ns)
{
    for (int k = 0; k <= 1; ++k)
        for (int c = 0; c < 2; ++c)
            for (const int N : Ns) try {
                Problem p(s, g, N, k, cases()[c]);
                const Form X = flux(p, [](In, Out v) { v[0] = U0; v[1] = U1; }, true);
                const auto L = p.lie(s, X);
                // g + c1 g' + c2 g'' at time t, for g the exact solution: a sum of two plane waves.
                const auto data = [k](Real t, Real c1, Real c2) {
                    return with_components(k, [=](Real x, Real y) {
                        Real v = 1.5;
                        for (const int sign : {1, -1}) {
                            const Real w = -2 * pi * (U0 + sign * U1), phase = 2 * pi * (x + sign * y) + w * t;
                            v += 0.5 * ((1 - c2 * w * w) * std::sin(phase) + c1 * w * std::cos(phase));
                        }
                        return v;
                    });
                };
                const auto at = [&](Real t) { return data(t, 0, 0); };
                Form q = p.form(at(0), 6);
                const int steps = static_cast<int>(std::ceil(std::getenv("KFORM_COURANT") ? 1.6 * N / courant(g) : 2 * N * std::pow(N / 16., 2. / 3)));
                const Real dt = 1. / steps;
                for (int n = 0; n < steps; ++n) {
                    const Real t0 = n * dt;
                    ssprk3(q, t0, dt, [&](Form& a, Real t) {
                        // The stages of ssprk3() are at t0, t0 + dt and t0 + dt / 2.
                        const int stage = t < t0 + dt / 4 ? 0 : t > t0 + 3 * dt / 4 ? 1 : 2;
                        const Real c1[] = {0, dt, dt / 2}, c2[] = {0, 0, dt * dt / 4};
                        p.inflow(a, s.stage_data ? data(t0, c1[stage], c2[stage]) : at(t), 6, s.own_wall);
                        return (*L)(a);
                    });
                }
                const auto v = values(q), e = values(p.form(at(1), 6));
                Real most = 0, size = 0, l1 = 0, n1 = 0;
                for (std::size_t i = 0; i < v.size(); ++i) {
                    most = std::max(most, std::abs(v[i] - e[i]));
                    size = std::max(size, std::abs(e[i]));
                    l1 += std::abs(v[i] - e[i]);
                    n1 += std::abs(e[i]);
                }
                std::printf("wave,%s,%s,%d,%s,%d,%.3e,%.3e\n", g.c_str(), s.name.c_str(), k, cases()[c].name, N, most / size, l1 / n1);
                std::fflush(stdout);
            }
            catch (const std::exception&) { std::printf("wave,%s,%s,%d,%s,%d,refused,\n", g.c_str(), s.name.c_str(), k, cases()[c].name, N); }
}

} // namespace

int main(int argc, char** argv)
{
    if (argc < 5) return std::fprintf(stderr, "usage: %s <mode> <schemes> <grids> <N,N,...>\n", argv[0]), 1;
    int none = 1;
    PetscInitialize(&none, &argv, nullptr, nullptr);
    PetscPushErrorHandler(PetscReturnErrorHandler, nullptr);
    const std::string mode = argv[1];
    std::vector<int> Ns;
    for (const auto& n : test::split_specs(argv[4])) Ns.push_back(std::stoi(n));
    if (mode == "operator") std::puts("grid,scheme,k,case,N,max,l1,max_interior,l1_interior,constant");
    else if (mode == "cost") std::puts("mode,grid,scheme,k,N,seconds");
    else if (mode == "line") std::puts("mode,scheme,k,N,l1,max,min,variation");
    else if (mode == "wave") std::puts("mode,grid,scheme,k,case,N,max,l1");
    else if (mode == "wall") std::puts("mode,scheme,k,case,N,left");
    else std::puts("mode,grid,scheme,data,N,l1,energy,max,min,closed,mass");
    for (const auto& g : test::split_specs(argv[3]))
        for (const auto& spec : test::split_specs(argv[2])) {
            const Scheme s = parse(spec);
            if (mode == "operator") run_operator(s, g, Ns);
            else if (mode == "transport") run_transport(s, g, Ns);
            else if (mode == "swirl") run_swirl(s, g, Ns);
            else if (mode == "through") run_through(s, g, Ns);
            else if (mode == "annulus") run_annulus(s, g, Ns);
            else if (mode == "cost") run_cost(s, g, Ns);
            else if (mode == "line") run_line(s, g, Ns);
            else if (mode == "wall") run_wall(s, Ns);
            else if (mode == "wave") run_wave(s, g, Ns);
            std::fflush(stdout);
        }
    PetscFinalize();
}
