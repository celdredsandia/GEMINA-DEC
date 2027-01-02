#include "gemina/ic/maxwell_fields.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>
#include <numbers>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

using Vec3 = std::array<Real, 3>;

Real dot(const Vec3& a, const Vec3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vec3 cross(const Vec3& a, const Vec3& b)
{
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

Vec3 read_vec(const Config& params, const std::string& key, const Vec3& fallback)
{
    if (!params.has(key)) return fallback;
    const Config c = params.child(key);
    if (!c.is_sequence() || c.size() != 3) throw ConfigError(c.path(), "expected three values");
    return {c.at(0).as<Real>(), c.at(1).as<Real>(), c.at(2).as<Real>()};
}

/// The polarization projected onto the plane normal to k, normalized.
Vec3 transverse(const Config& params, const Vec3& k)
{
    const Real kk = dot(k, k);
    Vec3 p{};
    if (params.has("polarization")) {
        p = read_vec(params, "polarization", {});
    } else {
        int axis = 0; // the axis least aligned with k
        for (int a = 1; a < 3; ++a)
            if (std::abs(k[a]) < std::abs(k[axis])) axis = a;
        p[axis] = 1;
    }
    const Real c = dot(p, k) / kk;
    for (int a = 0; a < 3; ++a) p[a] -= c * k[a];
    const Real n = std::sqrt(dot(p, p));
    if (!(n > 1e-12))
        throw ConfigError(params.path(), "the polarization has no component normal to the wave vector");
    for (auto& v : p) v /= n;
    return p;
}

/// Refuse a mesh that is periodic or open along one of the axes @p first to @p last, for a field between conducting walls.
void need_walls(const DecContext& ctx, const Config& params, const std::string& who, int first = 0, int last = 2)
{
    for (int a = first; a <= last; ++a)
        for (int side = 0; side < 2; ++side)
            if (ctx.periodic()[a] || ctx.boundary(a, side) != BoundaryType::SlipWall)
                throw ConfigError(params.path(), who + " needs conducting walls on every axis (periodic: false, without open boundaries)");
}

/// True when both faces of @p axis are open.
bool open_axis(const DecContext& ctx, int axis)
{
    const auto open = [&](int side) {
        const auto t = ctx.boundary(axis, side);
        return t == BoundaryType::Transmissive || t == BoundaryType::Inflow;
    };
    return !ctx.periodic()[axis] && open(0) && open(1);
}

Real positive(const Config& params, const std::string& key)
{
    const Real v = params.get<Real>(key, 1.0);
    if (!(v > 0)) throw ConfigError(params.child(key).path(), "must be positive");
    return v;
}

class Constant final : public ScalarField {
public:
    explicit Constant(Real v) : v_(v) {}
    [[nodiscard]] Real operator()(std::span<const Real>) const override { return v_; }

private:
    Real v_;
};


std::unique_ptr<ScalarField> read_temperature(const Config& params, const DecContext& ctx)
{
    if (!params.has("temperature")) return nullptr;
    const Config T = params.child("temperature");
    if (T.is_map()) return make_scalar_field(T, ctx);
    const Real v = T.as<Real>();
    if (!(v > 0)) throw ConfigError(T.path(), "must be positive");
    return std::make_unique<Constant>(v);
}

Real sinc(Real u) { return std::abs(u) < 1e-8 ? 1 - u * u / 6 : std::sin(u) / u; }

/// The Yee grid's K_h^2 = sum_a (2/dx_a)^2 sin^2(k_a dx_a / 2).
Real discrete_k2(const DecContext& ctx, const Vec3& k)
{
    Real s = 0;
    for (int a = 0; a < 3; ++a) {
        const Real dx = ctx.spacing(a), v = 2 / dx * std::sin(0.5 * k[a] * dx);
        s += v * v;
    }
    return s;
}

/// The axis of a polarization along a coordinate axis, or -1.
int coordinate_axis(const Vec3& p)
{
    int axis = -1;
    for (int a = 0; a < 3; ++a)
        if (std::abs(p[a]) > 1e-12) {
            if (axis >= 0) return -1;
            axis = a;
        }
    return axis;
}

/// The factor of H on the Yee grid for a mode polarized along axis c: prod_{a != c} sinc(k_a dx_a / 2).
Real yee_h_scale(const DecContext& ctx, const Vec3& k, int c)
{
    Real s = 1;
    for (int a = 0; a < 3; ++a)
        if (a != c) s *= sinc(0.5 * k[a] * ctx.spacing(a));
    return s;
}

// ------------------------------------------------------------------ modal equations

using Cplx = std::complex<Real>;

struct Mat2 {
    Real a = 0, b = 0, c = 0, d = 0; // [[a, b], [c, d]]
};

/// exp(M) of a real 2x2 matrix, by the closed form e^s [cosh q I + sinh(q)/q (M - s I)], s = tr/2.
Mat2 expm(const Mat2& M)
{
    const Cplx s = 0.5 * (M.a + M.d);
    const Cplx q = std::sqrt(s * s - Cplx(M.a * M.d - M.b * M.c));
    Cplx ch, sh; // e^s cosh q and e^s sinh(q)/q, written so that neither overflows for decaying modes
    if (std::abs(q) < 1e-5) {
        const Cplx es = std::exp(s);
        ch = es * (1.0 + q * q / 2.0);
        sh = es * (1.0 + q * q / 6.0);
    } else {
        const Cplx e1 = std::exp(s + q), e2 = std::exp(s - q);
        ch = 0.5 * (e1 + e2);
        sh = (e1 - e2) / (2.0 * q);
    }
    return {std::real(ch + sh * (M.a - s)), std::real(sh * M.b), std::real(sh * M.c), std::real(ch + sh * (M.d - s))};
}

/**
 * The modal equations eps e' = kk eta - a e - c g(t), mu eta' = -e - b eta from (e0, 0) at t = 0, solved
 * exactly: x(t) = Phi(t) x0 + int_0^t Phi(t - s) B g(s) ds, the integral by 8-point Gauss-Legendre on
 * panels shorter than every time scale of the mode and of g.
 */
std::array<Real, 2> modal_response(Real eps, Real mu, Real a, Real b, Real kk, Real e0, Real c,
                                   const CurrentSource* g, Real t)
{
    const Mat2 A{-a / eps, kk / eps, -1 / mu, -b / mu};
    auto times = [](const Mat2& m, Real tau) { return Mat2{m.a * tau, m.b * tau, m.c * tau, m.d * tau}; };
    if (t <= 0) return {e0, 0};
    const Mat2 P = expm(times(A, t));
    std::array<Real, 2> x{P.a * e0, P.c * e0};
    if (!g || c == 0) return x;
    // Time scales: the mode's eigenvalues and the source's.
    const Cplx tr = A.a + A.d, det = A.a * A.d - A.b * A.c, root = std::sqrt(tr * tr / 4.0 - det);
    const Real lam = std::max({std::abs(tr / 2.0 + root), std::abs(tr / 2.0 - root), 1e-300});
    Real hmax = 1 / lam;
    switch (g->shape) {
    case CurrentSource::Shape::Sine:
        if (g->frequency != 0) hmax = std::min(hmax, 0.25 / std::abs(g->frequency));
        if (g->ramp > 0) hmax = std::min(hmax, 0.5 * g->ramp);
        break;
    case CurrentSource::Shape::GaussianPulse:
    case CurrentSource::Shape::Ricker: hmax = std::min(hmax, 0.25 * g->width); break;
    case CurrentSource::Shape::Constant: break;
    }
    const long n = std::max<long>(4, static_cast<long>(std::ceil(t / hmax)));
    if (n > 50000000) throw Error("exact Maxwell fields: too many quadrature panels");
    const Real h = t / static_cast<Real>(n);
    static const Real xi[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                               0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363};
    static const Real wi[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                               0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    // x_{j+1} = Phi(h) x_j + sum_i (h/2) w_i Phi(h - s_i) B g(t_j + s_i), s_i = h (1 + xi_i) / 2.
    const Mat2 Ph = expm(times(A, h));
    Mat2 Pi[8];
    for (int i = 0; i < 8; ++i) Pi[i] = expm(times(A, h - 0.5 * h * (1 + xi[i])));
    const Real B0 = -c / eps;
    std::array<Real, 2> y{0, 0};
    for (long j = 0; j < n; ++j) {
        const Real tj = static_cast<Real>(j) * h;
        std::array<Real, 2> z{Ph.a * y[0] + Ph.b * y[1], Ph.c * y[0] + Ph.d * y[1]};
        for (int i = 0; i < 8; ++i) {
            const Real gi = 0.5 * h * wi[i] * B0 * g->time_factor(tj + 0.5 * h * (1 + xi[i]));
            z[0] += Pi[i].a * gi;
            z[1] += Pi[i].c * gi;
        }
        y = z;
    }
    return {x[0] + y[0], x[1] + y[1]};
}

/// The step profile block of a layered medium along one axis: inside value on [low, high], outside elsewhere.
struct Layers {
    Real inside = 1, outside = 1, low = 0, high = 0;
};

Layers read_layers(const Config& spec, const DecContext& ctx, int axis)
{
    if (!spec.is_map() || spec.get<std::string>("shape", "") != "step")
        throw ConfigError(spec.path(), "expected a step profile block (shape: step), the Hamiltonian's epsilon");
    (void)make_scalar_field(spec, ctx); // validate it as the Hamiltonian does
    Layers l;
    l.inside = spec.get<Real>("inside", 1.0);
    l.outside = spec.get<Real>("outside", 0.0);
    if (!(l.inside > 0) || !(l.outside > 0)) throw ConfigError(spec.path(), "inside and outside must be positive");
    const Config lo = spec.child("low"), hi = spec.child("high");
    for (int a = 0; a < 3; ++a) {
        const Real o = ctx.origin()[a], L = ctx.lengths()[a];
        const Real va = lo.at(a).as<Real>(), vb = hi.at(a).as<Real>();
        if (a == axis) {
            l.low = va;
            l.high = vb;
        } else if (va > o + 1e-12 * L || vb < o + L - 1e-12 * L) {
            throw ConfigError(spec.path(), "the layer must span the whole box along axis " + std::to_string(a));
        }
    }
    return l;
}

/// Read an axis index and a polarization axis normal to it.
std::array<int, 2> read_axes(const Config& params)
{
    const int axis = params.get<int>("axis", 0);
    if (axis < 0 || axis > 2) throw ConfigError(params.path() + ".axis", "must be 0, 1 or 2");
    int pol = (axis + 1) % 3;
    if (params.has("polarization")) {
        const Vec3 p = read_vec(params, "polarization", {});
        pol = coordinate_axis(p);
        if (pol < 0 || pol == axis)
            throw ConfigError(params.child("polarization").path(), "must be a coordinate axis normal to the axis");
    }
    return {axis, pol};
}

} // namespace

FieldDamping FieldDamping::read(const Config& params)
{
    auto nonnegative = [&params](const std::string& key) {
        const Real v = params.get<Real>(key, 0.0);
        if (!(v >= 0)) throw ConfigError(params.child(key).path(), "must be nonnegative");
        return v;
    };
    return {nonnegative("conductivity"), nonnegative("magnetization_relaxation"), nonnegative("polarization_relaxation")};
}

// ------------------------------------------------------------------ plane wave

PlaneWave::PlaneWave(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    on_box_ = ctx->keeps_box();
    params.expect_keys({"wavenumbers", "polarization", "amplitude", "phase", "epsilon", "mu", "conductivity",
                        "magnetization_relaxation", "polarization_relaxation", "temperature", "discrete_wavenumber", "reflected_at"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "plane-wave needs dim 3");
    const Vec3 n = read_vec(params, "wavenumbers", {1, 0, 0});
    for (int a = 0; a < 3; ++a)
        if (!open_axis(*ctx, a) && n[a] != std::round(n[a])) throw ConfigError(params.path() + ".wavenumbers", "must be an integer on a periodic axis");
    for (int a = 0; a < 3; ++a) {
        k_[a] = 2 * std::numbers::pi * n[a] / ctx->lengths()[a];
        origin_[a] = ctx->origin()[a];
    }
    if (!(dot(k_, k_) > 0)) throw ConfigError(params.path(), "the wavenumbers must not all be zero");
    p_ = transverse(params, k_);
    amplitude_ = params.get<Real>("amplitude", 1.0);
    phase_ = params.get<Real>("phase", 0.0);
    const Real eps = positive(params, "epsilon");
    mu_ = positive(params, "mu");
    Real kk = dot(k_, k_), h_scale = 1;
    discrete_ = params.get<bool>("discrete_wavenumber", false);
    if (discrete_) {
        const int c = coordinate_axis(p_);
        if (c < 0)
            throw ConfigError(params.path() + ".discrete_wavenumber", "needs a polarization along a coordinate axis");
        kk = discrete_k2(*ctx, k_);
        h_scale = yee_h_scale(*ctx, k_, c);
    }
    omega_ = std::sqrt(kk / (eps * mu_));

    // Damping: E and H ~ exp(i k.x + lambda t) with (eps lambda + a)(mu lambda + b) + |k|^2 = 0.
    const FieldDamping dmp = FieldDamping::read(params);
    const Real a = dmp.conductivity + dmp.magnetization * kk;
    const Real b = dmp.polarization * kk;
    using C = std::complex<Real>;
    const C disc = std::sqrt(C((eps * b - mu_ * a) * (eps * b - mu_ * a) - 4 * eps * mu_ * kk, 0));
    const C r1 = (-(eps * b + mu_ * a) + disc) / (2 * eps * mu_);
    const C r2 = (-(eps * b + mu_ * a) - disc) / (2 * eps * mu_);
    // The root that reduces to -i w without damping (Im < 0); of two real roots, the slower decay.
    lambda_ = r1.imag() < r2.imag() ? r1 : (r2.imag() < r1.imag() ? r2 : (r1.real() > r2.real() ? r1 : r2));
    h_factor_ = h_scale * C(0, -1) / (mu_ * lambda_ + b);
    temperature_ = read_temperature(params, *ctx);

    // Conducting walls only where the wave runs along them with E normal to them.
    for (int a = 0; a < 3; ++a) {
        if (ctx->periodic()[a] || open_axis(*ctx, a)) continue;
        if (ctx->boundary(a, 0) != BoundaryType::SlipWall || ctx->boundary(a, 1) != BoundaryType::SlipWall)
            throw ConfigError("mesh.boundaries." + DecContext::face_name(a, 0), "plane-wave needs both faces of an axis open, or none");
        if (k_[a] != 0 || std::abs(std::abs(p_[a]) - 1) > 1e-12)
            throw ConfigError(params.path(), "plane-wave needs a periodic box, open faces, or conducting walls normal to its polarization");
    }
    int leaves = -1; // the face with the reflected wave
    if (params.has("reflected_at")) {
        const auto name = params.get<std::string>("reflected_at", "");
        const std::string where = params.path() + ".reflected_at";
        for (int f = 0; f < 6; ++f)
            if (name == DecContext::face_name(f / 2, f % 2)) leaves = f;
        if (leaves < 0 || !open_axis(*ctx, leaves / 2)) throw ConfigError(where, "must be an open face (x-low, ..., z-high)");
        if (lambda_.real() != 0 || discrete_) throw ConfigError(where, "takes no damping and no discrete_wavenumber");
        reflect(leaves / 2, leaves % 2 == 0 ? -1 : 1, leaves % 2 == 0 ? 0 : ctx->lengths()[leaves / 2], where);
    }
    // Exact where each open face gets what enters there, or lets this wave through.
    for (const auto& s : ctx->boundary_segments()) {
        const Real kn = (s.side == 0 ? -1 : 1) * k_[s.axis];
        const bool normal = std::abs(kn - std::sqrt(dot(k_, k_))) < 1e-12 * kn;
        if (s.type == BoundaryType::Inflow ? !s.moving : s.type == BoundaryType::Transmissive && !normal && 2 * s.axis + s.side != leaves) on_box_ = false;
    }
}

void PlaneWave::reflect(int axis, Real side, Real at, const std::string& path)
{
    const Real k = std::sqrt(dot(k_, k_)), c = side * k_[axis] / k;
    if (!(c > 0)) throw ConfigError(path, "the wave does not leave through this face");
    Vec3 n{};
    n[axis] = side;
    kr_ = k_;
    kr_[axis] = -k_[axis];
    // With E normal to the plane of incidence the reflected E is -R times as large, with E in it R times its tangential part.
    const Real R = (1 - c) / (1 + c);
    Vec3 s = cross(n, k_);
    const Real ns = std::sqrt(dot(s, s));
    if (!(ns > 1e-12 * k)) return; // normal incidence
    for (auto& v : s) v /= ns;
    const Real ps = dot(p_, s);
    for (int a = 0; a < 3; ++a) {
        const Real in_plane = p_[a] - ps * s[a];
        pr_[a] = -R * ps * s[a] + R * (a == axis ? -in_plane : in_plane);
    }
    // Both waves have the same phase on the face.
    reflected_phase_ = (k_[axis] - kr_[axis]) * at;
    reflected_ = true;
}

PlaneWave::~PlaneWave() = default;

const ScalarField* PlaneWave::scalar(const std::string& name) const
{
    return name == "T" ? temperature_.get() : nullptr;
}

bool PlaneWave::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "E" && name != "H") return false;
    using C = std::complex<Real>;
    Vec3 dir = p_;
    C scale = amplitude_;
    if (name == "H") {
        dir = cross(k_, p_);
        scale = amplitude_ * h_factor_;
    }
    scale *= std::exp(lambda_ * t);
    const auto wave = [scale, x0 = origin_](const Vec3& k, const Vec3& dir, Real ph) {
        return [=](std::span<const Real> x, std::span<Scalar> v, Real add) {
            Real arg = ph;
            for (int a = 0; a < 3; ++a) arg += k[a] * (x[a] - x0[a]);
            const Real c = (scale * std::exp(C(0, arg))).real();
            for (int a = 0; a < 3; ++a) v[a] = add * v[a] + c * dir[a];
        };
    };
    f = [in = wave(k_, dir, phase_)](std::span<const Real> x, std::span<Scalar> v) { in(x, v, 0); };
    if (reflected_)
        f = [f, out = wave(kr_, name == "H" ? cross(kr_, pr_) : pr_, phase_ + reflected_phase_)](std::span<const Real> x, std::span<Scalar> v) {
            f(x, v);
            out(x, v, 1);
        };
    return true;
}


// ------------------------------------------------------------------ cavity mode

CavityMode::CavityMode(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    on_box_ = ctx->keeps_box();
    params.expect_keys({"modes", "polarization", "amplitude", "epsilon", "mu", "conductivity",
                        "magnetization_relaxation", "polarization_relaxation", "temperature", "discrete_wavenumber",
                        "current"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "cavity-mode needs dim 3");
    need_walls(*ctx, params, "cavity-mode");
    std::array<int, 3> m{1, 1, 0};
    if (params.has("modes")) {
        const Config c = params.child("modes");
        if (!c.is_sequence() || c.size() != 3) throw ConfigError(c.path(), "expected three integers");
        for (int a = 0; a < 3; ++a) m[a] = c.at(a).as<int>();
    }
    int nonzero = 0;
    for (int a = 0; a < 3; ++a) {
        if (m[a] < 0) throw ConfigError(params.child("modes").path(), "mode numbers must be 0 or more");
        nonzero += m[a] != 0;
        k_[a] = std::numbers::pi * m[a] / ctx->lengths()[a];
        origin_[a] = ctx->origin()[a];
    }
    if (nonzero < 2) throw ConfigError(params.path(), "a cavity mode needs at least two nonzero mode numbers");
    p_ = transverse(params, k_);
    amp_ = params.get<Real>("amplitude", 1.0);
    eps_ = positive(params, "epsilon");
    mu_ = positive(params, "mu");
    kk_ = dot(k_, k_);
    discrete_ = params.get<bool>("discrete_wavenumber", false);
    if (discrete_) {
        const int c = coordinate_axis(p_);
        if (c < 0)
            throw ConfigError(params.path() + ".discrete_wavenumber", "needs a polarization along a coordinate axis");
        kk_ = discrete_k2(*ctx, k_);
        h_scale_ = yee_h_scale(*ctx, k_, c);
    }
    omega_ = std::sqrt(kk_ / (eps_ * mu_));
    damping_ = FieldDamping::read(params);
    temperature_ = read_temperature(params, *ctx);
    if (params.has("current")) {
        current_ = std::make_unique<CurrentSource>(CurrentSource::parse(params.child("current"), *ctx));
        // The projection of J's pattern (profile x direction) on the mode, at the centres of a 24^3 grid.
        const int N = 24;
        Real jj = 0, je = 0, ee = 0;
        std::array<Real, 3> x{};
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                for (int l = 0; l < N; ++l) {
                    const int idx[3] = {i, j, l};
                    for (int a = 0; a < 3; ++a)
                        x[a] = origin_[a] + (idx[a] + 0.5) / N * ctx->lengths()[a];
                    const Real prof = current_->profile_at(x);
                    for (int a = 0; a < 3; ++a) {
                        Real e = p_[a];
                        for (int b = 0; b < 3; ++b) {
                            const Real arg = k_[b] * (x[b] - origin_[b]);
                            e *= b == a ? std::cos(arg) : std::sin(arg);
                        }
                        const Real J = prof * current_->direction[a];
                        jj += J * J;
                        je += J * e;
                        ee += e * e;
                    }
                }
        proj_ = je / ee;
        const Real resid = jj - je * je / ee;
        if (!(resid <= 1e-10 * std::max(jj, 1e-300)))
            throw ConfigError(params.child("current").path(),
                              "the current's profile times its direction must have the cavity mode's shape "
                              "(for modes [1, 1, 0] and polarization z: a sine profile with wavenumbers [0.5, 0.5, 0] "
                              "and direction [0, 0, 1])");
    }
}

CavityMode::~CavityMode() = default;

const ScalarField* CavityMode::scalar(const std::string& name) const
{
    return name == "T" ? temperature_.get() : nullptr;
}

std::array<Real, 2> CavityMode::amplitudes(Real t) const
{
    const Real a = damping_.conductivity + damping_.magnetization * kk_, b = damping_.polarization * kk_;
    return modal_response(eps_, mu_, a, b, kk_, amp_, proj_, current_.get(), t);
}

bool CavityMode::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "E" && name != "H") return false;
    const bool electric = name == "E";
    // E_a = p_a cos(k_a x_a) prod_{b != a} sin(k_b x_b); (curl E)_a = (k x p)_a sin(k_a x_a) prod_{b != a} cos(k_b x_b).
    const Vec3 amp = electric ? p_ : cross(k_, p_);
    const auto r = amplitudes(t);
    const Real time = electric ? r[0] : h_scale_ * r[1];
    f = [amp, time, electric, k = k_, x0 = origin_](std::span<const Real> x, std::span<Scalar> v) {
        Vec3 s, c;
        for (int a = 0; a < 3; ++a) {
            s[a] = std::sin(k[a] * (x[a] - x0[a]));
            c[a] = std::cos(k[a] * (x[a] - x0[a]));
        }
        for (int a = 0; a < 3; ++a) {
            Real prod = amp[a] * time;
            for (int b = 0; b < 3; ++b) prod *= (b == a) == electric ? c[b] : s[b];
            v[a] = prod;
        }
    };
    return true;
}

// ------------------------------------------------------------------ electrostatic

Electrostatic::Electrostatic(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    on_box_ = ctx->keeps_box();
    params.expect_keys({"wavenumbers", "amplitude", "epsilon", "conductivity", "temperature", "discretization"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "electrostatic needs dim 3");
    std::array<int, 3> n{1, 1, 1};
    if (params.has("wavenumbers")) {
        const Config c = params.child("wavenumbers");
        if (!c.is_sequence() || c.size() != 3) throw ConfigError(c.path(), "expected three integers");
        for (int a = 0; a < 3; ++a) n[a] = c.at(a).as<int>();
    }
    const Real rho0 = params.get<Real>("amplitude", 1.0);
    const Real eps = positive(params, "epsilon");
    Real kk = 0;
    for (int a = 0; a < 3; ++a) {
        if (n[a] < 0) throw ConfigError(params.child("wavenumbers").path(), "wavenumbers must be 0 or more");
        const bool periodic = ctx->periodic()[a];
        if (!periodic && n[a] == 0 && rho0 != 0)
            throw ConfigError(params.path() + ".wavenumbers",
                              "a bounded axis needs a wavenumber of 1 or more (phi must vanish on the walls)");
        k_[a] = (periodic ? 2 : 1) * std::numbers::pi * n[a] / ctx->lengths()[a];
        active_[a] = n[a] != 0;
        origin_[a] = ctx->origin()[a];
        kk += k_[a] * k_[a];
    }
    if (rho0 != 0 && !(kk > 0)) throw ConfigError(params.path() + ".wavenumbers", "must not all be zero");
    coef_ = rho0 != 0 ? rho0 / (eps * kk) : 0;
    const Real sigma = params.get<Real>("conductivity", 0.0);
    if (!(sigma >= 0)) throw ConfigError(params.path() + ".conductivity", "must be nonnegative");
    rate_ = sigma / eps;
    const auto disc = params.get<std::string>("discretization", "potential");
    if (disc != "potential" && disc != "flux")
        throw ConfigError(params.path() + ".discretization", "must be potential or flux, not '" + disc + "'");
    potential_ = disc == "potential";
    temperature_ = read_temperature(params, *ctx);
}

Electrostatic::~Electrostatic() = default;

const ScalarField* Electrostatic::scalar(const std::string& name) const
{
    return name == "T" ? temperature_.get() : nullptr;
}

bool Electrostatic::scalar_at(const std::string& name, Real t, ScalarFunction& f) const
{
    if (name == "phi") {
        if (!potential_) return false;
        const Real c = coef_ * std::exp(-rate_ * t);
        f = [c, k = k_, act = active_, x0 = origin_](std::span<const Real> x) {
            Real v = c;
            for (int a = 0; a < 3; ++a)
                if (act[a]) v *= std::sin(k[a] * (x[a] - x0[a]));
            return v;
        };
        return true;
    }
    return InitialCondition::scalar_at(name, t, f);
}

bool Electrostatic::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name == "H") {
        f = [](std::span<const Real>, std::span<Scalar> v) {
            for (auto& c : v) c = 0;
        };
        return true;
    }
    if (name != "E") return false;
    const Real c = coef_ * std::exp(-rate_ * t);
    f = [c, k = k_, act = active_, x0 = origin_](std::span<const Real> x, std::span<Scalar> v) {
        Vec3 s{1, 1, 1}, d{0, 0, 0};
        for (int a = 0; a < 3; ++a)
            if (act[a]) {
                s[a] = std::sin(k[a] * (x[a] - x0[a]));
                d[a] = k[a] * std::cos(k[a] * (x[a] - x0[a]));
            }
        for (int a = 0; a < 3; ++a) {
            Real g = -c * d[a]; // E = -grad phi
            for (int b = 0; b < 3; ++b)
                if (b != a) g *= s[b];
            v[a] = g;
        }
    };
    return true;
}

// ------------------------------------------------------------------ current-driven

CurrentDriven::CurrentDriven(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    on_box_ = ctx->keeps_box();
    params.expect_keys({"current", "axis", "epsilon", "mu", "conductivity", "magnetization_relaxation",
                        "polarization_relaxation", "modes", "temperature", "discrete_wavenumber"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "current-driven needs dim 3");
    for (int a = 0; a < 3; ++a)
        if (!ctx->periodic()[a]) throw ConfigError(params.path(), "current-driven needs a periodic box");
    if (!params.has("current")) throw ConfigError(params.path() + ".current", "is required (the current forcing's block)");
    current_ = CurrentSource::parse(params.child("current"), *ctx);
    axis_ = params.get<int>("axis", 0);
    if (axis_ < 0 || axis_ > 2) throw ConfigError(params.path() + ".axis", "must be 0, 1 or 2");
    if (current_.direction[axis_] != 0)
        throw ConfigError(params.child("current").path() + ".direction", "must be normal to the axis");
    dir_ = current_.direction;
    Vec3 e{};
    e[axis_] = 1;
    hdir_ = cross(e, dir_);
    eps_ = positive(params, "epsilon");
    mu_ = positive(params, "mu");
    damping_ = FieldDamping::read(params);
    temperature_ = read_temperature(params, *ctx);
    const int modes = params.get<int>("modes", 512);
    if (modes < 1) throw ConfigError(params.path() + ".modes", "must be positive");
    const bool discrete = discrete_ = params.get<bool>("discrete_wavenumber", false);
    origin_ = ctx->origin()[axis_];
    const Real L = ctx->lengths()[axis_], dx = ctx->spacing(axis_);

    // Samples of P along the axis through the box centre; P must not vary across the axis.
    std::array<Real, 3> x{};
    for (int a = 0; a < 3; ++a) x[a] = ctx->origin()[a] + 0.5 * ctx->lengths()[a];
    const int M = std::max(4096, 8 * modes);
    std::vector<Real> P(M);
    for (int j = 0; j < M; ++j) {
        x[axis_] = origin_ + L * j / M;
        P[j] = current_.profile_at(x);
    }
    for (int j = 0; j < 16; ++j) {
        std::array<Real, 3> y{};
        for (int a = 0; a < 3; ++a)
            y[a] = ctx->origin()[a] + ctx->lengths()[a] * std::fmod(0.137 + 0.618 * (j + 1) * (a + 1), 1.0);
        const Real along = y[axis_];
        x[axis_] = along;
        if (std::abs(current_.profile_at(y) - current_.profile_at(x)) > 1e-12 * (1 + std::abs(current_.profile_at(x))))
            throw ConfigError(params.child("current").path() + ".profile", "must vary only along the axis");
    }
    Real pmax = 0;
    for (const Real v : P) pmax = std::max(pmax, std::abs(v));
    for (int n = 0; n <= modes; ++n) {
        const Real k = 2 * std::numbers::pi * n / L;
        Real cs = 0, sn = 0;
        for (int j = 0; j < M; ++j) {
            const Real arg = k * L * j / M;
            cs += P[j] * std::cos(arg);
            sn += P[j] * std::sin(arg);
        }
        cs *= (n == 0 ? 1.0 : 2.0) / M;
        sn *= 2.0 / M;
        // Sampled sums leave O(1e-14) round-off in the modes a smooth profile does not have: drop them.
        if (std::abs(cs) + std::abs(sn) <= 1e-12 * std::max(pmax, 1e-300)) continue;
        Term term{k, cs, sn, k * k, 1};
        if (discrete && n > 0) {
            const Real kh = 2 / dx * std::sin(0.5 * k * dx);
            term.kk = kh * kh;
            term.h_scale = sinc(0.5 * k * dx);
        }
        terms_.push_back(term);
    }
}

CurrentDriven::~CurrentDriven() = default;

const ScalarField* CurrentDriven::scalar(const std::string& name) const
{
    return name == "T" ? temperature_.get() : nullptr;
}

const std::vector<std::array<Real, 2>>& CurrentDriven::responses(Real t) const
{
    std::lock_guard<std::mutex> lock(mutex_);
    if (t != cached_t_ || cached_.size() != terms_.size()) {
        cached_.resize(terms_.size());
        for (std::size_t i = 0; i < terms_.size(); ++i) {
            const Term& m = terms_[i];
            const Real a = damping_.conductivity + damping_.magnetization * m.kk, b = damping_.polarization * m.kk;
            cached_[i] = modal_response(eps_, mu_, a, b, m.kk, 0, 1, &current_, t);
        }
        cached_t_ = t;
    }
    return cached_;
}

bool CurrentDriven::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "E" && name != "H") return false;
    const bool electric = name == "E";
    // Coefficients of cos(k xi) and sin(k xi) per term: E from e, H from eta times d/dxi of the pattern.
    std::vector<std::array<Real, 3>> c;
    const auto& r = responses(t);
    for (std::size_t i = 0; i < terms_.size(); ++i) {
        const Term& m = terms_[i];
        if (electric) c.push_back({m.k, r[i][0] * m.cos_coef, r[i][0] * m.sin_coef});
        else {
            const Real s = m.h_scale * r[i][1] * m.k;
            c.push_back({m.k, s * m.sin_coef, -s * m.cos_coef});
        }
    }
    const Vec3 dir = electric ? dir_ : hdir_;
    f = [c = std::move(c), dir, ax = axis_, x0 = origin_](std::span<const Real> x, std::span<Scalar> v) {
        const Real xi = x[ax] - x0;
        Real s = 0;
        for (const auto& m : c) s += m[1] * std::cos(m[0] * xi) + m[2] * std::sin(m[0] * xi);
        for (int a = 0; a < 3; ++a) v[a] = s * dir[a];
    };
    return true;
}

// ------------------------------------------------------------------ matched pulse

MatchedPulse::MatchedPulse(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    on_box_ = ctx->keeps_box();
    params.expect_keys({"index", "axis", "polarization", "center", "width", "amplitude", "direction"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "matched-pulse needs dim 3");
    const auto axes = read_axes(params);
    axis_ = axes[0];
    pol_ = axes[1];
    open_ = open_axis(*ctx, axis_);
    if (!ctx->periodic()[axis_] && !open_) throw ConfigError(params.path() + ".axis", "must be periodic, or open at both ends");
    origin_ = ctx->origin()[axis_];
    length_ = ctx->lengths()[axis_];
    std::unique_ptr<ScalarField> index;
    Real constant = 1;
    if (params.has("index")) {
        const Config c = params.child("index");
        if (c.is_map()) index = make_scalar_field(c, *ctx);
        else {
            constant = c.as<Real>();
            if (!(constant > 0)) throw ConfigError(c.path(), "must be positive");
        }
    }
    // n along the axis through the box centre, integrated adaptively (exact enough at jumps of n).
    std::array<Real, 3> c{};
    for (int a = 0; a < 3; ++a) c[a] = ctx->origin()[a] + 0.5 * ctx->lengths()[a];
    auto n = [&](Real xi) {
        if (!index) return constant;
        std::array<Real, 3> y = c;
        y[axis_] = origin_ + xi;
        const Real v = (*index)(y);
        if (!(v > 0)) throw ConfigError(params.child("index").path(), "must be positive");
        return v;
    };
    std::function<Real(Real, Real, Real, Real, Real, int)> simpson = [&](Real a, Real b, Real fa, Real fm, Real fb,
                                                                        int depth) -> Real {
        const Real m = 0.5 * (a + b), lm = 0.5 * (a + m), rm = 0.5 * (m + b);
        const Real flm = n(lm), frm = n(rm);
        const Real whole = (b - a) / 6 * (fa + 4 * fm + fb);
        const Real left = (m - a) / 6 * (fa + 4 * flm + fm), right = (b - m) / 6 * (fm + 4 * frm + fb);
        if (depth > 50 || std::abs(left + right - whole) < 1e-15 * length_) return left + right + (left + right - whole) / 15;
        return simpson(a, m, fa, flm, fm, depth + 1) + simpson(m, b, fm, frm, fb, depth + 1);
    };
    const int M = 4096;
    h_ = length_ / M;
    table_.assign(M + 1, 0.0);
    for (int i = 0; i < M; ++i) {
        const Real a = i * h_, b = (i + 1) * h_;
        table_[i + 1] = table_[i] + simpson(a, b, n(a), n(0.5 * (a + b)), n(b), 0);
    }
    period_ = table_[M];
    // Values of n between table points, for travel_time(): keep the profile.
    index_ = std::move(index);
    constant_ = constant;
    centre_ = c;
    const Real x0 = params.get<Real>("center", origin_ + 0.25 * length_);
    tau0_ = travel_time(x0);
    width_ = params.get<Real>("width", 0.1 * period_);
    if (!(width_ > 0)) throw ConfigError(params.path() + ".width", "must be positive");
    amplitude_ = params.get<Real>("amplitude", 1.0);
    dir_ = params.get<int>("direction", 1);
    if (dir_ != 1 && dir_ != -1) throw ConfigError(params.path() + ".direction", "must be 1 or -1");
}

MatchedPulse::~MatchedPulse() = default;

Real MatchedPulse::travel_time(Real x) const
{
    Real xi = open_ ? std::clamp(x - origin_, Real(0), length_) : std::fmod(x - origin_, length_);
    if (xi < 0) xi += length_;
    const int i = std::min(static_cast<int>(xi / h_), static_cast<int>(table_.size()) - 2);
    const Real a = i * h_;
    if (!index_) return table_[i] + constant_ * (xi - a);
    // tau(a) + int_a^xi n, by adaptive Simpson again.
    auto n = [this](Real s) {
        std::array<Real, 3> y = centre_;
        y[axis_] = origin_ + s;
        return (*index_)(y);
    };
    std::function<Real(Real, Real, Real, Real, Real, int)> simpson = [&](Real lo, Real hi, Real fa, Real fm, Real fb,
                                                                        int depth) -> Real {
        const Real m = 0.5 * (lo + hi), lm = 0.5 * (lo + m), rm = 0.5 * (m + hi);
        const Real flm = n(lm), frm = n(rm);
        const Real whole = (hi - lo) / 6 * (fa + 4 * fm + fb);
        const Real left = (m - lo) / 6 * (fa + 4 * flm + fm), right = (hi - m) / 6 * (fm + 4 * frm + fb);
        if (depth > 50 || std::abs(left + right - whole) < 1e-15 * length_) return left + right + (left + right - whole) / 15;
        return simpson(lo, m, fa, flm, fm, depth + 1) + simpson(m, hi, fm, frm, fb, depth + 1);
    };
    if (xi <= a) return table_[i];
    return table_[i] + simpson(a, xi, n(a), n(0.5 * (a + xi)), n(xi), 0);
}

bool MatchedPulse::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "E" && name != "H") return false;
    Vec3 dir{};
    dir[pol_] = 1;
    if (name == "H") {
        Vec3 e{};
        e[axis_] = 1;
        dir = cross(e, dir);
        for (auto& v : dir) v *= dir_;
    }
    f = [this, dir, t](std::span<const Real> x, std::span<Scalar> v) {
        Real z = travel_time(x[axis_]) - tau0_ - dir_ * t;
        if (!open_) z -= period_ * std::round(z / period_);
        const Real g = amplitude_ * std::exp(-(z / width_) * (z / width_));
        for (int a = 0; a < 3; ++a) v[a] = g * dir[a];
    };
    return true;
}

// ------------------------------------------------------------------ layered pulse

LayeredPulse::LayeredPulse(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    on_box_ = ctx->keeps_box();
    params.expect_keys({"epsilon", "mu", "axis", "polarization", "center", "width", "amplitude", "direction"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "layered-pulse needs dim 3");
    const auto axes = read_axes(params);
    axis_ = axes[0];
    pol_ = axes[1];
    if (!ctx->periodic()[axis_]) throw ConfigError(params.path() + ".axis", "must be periodic");
    if (!params.has("epsilon")) throw ConfigError(params.path() + ".epsilon", "is required (a step profile)");
    const Layers l = read_layers(params.child("epsilon"), *ctx, axis_);
    origin_ = ctx->origin()[axis_];
    length_ = ctx->lengths()[axis_];
    low_ = l.low - origin_;
    high_ = l.high - origin_;
    if (!(low_ >= 0 && high_ <= length_ && high_ > low_))
        throw ConfigError(params.child("epsilon").path(), "the layer must lie inside the box along the axis");
    mu_ = positive(params, "mu");
    eps_ = {l.inside, l.outside};
    for (int i = 0; i < 2; ++i) {
        speed_[i] = 1 / std::sqrt(eps_[i] * mu_);
        imp_[i] = std::sqrt(mu_ / eps_[i]);
    }
    theta_low_ = low_ / speed_[1];
    theta_high_ = theta_low_ + (high_ - low_) / speed_[0];
    period_ = theta_high_ + (length_ - high_) / speed_[1];
    const Real x0 = params.get<Real>("center", origin_ + 0.5 * low_) - origin_;
    const Real w = params.get<Real>("width", 0.02 * length_);
    if (!(w > 0)) throw ConfigError(params.path() + ".width", "must be positive");
    layer0_ = layer_of(x0);
    const Real gap = std::min({std::abs(x0 - low_), std::abs(x0 - high_), std::abs(x0 + length_ - high_),
                               std::abs(x0 - length_ - low_)});
    if (gap < 7 * w) throw ConfigError(params.path() + ".center", "the pulse must start 7 widths away from both interfaces");
    tw_ = w / speed_[layer0_];
    theta0_ = theta(x0);
    amplitude_ = params.get<Real>("amplitude", 1.0);
    dir0_ = params.get<int>("direction", 1);
    if (dir0_ != 1 && dir0_ != -1) throw ConfigError(params.path() + ".direction", "must be 1 or -1");
}

int LayeredPulse::layer_of(Real x) const { return (x > low_ && x < high_) ? 0 : 1; }

Real LayeredPulse::theta(Real x) const
{
    Real xi = std::fmod(x, length_);
    if (xi < 0) xi += length_;
    if (xi <= low_) return xi / speed_[1];
    if (xi <= high_) return theta_low_ + (xi - low_) / speed_[0];
    return theta_high_ + (xi - high_) / speed_[1];
}

std::vector<LayeredPulse::Packet> LayeredPulse::packets(Real t) const
{
    // The segment of the unrolled travel-time line that holds theta0.
    Packet first{amplitude_, theta0_, 0, 0, dir0_, layer0_};
    if (layer0_ == 0) {
        first.lo = theta_low_;
        first.hi = theta_high_;
    } else if (theta0_ <= theta_low_) {
        first.lo = theta_high_ - period_;
        first.hi = theta_low_;
    } else {
        first.lo = theta_high_;
        first.hi = theta_low_ + period_;
    }
    std::vector<Packet> out, todo{first};
    while (!todo.empty()) {
        Packet p = todo.back();
        todo.pop_back();
        out.push_back(p);
        if (out.size() > 200000) throw Error("layered-pulse: too many wave packets (shorten the run)");
        // The interface ahead of the packet, and whether its centre gets within 8 widths of it by time t.
        const Real face = p.dir > 0 ? p.hi : p.lo;
        const Real reach = p.dir > 0 ? (p.p0 + t + 8 * tw_) - face : face - (p.p0 - t - 8 * tw_);
        if (reach <= 0) continue;
        const int other = 1 - p.layer;
        const Real z1 = imp_[p.layer], z2 = imp_[other];
        const Real R = (z2 - z1) / (z2 + z1), T = 2 * z2 / (z2 + z1);
        const Real seg_other = other == 0 ? theta_high_ - theta_low_ : period_ - (theta_high_ - theta_low_);
        if (std::abs(R * p.amp) > 1e-14 * std::abs(amplitude_))
            todo.push_back({R * p.amp, 2 * face - p.p0, p.lo, p.hi, -p.dir, p.layer});
        if (std::abs(T * p.amp) > 1e-14 * std::abs(amplitude_)) {
            Packet q{T * p.amp, p.p0, 0, 0, p.dir, other};
            if (p.dir > 0) {
                q.lo = face;
                q.hi = face + seg_other;
            } else {
                q.hi = face;
                q.lo = face - seg_other;
            }
            todo.push_back(q);
        }
    }
    return out;
}

bool LayeredPulse::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "E" && name != "H") return false;
    const bool electric = name == "E";
    Vec3 dir{};
    dir[pol_] = 1;
    if (!electric) {
        Vec3 e{};
        e[axis_] = 1;
        dir = cross(e, dir);
    }
    auto list = packets(t);
    f = [this, list = std::move(list), dir, electric, t](std::span<const Real> x, std::span<Scalar> v) {
        const Real xi = x[axis_] - origin_;
        const int layer = layer_of(std::fmod(std::fmod(xi, length_) + length_, length_));
        const Real th = theta(xi);
        Real s = 0;
        for (const Packet& p : list) {
            if (p.layer != layer) continue;
            const Real u = th + period_ * std::ceil((p.lo - th) / period_);
            if (u > p.hi) continue;
            const Real z = (u - p.p0 - p.dir * t) / tw_;
            const Real g = p.amp * std::exp(-z * z);
            s += electric ? g : p.dir * g / imp_[layer];
        }
        for (int a = 0; a < 3; ++a) v[a] = s * dir[a];
    };
    return true;
}

// ------------------------------------------------------------------ layered cavity

LayeredCavity::LayeredCavity(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    on_box_ = ctx->keeps_box();
    params.expect_keys({"epsilon", "root", "mode_y", "amplitude", "polarization"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "layered-cavity needs dim 3");
    te_ = params.get<std::string>("polarization", "tm") == "te";
    if (!te_) need_walls(*ctx, params, "layered-cavity");
    else if (ctx->periodic()[0] || ctx->periodic()[1] || !ctx->periodic()[2])
        throw ConfigError(params.path(), "layered-cavity with polarization te needs walls along x and y and a periodic z axis (B is along z)");
    if (!params.has("epsilon")) throw ConfigError(params.path() + ".epsilon", "is required (a step profile)");
    const Layers l = read_layers(params.child("epsilon"), *ctx, 0);
    for (int a = 0; a < 3; ++a) origin_[a] = ctx->origin()[a];
    lx_ = ctx->lengths()[0];
    Real el = 0, er = 0;
    const Real lo = l.low - origin_[0], hi = l.high - origin_[0];
    if (lo <= 1e-12 * lx_ && hi < lx_) {
        el = l.inside;
        er = l.outside;
        d_ = hi;
    } else if (hi >= lx_ * (1 - 1e-12) && lo > 0) {
        el = l.outside;
        er = l.inside;
        d_ = lo;
    } else {
        throw ConfigError(params.child("epsilon").path(), "the dielectric layer must touch exactly one x wall");
    }
    const int m = params.get<int>("mode_y", 1);
    if (m < 1) throw ConfigError(params.path() + ".mode_y", "must be 1 or more");
    ky_ = std::numbers::pi * m / ctx->lengths()[1];
    const int root = params.get<int>("root", 1);
    if (root < 1) throw ConfigError(params.path() + ".root", "must be 1 or more");
    amp_ = params.get<Real>("amplitude", 1.0);
    const auto polarization = params.get<std::string>("polarization", "tm");
    if (polarization != "tm" && polarization != "te") throw ConfigError(params.path() + ".polarization", "must be tm (E along z) or te (H along z)");
    // X'' + q2 X = 0 in each layer with q2 = eps w^2 - ky^2, which is negative (evanescent) below the
    // layer's cutoff. sn(q2, x) = sin(qx)/q (or sinh), cs(q2, x) = cos(qx) (or cosh): smooth through q2 = 0.
    // X = sn_l(x) for x < d and C sn_r(L - x) beyond; X and X' continuous give
    // F(w) = sn_l(d) cs_r(L - d) + cs_l(d) sn_r(L - d) = 0.
    el_ = el;
    er_ = er;
    auto F = [&](Real w) {
        const Real ql = el * w * w - ky_ * ky_, qr = er * w * w - ky_ * ky_;
        if (te_) return ql / el * sn(ql, d_) * cs(qr, lx_ - d_) + qr / er * sn(qr, lx_ - d_) * cs(ql, d_);
        return sn(ql, d_) * cs(qr, lx_ - d_) + cs(ql, d_) * sn(qr, lx_ - d_);
    };
    // Below the smaller cutoff both layers are evanescent and F > 0: scan up from there, then bisect.
    const Real w0 = ky_ / std::sqrt(std::max(el, er)) * (1 + 1e-9) + 1e-9;
    const Real dw = std::numbers::pi / (lx_ * std::sqrt(std::max(el, er))) / 200;
    Real a = w0, fa = F(a);
    int found = 0;
    for (int i = 0; i < 10000000 && found < root; ++i) {
        const Real b = a + dw, fb = F(b);
        if (fa == 0 || fa * fb < 0) {
            Real lo2 = a, hi2 = b, flo = fa;
            for (int it = 0; it < 200; ++it) {
                const Real mid = 0.5 * (lo2 + hi2), fm = F(mid);
                if ((fm < 0) == (flo < 0)) {
                    lo2 = mid;
                    flo = fm;
                } else {
                    hi2 = mid;
                }
            }
            if (++found == root) omega_ = 0.5 * (lo2 + hi2);
        }
        a = b;
        fa = fb;
    }
    if (found < root) throw ConfigError(params.path() + ".root", "no such root found");
    const Real ql = el * omega_ * omega_ - ky_ * ky_, qr = er * omega_ * omega_ - ky_ * ky_;
    const Real sr = sn(qr, lx_ - d_), cr = cs(qr, lx_ - d_);
    // X continuous: sn_l(d) = C sn_r(L - d); X' continuous: cs_l(d) = -C cs_r(L - d).
    c_ = std::abs(sr) * std::sqrt(std::abs(qr) + 1) > std::abs(cr) ? sn(ql, d_) / sr : -cs(ql, d_) / cr;
    // Y continuous: cs_l(d) = C cs_r(L - d); Y' / eps continuous: -ql sn_l(d) / el = C qr sn_r(L - d) / er.
    if (te_) c_ = std::abs(cr) > std::abs(sr) * std::sqrt(std::abs(qr)) ? cs(ql, d_) / cr : -(ql / el * sn(ql, d_)) / (qr / er * sr);
    alpha_ = ql;
    beta_ = qr;
}

Real LayeredCavity::sn(Real q2, Real x)
{
    if (std::abs(q2) * x * x < 1e-8) return x * (1 - q2 * x * x / 6);
    if (q2 > 0) return std::sin(std::sqrt(q2) * x) / std::sqrt(q2);
    return std::sinh(std::sqrt(-q2) * x) / std::sqrt(-q2);
}

Real LayeredCavity::cs(Real q2, Real x)
{
    if (q2 > 0) return std::cos(std::sqrt(q2) * x);
    return std::cosh(std::sqrt(-q2) * x);
}

std::array<Real, 2> LayeredCavity::profile(Real x) const
{
    // alpha_, beta_ hold q2 of the two layers; X' = cs since d sn / dx = cs and d cs / dx = -q2 sn.
    if (te_) {
        if (x <= d_) return {cs(alpha_, x), -alpha_ * sn(alpha_, x)};
        return {c_ * cs(beta_, lx_ - x), c_ * beta_ * sn(beta_, lx_ - x)};
    }
    if (x <= d_) return {sn(alpha_, x), cs(alpha_, x)};
    return {c_ * sn(beta_, lx_ - x), -c_ * cs(beta_, lx_ - x)};
}

bool LayeredCavity::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "E" && name != "H") return false;
    const bool electric = name == "E";
    const Real cosine = amp_ * std::cos(omega_ * t), sine = amp_ * std::sin(omega_ * t) / omega_;
    const Real time = te_ ? (electric ? sine : cosine) : electric ? cosine : -sine;
    f = [this, time, electric](std::span<const Real> x, std::span<Scalar> v) {
        const auto X = profile(x[0] - origin_[0]);
        const Real y = x[1] - origin_[1];
        if (te_) {
            const Real eps = x[0] - origin_[0] <= d_ ? el_ : er_;
            v[0] = electric ? -time / eps * ky_ * X[0] * std::sin(ky_ * y) : 0;
            v[1] = electric ? -time / eps * X[1] * std::cos(ky_ * y) : 0;
            v[2] = electric ? 0 : time * X[0] * std::cos(ky_ * y);
            return;
        }
        if (electric) {
            v[0] = v[1] = 0;
            v[2] = time * X[0] * std::sin(ky_ * y);
        } else { // curl(E_z z) = (dE_z/dy, -dE_z/dx, 0)
            v[0] = time * X[0] * ky_ * std::cos(ky_ * y);
            v[1] = -time * X[1] * std::sin(ky_ * y);
            v[2] = 0;
        }
    };
    return true;
}

// ------------------------------------------------------------------ annulus mode

namespace {

/// J_nu and Y_nu at x, and their derivatives: f' = (nu / x) f_nu - f_{nu + 1}.
struct Bessel {
    Bessel(Real nu, Real x) : J(std::cyl_bessel_j(nu, x)), Y(std::cyl_neumann(nu, x))
    {
        dJ = nu / x * J - std::cyl_bessel_j(nu + 1, x);
        dY = nu / x * Y - std::cyl_neumann(nu + 1, x);
    }
    Real J, Y, dJ, dY;
};

} // namespace

AnnulusMode::AnnulusMode(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    params.expect_keys({"polarization", "mode", "root", "amplitude", "epsilon", "mu"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "annulus-mode needs dim 3");
    const MeshGeometry& g = ctx->geometry();
    if (g.type != MeshGeometry::Type::Annulus) throw ConfigError(params.path(), "annulus-mode needs mesh.geometry annulus");
    const auto pol = params.get<std::string>("polarization", "tm");
    if (pol != "tm" && pol != "te" && pol != "tem")
        throw ConfigError(params.path() + ".polarization", "must be tm, te or tem, not '" + pol + "'");
    te_ = pol == "te";
    if (te_ && !ctx->periodic()[2])
        throw ConfigError(params.path() + ".polarization", "te needs a periodic z axis (its H is normal to walls there)");
    const int m = params.get<int>("mode", 1), root = params.get<int>("root", 1);
    if (pol == "tem") {
        tem_ = true;
        travelling_ = open_axis(*ctx, 2);
        if (!ctx->periodic()[1] || !(ctx->periodic()[2] || travelling_))
            throw ConfigError(params.path() + ".polarization", "tem needs a full ring and a z axis that is periodic or open at both ends");
        need_walls(*ctx, params, "annulus-mode", 0, 0);
        if (m < 0) throw ConfigError(params.path() + ".mode", "must be 0 or more");
        if (params.has("root")) throw ConfigError(params.path() + ".root", "does not apply to polarization tem");
        center_ = g.center;
        amp_ = params.get<Real>("amplitude", 1.0);
        eps_ = positive(params, "epsilon");
        mu_ = positive(params, "mu");
        k_ = 2 * std::numbers::pi * m / ctx->lengths()[2];
        omega_ = k_ / std::sqrt(eps_ * mu_);
        return;
    }
    if (m < (te_ ? 0 : 1)) throw ConfigError(params.path() + ".mode", te_ ? "must be 0 or more" : "must be 1 or more");
    if (root < 1) throw ConfigError(params.path() + ".root", "must be 1 or more");
    for (const auto& s : ctx->boundary_segments())
        if (s.type != BoundaryType::SlipWall) throw ConfigError(s.path, "annulus-mode of polarization " + pol + " needs conducting walls");
    r0_ = g.radii[0];
    r1_ = g.radii[1];
    angle_ = g.angles[0];
    center_ = g.center;
    nu_ = (ctx->periodic()[1] ? 2 : 1) * std::numbers::pi * m / (g.angles[1] - g.angles[0]);
    amp_ = params.get<Real>("amplitude", 1.0);
    eps_ = positive(params, "epsilon");
    mu_ = positive(params, "mu");

    // The condition at r1 as a function of k. Its roots are close to pi / (r1 - r0) apart, and none lies below the
    // smallest k that reaches the angular wavenumber at r1, nu / r1.
    const auto F = [&](Real k) {
        const Bessel a(nu_, k * r0_), b(nu_, k * r1_);
        return te_ ? b.dJ * a.dY - b.dY * a.dJ : b.J * a.Y - b.Y * a.J;
    };
    const Real dk = std::numbers::pi / (r1_ - r0_) / 200;
    Real lo = std::max(nu_ / r1_, 1e-3 * dk) * (1 + 1e-9), flo = F(lo);
    for (int found = 0, i = 0; found < root; ++i) {
        if (i > 200 * (root + 100) * 10) throw ConfigError(params.path() + ".root", "no such root found");
        const Real hi = lo + dk, fhi = F(hi);
        if ((flo < 0) != (fhi < 0) && ++found == root) {
            Real a = lo, b = hi;
            for (int it = 0; it < 100; ++it) {
                const Real mid = 0.5 * (a + b);
                ((F(mid) < 0) == (flo < 0) ? a : b) = mid;
            }
            k_ = 0.5 * (a + b);
        }
        lo = hi;
        flo = fhi;
    }
    omega_ = k_ / std::sqrt(eps_ * mu_);
    const Bessel a(nu_, k_ * r0_);
    at_r0_ = te_ ? std::array<Real, 2>{a.dY, -a.dJ} : std::array<Real, 2>{a.Y, -a.J};
    Real most = 0;
    for (int i = 0; i <= 1000; ++i) most = std::max(most, std::abs(radial(r0_ + (r1_ - r0_) * i / 1000)[0]));
    scale_ = 1 / most;
}

std::array<Real, 2> AnnulusMode::radial(Real r) const
{
    const Bessel b(nu_, k_ * r);
    return {scale_ * (at_r0_[0] * b.J + at_r0_[1] * b.Y), scale_ * k_ * (at_r0_[0] * b.dJ + at_r0_[1] * b.dY)};
}

bool AnnulusMode::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "E" && name != "H") return false;
    if (tem_) {
        const bool electric = name == "E";
        const Real size = amp_ * (electric ? 1 : std::sqrt(eps_ / mu_)), c = size * (electric ? std::cos(omega_ * t) : std::sin(omega_ * t));
        f = [this, electric, c, size, t](std::span<const Real> x, std::span<Scalar> v) {
            const Real X = x[0] - center_[0], Y = x[1] - center_[1], r2 = X * X + Y * Y;
            const Real s = (travelling_ ? size * std::cos(k_ * x[2] - omega_ * t) : c * (electric ? std::cos(k_ * x[2]) : std::sin(k_ * x[2]))) / r2;
            // e_r / r or e_theta / r.
            v[0] = electric ? s * X : -s * Y;
            v[1] = electric ? s * Y : s * X;
            v[2] = 0;
        };
        return true;
    }
    const bool along_z = (name == "E") != te_;
    const Real c = along_z ? amp_ * std::cos(omega_ * t)
                           : amp_ * std::sin(omega_ * t) / omega_ * (te_ ? 1 / eps_ : -1 / mu_);
    f = [this, along_z, c](std::span<const Real> x, std::span<Scalar> v) {
        const Real X = x[0] - center_[0], Y = x[1] - center_[1], r = std::hypot(X, Y);
        // The angle from angles[0], in [0, 2 pi) up to round-off just below 0.
        Real a = std::atan2(Y, X) - angle_;
        const Real turn = 2 * std::numbers::pi;
        a -= turn * std::floor(a / turn + 1e-9);
        const auto [R, dR] = radial(r);
        const Real s = std::sin(nu_ * a), k = std::cos(nu_ * a), g = te_ ? k : s, dg = te_ ? -nu_ * s : nu_ * k;
        v[0] = v[1] = v[2] = 0;
        if (along_z) {
            v[2] = c * R * g;
            return;
        }
        // curl(u z) = (1 / r) u_theta e_r - u_r e_theta.
        const Real er = c * R * dg / r, et = -c * dR * g;
        v[0] = (er * X - et * Y) / r;
        v[1] = (er * Y + et * X) / r;
    };
    return true;
}

} // namespace gemina
