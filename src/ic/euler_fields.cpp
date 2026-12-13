#include "gemina/ic/euler_fields.hpp"

#include <cmath>
#include <numbers>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

constexpr Real pi = std::numbers::pi_v<Real>;

class AtZero final : public ScalarField {
public:
    explicit AtZero(EulerFields::TimeScalar f) : f_(std::move(f)) {}
    [[nodiscard]] Real operator()(std::span<const Real> x) const override { return f_(x, 0.0); }

private:
    EulerFields::TimeScalar f_;
};

EulerState read_state(const Config& c, int dim)
{
    static const char* comps[] = {"u", "v", "w"};
    std::vector<std::string> keys{"rho", "p"};
    for (int a = 0; a < dim; ++a) keys.push_back(comps[a]);
    c.expect_keys(keys);
    EulerState s;
    s.rho = c.get<Real>("rho");
    s.p = c.get<Real>("p");
    if (!(s.rho > 0)) throw ConfigError(c.path() + ".rho", "must be positive");
    if (!(s.p > 0)) throw ConfigError(c.path() + ".p", "must be positive");
    for (int a = 0; a < dim; ++a) s.u[a] = c.get<Real>(comps[a], 0.0);
    return s;
}

std::vector<Real> per_axis(const Config& params, const std::string& key, int dim, std::vector<Real> fallback)
{
    if (!params.has(key)) return fallback;
    const Config c = params.child(key);
    if (!c.is_sequence() || static_cast<int>(c.size()) != dim)
        throw ConfigError(c.path(), "expected " + std::to_string(dim) + " entries, one per axis");
    std::vector<Real> out;
    for (std::size_t i = 0; i < c.size(); ++i) out.push_back(c.at(i).as<Real>());
    return out;
}

} // namespace

void EulerFields::set(TimeScalar rho, TimeScalar p, TimeVector u, bool exact, bool timed)
{
    timed_ = exact || timed;
    rho_ = std::move(rho);
    p_ = std::move(p);
    u_ = std::move(u);
    exact_ = exact;
    at0_["rho"] = std::make_unique<AtZero>(rho_);
    at0_["p"] = std::make_unique<AtZero>(p_);
}

const ScalarField* EulerFields::scalar(const std::string& name) const
{
    const auto it = at0_.find(name);
    return it == at0_.end() ? nullptr : it->second.get();
}

bool EulerFields::scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const
{
    if (t > 0 && !timed_) return false;
    if (name == "rho") f = [r = rho_, t](std::span<const Real> x) { return r(x, t); };
    else if (name == "p") f = [p = p_, t](std::span<const Real> x) { return p(x, t); };
    else return false;
    return true;
}

bool EulerFields::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "u" || (t > 0 && !timed_)) return false;
    f = [u = u_, t](std::span<const Real> x, std::span<Scalar> v) { u(x, t, v); };
    return true;
}

RiemannProblem::RiemannProblem(std::shared_ptr<const DecContext> ctx, const Config& params) : EulerFields(std::move(ctx))
{
    params.expect_keys({"axis", "x0", "left", "right"});
    const int n = ctx_->dim();
    const int axis = params.get<int>("axis", 0);
    if (axis < 0 || axis >= n) throw ConfigError(params.path() + ".axis", "must be between 0 and dim - 1");
    const Real x0 = params.get<Real>("x0", ctx_->origin()[axis] + 0.5 * ctx_->lengths()[axis]);
    auto state = [](const Config& c) {
        c.expect_keys({"rho", "u", "p"});
        EulerState s;
        s.rho = c.get<Real>("rho");
        s.p = c.get<Real>("p");
        s.u[0] = c.get<Real>("u", 0.0);
        if (!(s.rho > 0)) throw ConfigError(c.path() + ".rho", "must be positive");
        if (!std::isfinite(s.p)) throw ConfigError(c.path() + ".p", "must be finite");
        return s;
    };
    const EulerState L = state(params.child("left")), R = state(params.child("right"));
    auto pick = [axis, x0, L, R](std::span<const Real> x) { return x[axis] < x0 ? L : R; };
    set([pick](std::span<const Real> x, Real) { return pick(x).rho; },
        [pick](std::span<const Real> x, Real) { return pick(x).p; },
        [pick, axis](std::span<const Real> x, Real, std::span<Scalar> v) {
            for (auto& c : v) c = 0;
            v[axis] = pick(x).u[0];
        },
        false);
}

RiemannProblem2D::RiemannProblem2D(std::shared_ptr<const DecContext> ctx, const Config& params)
    : EulerFields(std::move(ctx))
{
    params.expect_keys({"center", "ne", "nw", "sw", "se"});
    if (ctx_->dim() != 2) throw ConfigError(params.path(), "riemann-2d needs dim 2");
    const auto c = per_axis(params, "center", 2,
                            {ctx_->origin()[0] + 0.5 * ctx_->lengths()[0], ctx_->origin()[1] + 0.5 * ctx_->lengths()[1]});
    const EulerState ne = read_state(params.child("ne"), 2), nw = read_state(params.child("nw"), 2),
                     sw = read_state(params.child("sw"), 2), se = read_state(params.child("se"), 2);
    auto pick = [c, ne, nw, sw, se](std::span<const Real> x) {
        if (x[1] >= c[1]) return x[0] >= c[0] ? ne : nw;
        return x[0] >= c[0] ? se : sw;
    };
    set([pick](std::span<const Real> x, Real) { return pick(x).rho; },
        [pick](std::span<const Real> x, Real) { return pick(x).p; },
        [pick](std::span<const Real> x, Real, std::span<Scalar> v) {
            const EulerState s = pick(x);
            v[0] = s.u[0];
            v[1] = s.u[1];
        },
        false);
}

EntropyWave::EntropyWave(std::shared_ptr<const DecContext> ctx, const Config& params) : EulerFields(std::move(ctx))
{
    params.expect_keys({"rho0", "p0", "amplitude", "velocity", "wavenumber"});
    const int n = ctx_->dim();
    const Real rho0 = params.get<Real>("rho0", 1.0), p0 = params.get<Real>("p0", 1.0);
    const Real A = params.get<Real>("amplitude", 0.2);
    if (!(rho0 > 0) || !(p0 > 0)) throw ConfigError(params.path(), "rho0 and p0 must be positive");
    if (!(std::abs(A) < 1)) throw ConfigError(params.path() + ".amplitude", "must be below 1 in magnitude");
    std::vector<Real> u0(n, 0.0), k0(n, 0.0);
    u0[0] = 1;
    k0[0] = 1;
    const auto u = per_axis(params, "velocity", n, u0), k = per_axis(params, "wavenumber", n, k0);
    for (int a = 0; a < n; ++a)
        if (k[a] != 0 && !ctx_->periodic()[a])
            throw ConfigError(params.path() + ".wavenumber", "entropy-wave needs a periodic axis along the wave");
    const auto o = ctx_->origin(), L = ctx_->lengths();
    auto phase = [=](std::span<const Real> x, Real t) {
        Real s = 0;
        for (int a = 0; a < n; ++a) s += k[a] * (x[a] - o[a] - u[a] * t) / L[a];
        return 2 * pi * s;
    };
    set([=](std::span<const Real> x, Real t) { return rho0 * (1 + A * std::sin(phase(x, t))); },
        [p0](std::span<const Real>, Real) { return p0; },
        [u, n](std::span<const Real>, Real, std::span<Scalar> v) {
            for (int a = 0; a < n; ++a) v[a] = u[a];
        },
        true);
}

AcousticWave::AcousticWave(std::shared_ptr<const DecContext> ctx, const Config& params) : EulerFields(std::move(ctx))
{
    params.expect_keys({"axis", "rho0", "p0", "gamma", "amplitude", "wavenumber"});
    const int n = ctx_->dim();
    const int axis = params.get<int>("axis", 0);
    if (axis < 0 || axis >= n) throw ConfigError(params.path() + ".axis", "must be between 0 and dim - 1");
    if (!ctx_->periodic()[axis]) throw ConfigError(params.path() + ".axis", "acoustic-wave needs a periodic axis");
    const Real rho0 = params.get<Real>("rho0", 1.0), p0 = params.get<Real>("p0", 1.0);
    const Real gamma = params.get<Real>("gamma", 1.4), A = params.get<Real>("amplitude", 1e-4);
    const Real k = params.get<Real>("wavenumber", 1.0);
    if (!(rho0 > 0) || !(p0 > 0) || !(gamma > 1)) throw ConfigError(params.path(), "needs rho0 > 0, p0 > 0, gamma > 1");
    const Real c0 = std::sqrt(gamma * p0 / rho0);
    const Real o = ctx_->origin()[axis], L = ctx_->lengths()[axis];
    auto S = [=](std::span<const Real> x, Real t) { return std::sin(2 * pi * k * (x[axis] - o - c0 * t) / L); };
    set([=](std::span<const Real> x, Real t) { return rho0 * (1 + A * S(x, t)); },
        [=](std::span<const Real> x, Real t) { return p0 + A * rho0 * c0 * c0 * S(x, t); },
        [=](std::span<const Real> x, Real t, std::span<Scalar> v) {
            for (auto& c : v) c = 0;
            v[axis] = A * c0 * S(x, t);
        },
        true);
}

IsentropicVortex::IsentropicVortex(std::shared_ptr<const DecContext> ctx, const Config& params)
    : EulerFields(std::move(ctx))
{
    params.expect_keys({"gamma", "beta", "center", "velocity"});
    if (ctx_->dim() != 2) throw ConfigError(params.path(), "isentropic-vortex needs dim 2");
    if (!ctx_->periodic()[0] || !ctx_->periodic()[1])
        throw ConfigError(params.path(), "isentropic-vortex needs a doubly periodic domain");
    const Real gamma = params.get<Real>("gamma", 1.4), beta = params.get<Real>("beta", 5.0);
    if (!(gamma > 1)) throw ConfigError(params.path() + ".gamma", "must be greater than 1");
    const auto o = ctx_->origin(), L = ctx_->lengths();
    const auto c = per_axis(params, "center", 2, {o[0] + 0.5 * L[0], o[1] + 0.5 * L[1]});
    const auto u = per_axis(params, "velocity", 2, {1.0, 1.0});
    // The offset from the (periodically translated) center, as the nearest periodic image.
    auto offset = [=](std::span<const Real> x, Real t, Real* d) {
        for (int a = 0; a < 2; ++a) {
            Real r = x[a] - c[a] - u[a] * t;
            r -= L[a] * std::round(r / L[a]);
            d[a] = r;
        }
    };
    auto rho = [=](std::span<const Real> x, Real t) {
        Real d[2];
        offset(x, t, d);
        const Real r2 = d[0] * d[0] + d[1] * d[1];
        return std::pow(1 - (gamma - 1) * beta * beta / (8 * gamma * pi * pi) * std::exp(1 - r2), 1 / (gamma - 1));
    };
    set(rho, [=](std::span<const Real> x, Real t) { return std::pow(rho(x, t), gamma); },
        [=](std::span<const Real> x, Real t, std::span<Scalar> v) {
            Real d[2];
            offset(x, t, d);
            const Real e = beta / (2 * pi) * std::exp(0.5 * (1 - d[0] * d[0] - d[1] * d[1]));
            v[0] = u[0] - e * d[1];
            v[1] = u[1] + e * d[0];
        },
        true);
}

PiecewiseProblem::PiecewiseProblem(std::shared_ptr<const DecContext> ctx, const Config& params)
    : EulerFields(std::move(ctx))
{
    params.expect_keys({"axis", "interfaces", "states"});
    const int n = ctx_->dim();
    const int axis = params.get<int>("axis", 0);
    if (axis < 0 || axis >= n) throw ConfigError(params.path() + ".axis", "must be between 0 and dim - 1");
    if (!params.has("interfaces") || !params.has("states"))
        throw ConfigError(params.path(), "piecewise needs 'interfaces' and 'states'");
    const Config ci = params.child("interfaces"), cs = params.child("states");
    if (!ci.is_sequence()) throw ConfigError(ci.path(), "expected a list of positions");
    if (!cs.is_sequence() || cs.size() != ci.size() + 1)
        throw ConfigError(cs.path(), "expected one state more than interfaces");
    struct Piece {
        Real rho, u, p, amplitude, k;
    };
    std::vector<Real> x;
    for (std::size_t i = 0; i < ci.size(); ++i) {
        x.push_back(ci.at(i).as<Real>());
        if (i > 0 && !(x[i] > x[i - 1])) throw ConfigError(ci.path(), "positions must increase");
    }
    std::vector<Piece> pieces;
    for (std::size_t i = 0; i < cs.size(); ++i) {
        const Config c = cs.at(i);
        c.expect_keys({"rho", "u", "p", "density_wave"});
        Piece q{c.get<Real>("rho"), c.get<Real>("u", 0.0), c.get<Real>("p"), 0, 0};
        if (c.has("density_wave")) {
            const Config w = c.child("density_wave");
            w.expect_keys({"amplitude", "wavenumber"});
            q.amplitude = w.get<Real>("amplitude", 0.0);
            q.k = w.get<Real>("wavenumber", 0.0);
        }
        if (!(q.rho - std::abs(q.amplitude) > 0)) throw ConfigError(c.path() + ".rho", "must stay positive");
        if (!std::isfinite(q.p)) throw ConfigError(c.path() + ".p", "must be finite");
        pieces.push_back(q);
    }
    auto pick = [axis, x, pieces](std::span<const Real> y) {
        std::size_t i = 0;
        while (i < x.size() && y[axis] >= x[i]) ++i;
        return pieces[i];
    };
    set([pick, axis](std::span<const Real> y, Real) {
            const Piece q = pick(y);
            return q.rho + q.amplitude * std::sin(q.k * y[axis]);
        },
        [pick](std::span<const Real> y, Real) { return pick(y).p; },
        [pick, axis](std::span<const Real> y, Real, std::span<Scalar> v) {
            for (auto& c : v) c = 0;
            v[axis] = pick(y).u;
        },
        false);
}

SimpleWave::SimpleWave(std::shared_ptr<const DecContext> ctx, const Config& params) : EulerFields(std::move(ctx))
{
    params.expect_keys({"axis", "rho0", "p0", "u0", "gamma", "amplitude", "wavenumber"});
    const int n = ctx_->dim();
    const int axis = params.get<int>("axis", 0);
    if (axis < 0 || axis >= n) throw ConfigError(params.path() + ".axis", "must be between 0 and dim - 1");
    if (!ctx_->periodic()[axis]) throw ConfigError(params.path() + ".axis", "simple-wave needs a periodic axis");
    const Real rho0 = params.get<Real>("rho0", 1.0), p0 = params.get<Real>("p0", 1.0), u0 = params.get<Real>("u0", 0.0);
    const Real gamma = params.get<Real>("gamma", 1.4), A = params.get<Real>("amplitude", 0.1);
    const int k = params.get<int>("wavenumber", 1);
    if (!(rho0 > 0) || !(p0 > 0) || !(gamma > 1)) throw ConfigError(params.path(), "needs rho0 > 0, p0 > 0, gamma > 1");
    const Real c0 = std::sqrt(gamma * p0 / rho0);
    if (!(c0 - 0.5 * (gamma - 1) * std::abs(A) > 0)) throw ConfigError(params.path() + ".amplitude", "too large: c <= 0");
    const Real o = ctx_->origin()[axis], L = ctx_->lengths()[axis], kk = 2 * pi * k / L;
    const Real lam0 = u0 + c0, a = 0.5 * (gamma + 1) * A;
    // The foot xi of the characteristic through (x, t): xi + (lam0 + a sin(kk (xi - o))) t = x.
    auto foot = [=](Real x, Real t) {
        Real xi = x - lam0 * t;
        for (int it = 0; it < 100; ++it) {
            const Real th = kk * (xi - o);
            const Real f = xi + (lam0 + a * std::sin(th)) * t - x, d = 1 + a * kk * std::cos(th) * t;
            const Real step = f / d;
            xi -= step;
            if (std::abs(step) <= 1e-15 * (std::abs(xi) + L)) break;
        }
        return std::sin(kk * (xi - o));
    };
    auto rho = [=](std::span<const Real> x, Real t) {
        const Real c = c0 + 0.5 * (gamma - 1) * A * foot(x[axis], t);
        return rho0 * std::pow(c / c0, 2 / (gamma - 1));
    };
    set(rho, [=](std::span<const Real> x, Real t) { return p0 * std::pow(rho(x, t) / rho0, gamma); },
        [=](std::span<const Real> x, Real t, std::span<Scalar> v) {
            for (auto& c : v) c = 0;
            v[axis] = u0 + A * foot(x[axis], t);
        },
        true);
}

UniformState::UniformState(std::shared_ptr<const DecContext> ctx, const Config& params) : EulerFields(std::move(ctx))
{
    const EulerState q = read_state(params, ctx_->dim());
    set([q](std::span<const Real>, Real) { return q.rho; }, [q](std::span<const Real>, Real) { return q.p; },
        [q](std::span<const Real>, Real, std::span<Scalar> v) {
            for (std::size_t a = 0; a < v.size(); ++a) v[a] = a < 3 ? q.u[a] : 0;
        },
        true);
}

ObliqueShock::ObliqueShock(std::shared_ptr<const DecContext> ctx, const Config& params) : EulerFields(std::move(ctx))
{
    params.expect_keys({"mach", "angle", "point", "pre", "gamma"});
    const int n = ctx_->dim();
    if (n < 2) throw ConfigError(params.path(), "oblique-shock needs a 2D or 3D mesh");
    const Real M = params.get<Real>("mach", 10.0), angle = params.get<Real>("angle", 60.0),
               gamma = params.get<Real>("gamma", 1.4);
    if (!(M > 1)) throw ConfigError(params.path() + ".mach", "must be greater than 1");
    if (!(gamma > 1)) throw ConfigError(params.path() + ".gamma", "must be greater than 1");
    if (!(angle > 0 && angle < 180)) throw ConfigError(params.path() + ".angle", "must be between 0 and 180 degrees");
    const std::vector<Real> point = per_axis(params, "point", n, ctx_->origin());
    Real rho1 = 1.4, p1 = 1;
    if (params.has("pre")) {
        const Config c = params.child("pre");
        c.expect_keys({"rho", "p"});
        rho1 = c.get<Real>("rho");
        p1 = c.get<Real>("p");
        if (!(rho1 > 0)) throw ConfigError(c.path() + ".rho", "must be positive");
        if (!(p1 > 0)) throw ConfigError(c.path() + ".p", "must be positive");
    }
    const Real a = angle * pi / 180;
    const std::array<Real, 3> nrm{std::sin(a), -std::cos(a), 0};
    const Real D = M * std::sqrt(gamma * p1 / rho1);
    const Real rho2 = rho1 * (gamma + 1) * M * M / ((gamma - 1) * M * M + 2);
    const Real p2 = p1 * (2 * gamma * M * M - (gamma - 1)) / (gamma + 1);
    const Real u2 = D * (1 - rho1 / rho2);
    auto ahead = [nrm, point, D](std::span<const Real> x, Real t) {
        Real s = 0;
        for (std::size_t b = 0; b < x.size() && b < 3; ++b) s += nrm[b] * (x[b] - point[b]);
        return s > D * t;
    };
    set([=](std::span<const Real> x, Real t) { return ahead(x, t) ? rho1 : rho2; },
        [=](std::span<const Real> x, Real t) { return ahead(x, t) ? p1 : p2; },
        [=](std::span<const Real> x, Real t, std::span<Scalar> v) {
            const bool pre = ahead(x, t);
            for (std::size_t b = 0; b < v.size(); ++b) v[b] = pre || b >= 3 ? 0 : u2 * nrm[b];
        },
        false, true);
}

NohProblem::NohProblem(std::shared_ptr<const DecContext> ctx, const Config& params) : EulerFields(std::move(ctx))
{
    params.expect_keys({"gamma", "rho0", "p0", "speed", "center"});
    const int n = ctx_->dim();
    const Real gamma = params.get<Real>("gamma", 5.0 / 3.0), rho0 = params.get<Real>("rho0", 1.0),
               p0 = params.get<Real>("p0", 1e-6), speed = params.get<Real>("speed", 1.0);
    if (!(gamma > 1)) throw ConfigError(params.path() + ".gamma", "must be greater than 1");
    if (!(rho0 > 0)) throw ConfigError(params.path() + ".rho0", "must be positive");
    if (!(p0 > 0)) throw ConfigError(params.path() + ".p0", "must be positive (the entropy is singular at p = 0)");
    if (!(speed > 0)) throw ConfigError(params.path() + ".speed", "must be positive");
    const std::vector<Real> c = per_axis(params, "center", n, std::vector<Real>(n, 0.0));
    const Real D = 0.5 * (gamma - 1) * speed;
    const Real rho_in = rho0 * std::pow((gamma + 1) / (gamma - 1), n);
    const Real p_in = 0.5 * (gamma - 1) * rho_in * speed * speed;
    auto radius = [c](std::span<const Real> x) {
        Real r2 = 0;
        for (std::size_t b = 0; b < x.size(); ++b) r2 += (x[b] - c[b]) * (x[b] - c[b]);
        return std::sqrt(r2);
    };
    auto rho_out = [=](Real r, Real t) { return rho0 * std::pow(1 + speed * t / r, n - 1); };
    set([=](std::span<const Real> x, Real t) {
            const Real r = radius(x);
            if (t > 0 && r < D * t) return rho_in;
            return r > 0 ? rho_out(r, t) : rho0;
        },
        [=](std::span<const Real> x, Real t) {
            const Real r = radius(x);
            if (t > 0 && r < D * t) return p_in;
            return r > 0 ? p0 * std::pow(rho_out(r, t) / rho0, gamma) : p0;
        },
        [=](std::span<const Real> x, Real t, std::span<Scalar> v) {
            const Real r = radius(x);
            for (auto& q : v) q = 0;
            if ((t > 0 && r < D * t) || r == 0) return;
            for (std::size_t b = 0; b < v.size(); ++b) v[b] = -speed * (x[b] - c[b]) / r;
        },
        true);
}

SedovBlast::SedovBlast(std::shared_ptr<const DecContext> ctx, const Config& params) : EulerFields(std::move(ctx))
{
    params.expect_keys({"gamma", "rho0", "p0", "energy", "radius", "center"});
    const int n = ctx_->dim();
    const Real gamma = params.get<Real>("gamma", 1.4), rho0 = params.get<Real>("rho0", 1.0),
               p0 = params.get<Real>("p0", 1e-5), E = params.get<Real>("energy", 1.0),
               R = params.get<Real>("radius", 0.05);
    if (!(gamma > 1)) throw ConfigError(params.path() + ".gamma", "must be greater than 1");
    if (!(rho0 > 0)) throw ConfigError(params.path() + ".rho0", "must be positive");
    if (!(p0 > 0)) throw ConfigError(params.path() + ".p0", "must be positive (the entropy is singular at p = 0)");
    if (!(E > 0)) throw ConfigError(params.path() + ".energy", "must be positive");
    if (!(R > 0)) throw ConfigError(params.path() + ".radius", "must be positive");
    const std::vector<Real> c = per_axis(params, "center", n, std::vector<Real>(n, 0.0));
    const Real ball = n == 1 ? 2 * R : n == 2 ? std::numbers::pi * R * R : 4 * std::numbers::pi * R * R * R / 3;
    const Real p_in = (gamma - 1) * E / ball;
    auto inside = [c, R](std::span<const Real> x) {
        Real r2 = 0;
        for (std::size_t b = 0; b < x.size(); ++b) r2 += (x[b] - c[b]) * (x[b] - c[b]);
        return r2 < R * R;
    };
    set([rho0](std::span<const Real>, Real) { return rho0; },
        [=](std::span<const Real> x, Real) { return inside(x) ? p_in + p0 : p0; },
        [](std::span<const Real>, Real, std::span<Scalar> v) {
            for (auto& q : v) q = 0;
        },
        false);
}

} // namespace gemina
