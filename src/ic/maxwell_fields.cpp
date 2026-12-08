#include "gemina/ic/maxwell_fields.hpp"

#include <cmath>
#include <complex>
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

} // namespace

PlaneWave::PlaneWave(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    params.expect_keys({"wavenumbers", "polarization", "amplitude", "phase", "epsilon", "mu", "conductivity",
                        "magnetization_relaxation", "polarization_relaxation", "temperature"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "plane-wave needs dim 3");
    for (int a = 0; a < 3; ++a)
        if (!ctx->periodic()[a]) throw ConfigError(params.path(), "plane-wave needs a periodic box");
    std::array<int, 3> n{1, 0, 0};
    if (params.has("wavenumbers")) {
        const Config c = params.child("wavenumbers");
        if (!c.is_sequence() || c.size() != 3) throw ConfigError(c.path(), "expected three integers");
        for (int a = 0; a < 3; ++a) n[a] = c.at(a).as<int>();
    }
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
    omega_ = std::sqrt(dot(k_, k_) / (eps * mu_));

    // Damping: E and H ~ exp(i k.x + lambda t) with (eps lambda + a)(mu lambda + b) + |k|^2 = 0.
    auto nonnegative = [&params](const std::string& key) {
        const Real v = params.get<Real>(key, 0.0);
        if (!(v >= 0)) throw ConfigError(params.child(key).path(), "must be nonnegative");
        return v;
    };
    const Real kk = dot(k_, k_);
    const Real a = nonnegative("conductivity") + nonnegative("magnetization_relaxation") * kk;
    const Real b = nonnegative("polarization_relaxation") * kk;
    using C = std::complex<Real>;
    const C disc = std::sqrt(C((eps * b - mu_ * a) * (eps * b - mu_ * a) - 4 * eps * mu_ * kk, 0));
    const C r1 = (-(eps * b + mu_ * a) + disc) / (2 * eps * mu_);
    const C r2 = (-(eps * b + mu_ * a) - disc) / (2 * eps * mu_);
    // The root that reduces to -i w without damping (Im < 0); of two real roots, the slower decay.
    lambda_ = r1.imag() < r2.imag() ? r1 : (r2.imag() < r1.imag() ? r2 : (r1.real() > r2.real() ? r1 : r2));
    h_factor_ = C(0, -1) / (mu_ * lambda_ + b);

    if (params.has("temperature")) {
        const Config T = params.child("temperature");
        if (T.is_map()) {
            temperature_ = make_scalar_field(T, *ctx);
        } else {
            const Real v = T.as<Real>();
            if (!(v > 0)) throw ConfigError(T.path(), "must be positive");
            temperature_ = std::make_unique<Constant>(v);
        }
    }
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
    f = [dir, scale, k = k_, x0 = origin_, ph = phase_](std::span<const Real> x, std::span<Scalar> v) {
        Real arg = ph;
        for (int a = 0; a < 3; ++a) arg += k[a] * (x[a] - x0[a]);
        const Real c = (scale * std::exp(C(0, arg))).real();
        for (int a = 0; a < 3; ++a) v[a] = c * dir[a];
    };
    return true;
}

CavityMode::CavityMode(std::shared_ptr<const DecContext> ctx, const Config& params)
{
    params.expect_keys({"modes", "polarization", "amplitude", "epsilon", "mu"});
    if (ctx->dim() != 3) throw ConfigError(params.path(), "cavity-mode needs dim 3");
    for (int a = 0; a < 3; ++a)
        if (ctx->periodic()[a]) throw ConfigError(params.path(), "cavity-mode needs walls on every axis (periodic: false)");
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
    const Vec3 p = transverse(params, k_);
    const Real amp = params.get<Real>("amplitude", 1.0);
    for (int a = 0; a < 3; ++a) A_[a] = amp * p[a];
    const Real eps = positive(params, "epsilon");
    mu_ = positive(params, "mu");
    omega_ = std::sqrt(dot(k_, k_) / (eps * mu_));
}

bool CavityMode::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "E" && name != "H") return false;
    const bool electric = name == "E";
    // E_a = A_a cos(k_a x_a) prod_{b != a} sin(k_b x_b); (curl E)_a = (k x A)_a sin(k_a x_a) prod_{b != a} cos(k_b x_b).
    const Vec3 amp = electric ? A_ : cross(k_, A_);
    const Real time = electric ? std::cos(omega_ * t) : -std::sin(omega_ * t) / (mu_ * omega_);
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

} // namespace gemina
