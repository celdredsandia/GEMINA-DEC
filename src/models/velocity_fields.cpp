#include "gemina/models/velocity_fields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace gemina {

namespace {

constexpr Real pi = std::numbers::pi_v<Real>;

/// The domain: lengths, origin and which axes are periodic.
struct Box {
    int n = 0;
    std::vector<Real> L, o;
    std::vector<bool> periodic;

    explicit Box(const DecContext& ctx) : n(ctx.dim())
    {
        const auto e = ctx.extent();
        L = e.lengths, o = e.origin, periodic = e.periodic;
    }

    /// Normalized coordinate along axis a.
    [[nodiscard]] Real xi(std::span<const Real> x, int a) const { return (x[a] - o[a]) / L[a]; }
    [[nodiscard]] std::vector<Real> centre() const
    {
        std::vector<Real> c(n);
        for (int a = 0; a < n; ++a) c[a] = o[a] + 0.5 * L[a];
        return c;
    }
    [[nodiscard]] Real min_length() const { return *std::min_element(L.begin(), L.end()); }
    /// The offset d along axis a, to the nearest periodic image on periodic axes.
    [[nodiscard]] Real wrap(Real d, int a) const { return periodic[a] ? d - L[a] * std::round(d / L[a]) : d; }
    /// The largest distance from c to a corner of the box.
    [[nodiscard]] Real corner_radius(const std::vector<Real>& c) const
    {
        Real r2max = 0;
        for (int corner = 0; corner < (1 << n); ++corner) {
            Real r2 = 0;
            for (int a = 0; a < n; ++a) {
                const Real xa = o[a] + (((corner >> a) & 1) ? L[a] : 0);
                r2 += (xa - c[a]) * (xa - c[a]);
            }
            r2max = std::max(r2max, r2);
        }
        return std::sqrt(r2max);
    }
};

void identity(int n, std::span<Real> J)
{
    for (int a = 0; a < n; ++a)
        for (int b = 0; b < n; ++b) J[a * n + b] = a == b ? 1 : 0;
}

/// True if t is a whole multiple of period, up to round-off.
bool at_multiple(Real t, Real period)
{
    const Real m = t / period;
    return std::abs(m - std::round(m)) <= 1e-10 * std::max<Real>(1, std::abs(m));
}

/// Rotation by the angle th about the unit axis a (3D, Rodrigues) or about e_z (2D), row-major.
void rotation(int n, Real th, const std::array<Real, 3>& a, Real* R)
{
    const Real c = std::cos(th), s = std::sin(th);
    if (n == 2) {
        R[0] = c, R[1] = -s, R[2] = s, R[3] = c;
        return;
    }
    const Real K[3][3] = {{0, -a[2], a[1]}, {a[2], 0, -a[0]}, {-a[1], a[0], 0}};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) R[i * 3 + j] = (i == j ? c : 0) + s * K[i][j] + (1 - c) * a[i] * a[j];
}

/// u = W a x d (2D: a = e_z).
void cross_axis(int n, const std::array<Real, 3>& a, const Real* d, Real W, std::span<Real> u)
{
    if (n == 2) {
        u[0] = -W * d[1];
        u[1] = W * d[0];
        return;
    }
    u[0] = W * (a[1] * d[2] - a[2] * d[1]);
    u[1] = W * (a[2] * d[0] - a[0] * d[2]);
    u[2] = W * (a[0] * d[1] - a[1] * d[0]);
}

/// The potential @p psi of a rotation: a number in 2D, along the axis @p a in 3D.
void along_axis(int n, const std::array<Real, 3>& a, Real psi, std::span<Real> A)
{
    if (n == 2) {
        A[0] = psi;
        return;
    }
    for (int i = 0; i < 3; ++i) A[i] = psi * a[i];
}

class Uniform final : public VelocityField {
public:
    Uniform(int n, std::vector<Real> u) : n_(n), u_(std::move(u)) {}
    std::string name() const override { return "uniform"; }
    void velocity(std::span<const Real>, Real, std::span<Real> u) const override
    {
        std::copy(u_.begin(), u_.end(), u.begin());
    }
    bool steady() const override { return true; }
    bool divergence_free() const override { return true; }
    Real max_speed(Real) const override
    {
        Real s = 0;
        for (Real v : u_) s += std::abs(v);
        return s;
    }
    bool inverse_flow(std::span<const Real> x, Real t, std::span<Real> y, std::span<Real> J) const override
    {
        for (int a = 0; a < n_; ++a) y[a] = x[a] - u_[a] * t;
        identity(n_, J);
        return true;
    }
    // A = u y - v x in 2D, u x x / 2 in 3D.
    bool potential(std::span<const Real> x, Real, std::span<Real> A) const override
    {
        if (n_ == 1) return false;
        if (n_ == 2) {
            A[0] = u_[0] * x[1] - u_[1] * x[0];
            return true;
        }
        A[0] = (u_[1] * x[2] - u_[2] * x[1]) / 2;
        A[1] = (u_[2] * x[0] - u_[0] * x[2]) / 2;
        A[2] = (u_[0] * x[1] - u_[1] * x[0]) / 2;
        return true;
    }

private:
    int n_;
    std::vector<Real> u_;
};

class SolidBody final : public VelocityField {
public:
    SolidBody(Box box, Real omega, std::vector<Real> c, std::array<Real, 3> axis)
        : box_(std::move(box)), omega_(omega), c_(std::move(c)), a_(axis)
    {
    }
    std::string name() const override { return "solid-body"; }
    void velocity(std::span<const Real> x, Real, std::span<Real> u) const override
    {
        const Real d[3] = {x[0] - c_[0], x[1] - c_[1], box_.n == 3 ? x[2] - c_[2] : 0};
        cross_axis(box_.n, a_, d, omega_, u);
    }
    bool steady() const override { return true; }
    bool divergence_free() const override { return true; }
    Real max_speed(Real) const override
    {
        if (box_.n == 2) {
            // |u_x| + |u_y| <= |omega| (max |y - c_y| + max |x - c_x|).
            Real s = 0;
            for (int a = 0; a < 2; ++a) {
                const Real lo = box_.o[a], hi = lo + box_.L[a];
                s += std::max(std::abs(lo - c_[a]), std::abs(hi - c_[a]));
            }
            return std::abs(omega_) * s;
        }
        // |u|_1 <= sqrt(3) |u|_2 <= sqrt(3) |omega| r.
        return std::sqrt(Real(3)) * std::abs(omega_) * box_.corner_radius(c_);
    }
    bool inverse_flow(std::span<const Real> x, Real t, std::span<Real> y, std::span<Real> J) const override
    {
        const int n = box_.n;
        rotation(n, -omega_ * t, a_, J.data()); // rotate back
        for (int i = 0; i < n; ++i) {
            y[i] = c_[i];
            for (int j = 0; j < n; ++j) y[i] += J[i * n + j] * (x[j] - c_[j]);
        }
        return true;
    }
    // -omega |x - c|^2 / 2, times the axis in 3D.
    bool potential(std::span<const Real> x, Real, std::span<Real> A) const override
    {
        Real r2 = 0;
        for (int i = 0; i < box_.n; ++i) r2 += (x[i] - c_[i]) * (x[i] - c_[i]);
        along_axis(box_.n, a_, -omega_ * r2 / 2, A);
        return true;
    }

private:
    Box box_;
    Real omega_;
    std::vector<Real> c_;
    std::array<Real, 3> a_;
};

/// A smooth step: 0 for s <= 0, 1 for s >= 1, infinitely differentiable in between.
struct SmoothStep {
    static Real f(Real s) { return s > 0 ? std::exp(-1 / s) : 0; }
    static Real df(Real s) { return s > 0 ? std::exp(-1 / s) / (s * s) : 0; }
    static Real value(Real s)
    {
        if (s <= 0) return 0;
        if (s >= 1) return 1;
        return f(s) / (f(s) + f(1 - s));
    }
    static Real derivative(Real s)
    {
        if (s <= 0 || s >= 1) return 0;
        const Real a = f(s), b = f(1 - s), da = df(s), db = -df(1 - s);
        return (da * (a + b) - a * (da + db)) / ((a + b) * (a + b));
    }
};

/// Rotation at the angular velocity omega S(r), r the distance to the centre (nearest image on periodic axes).
class Vortex final : public VelocityField {
public:
    Vortex(Box box, Real omega, std::vector<Real> c, std::array<Real, 3> axis, Real r0, Real r1)
        : box_(std::move(box)), omega_(omega), c_(std::move(c)), a_(axis), r0_(r0), r1_(r1)
    {
    }
    std::string name() const override { return "vortex"; }
    void velocity(std::span<const Real> x, Real, std::span<Real> u) const override
    {
        Real d[3] = {0, 0, 0};
        const Real W = omega_ * shape(x, d);
        cross_axis(box_.n, a_, d, W, u);
    }
    bool steady() const override { return true; }
    bool divergence_free() const override { return true; }
    // |u|_2 <= |omega| r1, so |u|_1 <= sqrt(n) |omega| r1.
    Real max_speed(Real) const override { return std::sqrt(Real(box_.n)) * std::abs(omega_) * r1_; }
    bool inverse_flow(std::span<const Real> x, Real t, std::span<Real> y, std::span<Real> J) const override
    {
        const int n = box_.n;
        Real d[3] = {0, 0, 0};
        const Real S = shape(x, d);
        Real r = 0;
        for (int i = 0; i < n; ++i) r += d[i] * d[i];
        r = std::sqrt(r);
        Real R[9];
        rotation(n, -omega_ * S * t, a_, R); // rotate back by the local angle
        Real Rd[3] = {0, 0, 0};
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) Rd[i] += R[i * n + j] * d[j];
            y[i] = c_[i] + Rd[i];
        }
        // J = R + (dy/dtheta) (grad theta)^T with theta = omega S(r) t and dy/dtheta = -a x (R d).
        Real w[3];
        cross_axis(n, a_, Rd, -1, std::span<Real>(w, n));
        const Real dS = r > 0 ? shape_derivative(r) : 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                J[i * n + j] = R[i * n + j] + (dS != 0 ? w[i] * omega_ * t * dS * d[j] / r : 0);
        return true;
    }
    // omega times the integral of S(s) s from r to r1, which vanishes outside the vortex; along the axis in 3D.
    bool potential(std::span<const Real> x, Real, std::span<Real> A) const override
    {
        Real r = 0;
        for (int i = 0; i < box_.n; ++i) r += std::pow(box_.wrap(x[i] - c_[i], i), 2);
        r = std::sqrt(r);
        Real psi = 0;
        if (r < r1_) {
            const Real from = std::max(r, r0_);
            if (r < r0_) psi += (r0_ - r) * (r0_ + r) / 2;
            // Gauss's rule of five points on 16 pieces of [from, r1].
            static constexpr Real p[3] = {0, 0.5384693101056831, 0.9061798459386640};
            static constexpr Real w[3] = {0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
            constexpr int pieces = 16;
            const Real h = (r1_ - from) / pieces;
            for (int k = 0; k < pieces; ++k) {
                const Real mid = from + (k + Real(0.5)) * h;
                for (int q = -2; q <= 2; ++q) {
                    const Real s = mid + (q < 0 ? -1 : 1) * p[std::abs(q)] * h / 2;
                    psi += w[std::abs(q)] * h / 2 * s * SmoothStep::value((r1_ - s) / (r1_ - r0_));
                }
            }
        }
        along_axis(box_.n, a_, omega_ * psi, A);
        return true;
    }
    bool potential_periodic() const override { return true; }

private:
    /// S(r) at x; writes the offset d = x - c.
    Real shape(std::span<const Real> x, Real* d) const
    {
        Real r2 = 0;
        for (int i = 0; i < box_.n; ++i) {
            d[i] = box_.wrap(x[i] - c_[i], i);
            r2 += d[i] * d[i];
        }
        return SmoothStep::value((r1_ - std::sqrt(r2)) / (r1_ - r0_));
    }
    Real shape_derivative(Real r) const { return -SmoothStep::derivative((r1_ - r) / (r1_ - r0_)) / (r1_ - r0_); }

    Box box_;
    Real omega_;
    std::vector<Real> c_;
    std::array<Real, 3> a_;
    Real r0_, r1_;
};

/// LeVeque's swirling deformation, modulated by cos(pi t / T).
class Deformation final : public VelocityField {
public:
    Deformation(Box box, Real period) : box_(std::move(box)), T_(period) {}
    std::string name() const override { return "deformation"; }
    void velocity(std::span<const Real> x, Real t, std::span<Real> u) const override
    {
        const Real g = std::cos(pi * t / T_);
        auto s = [&](int a) { return std::sin(pi * box_.xi(x, a)); };
        auto s2 = [&](int a) { return std::sin(2 * pi * box_.xi(x, a)); };
        const auto& L = box_.L;
        if (box_.n == 2) {
            u[0] = L[0] * s(0) * s(0) * s2(1) * g;
            u[1] = -L[1] * s(1) * s(1) * s2(0) * g;
        } else {
            u[0] = 2 * L[0] * s(0) * s(0) * s2(1) * s2(2) * g;
            u[1] = -L[1] * s2(0) * s(1) * s(1) * s2(2) * g;
            u[2] = -L[2] * s2(0) * s2(1) * s(2) * s(2) * g;
        }
    }
    bool steady() const override { return false; }
    std::optional<Real> time_factor(Real t) const override { return std::cos(pi * t / T_); }
    bool flow_known_at_all_times() const override { return false; }
    bool divergence_free() const override { return true; }
    Real max_speed(Real t) const override
    {
        const Real g = std::abs(std::cos(pi * t / T_));
        const auto& L = box_.L;
        return g * (box_.n == 2 ? L[0] + L[1] : 2 * L[0] + L[1] + L[2]);
    }
    bool inverse_flow(std::span<const Real> x, Real t, std::span<Real> y, std::span<Real> J) const override
    {
        if (!at_multiple(t, T_)) return false;
        std::copy(x.begin(), x.end(), y.begin());
        identity(box_.n, J);
        return true;
    }
    bool potential(std::span<const Real> x, Real t, std::span<Real> A) const override
    {
        const Real g = std::cos(pi * t / T_) / pi;
        auto s = [&](int a) { return std::sin(pi * box_.xi(x, a)); };
        auto s2 = [&](int a) { return std::sin(2 * pi * box_.xi(x, a)); };
        const auto& L = box_.L;
        const Real s0 = s(0) * s(0);
        if (box_.n == 2) {
            A[0] = L[0] * L[1] * s0 * s(1) * s(1) * g;
        } else {
            A[0] = 0;
            A[1] = -L[0] * L[2] * s0 * s2(1) * s(2) * s(2) * g;
            A[2] = L[0] * L[1] * s0 * s(1) * s(1) * s2(2) * g;
        }
        return true;
    }
    bool potential_periodic() const override { return true; }

private:
    Box box_;
    Real T_;
};

/// X = U (1 + epsilon sin(2 pi xi_a)) e_a: compressible unless epsilon = 0.
class Compressible final : public VelocityField {
public:
    Compressible(Box box, Real eps, Real speed, int axis) : box_(std::move(box)), eps_(eps), U_(speed), axis_(axis) {}
    std::string name() const override { return "compressible"; }
    void velocity(std::span<const Real> x, Real, std::span<Real> u) const override
    {
        std::fill(u.begin(), u.end(), Real(0));
        u[axis_] = U_ * (1 + eps_ * std::sin(2 * pi * box_.xi(x, axis_)));
    }
    bool steady() const override { return true; }
    bool flow_known_at_all_times() const override { return false; }
    bool divergence_free() const override { return eps_ == 0; }
    Real max_speed(Real) const override { return std::abs(U_) * (1 + std::abs(eps_)); }
    bool inverse_flow(std::span<const Real> x, Real t, std::span<Real> y, std::span<Real> J) const override
    {
        // Every point comes back after L_a / (|U| sqrt(1 - epsilon^2)).
        if (!at_multiple(t, box_.L[axis_] / (std::abs(U_) * std::sqrt(1 - eps_ * eps_)))) return false;
        std::copy(x.begin(), x.end(), y.begin());
        identity(box_.n, J);
        return true;
    }

private:
    Box box_;
    Real eps_, U_;
    int axis_;
};

std::vector<Real> read_list(const Config& c, const std::string& key, std::vector<Real> fallback)
{
    if (!c.has(key) || c.child(key).is_null()) return fallback;
    const Config v = c.child(key);
    if (!v.is_sequence() || v.size() != fallback.size())
        throw ConfigError(v.path(), "expected a list of " + std::to_string(fallback.size()) + " numbers");
    for (std::size_t i = 0; i < v.size(); ++i) fallback[i] = v.at(i).as<Real>();
    return fallback;
}

std::array<Real, 3> read_axis(const Config& c, int n)
{
    std::array<Real, 3> a{0, 0, 1};
    if (n != 3) return a;
    const auto v = read_list(c, "axis", {0, 0, 1});
    const Real norm = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    if (!(norm > 0)) throw ConfigError(c.child("axis").path(), "must be non-zero");
    for (int i = 0; i < 3; ++i) a[i] = v[i] / norm;
    return a;
}

/// The allowed keys: the field's own and the caller's.
std::vector<std::string> keys(std::vector<std::string> own, const std::vector<std::string>& other)
{
    own.emplace_back("type");
    own.insert(own.end(), other.begin(), other.end());
    return own;
}

} // namespace

std::vector<std::string> velocity_field_names() { return {"uniform", "solid-body", "vortex", "deformation", "compressible"}; }

std::unique_ptr<VelocityField> make_velocity(const Config& vel, const DecContext& ctx,
                                             const std::vector<std::string>& other_keys)
{
    const Box box(ctx);
    const int n = box.n;
    const auto type = vel.get<std::string>("type");
    const std::string where = vel.child("type").path();
    if (type == "uniform") {
        vel.expect_keys(keys({"value"}, other_keys));
        const Config v = vel.child("value");
        if (!v.is_sequence() || static_cast<int>(v.size()) != n)
            throw ConfigError(v.path(), "expected " + std::to_string(n) + " components");
        std::vector<Real> u;
        for (int a = 0; a < n; ++a) u.push_back(v.at(a).as<Real>());
        return std::make_unique<Uniform>(n, std::move(u));
    }
    if (type == "solid-body" || type == "vortex") {
        if (n < 2) throw ConfigError(where, type + " needs dim 2 or 3");
        const Real omega = vel.get<Real>("angular_velocity", 2 * pi);
        const auto c = read_list(vel, "center", box.centre());
        const auto axis = read_axis(vel, n);
        if (n == 2 && vel.has("axis")) throw ConfigError(vel.child("axis").path(), "only in 3D");
        if (type == "solid-body") {
            vel.expect_keys(keys({"angular_velocity", "center", "axis"}, other_keys));
            return std::make_unique<SolidBody>(box, omega, c, axis);
        }
        vel.expect_keys(keys({"angular_velocity", "center", "axis", "inner_radius", "outer_radius"}, other_keys));
        const Real r0 = vel.get<Real>("inner_radius", 0.2 * box.min_length());
        const Real r1 = vel.get<Real>("outer_radius", 0.45 * box.min_length());
        if (!(r0 >= 0 && r1 > r0)) throw ConfigError(vel.path(), "needs 0 <= inner_radius < outer_radius");
        if (r1 > 0.5 * box.min_length() * (1 + 1e-12))
            throw ConfigError(vel.child("outer_radius").path(), "must be at most half the shortest side");
        return std::make_unique<Vortex>(box, omega, c, axis, r0, r1);
    }
    if (type == "deformation") {
        if (n < 2) throw ConfigError(where, "deformation needs dim 2 or 3");
        vel.expect_keys(keys({"period"}, other_keys));
        const Real T = vel.get<Real>("period", 1.0);
        if (!(T > 0)) throw ConfigError(vel.child("period").path(), "must be positive");
        return std::make_unique<Deformation>(box, T);
    }
    if (type == "compressible") {
        vel.expect_keys(keys({"epsilon", "speed", "axis"}, other_keys));
        const Real eps = vel.get<Real>("epsilon", 0.5);
        const Real U = vel.get<Real>("speed", 1.0);
        const int axis = vel.get<int>("axis", 0);
        if (!(std::abs(eps) < 1)) throw ConfigError(vel.child("epsilon").path(), "must satisfy |epsilon| < 1");
        if (!(U != 0)) throw ConfigError(vel.child("speed").path(), "must be non-zero");
        if (axis < 0 || axis >= n) throw ConfigError(vel.child("axis").path(), "must be an axis of the mesh");
        return std::make_unique<Compressible>(box, eps, U, axis);
    }
    std::string known;
    for (const auto& s : velocity_field_names()) known += (known.empty() ? "" : ", ") + s;
    throw ConfigError(where, "unknown velocity '" + type + "' (known: " + known + ")");
}

FiberTransform fiber_transform(const declib::FormType& type)
{
    switch (type.bundle.kind()) {
    case declib::BundleKind::Tangent: return FiberTransform::Tangent;
    case declib::BundleKind::Cotangent: return FiberTransform::Cotangent;
    default: return FiberTransform::Identity;
    }
}

namespace {

/// Determinant of the k x k minor of the n x n row-major J with rows R and columns C.
Real minor_det(std::span<const Real> J, int n, const std::vector<int>& R, const std::vector<int>& C)
{
    const int k = static_cast<int>(R.size());
    auto m = [&](int i, int j) { return J[R[i] * n + C[j]]; };
    switch (k) {
    case 0: return 1;
    case 1: return m(0, 0);
    case 2: return m(0, 0) * m(1, 1) - m(0, 1) * m(1, 0);
    default:
        return m(0, 0) * (m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1)) - m(0, 1) * (m(1, 0) * m(2, 2) - m(1, 2) * m(2, 0)) +
               m(0, 2) * (m(1, 0) * m(2, 1) - m(1, 1) * m(2, 0));
    }
}

} // namespace

std::optional<declib::FormFunction> pullback(const FormProfile& profile, const declib::FormType& type, int n,
                                             const VelocityField& X, Real t)
{
    {
        // The flow map is known at t or not, whatever the point.
        std::vector<Real> x(n, 0), y(n), J(n * n);
        if (!X.inverse_flow(x, t, y, J)) return std::nullopt;
    }
    const int k = type.degree;
    const int r = type.bundle.rank();
    if (static_cast<int>(profile.parts.size()) != r)
        throw Error("pullback: the profile has " + std::to_string(profile.parts.size()) +
                    " fiber component(s), the form " + std::to_string(r));
    const auto sets = index_sets(n, k);
    std::vector<std::vector<Real>> coef;
    for (std::size_t c = 0; c < profile.parts.size(); ++c) coef.push_back(profile.coefficients(c, n, k));
    const FiberTransform tr = fiber_transform(type);
    const bool twisted = type.bundle.fiber_orientation() == declib::Orientation::Twisted;
    const FormProfile* P = &profile;
    const VelocityField* Xp = &X;
    return [P, coef, r, sets, n, t, Xp, tr, twisted](std::span<const Real> x, std::span<Scalar> v) {
        std::array<Real, 3> y{};
        std::array<Real, 9> J{};
        (void)Xp->inverse_flow(x, t, std::span<Real>(y.data(), n), std::span<Real>(J.data(), n * n));
        const std::span<const Real> Js(J.data(), n * n);
        const std::size_t m = sets.size();
        // s[c m + I]: fiber component c pulled back as a scalar form.
        std::vector<Real> s(static_cast<std::size_t>(r) * m);
        for (int c = 0; c < r; ++c) {
            const Real fy = (*P->parts[c].shape)(std::span<const Real>(y.data(), n));
            const auto& a = coef[c];
            for (std::size_t I = 0; I < m; ++I) {
                Real acc = 0;
                for (std::size_t K = 0; K < m; ++K)
                    if (a[K] != 0) acc += a[K] * minor_det(Js, n, sets[K], sets[I]);
                s[c * m + I] = fy * acc;
            }
        }
        if (tr == FiberTransform::Identity) {
            for (std::size_t I = 0; I < m; ++I)
                for (int c = 0; c < r; ++c) v[I * r + c] = s[c * m + I];
            return;
        }
        // The fiber map M: J^{-1} for vectors, J^T for covectors.
        std::vector<int> all(n);
        for (int i = 0; i < n; ++i) all[i] = i;
        const Real det = minor_det(Js, n, all, all);
        std::array<Real, 9> M{};
        for (int a = 0; a < n; ++a)
            for (int b = 0; b < n; ++b) {
                if (tr == FiberTransform::Cotangent) {
                    M[a * n + b] = J[b * n + a];
                } else {
                    // (J^{-1})_{ab} = cofactor_{ba} / det.
                    std::vector<int> rows, cols;
                    for (int i = 0; i < n; ++i)
                        if (i != b) rows.push_back(i);
                    for (int i = 0; i < n; ++i)
                        if (i != a) cols.push_back(i);
                    const Real minor = n == 1 ? 1 : minor_det(Js, n, rows, cols);
                    M[a * n + b] = ((a + b) % 2 ? -1 : 1) * minor / det;
                }
            }
        const Real sign = twisted && det < 0 ? -1 : 1;
        for (std::size_t I = 0; I < m; ++I)
            for (int a = 0; a < r; ++a) {
                Real acc = 0;
                for (int b = 0; b < r; ++b) acc += M[a * n + b] * s[b * m + I];
                v[I * r + a] = sign * acc;
            }
    };
}

} // namespace gemina
