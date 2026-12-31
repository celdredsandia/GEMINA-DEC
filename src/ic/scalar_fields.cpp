#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

#include "gemina/ic/scalar_field.hpp"

namespace gemina {

namespace {

/// Geometry shared by the profiles: minimum-image offsets on periodic axes.
struct Frame {
    int dim = 0;
    std::vector<Real> lengths, origin;
    std::vector<bool> periodic;

    explicit Frame(const DecContext& ctx)
        : dim(ctx.dim())
    {
        const auto e = ctx.extent();
        lengths = e.lengths, origin = e.origin, periodic = e.periodic;
    }

    [[nodiscard]] Real offset(std::span<const Real> x, const std::vector<Real>& c, int a) const
    {
        Real d = x[a] - c[a];
        if (periodic[a]) d -= lengths[a] * std::round(d / lengths[a]);
        return d;
    }

    [[nodiscard]] Real dist2(std::span<const Real> x, const std::vector<Real>& c) const
    {
        Real r2 = 0;
        for (int a = 0; a < dim; ++a) {
            const Real d = offset(x, c, a);
            r2 += d * d;
        }
        return r2;
    }

    [[nodiscard]] std::vector<Real> centre() const
    {
        std::vector<Real> c(dim);
        for (int a = 0; a < dim; ++a) c[a] = origin[a] + 0.5 * lengths[a];
        return c;
    }

    [[nodiscard]] Real min_length() const { return *std::min_element(lengths.begin(), lengths.end()); }
};

std::vector<Real> read_point(const Config& spec, const std::string& key, const std::vector<Real>& fallback)
{
    if (!spec.has(key)) return fallback;
    const Config c = spec.child(key);
    if (!c.is_sequence() || c.size() != fallback.size())
        throw ConfigError(c.path(), "expected a list of " + std::to_string(fallback.size()) + " numbers");
    std::vector<Real> out;
    for (std::size_t i = 0; i < c.size(); ++i) out.push_back(c.at(i).as<Real>());
    return out;
}

class Constant final : public ScalarField {
public:
    explicit Constant(Real v) : v_(v) {}
    Real operator()(std::span<const Real>) const override { return v_; }
    std::optional<ScalarJet> jet(std::span<const Real>) const override { return ScalarJet::constant(v_); }
    bool constant() const override { return true; }

private:
    Real v_;
};

class Gaussian final : public ScalarField {
public:
    /// @p inv2 holds 1 / width^2 per axis (0: constant along that axis).
    Gaussian(Frame f, std::vector<Real> c, std::vector<Real> inv2, Real amp, Real bg)
        : f_(std::move(f)), c_(std::move(c)), inv2_(std::move(inv2)), amp_(amp), bg_(bg)
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        Real e = 0;
        for (int a = 0; a < f_.dim; ++a) {
            if (inv2_[a] == 0) continue;
            const Real d = f_.offset(x, c_, a);
            e += d * d * inv2_[a];
        }
        return bg_ + amp_ * std::exp(-e);
    }

private:
    Frame f_;
    std::vector<Real> c_, inv2_;
    Real amp_, bg_;
};

class Cone final : public ScalarField {
public:
    Cone(Frame f, std::vector<Real> c, Real r, Real amp, Real bg)
        : f_(std::move(f)), c_(std::move(c)), r_(r), amp_(amp), bg_(bg)
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        const Real r = std::sqrt(f_.dist2(x, c_));
        return r < r_ ? bg_ + amp_ * (1 - r / r_) : bg_;
    }

private:
    Frame f_;
    std::vector<Real> c_;
    Real r_, amp_, bg_;
};

class Linear final : public ScalarField {
public:
    Linear(Frame f, std::vector<Real> c, std::vector<Real> grad, Real bg)
        : f_(std::move(f)), c_(std::move(c)), grad_(std::move(grad)), bg_(bg)
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        Real v = bg_;
        for (int a = 0; a < f_.dim; ++a) v += grad_[a] * (x[a] - c_[a]);
        return v;
    }

private:
    Frame f_;
    std::vector<Real> c_, grad_;
    Real bg_;
};

class CosineBell final : public ScalarField {
public:
    CosineBell(Frame f, std::vector<Real> c, Real r, Real amp, Real bg)
        : f_(std::move(f)), c_(std::move(c)), r_(r), amp_(amp), bg_(bg)
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        const Real r = std::sqrt(f_.dist2(x, c_));
        return r < r_ ? bg_ + 0.5 * amp_ * (1 + std::cos(M_PI * r / r_)) : bg_;
    }

private:
    Frame f_;
    std::vector<Real> c_;
    Real r_, amp_, bg_;
};

class Sine final : public ScalarField {
public:
    Sine(Frame f, std::vector<Real> k, Real amp, Real bg, std::vector<Real> phase)
        : f_(std::move(f)), k_(std::move(k)), amp_(amp), bg_(bg), phase_(std::move(phase))
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        Real p = 1;
        for (int a = 0; a < f_.dim; ++a)
            if (k_[a] != 0) p *= std::sin(arg(x, a));
        return bg_ + amp_ * p;
    }
    std::optional<ScalarJet> jet(std::span<const Real> x) const override
    {
        // The product of the factors s_a = sin(w_a y_a + p_a), with s_a' = w_a cos and s_a'' = -w_a^2 s_a.
        std::array<Real, 3> s{1, 1, 1}, ds{}, dds{};
        for (int a = 0; a < f_.dim; ++a) {
            if (k_[a] == 0) continue;
            const Real w = omega(a), t = arg(x, a);
            s[a] = std::sin(t);
            ds[a] = w * std::cos(t);
            dds[a] = -w * w * std::sin(t);
        }
        auto prod = [&](int skip1, int skip2) {
            Real p = 1;
            for (int a = 0; a < f_.dim; ++a)
                if (a != skip1 && a != skip2) p *= s[a];
            return p;
        };
        ScalarJet j;
        j.v = bg_ + amp_ * prod(-1, -1);
        for (int a = 0; a < f_.dim; ++a) {
            j.g[a] = amp_ * ds[a] * prod(a, -1);
            for (int b = 0; b < f_.dim; ++b)
                j.H[a][b] = amp_ * (a == b ? dds[a] * prod(a, -1) : ds[a] * ds[b] * prod(a, b));
        }
        return j;
    }
    bool constant() const override { return amp_ == 0; }

private:
    Real omega(int a) const { return 2 * M_PI * k_[a] / f_.lengths[a]; }
    Real arg(std::span<const Real> x, int a) const { return omega(a) * (x[a] - f_.origin[a]) + phase_[a]; }

    Frame f_;
    std::vector<Real> k_;
    Real amp_, bg_;
    std::vector<Real> phase_;
};

class Layers final : public ScalarField {
public:
    Layers(int axis, std::vector<Real> interfaces, std::vector<Real> values, int dim)
        : axis_(axis), interfaces_(std::move(interfaces)), values_(std::move(values)), dim_(dim)
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        std::size_t i = 0;
        while (i < interfaces_.size() && x[axis_] > interfaces_[i]) ++i;
        return values_[i];
    }
    bool piecewise_constant() const override { return true; }
    std::vector<std::vector<Real>> interfaces() const override
    {
        std::vector<std::vector<Real>> out(static_cast<std::size_t>(dim_));
        out[static_cast<std::size_t>(axis_)] = interfaces_;
        return out;
    }

private:
    int axis_;
    std::vector<Real> interfaces_, values_;
    int dim_;
};

class Step final : public ScalarField {
public:
    Step(Frame f, std::vector<Real> lo, std::vector<Real> hi, Real in, Real out)
        : f_(std::move(f)), lo_(std::move(lo)), hi_(std::move(hi)), in_(in), out_(out)
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        // The box is periodic too: test the image of x nearest to the box centre.
        for (int a = 0; a < f_.dim; ++a) {
            const Real c = 0.5 * (lo_[a] + hi_[a]);
            const Real d = f_.offset(x, std::vector<Real>(f_.dim, c), a);
            if (std::abs(d) > 0.5 * (hi_[a] - lo_[a])) return out_;
        }
        return in_;
    }
    bool piecewise_constant() const override { return true; }
    std::vector<std::vector<Real>> interfaces() const override
    {
        std::vector<std::vector<Real>> out(static_cast<std::size_t>(f_.dim));
        for (int a = 0; a < f_.dim; ++a) out[static_cast<std::size_t>(a)] = {lo_[a], hi_[a]};
        return out;
    }

private:
    Frame f_;
    std::vector<Real> lo_, hi_;
    Real in_, out_;
};

class Checkerboard final : public ScalarField {
public:
    Checkerboard(std::vector<Real> c, std::array<Real, 2> values) : c_(std::move(c)), values_(values) {}
    Real operator()(std::span<const Real> x) const override
    {
        bool odd = false;
        for (std::size_t a = 0; a < c_.size(); ++a) odd = odd != (x[a] < c_[a]);
        return values_[odd ? 1 : 0];
    }
    bool piecewise_constant() const override { return true; }
    std::vector<std::vector<Real>> interfaces() const override
    {
        std::vector<std::vector<Real>> out;
        for (const Real c : c_) out.push_back({c});
        return out;
    }

private:
    std::vector<Real> c_;
    std::array<Real, 2> values_;
};

class Disc final : public ScalarField {
public:
    /// With @p slot_width > 0 a slot along axis 1 (Zalesak's cylinder), open at the low side, @p slot_length deep.
    Disc(Frame f, std::vector<Real> c, Real r, Real slot_width, Real slot_length, Real in, Real out)
        : f_(std::move(f)), c_(std::move(c)), r_(r), width_(slot_width), length_(slot_length), in_(in), out_(out)
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        // The slotted cylinder does not depend on the third axis; the disc is a ball there.
        Real r2 = 0;
        for (int a = 0; a < (width_ > 0 ? 2 : f_.dim); ++a) r2 += f_.offset(x, c_, a) * f_.offset(x, c_, a);
        if (r2 > r_ * r_) return out_;
        if (width_ > 0 && std::abs(f_.offset(x, c_, 0)) < 0.5 * width_ && f_.offset(x, c_, 1) < length_ - r_) return out_;
        return in_;
    }

private:
    Frame f_;
    std::vector<Real> c_;
    Real r_, width_, length_, in_, out_;
};

/// The Gaussian, square, triangle and half ellipse of Jiang and Shu (J. Comput. Phys. 126, 1996) along one axis.
class JiangShu final : public ScalarField {
public:
    JiangShu(Frame f, int axis, Real amp, Real bg) : f_(std::move(f)), axis_(axis), amp_(amp), bg_(bg) {}
    Real operator()(std::span<const Real> x) const override
    {
        const Real s = (x[axis_] - f_.origin[axis_]) / f_.lengths[axis_];
        const Real z = 2 * (f_.periodic[axis_] ? s - std::floor(s) : s) - 1;
        return bg_ + amp_ * profile(z);
    }

private:
    static Real profile(Real x)
    {
        constexpr Real a = 0.5, c = -0.7, delta = 0.005, alpha = 10;
        const Real beta = std::log(2.0) / (36 * delta * delta);
        const auto G = [&](Real z) { return std::exp(-beta * (x - z) * (x - z)); };
        const auto F = [&](Real z) { return std::sqrt(std::max<Real>(1 - alpha * alpha * (x - z) * (x - z), 0)); };
        if (x >= -0.8 && x <= -0.6) return (G(c - delta) + G(c + delta) + 4 * G(c)) / 6;
        if (x >= -0.4 && x <= -0.2) return 1;
        if (x >= 0 && x <= 0.2) return 1 - std::abs(10 * (x - 0.1));
        if (x >= 0.4 && x <= 0.6) return (F(a - delta) + F(a + delta) + 4 * F(a)) / 6;
        return 0;
    }
    Frame f_;
    int axis_;
    Real amp_, bg_;
};

/// sin(theta - sin(theta) / pi) with theta = sum_a 2 pi n_a xi_a: unlike a sine's, its third derivative does
/// not vanish at its critical points (Henrick, Aslam and Powers, J. Comput. Phys. 207, 2005).
class CriticalSine final : public ScalarField {
public:
    CriticalSine(Frame f, std::vector<Real> waves, Real amp, Real bg)
        : f_(std::move(f)), waves_(std::move(waves)), amp_(amp), bg_(bg)
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        constexpr Real pi = std::numbers::pi_v<Real>;
        Real theta = 0;
        for (int a = 0; a < f_.dim; ++a) theta += 2 * pi * waves_[a] * (x[a] - f_.origin[a]) / f_.lengths[a];
        return bg_ + amp_ * std::sin(theta - std::sin(theta) / pi);
    }

private:
    Frame f_;
    std::vector<Real> waves_;
    Real amp_, bg_;
};

/// The key `axis` of @p spec: 0, 1, 2 or x, y, z.
int read_axis(const Config& spec, int dim)
{
    int axis = 0;
    const Config ac = spec.child("axis");
    const std::string names = "xyz";
    try {
        axis = ac.as<int>();
    } catch (const std::exception&) {
        const auto a = ac.as<std::string>();
        axis = a.size() == 1 && names.find(a[0]) != std::string::npos ? static_cast<int>(names.find(a[0])) : -1;
    }
    if (axis < 0 || axis >= dim) throw ConfigError(ac.path(), "must be an axis below the dimension (0, 1, 2 or x, y, z)");
    return axis;
}

} // namespace

ScalarJet operator+(const ScalarJet& a, const ScalarJet& b) noexcept
{
    ScalarJet r = a;
    r.v += b.v;
    for (int i = 0; i < 3; ++i) {
        r.g[i] += b.g[i];
        for (int j = 0; j < 3; ++j) r.H[i][j] += b.H[i][j];
    }
    return r;
}

ScalarJet operator*(const ScalarJet& a, const ScalarJet& b) noexcept
{
    ScalarJet r;
    r.v = a.v * b.v;
    for (int i = 0; i < 3; ++i) {
        r.g[i] = a.g[i] * b.v + a.v * b.g[i];
        for (int j = 0; j < 3; ++j)
            r.H[i][j] = a.H[i][j] * b.v + a.g[i] * b.g[j] + a.g[j] * b.g[i] + a.v * b.H[i][j];
    }
    return r;
}

ScalarJet reciprocal(const ScalarJet& a) noexcept
{
    // f = 1/a: f_i = -a_i / a^2, f_ij = 2 a_i a_j / a^3 - a_ij / a^2.
    ScalarJet r;
    const Real a2 = a.v * a.v;
    r.v = 1 / a.v;
    for (int i = 0; i < 3; ++i) {
        r.g[i] = -a.g[i] / a2;
        for (int j = 0; j < 3; ++j) r.H[i][j] = 2 * a.g[i] * a.g[j] / (a2 * a.v) - a.H[i][j] / a2;
    }
    return r;
}

std::vector<std::string> scalar_field_shapes()
{
    return {"checkerboard", "constant", "cone", "cosine-bell", "critical-sine", "disc", "gaussian", "jiang-shu", "layers",
            "linear", "sine", "slotted-cylinder", "step"};
}

std::unique_ptr<ScalarField> make_scalar_field(const Config& spec, const DecContext& ctx,
                                               const std::vector<std::string>& extra_keys)
{
    Frame f(ctx);
    auto expect = [&](std::vector<std::string> keys) {
        keys.insert(keys.end(), extra_keys.begin(), extra_keys.end());
        spec.expect_keys(keys);
    };
    const auto shape = spec.get<std::string>("shape");
    const Real tenth = 0.1 * f.min_length();
    if (shape == "constant") {
        expect({"shape", "value"});
        return std::make_unique<Constant>(spec.get<Real>("value"));
    }
    if (shape == "gaussian") {
        expect({"shape", "center", "width", "widths", "amplitude", "background"});
        std::vector<Real> inv2(f.dim);
        if (spec.has("widths")) {
            if (spec.has("width")) throw ConfigError(spec.path(), "give either width or widths, not both");
            const std::vector<Real> w = read_point(spec, "widths", std::vector<Real>(f.dim, tenth));
            bool any = false;
            for (int a = 0; a < f.dim; ++a) {
                if (w[a] < 0) throw ConfigError(spec.child("widths").path(), "widths must be 0 or positive");
                inv2[a] = w[a] > 0 ? 1 / (w[a] * w[a]) : 0;
                any = any || w[a] > 0;
            }
            if (!any) throw ConfigError(spec.child("widths").path(), "at least one width must be positive");
        } else {
            const Real w = spec.get<Real>("width", tenth);
            if (!(w > 0)) throw ConfigError(spec.child("width").path(), "must be positive");
            for (auto& v : inv2) v = 1 / (w * w);
        }
        return std::make_unique<Gaussian>(f, read_point(spec, "center", f.centre()), inv2,
                                          spec.get<Real>("amplitude", 1.0), spec.get<Real>("background", 0.0));
    }
    if (shape == "cone") {
        expect({"shape", "center", "radius", "amplitude", "background"});
        const Real r = spec.get<Real>("radius", 2 * tenth);
        if (!(r > 0)) throw ConfigError(spec.child("radius").path(), "must be positive");
        return std::make_unique<Cone>(f, read_point(spec, "center", f.centre()), r, spec.get<Real>("amplitude", 1.0),
                                      spec.get<Real>("background", 0.0));
    }
    if (shape == "linear") {
        expect({"shape", "center", "gradient", "background"});
        const std::vector<Real> grad = read_point(spec, "gradient", std::vector<Real>(f.dim, 0.0));
        for (int a = 0; a < f.dim; ++a)
            if (grad[a] != 0 && f.periodic[a])
                throw ConfigError(spec.child("gradient").path(),
                                  "a linear profile cannot vary along periodic axis " + std::to_string(a));
        return std::make_unique<Linear>(f, read_point(spec, "center", f.centre()), grad,
                                        spec.get<Real>("background", 0.0));
    }
    if (shape == "cosine-bell") {
        expect({"shape", "center", "radius", "amplitude", "background"});
        const Real r = spec.get<Real>("radius", 2 * tenth);
        if (!(r > 0)) throw ConfigError(spec.child("radius").path(), "must be positive");
        return std::make_unique<CosineBell>(f, read_point(spec, "center", f.centre()), r,
                                            spec.get<Real>("amplitude", 1.0), spec.get<Real>("background", 0.0));
    }
    if (shape == "sine") {
        expect({"shape", "wavenumbers", "amplitude", "background", "phase"});
        std::vector<Real> k(f.dim, 1);
        if (spec.has("wavenumbers")) {
            const Config c = spec.child("wavenumbers");
            if (!c.is_sequence() || static_cast<int>(c.size()) != f.dim)
                throw ConfigError(c.path(), "expected " + std::to_string(f.dim) + " numbers, one per axis");
            for (int a = 0; a < f.dim; ++a) {
                k[a] = c.at(a).as<Real>();
                // Periodic axes need whole wavenumbers; on bounded axes k = 1/2 gives sin(pi x / L).
                if (f.periodic[a] && k[a] != std::round(k[a]))
                    throw ConfigError(c.path(), "periodic axis " + std::to_string(a) + " needs a whole wavenumber");
            }
        }
        std::vector<Real> phase(f.dim, 0.0);
        if (spec.has("phase")) {
            const Config c = spec.child("phase");
            if (c.is_sequence()) phase = read_point(spec, "phase", phase);
            else std::fill(phase.begin(), phase.end(), c.as<Real>());
        }
        return std::make_unique<Sine>(f, k, spec.get<Real>("amplitude", 1.0), spec.get<Real>("background", 0.0),
                                      phase);
    }
    if (shape == "step") {
        expect({"shape", "low", "high", "inside", "outside"});
        const std::vector<Real> c = f.centre();
        std::vector<Real> lo(f.dim), hi(f.dim);
        for (int a = 0; a < f.dim; ++a) {
            lo[a] = c[a] - 2 * tenth;
            hi[a] = c[a] + 2 * tenth;
        }
        lo = read_point(spec, "low", lo);
        hi = read_point(spec, "high", hi);
        for (int a = 0; a < f.dim; ++a)
            if (!(hi[a] > lo[a])) throw ConfigError(spec.path(), "high must exceed low on every axis");
        return std::make_unique<Step>(f, lo, hi, spec.get<Real>("inside", 1.0), spec.get<Real>("outside", 0.0));
    }
    if (shape == "layers") {
        expect({"shape", "axis", "interfaces", "values"});
        const int axis = read_axis(spec, f.dim);
        auto numbers = [&](const std::string& key) {
            const Config c = spec.child(key);
            if (!c.is_sequence()) throw ConfigError(c.path(), "expected a list of numbers");
            std::vector<Real> v;
            for (std::size_t i = 0; i < c.size(); ++i) v.push_back(c.at(i).as<Real>());
            return v;
        };
        const std::vector<Real> in = numbers("interfaces"), values = numbers("values");
        if (values.size() != in.size() + 1)
            throw ConfigError(spec.child("values").path(), "needs one more value than interfaces");
        for (std::size_t i = 1; i < in.size(); ++i)
            if (!(in[i] > in[i - 1])) throw ConfigError(spec.child("interfaces").path(), "must increase");
        return std::make_unique<Layers>(axis, in, values, f.dim);
    }
    if (shape == "checkerboard") {
        expect({"shape", "center", "values"});
        const Config v = spec.child("values");
        if (!v.is_sequence() || v.size() != 2) throw ConfigError(v.path(), "expected two numbers");
        return std::make_unique<Checkerboard>(read_point(spec, "center", f.centre()),
                                              std::array<Real, 2>{v.at(0).as<Real>(), v.at(1).as<Real>()});
    }
    if (shape == "critical-sine") {
        expect({"shape", "wavenumbers", "amplitude", "background"});
        const std::vector<Real> waves = read_point(spec, "wavenumbers", std::vector<Real>(f.dim, 1.0));
        for (int a = 0; a < f.dim; ++a)
            if (f.periodic[a] && waves[a] != std::round(waves[a]))
                throw ConfigError(spec.child("wavenumbers").path(), "must be whole along periodic axes");
        return std::make_unique<CriticalSine>(f, waves, spec.get<Real>("amplitude", 1.0), spec.get<Real>("background", 0.0));
    }
    if (shape == "disc") {
        expect({"shape", "center", "radius", "inside", "outside"});
        const Real r = spec.get<Real>("radius", 2 * tenth);
        if (!(r > 0)) throw ConfigError(spec.child("radius").path(), "must be positive");
        return std::make_unique<Disc>(f, read_point(spec, "center", f.centre()), r, 0, 0, spec.get<Real>("inside", 1.0),
                                      spec.get<Real>("outside", 0.0));
    }
    if (shape == "slotted-cylinder") {
        expect({"shape", "center", "radius", "slot_width", "slot_length", "inside", "outside"});
        if (f.dim < 2) throw ConfigError(spec.child("shape").path(), "slotted-cylinder needs two or three dimensions");
        const Real r = spec.get<Real>("radius", 1.5 * tenth), w = spec.get<Real>("slot_width", r / 3),
                   l = spec.get<Real>("slot_length", 5 * r / 3);
        if (!(r > 0)) throw ConfigError(spec.child("radius").path(), "must be positive");
        if (!(w > 0 && w < 2 * r)) throw ConfigError(spec.child("slot_width").path(), "must be positive and below the diameter");
        if (!(l > 0 && l < 2 * r)) throw ConfigError(spec.child("slot_length").path(), "must be positive and below the diameter");
        return std::make_unique<Disc>(f, read_point(spec, "center", f.centre()), r, w, l, spec.get<Real>("inside", 1.0),
                                      spec.get<Real>("outside", 0.0));
    }
    if (shape == "jiang-shu") {
        expect({"shape", "axis", "amplitude", "background"});
        return std::make_unique<JiangShu>(f, spec.has("axis") ? read_axis(spec, f.dim) : 0, spec.get<Real>("amplitude", 1.0),
                                          spec.get<Real>("background", 0.0));
    }
    std::string known;
    for (const auto& s : scalar_field_shapes()) known += (known.empty() ? "" : ", ") + s;
    throw ConfigError(spec.child("shape").path(), "unknown shape '" + shape + "' (known: " + known + ")");
}

} // namespace gemina
