#include <algorithm>
#include <cmath>

#include "gemina/ic/scalar_field.hpp"

namespace gemina {

namespace {

/// Geometry shared by the profiles: minimum-image offsets on periodic axes.
struct Frame {
    int dim = 0;
    std::vector<Real> lengths, origin;
    std::vector<bool> periodic;

    explicit Frame(const DecContext& ctx)
        : dim(ctx.dim()), lengths(ctx.lengths()), origin(ctx.origin()), periodic(ctx.periodic())
    {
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
    Sine(Frame f, std::vector<Real> k, Real amp, Real bg, Real phase)
        : f_(std::move(f)), k_(std::move(k)), amp_(amp), bg_(bg), phase_(phase)
    {
    }
    Real operator()(std::span<const Real> x) const override
    {
        Real p = 1;
        for (int a = 0; a < f_.dim; ++a)
            if (k_[a] != 0) p *= std::sin(2 * M_PI * k_[a] * (x[a] - f_.origin[a]) / f_.lengths[a] + phase_);
        return bg_ + amp_ * p;
    }

private:
    Frame f_;
    std::vector<Real> k_;
    Real amp_, bg_, phase_;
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

private:
    Frame f_;
    std::vector<Real> lo_, hi_;
    Real in_, out_;
};

} // namespace

std::vector<std::string> scalar_field_shapes() { return {"constant", "cone", "cosine-bell", "gaussian", "linear", "sine", "step"}; }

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
        return std::make_unique<Sine>(f, k, spec.get<Real>("amplitude", 1.0), spec.get<Real>("background", 0.0),
                                      spec.get<Real>("phase", 0.0));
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
    std::string known;
    for (const auto& s : scalar_field_shapes()) known += (known.empty() ? "" : ", ") + s;
    throw ConfigError(spec.child("shape").path(), "unknown shape '" + shape + "' (known: " + known + ")");
}

} // namespace gemina
