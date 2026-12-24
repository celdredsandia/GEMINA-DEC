#include "gemina/forcings/current_source.hpp"

#include <cmath>
#include <numbers>

#include "gemina/core/errors.hpp"
#include "gemina/ic/scaled_fields.hpp"

namespace gemina {

CurrentSource CurrentSource::parse(const Config& block, const DecContext& ctx)
{
    block.expect_keys({"type", "amplitude", "direction", "profile", "time"});
    CurrentSource s;
    s.amplitude = block.get<Real>("amplitude", 1.0);
    if (!std::isfinite(s.amplitude)) throw ConfigError(block.path() + ".amplitude", "must be finite");
    s.amplitude = ctx.scaled(s.amplitude, Unit::value("D") / Unit::time());
    if (block.has("direction")) {
        const Config d = block.child("direction");
        if (!d.is_sequence() || d.size() != 3) throw ConfigError(d.path(), "expected three values");
        for (int a = 0; a < 3; ++a) s.direction[a] = d.at(a).as<Real>();
        if (s.direction[0] == 0 && s.direction[1] == 0 && s.direction[2] == 0)
            throw ConfigError(d.path(), "must not be zero");
    }
    if (block.has("profile")) s.profile = make_coefficient_field(block.child("profile"), ctx, Unit::one());
    const Config tc = block.child_or_empty("time");
    if (!tc.is_null()) {
        tc.expect_keys({"shape", "frequency", "phase", "ramp", "center", "width"});
        const auto shape = tc.get<std::string>("shape", "constant");
        auto width = [&tc, &s] {
            s.center = tc.get<Real>("center", 0.0);
            s.width = tc.get<Real>("width", 1.0);
            if (!(s.width > 0)) throw ConfigError(tc.path() + ".width", "must be positive");
        };
        if (shape == "constant") {
            s.shape = Shape::Constant;
        } else if (shape == "sine") {
            s.shape = Shape::Sine;
            s.frequency = tc.get<Real>("frequency", 1.0);
            s.phase = tc.get<Real>("phase", 0.0);
            s.ramp = tc.get<Real>("ramp", 0.0);
            if (s.ramp < 0) throw ConfigError(tc.path() + ".ramp", "must be 0 (none) or positive");
        } else if (shape == "gaussian-pulse") {
            s.shape = Shape::GaussianPulse;
            width();
        } else if (shape == "ricker") {
            s.shape = Shape::Ricker;
            width();
        } else {
            throw ConfigError(tc.child("shape").path(),
                              "unknown shape '" + shape + "' (known: constant, sine, gaussian-pulse, ricker)");
        }
        if (s.shape != Shape::Sine)
            for (const char* key : {"frequency", "phase", "ramp"})
                if (tc.has(key)) throw ConfigError(tc.path() + "." + key, "only the sine shape takes it");
        if (s.shape != Shape::GaussianPulse && s.shape != Shape::Ricker)
            for (const char* key : {"center", "width"})
                if (tc.has(key)) throw ConfigError(tc.path() + "." + key, "only the pulse shapes take it");
        s.frequency = ctx.scaled(s.frequency, Unit::one() / Unit::time());
        for (Real* t : {&s.ramp, &s.center, &s.width}) *t = ctx.scaled(*t, Unit::time());
    }
    return s;
}

std::string CurrentSource::shape_name() const
{
    switch (shape) {
    case Shape::Sine: return "sine";
    case Shape::GaussianPulse: return "gaussian-pulse";
    case Shape::Ricker: return "ricker";
    case Shape::Constant: break;
    }
    return "constant";
}

Real CurrentSource::time_derivative(Real t, int k) const
{
    auto too_high = [k] {
        return Error("current: time derivatives of order " + std::to_string(k) + " are not available");
    };
    switch (shape) {
    case Shape::Constant: return k == 0 ? amplitude : 0;
    case Shape::Sine: {
        const Real w = 2 * std::numbers::pi * frequency;
        // The k-th derivative of sin(w t + phase).
        auto sk = [&](int j) { return std::pow(w, j) * std::sin(w * t + phase + j * std::numbers::pi / 2); };
        if (ramp <= 0) return amplitude * sk(k);
        if (k > 2) throw too_high();
        // r = 1 - exp(-(t/ramp)^2) for t > 0 (0 before), and its derivatives.
        Real r = 0, r1 = 0, r2 = 0;
        if (t > 0) {
            const Real q = t / ramp, e = std::exp(-q * q);
            r = 1 - e;
            r1 = 2 * t / (ramp * ramp) * e;
            r2 = (2 / (ramp * ramp) - 4 * t * t / std::pow(ramp, 4)) * e;
        }
        if (k == 0) return amplitude * r * sk(0);
        if (k == 1) return amplitude * (r1 * sk(0) + r * sk(1));
        return amplitude * (r2 * sk(0) + 2 * r1 * sk(1) + r * sk(2));
    }
    case Shape::GaussianPulse: {
        const Real z = (t - center) / width, g = amplitude * std::exp(-z * z);
        if (k == 0) return g;
        if (k == 1) return -2 * z / width * g;
        if (k == 2) return (4 * z * z - 2) / (width * width) * g;
        throw too_high();
    }
    case Shape::Ricker: {
        const Real z = (t - center) / width, e = amplitude * std::exp(-z * z);
        if (k == 0) return -2 * z * e;
        if (k == 1) return (4 * z * z - 2) / width * e;
        if (k == 2) return (12 * z - 8 * z * z * z) / (width * width) * e;
        throw too_high();
    }
    }
    return 0;
}

} // namespace gemina
