#include "gemina/ic/hodge_manufactured.hpp"

#include <cmath>
#include <numbers>

#include "gemina/ic/scalar_field.hpp"

namespace gemina {

struct HodgeManufactured::Field final : ScalarField {
    const HodgeManufactured* ic = nullptr;
    Real scale = 1;
    Real operator()(std::span<const Real> x) const override { return scale * ic->value(x); }
};

HodgeManufactured::HodgeManufactured(std::shared_ptr<const DecContext> ctx, const Config& params) : n_(ctx->dim())
{
    params.expect_keys({"modes", "phases", "amplitude"});
    if (ctx->mapped()) throw ConfigError(params.path(), "hodge-manufactured needs a rectilinear mesh (no mesh.geometry map)");
    auto per_axis = [&](const char* key, Real fallback) {
        std::vector<Real> v(static_cast<std::size_t>(n_), fallback);
        if (!params.has(key)) return v;
        const Config c = params.child(key);
        if (!c.is_sequence() || static_cast<int>(c.size()) != n_)
            throw ConfigError(c.path(), "expected " + std::to_string(n_) + " numbers, one per axis");
        for (int a = 0; a < n_; ++a) v[static_cast<std::size_t>(a)] = c.at(static_cast<std::size_t>(a)).as<Real>();
        return v;
    };
    std::vector<Real> modes = per_axis("modes", 1);
    if (!params.has("modes"))
        for (int a = 0; a < n_; ++a)
            if (ctx->periodic()[static_cast<std::size_t>(a)]) modes[static_cast<std::size_t>(a)] = 2;
    phase_ = per_axis("phases", 0);
    amplitude_ = params.get<Real>("amplitude", 1.0);
    for (int a = 0; a < n_; ++a) {
        const Real m = modes[static_cast<std::size_t>(a)];
        if (ctx->periodic()[static_cast<std::size_t>(a)] && (m != std::round(m) || std::lround(m) % 2 != 0))
            throw ConfigError(params.path() + ".modes",
                              "axis " + std::to_string(a) + " is periodic: its mode must be an even integer");
        const Real k = std::numbers::pi * m / ctx->lengths()[static_cast<std::size_t>(a)];
        k_.push_back(k);
        kappa_ += k * k;
        origin_.push_back(ctx->origin()[static_cast<std::size_t>(a)]);
    }
    u_ = std::make_unique<Field>();
    u_->ic = this;
    f_ = std::make_unique<Field>();
    f_->ic = this;
    f_->scale = kappa_;
}

HodgeManufactured::~HodgeManufactured() = default;

Real HodgeManufactured::value(std::span<const Real> x) const
{
    Real v = amplitude_;
    for (int a = 0; a < n_; ++a) {
        const auto i = static_cast<std::size_t>(a);
        v *= std::cos(k_[i] * (x[i] - origin_[i]) + phase_[i]);
    }
    return v;
}

void HodgeManufactured::gradient(std::span<const Real> x, std::span<Scalar> g) const
{
    for (int a = 0; a < n_; ++a) {
        Real v = amplitude_;
        for (int b = 0; b < n_; ++b) {
            const auto i = static_cast<std::size_t>(b);
            const Real arg = k_[i] * (x[i] - origin_[i]) + phase_[i];
            v *= b == a ? -k_[i] * std::sin(arg) : std::cos(arg);
        }
        g[static_cast<std::size_t>(a)] = v;
    }
}

const ScalarField* HodgeManufactured::scalar(const std::string& name) const
{
    if (name == "u") return u_.get();
    if (name == "source") return f_.get();
    return nullptr;
}

bool HodgeManufactured::scalar_at(const std::string& name, Real t, ScalarFunction& f) const
{
    (void)t;
    const ScalarField* s = scalar(name);
    if (!s) return false;
    f = [s](std::span<const Real> x) { return (*s)(x); };
    return true;
}

bool HodgeManufactured::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    (void)t;
    if (name != "grad_u") return false;
    f = [this](std::span<const Real> x, std::span<Scalar> g) { gradient(x, g); };
    return true;
}

} // namespace gemina
