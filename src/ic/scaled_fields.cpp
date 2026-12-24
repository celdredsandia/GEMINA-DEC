#include "gemina/ic/scaled_fields.hpp"

#include <array>

namespace gemina {

namespace {

/// @p x times @p length, on the stack.
struct ConfiguredPoint {
    std::array<Real, 3> y{};
    std::size_t n;
    ConfiguredPoint(std::span<const Real> x, Real length) : n(x.size())
    {
        for (std::size_t a = 0; a < n; ++a) y[a] = length * x[a];
    }
    [[nodiscard]] std::span<const Real> span() const { return {y.data(), n}; }
};

} // namespace

Real ScaledField::operator()(std::span<const Real> x) const { return (*f_)(ConfiguredPoint(x, length_).span()) / size_; }

std::optional<ScalarJet> ScaledField::jet(std::span<const Real> x) const
{
    auto j = f_->jet(ConfiguredPoint(x, length_).span());
    if (!j) return j;
    j->v /= size_;
    for (std::size_t a = 0; a < 3; ++a) {
        j->g[a] *= length_ / size_;
        for (std::size_t b = 0; b < 3; ++b) j->H[a][b] *= length_ * length_ / size_;
    }
    return j;
}

std::vector<std::vector<Real>> ScaledField::interfaces() const
{
    auto planes = f_->interfaces();
    for (auto& axis : planes)
        for (Real& p : axis) p /= length_;
    return planes;
}

ScaledInitialCondition::ScaledInitialCondition(std::unique_ptr<InitialCondition> ic, std::shared_ptr<const DecContext> ctx)
    : ic_(std::move(ic)), ctx_(std::move(ctx)), length_(ctx_->size(Unit::length())), time_(ctx_->size(Unit::time()))
{
}

Real ScaledInitialCondition::size(const std::string& name) const { return ctx_->size(Unit::value(name)); }

const ScalarField* ScaledInitialCondition::scalar(const std::string& name) const
{
    if (const auto it = cache_.find(name); it != cache_.end()) return it->second.get();
    const ScalarField* f = ic_->scalar(name);
    if (!f) return nullptr;
    return (cache_[name] = std::make_unique<ScaledField>(*f, length_, size(name))).get();
}

bool ScaledInitialCondition::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    VectorFunction g;
    if (!ic_->vector_field(name, time_ * t, g)) return false;
    f = [g, L = length_, s = size(name)](std::span<const Real> x, std::span<Scalar> v) {
        g(ConfiguredPoint(x, L).span(), v);
        for (Scalar& c : v) c /= s;
    };
    return true;
}

bool ScaledInitialCondition::scalar_at(const std::string& name, Real t, ScalarFunction& f) const
{
    ScalarFunction g;
    if (!ic_->scalar_at(name, time_ * t, g)) return false;
    f = [g, L = length_, s = size(name)](std::span<const Real> x) { return g(ConfiguredPoint(x, L).span()) / s; };
    return true;
}

std::unique_ptr<InitialCondition> make_initial_condition(const std::string& name, const std::string& path,
                                                         const std::shared_ptr<const DecContext>& ctx, const Config& params)
{
    auto ic = InitialConditionRegistry::instance().create(name, path, ctx->configured(), params);
    if (!ctx->scales()) return ic;
    return std::make_unique<ScaledInitialCondition>(std::move(ic), ctx);
}

std::unique_ptr<ScalarField> make_coefficient_field(const Config& spec, const DecContext& ctx, const Unit& unit)
{
    auto f = make_scalar_field(spec, *ctx.configured());
    if (!ctx.scales()) return f;
    return std::make_unique<ScaledField>(std::move(f), ctx.size(Unit::length()), ctx.size(unit));
}

} // namespace gemina
