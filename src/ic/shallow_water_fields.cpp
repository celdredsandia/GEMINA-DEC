#include "gemina/ic/shallow_water_fields.hpp"

#include <cmath>
#include <numbers>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

constexpr Real pi = std::numbers::pi_v<Real>;

class FunctionField final : public ScalarField {
public:
    explicit FunctionField(std::function<Real(std::span<const Real>)> f) : f_(std::move(f)) {}
    [[nodiscard]] Real operator()(std::span<const Real> x) const override { return f_(x); }

private:
    std::function<Real(std::span<const Real>)> f_;
};

Real positive(const Config& params, const std::string& key, Real fallback)
{
    const Real v = params.get<Real>(key, fallback);
    if (!(v > 0)) throw ConfigError(params.path() + "." + key, "must be positive");
    return v;
}

void need_dim(const DecContext& ctx, const Config& params, int dim, const char* name)
{
    if (ctx.dim() != dim)
        throw ConfigError(params.path(), std::string(name) + " needs dim " + std::to_string(dim) + ", the mesh has dim " +
                                             std::to_string(ctx.dim()));
}

} // namespace

ShallowWaterFields::ShallowWaterFields(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ctx_(std::move(ctx))
{
    const Config tracers = params.child_or_empty("tracers");
    if (!tracers.is_null()) {
        if (!tracers.is_map()) throw ConfigError(tracers.path(), "expected a map from field names to profiles");
        for (const auto& name : tracers.keys()) fields_[name] = make_scalar_field(tracers.child(name), *ctx_);
    }
    velocity_ = [](std::span<const Real>, std::span<Scalar> v) {
        for (auto& c : v) c = 0;
    };
}

void ShallowWaterFields::set(const std::string& name, Function f) { fields_[name] = std::make_unique<FunctionField>(std::move(f)); }

const ScalarField* ShallowWaterFields::scalar(const std::string& name) const
{
    const auto it = fields_.find(name);
    return it == fields_.end() ? nullptr : it->second.get();
}

bool ShallowWaterFields::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "u" || t > 0) return false;
    f = velocity_;
    return true;
}

DoubleVortex::DoubleVortex(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"f", "g", "H0", "dh", "ox", "oy", "sigma", "c", "a", "zeta", "q0", "tracers"});
    need_dim(*ctx_, params, 2, "double-vortex");
    const Real Lx = ctx_->lengths()[0], Ly = ctx_->lengths()[1];
    const Real x0 = ctx_->origin()[0], y0 = ctx_->origin()[1];
    const Real f = positive(params, "f", 0.00006147), g = positive(params, "g", 9.80616);
    const Real H0 = positive(params, "H0", 750.0), dh = params.get<Real>("dh", 75.0);
    const Real ox = params.get<Real>("ox", 0.1), oy = params.get<Real>("oy", 0.1);
    const Real sx = positive(params, "sigma", 3.0 / 40.0 * Lx), sy = sx;
    const Real c = params.get<Real>("c", 0.05), a = positive(params, "a", 1.0 / 3.0), D = 0.5 * Lx;
    const Real zeta = params.get<Real>("zeta", 0.0), q0 = positive(params, "q0", 0.002);
    const Real xc1 = x0 + (0.5 - ox) * Lx, yc1 = y0 + (0.5 - oy) * Ly;
    const Real xc2 = x0 + (0.5 + ox) * Lx, yc2 = y0 + (0.5 + oy) * Ly;
    const Real xc = x0 + 0.5 * Lx, yc = y0 + 0.5 * Ly;

    struct Vortex {
        Real e, xpp, ypp;
    };
    auto vortex = [=](std::span<const Real> x, Real cx, Real cy) {
        const Real xp = Lx / (pi * sx) * std::sin(pi / Lx * (x[0] - cx));
        const Real yp = Ly / (pi * sy) * std::sin(pi / Ly * (x[1] - cy));
        return Vortex{std::exp(-0.5 * (xp * xp + yp * yp)), Lx / (2 * pi * sx) * std::sin(2 * pi / Lx * (x[0] - cx)),
                      Ly / (2 * pi * sy) * std::sin(2 * pi / Ly * (x[1] - cy))};
    };
    auto depth = [=](std::span<const Real> x) {
        const Vortex v1 = vortex(x, xc1, yc1), v2 = vortex(x, xc2, yc2);
        return H0 - dh * (v1.e + v2.e - 4 * pi * sx * sy / (Lx * Ly));
    };
    auto buoyancy = [=](std::span<const Real> x) {
        const Real r2 = (x[0] - xc) * (x[0] - xc) + (x[1] - yc) * (x[1] - yc);
        return g * (1 + c * std::exp(-r2 / (a * a * D * D)));
    };
    set("h", depth);
    set("S", [=](std::span<const Real> x) { return depth(x) * buoyancy(x); });
    set("Qv", [=](std::span<const Real> x) {
        const Real h = depth(x), s = buoyancy(x);
        return h * (1 - zeta) * q0 * H0 / h * std::exp(20 * (1 - s / g));
    });
    set("Qc", [](std::span<const Real>) { return 0.0; });
    set("Qr", [](std::span<const Real>) { return 0.0; });
    velocity_ = [=](std::span<const Real> x, std::span<Scalar> u) {
        const Vortex v1 = vortex(x, xc1, yc1), v2 = vortex(x, xc2, yc2);
        u[0] = -g * dh / f / sy * (v1.ypp * v1.e + v2.ypp * v2.e);
        u[1] = g * dh / f / sx * (v1.xpp * v1.e + v2.xpp * v2.e);
    };
}

DensityWave::DensityWave(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"f", "g", "tracers"});
    need_dim(*ctx_, params, 2, "density-wave");
    const Real Lx = ctx_->lengths()[0], Ly = ctx_->lengths()[1];
    const Real x0 = ctx_->origin()[0], y0 = ctx_->origin()[1];
    const Real f = params.get<Real>("f", 5.0), g = positive(params, "g", 5.0);
    auto depth = [=](std::span<const Real> x) { return 1 + f / (4 * pi * g) * std::sin(4 * pi * (x[1] - y0) / Ly); };
    set("h", depth);
    set("S", [=](std::span<const Real> x) { return g * depth(x); });
    velocity_ = [=](std::span<const Real> x, std::span<Scalar> u) {
        u[0] = 0;
        u[1] = std::sin(2 * pi * (x[0] - x0) / Lx);
    };
}

ShallowWaterGaussian::ShallowWaterGaussian(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"g", "H0", "dh", "sigma", "c", "a", "tracers"});
    const int n = ctx_->dim();
    if (n > 2) throw ConfigError(params.path(), "shallow-water-gaussian needs dim 1 or 2");
    const auto L = ctx_->lengths();
    std::vector<Real> centre(n), sigma(n);
    for (int k = 0; k < n; ++k) {
        centre[k] = ctx_->origin()[k] + 0.5 * L[k];
        sigma[k] = 3.0 / 40.0 * L[k];
    }
    if (params.has("sigma")) {
        const Real s = positive(params, "sigma", 1);
        for (auto& v : sigma) v = s;
    }
    const Real g = positive(params, "g", 9.80616), H0 = positive(params, "H0", 750.0), dh = params.get<Real>("dh", 75.0);
    const Real c = params.get<Real>("c", 0.05), a = positive(params, "a", 1.0 / 3.0), D = 0.5 * L[0];
    auto depth = [=](std::span<const Real> x) {
        Real r2 = 0;
        for (int k = 0; k < n; ++k) {
            const Real xp = L[k] / (pi * sigma[k]) * std::sin(pi / L[k] * (x[k] - centre[k]));
            r2 += xp * xp;
        }
        return H0 + dh * std::exp(-0.5 * r2);
    };
    auto buoyancy = [=](std::span<const Real> x) {
        Real r2 = 0;
        for (int k = 0; k < n; ++k) r2 += (x[k] - centre[k]) * (x[k] - centre[k]);
        return g * (1 + c * std::exp(-r2 / (a * a * D * D)));
    };
    set("h", depth);
    set("S", [=](std::span<const Real> x) { return depth(x) * buoyancy(x); });
}

} // namespace gemina
