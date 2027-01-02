#include "gemina/ic/shallow_water_fields.hpp"

#include <cmath>
#include <algorithm>
#include <numbers>
#include <vector>

#include "gemina/core/errors.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"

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


/// A number or a profile block, as a function; @p present is false when the key is absent or zero.
std::function<Real(std::span<const Real>)> read_profile(const Config& params, const std::string& key,
                                                        const DecContext& ctx, bool& present)
{
    present = false;
    if (!params.has(key)) return [](std::span<const Real>) { return 0.0; };
    const Config c = params.child(key);
    if (c.is_map()) {
        present = true;
        std::shared_ptr<const ScalarField> f = make_scalar_field(c, ctx);
        return [f](std::span<const Real> x) { return (*f)(x); };
    }
    const Real v = c.as<Real>();
    present = v != 0;
    return [v](std::span<const Real>) { return v; };
}

/// Phi(z) = int_0^z phi'(z') dz' on [0, length]: 5-point Gauss per interval, cubic Hermite in between.
class Antiderivative {
public:
    Antiderivative(std::function<Real(Real)> d, Real length, int n = 4096)
        : d_(std::move(d)), dz_(length / n), v_(n + 1), dv_(n + 1)
    {
        static const Real xg[5] = {-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831,
                                   0.9061798459386640};
        static const Real wg[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665,
                                   0.2369268850561891};
        v_[0] = 0;
        dv_[0] = d_(0);
        for (int i = 0; i < n; ++i) {
            Real sum = 0;
            for (int q = 0; q < 5; ++q) sum += wg[q] * d_((i + 0.5 * (1 + xg[q])) * dz_);
            v_[i + 1] = v_[i] + 0.5 * dz_ * sum;
            dv_[i + 1] = d_((i + 1) * dz_);
        }
        // Mean of the interpolant: exact integral of each Hermite cubic.
        Real m = 0;
        for (int i = 0; i < n; ++i) m += 0.5 * dz_ * (v_[i] + v_[i + 1]) + dz_ * dz_ * (dv_[i] - dv_[i + 1]) / 12;
        mean_ = m / length;
    }
    [[nodiscard]] Real operator()(Real z) const
    {
        const int n = static_cast<int>(v_.size()) - 1;
        Real u = z / dz_;
        int i = static_cast<int>(std::floor(u));
        i = std::clamp(i, 0, n - 1);
        const Real t = u - i, t2 = t * t, t3 = t2 * t;
        return (2 * t3 - 3 * t2 + 1) * v_[i] + (t3 - 2 * t2 + t) * dz_ * dv_[i] + (-2 * t3 + 3 * t2) * v_[i + 1] +
               (t3 - t2) * dz_ * dv_[i + 1];
    }
    [[nodiscard]] Real mean() const { return mean_; }

private:
    std::function<Real(Real)> d_;
    Real dz_;
    std::vector<Real> v_, dv_;
    Real mean_ = 0;
};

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

void ShallowWaterFields::set(const std::string& name, Function f)
{
    if (name.starts_with('Q') && fields_.contains(name)) return; // the profile of `tracers`
    fields_[name] = std::make_unique<FunctionField>(std::move(f));
}

const ScalarField* ShallowWaterFields::scalar(const std::string& name) const
{
    const auto it = fields_.find(name);
    return it == fields_.end() ? nullptr : it->second.get();
}

bool ShallowWaterFields::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "u" || (t > 0 && !steady_)) return false;
    f = velocity_;
    return true;
}

bool ShallowWaterFields::scalar_at(const std::string& name, Real t, ScalarFunction& f) const
{
    if (t > 0 && !steady_) return false;
    const ScalarField* s = scalar(name);
    if (!s) return false;
    f = [s](std::span<const Real> x) { return (*s)(x); };
    return true;
}

void ShallowWaterFields::set_moisture(const Config& params, Function depth, Function buoyancy, Function topography)
{
    const Config m = params.child_or_empty("moisture");
    if (m.is_null()) {
        for (const char* q : {"Qv", "Qc", "Qr"}) set(q, [](std::span<const Real>) { return 0.0; });
        return;
    }
    m.expect_keys({"xi", "family", "q0", "H0", "g", "alpha", "physics"});
    if (m.has("physics"))
        for (const char* k : {"family", "q0", "H0", "g", "alpha"})
            if (m.has(k)) throw ConfigError(m.path() + "." + k, "give it in `physics` or here, not both");
    const SaturationCurve q_sat = SaturationCurve::from(m.has("physics") ? m.child("physics") : m, *ctx_);
    const Real xi = m.get<Real>("xi", 0.0);
    if (!(xi >= 0 && xi < 1)) throw ConfigError(m.path() + ".xi", "must be in [0, 1)");
    set("Qv", [=](std::span<const Real> x) {
        const Real h = depth(x), s = buoyancy(x);
        return h * (1 - xi) * q_sat(0.5 * h + topography(x), s);
    });
    set("Qc", [](std::span<const Real>) { return 0.0; });
    set("Qr", [](std::span<const Real>) { return 0.0; });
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
    const SaturationCurve q_sat{q0, H0, g};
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
        return h * (1 - zeta) * q_sat(0.5 * h, s);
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
    params.expect_keys({"g", "H0", "dh", "sigma", "center", "c", "a", "tracers"});
    const int n = ctx_->dim();
    if (n > 2) throw ConfigError(params.path(), "shallow-water-gaussian needs dim 1 or 2");
    const auto box = ctx_->extent();
    const auto L = box.lengths;
    std::vector<Real> centre(n), sigma(n);
    for (int k = 0; k < n; ++k) {
        centre[k] = box.origin[k] + 0.5 * L[k];
        sigma[k] = 3.0 / 40.0 * L[k];
    }
    if (params.has("sigma")) {
        const Real s = positive(params, "sigma", 1);
        for (auto& v : sigma) v = s;
    }
    if (params.has("center")) {
        const Config at = params.child("center");
        if (!at.is_sequence() || static_cast<int>(at.size()) != n) throw ConfigError(at.path(), "expected " + std::to_string(n) + " numbers");
        for (int k = 0; k < n; ++k) centre[k] = at.at(k).as<Real>();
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

ZonalFlow::ZonalFlow(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"profile", "U0", "f0", "beta", "y_ref", "g", "H0", "delta", "diagonal", "radius", "lower",
                        "upper", "shift", "topography", "perturbation", "moisture", "tracers"});
    need_dim(*ctx_, params, 2, "zonal-flow");
    const auto box = ctx_->extent();
    const Real Lx = box.lengths[0], Ly = box.lengths[1];
    const Real x0 = box.origin[0], y0 = box.origin[1];
    const auto per = box.periodic;
    const std::string profile = params.get<std::string>("profile", "uniform");
    const bool jet = profile == "galewsky" || profile == "double-galewsky";
    if (!jet && profile != "uniform" && profile != "sine")
        throw ConfigError(params.path() + ".profile", "must be uniform, sine, galewsky or double-galewsky");
    if (params.has("shift") && profile != "sine") throw ConfigError(params.path() + ".shift", "applies to profile: sine only");
    const Real shift = params.get<Real>("shift", 0.0);
    const Real U0 = params.get<Real>("U0", jet ? 80.0 : 20.0);
    const Real f0 = params.get<Real>("f0", 1.0313e-4), beta = params.get<Real>("beta", 0.0);
    const Real y_ref = params.get<Real>("y_ref", y0 + 0.5 * Ly);
    const Real g = positive(params, "g", 9.80616), H0 = positive(params, "H0", 3.0e4 / 9.80616);
    const Real delta = params.get<Real>("delta", 0.0);
    const bool diagonal = params.get<bool>("diagonal", false);
    const Real radius = positive(params, "radius", 6.37122e6);
    const Real lower = params.get<Real>("lower", pi * radius / 7), upper = params.get<Real>("upper", 5 * pi * radius / 14);
    if (jet && !(upper > lower)) throw ConfigError(params.path() + ".upper", "must exceed lower");

    // Cross-stream coordinate zeta in [0, P) and the along-stream direction t (n = t rotated by +90 degrees).
    Real P = Ly;
    std::array<Real, 2> t{1, 0}, nrm{0, 1};
    if (diagonal) {
        if (!per[0] || !per[1] || std::abs(Lx - Ly) > 1e-12 * Lx)
            throw ConfigError(params.path() + ".diagonal", "needs a square, doubly periodic box");
        if (beta != 0) throw ConfigError(params.path() + ".beta", "must be 0 with diagonal: true (an f-plane)");
        P = Lx / std::sqrt(2.0);
        t = {1 / std::sqrt(2.0), -1 / std::sqrt(2.0)};
        nrm = {1 / std::sqrt(2.0), 1 / std::sqrt(2.0)};
    }
    if (beta != 0 && per[1]) throw ConfigError(params.path() + ".beta", "a beta plane needs walls in y (periodic: [true, false])");
    if (jet && upper > P) throw ConfigError(params.path() + ".upper", "the jet must fit in the box");
    auto zeta_of = [=](std::span<const Real> x) {
        if (!diagonal) return x[1] - y0;
        const Real z = ((x[0] - x0) + (x[1] - y0)) / std::sqrt(2.0);
        return z - P * std::floor(z / P);
    };
    const Real D = (upper - lower) / radius;
    auto galewsky = [=](Real z) {
        if (z <= lower || z >= upper) return 0.0;
        const Real e = (z - lower) / (upper - lower);
        return U0 * std::exp((4 + 1 / (e * (e - 1))) / (D * D));
    };
    std::function<Real(Real)> u;
    if (profile == "uniform") u = [U0](Real) { return U0; };
    else if (profile == "sine") u = [U0, P, shift](Real z) { return U0 * std::sin(2 * pi * (z - shift) / P); };
    else if (profile == "galewsky") u = galewsky;
    else u = [galewsky, P](Real z) { return galewsky(z) - galewsky(P - z); };
    // f along zeta: the beta plane only without diagonal, where zeta = y - y0.
    auto f = [=](Real z) { return f0 + beta * (y0 + z - y_ref); };
    auto Phi = std::make_shared<Antiderivative>([u, f](Real z) { return f(z) * u(z); }, P);
    if (per[1] && !diagonal && std::abs((*Phi)(P)) > 1e-9 * (std::abs(f0 * U0 * P) + 1e-300))
        throw ConfigError(params.path() + ".profile",
                          "int f u over the period is not zero, so Phi is not periodic: use walls in y or another profile");

    bool has_b = false;
    const auto b = read_profile(params, "topography", *ctx_, has_b);
    const Real phibar = Phi->mean();
    auto eta = [=](std::span<const Real> x) { return H0 - ((*Phi)(zeta_of(x)) - phibar) / g; };
    auto buoyancy = [=](std::span<const Real> x) {
        const Real e = eta(x);
        return g * (1 + delta * H0 * H0 / (e * e));
    };

    // The perturbation, in flow-aligned offsets from its centre.
    std::function<Real(std::span<const Real>)> bump = [](std::span<const Real>) { return 0.0; };
    const Config pert = params.child_or_empty("perturbation");
    const bool perturbed = !pert.is_null();
    if (perturbed) {
        pert.expect_keys({"amplitude", "center", "widths"});
        const Real amp = pert.get<Real>("amplitude", 120.0);
        const Real zc = jet ? 0.5 * (lower + upper) : 0.5 * P;
        std::array<Real, 2> c{x0 + 0.5 * Lx, y0 + zc};
        if (diagonal) c = {x0 + zc / std::sqrt(2.0), y0 + zc / std::sqrt(2.0)};
        std::array<Real, 2> w{radius * std::cos(pi / 4) / 3, radius / 15};
        for (auto [key, out] : {std::pair{"center", &c}, std::pair{"widths", &w}}) {
            if (!pert.has(key)) continue;
            const Config v = pert.child(key);
            if (!v.is_sequence() || v.size() != 2) throw ConfigError(v.path(), "expected two numbers");
            (*out)[0] = v.at(0).as<Real>();
            (*out)[1] = v.at(1).as<Real>();
        }
        if (!(w[0] > 0 && w[1] > 0)) throw ConfigError(pert.path() + ".widths", "must be positive");
        const std::array<Real, 2> len{Lx, Ly};
        bump = [=](std::span<const Real> x) {
            Real d[2];
            for (int a = 0; a < 2; ++a) {
                d[a] = x[a] - c[a];
                if (per[a]) d[a] -= len[a] * std::round(d[a] / len[a]);
            }
            const Real along = (d[0] * t[0] + d[1] * t[1]) / w[0], across = (d[0] * nrm[0] + d[1] * nrm[1]) / w[1];
            return amp * std::exp(-along * along - across * across);
        };
    }
    auto depth = [=](std::span<const Real> x) { return eta(x) - b(x) + bump(x); };
    set("h", depth);
    set("S", [=](std::span<const Real> x) { return depth(x) * buoyancy(x); });
    set_moisture(params, depth, buoyancy, b);
    velocity_ = [=](std::span<const Real> x, std::span<Scalar> v) {
        const Real s = u(zeta_of(x));
        v[0] = s * t[0];
        v[1] = s * t[1];
    };
    // Topography that does not change along the flow leaves a flow of uniform buoyancy steady: its free surface is balanced.
    bool along = delta == 0;
    for (int i = 0; along && has_b && i < 64; ++i)
        for (int j = 1; along && j < 16; ++j) {
            const Real z = (i + 0.37) / 64 * P, a = (j + 0.21) / 16 * Lx;
            const auto at = [&](Real s) {
                std::array<Real, 2> x{x0 + z * nrm[0] + s * t[0], y0 + z * nrm[1] + s * t[1]};
                for (int k = 0; k < 2; ++k)
                    if (per[k]) x[k] = ctx_->origin()[k] + std::fmod(std::fmod(x[k] - ctx_->origin()[k], ctx_->lengths()[k]) + ctx_->lengths()[k], ctx_->lengths()[k]);
                return b(x);
            };
            along = std::abs(at(a) - at(0)) <= 1e-10 * H0;
        }
    steady_ = !perturbed && (!has_b || along);
}

LakeAtRest::LakeAtRest(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"variant", "h0", "s0", "topography", "amplitude", "wavenumbers", "moisture", "tracers"});
    const int n = ctx_->dim();
    if (n > 2) throw ConfigError(params.path(), "lake-at-rest needs dim 1 or 2");
    const std::string variant = params.get<std::string>("variant", "a");
    const Real h0 = positive(params, "h0", 750.0), s0 = positive(params, "s0", 9.80616);
    bool has_b = false;
    const auto b = read_profile(params, "topography", *ctx_, has_b);
    Function depth, buoyancy;
    if (variant == "a") {
        depth = [=](std::span<const Real> x) { return h0 - b(x); };
        buoyancy = [s0](std::span<const Real>) { return s0; };
    } else if (variant == "b") {
        if (has_b) throw ConfigError(params.path() + ".topography", "variant b is for a flat bottom");
        const Real amp = params.get<Real>("amplitude", 0.1);
        if (!(std::abs(amp) < 1)) throw ConfigError(params.path() + ".amplitude", "must be below 1 in size");
        std::vector<Real> k(n, 0.0);
        k[0] = 1;
        if (params.has("wavenumbers")) {
            const Config w = params.child("wavenumbers");
            if (!w.is_sequence() || static_cast<int>(w.size()) != n)
                throw ConfigError(w.path(), "expected " + std::to_string(n) + " numbers");
            for (int a = 0; a < n; ++a) k[a] = w.at(a).as<Real>();
        }
        for (int a = 0; a < n; ++a) {
            if (!ctx_->periodic()[a] && k[a] != 0)
                throw ConfigError(params.path() + ".wavenumbers", "the sine must be along periodic axes");
            if (k[a] != std::round(k[a])) throw ConfigError(params.path() + ".wavenumbers", "must be whole numbers");
            k[a] *= 2 * pi / ctx_->lengths()[a];
        }
        const auto o = ctx_->origin();
        std::vector<Real> origin(o.begin(), o.begin() + n);
        depth = [=](std::span<const Real> x) {
            Real ph = 0;
            for (int a = 0; a < n; ++a) ph += k[a] * (x[a] - origin[a]);
            return h0 * (1 + amp * std::sin(ph));
        };
        buoyancy = [=](std::span<const Real> x) {
            const Real h = depth(x);
            return s0 * h0 * h0 / (h * h);
        };
    } else if (variant == "c") {
        depth = [h0](std::span<const Real>) { return h0; };
        buoyancy = [=](std::span<const Real> x) { return s0 * std::exp(-2 * b(x) / h0); };
    } else {
        throw ConfigError(params.path() + ".variant", "must be a, b or c");
    }
    set("h", depth);
    set("S", [=](std::span<const Real> x) { return depth(x) * buoyancy(x); });
    set_moisture(params, depth, buoyancy, b);
    steady_ = true;
}

GeostrophicAdjustment::GeostrophicAdjustment(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"f", "s0", "H0", "epsilon", "radius", "center", "buoyancy_amplitude", "moisture", "tracers"});
    need_dim(*ctx_, params, 2, "geostrophic-adjustment");
    if (!ctx_->periodic()[0] || !ctx_->periodic()[1])
        throw ConfigError(params.path(), "geostrophic-adjustment needs a doubly periodic box");
    f_ = params.get<Real>("f", 1e-4);
    s0_ = positive(params, "s0", 9.80616);
    H0_ = positive(params, "H0", 750.0);
    const Real eps = params.get<Real>("epsilon", 0.01);
    if (!(f_ != 0)) throw ConfigError(params.path() + ".f", "must not be zero (no deformation radius)");
    const Real R = positive(params, "radius", std::sqrt(s0_ * H0_) / std::abs(f_));
    const Real sb = params.get<Real>("buoyancy_amplitude", 0.0);
    for (int a = 0; a < 2; ++a) {
        lengths_[a] = ctx_->lengths()[a];
        centre_[a] = ctx_->origin()[a] + 0.5 * lengths_[a];
    }
    if (params.has("center")) {
        const Config c = params.child("center");
        if (!c.is_sequence() || c.size() != 2) throw ConfigError(c.path(), "expected two numbers");
        for (int a = 0; a < 2; ++a) centre_[a] = c.at(a).as<Real>();
    }
    if (R > 0.125 * std::min(lengths_[0], lengths_[1]))
        throw ConfigError(params.path() + ".radius", "must be at most an eighth of the box (the image sum)");
    // Modes with exp(-K^2 R^2 / 4) > 1e-16: K R / 2 < 6.07.
    const Real kmax = 12.14 / R;
    nx_ = static_cast<int>(std::ceil(kmax * lengths_[0] / (2 * pi)));
    ny_ = static_cast<int>(std::ceil(kmax * lengths_[1] / (2 * pi)));
    const auto L = lengths_;
    const auto c = centre_;
    // The periodic Gaussian: the sum over the images within reach.
    auto gauss = [=](std::span<const Real> x) {
        Real sum = 0;
        for (int i = -1; i <= 1; ++i)
            for (int j = -1; j <= 1; ++j) {
                Real dx = x[0] - c[0], dy = x[1] - c[1];
                dx -= L[0] * std::round(dx / L[0]);
                dy -= L[1] * std::round(dy / L[1]);
                dx += i * L[0];
                dy += j * L[1];
                sum += std::exp(-(dx * dx + dy * dy) / (R * R));
            }
        return sum;
    };
    const Real H0 = H0_, s0 = s0_;
    auto depth = [=](std::span<const Real> x) { return H0 * (1 + eps * gauss(x)); };
    auto buoyancy = [=](std::span<const Real> x) { return s0 * (1 + sb * gauss(x)); };
    set("h", depth);
    set("S", [=](std::span<const Real> x) { return depth(x) * buoyancy(x); });
    set_moisture(params, depth, buoyancy, [](std::span<const Real>) { return 0.0; });
    exact_ = sb == 0 && params.child_or_empty("moisture").is_null();
    amp_ = eps * H0 * pi * R * R / (L[0] * L[1]);
    radius_ = R;
}

std::vector<GeostrophicAdjustment::Mode> GeostrophicAdjustment::active_modes() const
{
    std::vector<Mode> m;
    for (int i = -nx_; i <= nx_; ++i)
        for (int j = -ny_; j <= ny_; ++j) {
            const Real kx = 2 * pi * i / lengths_[0], ky = 2 * pi * j / lengths_[1], k2 = kx * kx + ky * ky;
            const Real h0 = amp_ * std::exp(-0.25 * k2 * radius_ * radius_);
            if (h0 < 1e-16 * amp_) continue;
            m.push_back({kx, ky, h0, k2});
        }
    return m;
}

bool GeostrophicAdjustment::scalar_at(const std::string& name, Real t, ScalarFunction& f) const
{
    if (t <= 0) return ShallowWaterFields::scalar_at(name, t, f);
    if (!exact_ || (name != "h" && name != "S")) return false;
    // h_k(t) = h_k(0) [1 - s0 H0 K^2 (1 - cos w t) / w^2]; the k = 0 mode is the mean depth.
    struct Term {
        Real kx, ky, a;
    };
    std::vector<Term> terms;
    for (const Mode& m : active_modes()) {
        const Real w2 = f_ * f_ + s0_ * H0_ * m.k2;
        terms.push_back({m.kx, m.ky, m.h0 * (1 - s0_ * H0_ * m.k2 * (1 - std::cos(std::sqrt(w2) * t)) / w2)});
    }
    const Real scale = name == "S" ? s0_ : 1.0;
    f = [terms = std::move(terms), c = centre_, H0 = H0_, scale](std::span<const Real> x) {
        Real h = H0;
        for (const Term& m : terms) h += m.a * std::cos(m.kx * (x[0] - c[0]) + m.ky * (x[1] - c[1]));
        return scale * h;
    };
    return true;
}

bool GeostrophicAdjustment::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "u") return false;
    if (t <= 0) return ShallowWaterFields::vector_field(name, t, f);
    if (!exact_) return false;
    // Divergence d = s0 K^2 h_k(0) sin(w t) / w and vorticity z = -f s0 K^2 h_k(0) (1 - cos w t) / w^2:
    // u = sum (kx d - ky z) / K^2 sin(k.x), v = sum (ky d + kx z) / K^2 sin(k.x).
    struct Term {
        Real kx, ky, au, av;
    };
    std::vector<Term> terms;
    for (const Mode& m : active_modes()) {
        if (m.k2 == 0) continue;
        const Real w = std::sqrt(f_ * f_ + s0_ * H0_ * m.k2);
        const Real d = s0_ * m.k2 * m.h0 * std::sin(w * t) / w;
        const Real z = -f_ * s0_ * m.k2 * m.h0 * (1 - std::cos(w * t)) / (w * w);
        terms.push_back({m.kx, m.ky, (m.kx * d - m.ky * z) / m.k2, (m.ky * d + m.kx * z) / m.k2});
    }
    f = [terms = std::move(terms), c = centre_](std::span<const Real> x, std::span<Scalar> v) {
        Real u = 0, w = 0;
        for (const Term& m : terms) {
            const Real s = std::sin(m.kx * (x[0] - c[0]) + m.ky * (x[1] - c[1]));
            u += m.au * s;
            w += m.av * s;
        }
        v[0] = u;
        v[1] = w;
    };
    return true;
}

KelvinWave::KelvinWave(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"f", "s0", "H0", "epsilon", "wavenumber", "wall", "tracers"});
    need_dim(*ctx_, params, 2, "kelvin-wave");
    if (!ctx_->periodic()[0] || ctx_->periodic()[1])
        throw ConfigError(params.path(), "kelvin-wave needs a channel along x (mesh.periodic: [true, false])");
    const Real f = params.get<Real>("f", 1e-4);
    if (!(f != 0)) throw ConfigError(params.path() + ".f", "must not be zero (the wave is trapped by the rotation)");
    s0_ = positive(params, "s0", 9.80616);
    H0_ = positive(params, "H0", 750.0);
    epsilon_ = params.get<Real>("epsilon", 1e-4);
    const int waves = params.get<int>("wavenumber", 1);
    const auto wall = params.get<std::string>("wall", "y-low");
    if (wall != "y-low" && wall != "y-high") throw ConfigError(params.path() + ".wall", "must be y-low or y-high");
    const bool low = wall == "y-low";
    const Real c = std::sqrt(s0_ * H0_);
    k_ = 2 * pi * waves / ctx_->lengths()[0];
    decay_ = std::abs(f) / c;
    inward_ = low ? 1 : -1;
    speed_ = (f > 0 ? c : -c) * inward_;
    x0_ = ctx_->origin()[0];
    wall_ = ctx_->origin()[1] + (low ? 0 : ctx_->lengths()[1]);
    const auto eta = elevation(0);
    const Real H0 = H0_, s0 = s0_;
    const auto depth = [=](std::span<const Real> x) { return H0 * (1 + eta(x)); };
    set("h", depth);
    set("S", [=](std::span<const Real> x) { return s0 * depth(x); });
    set_moisture(params, depth, [s0](std::span<const Real>) { return s0; }, [](std::span<const Real>) { return 0.0; });
}

ShallowWaterFields::ScalarFunction KelvinWave::elevation(Real t) const
{
    const Real eps = epsilon_, k = k_, d = decay_, shift = x0_ + speed_ * t, wall = wall_, in = inward_;
    return [=](std::span<const Real> x) {
        return eps * std::exp(-d * in * (x[1] - wall)) * std::sin(k * (x[0] - shift));
    };
}

bool KelvinWave::scalar_at(const std::string& name, Real t, ScalarFunction& f) const
{
    if (name != "h" && name != "S") return false;
    const Real scale = name == "S" ? s0_ * H0_ : H0_;
    f = [eta = elevation(t), scale](std::span<const Real> x) { return scale * (1 + eta(x)); };
    return true;
}

bool KelvinWave::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "u") return false;
    f = [eta = elevation(t), c = speed_](std::span<const Real> x, std::span<Scalar> u) {
        u[0] = c * eta(x);
        u[1] = 0;
    };
    return true;
}

BuoyancyPatch::BuoyancyPatch(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"velocity", "s0", "H0", "jump", "center", "radius", "width", "tracers"});
    const int n = ctx_->dim();
    if (n > 2) throw ConfigError(params.path(), "buoyancy-patch needs dim 1 or 2");
    const auto numbers = [&params, n](const std::string& key, std::vector<Real> v) {
        if (!params.has(key)) return v;
        const Config c = params.child(key);
        if (!c.is_sequence() || static_cast<int>(c.size()) != n)
            throw ConfigError(c.path(), "expected " + std::to_string(n) + " numbers");
        for (int a = 0; a < n; ++a) v[static_cast<std::size_t>(a)] = c.at(static_cast<std::size_t>(a)).as<Real>();
        return v;
    };
    std::vector<Real> middle;
    for (int a = 0; a < n; ++a) {
        if (!ctx_->periodic()[a] && (ctx_->boundary(a, 0) == BoundaryType::SlipWall || ctx_->boundary(a, 1) == BoundaryType::SlipWall))
            throw ConfigError(params.path(), "buoyancy-patch needs a mesh without walls (periodic axes or open boundaries)");
        lengths_.push_back(ctx_->lengths()[a]);
        middle.push_back(ctx_->origin()[a] + 0.5 * lengths_.back());
    }
    velocity_field_ = numbers("velocity", std::vector<Real>(static_cast<std::size_t>(n), 10.0));
    centre_ = numbers("center", middle);
    s0_ = positive(params, "s0", 9.80616);
    H0_ = positive(params, "H0", 750.0);
    jump_ = params.get<Real>("jump", 0.2);
    if (!(jump_ > -1)) throw ConfigError(params.path() + ".jump", "must exceed -1 (the buoyancy is positive)");
    radius_ = positive(params, "radius", 0.25 * *std::min_element(lengths_.begin(), lengths_.end()));
    width_ = params.get<Real>("width", 0.1 * radius_);
    if (!(width_ >= 0)) throw ConfigError(params.path() + ".width", "must not be negative");
    for (const std::string name : {"h", "S"}) {
        ScalarFunction f;
        scalar_at(name, 0, f);
        set(name, f);
    }
}

ShallowWaterFields::ScalarFunction BuoyancyPatch::buoyancy(Real t) const
{
    std::vector<Real> centre = centre_;
    for (std::size_t a = 0; a < centre.size(); ++a) centre[a] += velocity_field_[a] * t;
    return [centre, lengths = lengths_, periodic = ctx_->periodic(), s0 = s0_, jump = jump_, radius = radius_, width = width_](std::span<const Real> x) {
        Real r2 = 0;
        for (std::size_t a = 0; a < centre.size(); ++a) {
            Real d = x[a] - centre[a];
            if (periodic[a]) d -= lengths[a] * std::round(d / lengths[a]);
            r2 += d * d;
        }
        const Real r = std::sqrt(r2);
        const Real P = width > 0 ? 0.5 * (1 - std::tanh((r - radius) / width)) : (r < radius ? 1.0 : 0.0);
        return s0 * (1 + jump * P);
    };
}

bool BuoyancyPatch::scalar_at(const std::string& name, Real t, ScalarFunction& f) const
{
    if (name != "h" && name != "S") {
        const ScalarField* tracer = scalar(name);
        if (!tracer) return false;
        f = [tracer, t, u = velocity_field_, lengths = lengths_, periodic = ctx_->periodic(), origin = ctx_->origin()](std::span<const Real> x) {
            std::vector<Real> from(x.begin(), x.end());
            for (std::size_t a = 0; a < lengths.size() && t != 0; ++a) {
                const Real d = from[a] - origin[a] - u[a] * t;
                from[a] = origin[a] + d - (periodic[a] ? lengths[a] * std::floor(d / lengths[a]) : 0);
            }
            return (*tracer)(from);
        };
        return true;
    }
    f = [s = buoyancy(t), s0 = s0_, H0 = H0_, density = name == "S"](std::span<const Real> x) {
        const Real b = s(x), h = H0 * std::sqrt(s0 / b);
        return density ? b * h : h;
    };
    return true;
}

bool BuoyancyPatch::vector_field(const std::string& name, Real, VectorFunction& f) const
{
    if (name != "u") return false;
    f = [u = velocity_field_](std::span<const Real>, std::span<Scalar> out) { std::copy(u.begin(), u.end(), out.begin()); };
    return true;
}

ThermalVortex::ThermalVortex(std::shared_ptr<const DecContext> ctx, const Config& params) : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"profile", "U0", "f", "s0", "H0", "radius", "center", "power", "velocity", "perturbation", "tracers"});
    need_dim(*ctx_, params, 2, "thermal-vortex");
    const auto profile = params.get<std::string>("profile", "compact");
    compact_ = profile == "compact";
    if (!compact_ && profile != "gaussian") throw ConfigError(params.path() + ".profile", "must be compact or gaussian");
    const auto box = ctx_->extent();
    const bool annulus = ctx_->geometry().type == MeshGeometry::Type::Annulus;
    if (annulus && !ctx_->periodic()[1]) throw ConfigError(params.path(), "thermal-vortex needs the whole turn of an annulus");
    for (std::size_t a = 0; a < 2; ++a) {
        lengths_[a] = box.lengths[a];
        periodic_[a] = box.periodic[a];
        centre_[a] = box.origin[a] + 0.5 * box.lengths[a];
    }
    const auto pair = [&params](const char* key, std::array<Real, 2>& out) {
        if (!params.has(key)) return;
        const Config v = params.child(key);
        if (!v.is_sequence() || v.size() != 2) throw ConfigError(v.path(), "expected two numbers");
        out = {v.at(0).as<Real>(), v.at(1).as<Real>()};
    };
    pair("center", centre_);
    pair("velocity", velocity_field_);
    U0_ = params.get<Real>("U0", 10.0);
    f_ = params.get<Real>("f", 0.0);
    s0_ = positive(params, "s0", 9.80616);
    H0_ = positive(params, "H0", 750.0);
    const Real side = std::min(lengths_[0], lengths_[1]);
    radius_ = positive(params, "radius", annulus ? 0.5 * side : 0.25 * side);
    if (params.has("power") && !compact_) throw ConfigError(params.path() + ".power", "needs profile: compact");
    power_ = params.get<Real>("power", 6.0);
    if (!(power_ >= 1)) throw ConfigError(params.path() + ".power", "must be at least 1");
    // rho (1 - rho^2)^p is largest at rho^2 = 1 / (2 p + 1).
    const Real top = 1 / (2 * power_ + 1);
    factor_ = 1 / (std::sqrt(top) * std::pow(1 - top, power_));

    const bool moves = velocity_field_[0] != 0 || velocity_field_[1] != 0;
    if (moves) {
        const std::string at = params.path() + ".velocity";
        if (!compact_ || f_ != 0) throw ConfigError(at, "needs profile: compact and f: 0 (rotation deflects the uniform flow)");
        for (int a = 0; a < 2; ++a)
            if (annulus || (!periodic_[static_cast<std::size_t>(a)] &&
                            (ctx_->boundary(a, 0) == BoundaryType::SlipWall || ctx_->boundary(a, 1) == BoundaryType::SlipWall)))
                throw ConfigError(at, "needs a mesh without walls (periodic axes or open boundaries)");
    }
    const Config pert = params.child_or_empty("perturbation");
    if (!pert.is_null()) {
        if (compact_) throw ConfigError(pert.path(), "needs profile: gaussian");
        pert.expect_keys({"amplitude", "waves"});
        amplitude_ = pert.get<Real>("amplitude", 0.01);
        waves_ = pert.get<int>("waves", 4);
    }
    // The vortex must not meet a wall or its periodic image, but the walls of a ring that it surrounds.
    if (compact_ && !annulus)
        for (std::size_t a = 0; a < 2; ++a) {
            const Real low = centre_[a] - box.origin[a], room = periodic_[a] ? 0.5 * lengths_[a] : std::min(low, lengths_[a] - low);
            if (radius_ > room * (1 + 1e-12)) throw ConfigError(params.path() + ".radius", "the vortex must fit in the domain");
        }
    if (!(buoyancy(0) > 0)) throw ConfigError(params.path() + ".U0", "the buoyancy at the centre of the vortex is not positive");
    // On an annulus the flow is steady around the hole only.
    bool centred = true;
    if (annulus)
        for (std::size_t a = 0; a < 2; ++a) centred = centred && std::abs(centre_[a] - ctx_->geometry().center[a]) <= 1e-12 * lengths_[a];
    if (!centred) throw ConfigError(params.path() + ".center", "must be the centre of the annulus");
    steady_ = compact_ || annulus;
    if (amplitude_ != 0) steady_ = false;

    for (const std::string name : {"h", "S"}) {
        ScalarFunction f;
        scalar_at(name, 0, f);
        set(name, f);
    }
}

ThermalVortex::Place ThermalVortex::place(std::span<const Real> x, Real t) const
{
    std::array<Real, 2> d{};
    for (std::size_t a = 0; a < 2; ++a) {
        d[a] = x[a] - centre_[a] - velocity_field_[a] * t;
        if (periodic_[a]) d[a] -= lengths_[a] * std::round(d[a] / lengths_[a]);
        d[a] /= radius_;
    }
    return {d[0], d[1], std::hypot(d[0], d[1])};
}

Real ThermalVortex::speed_over_rho(Real rho) const
{
    if (!compact_) return U0_ * std::exp(0.5 * (1 - rho * rho));
    return rho < 1 ? U0_ * factor_ * std::pow(1 - rho * rho, power_) : 0.0;
}

Real ThermalVortex::buoyancy(Real rho) const
{
    // s0 minus the integral of (2 / H0) (u^2 / r + f u) from r outwards.
    Real swirl = 0, turning = 0; // of u^2 / r and of u
    if (compact_) {
        const Real w = std::max(1 - rho * rho, Real(0)), a = U0_ * factor_;
        swirl = a * a * std::pow(w, 2 * power_ + 1) / (2 * (2 * power_ + 1));
        turning = a * radius_ * std::pow(w, power_ + 1) / (2 * (power_ + 1));
    } else {
        const Real e = std::exp(0.5 * (1 - rho * rho));
        swirl = 0.5 * U0_ * U0_ * e * e;
        turning = U0_ * radius_ * e;
    }
    return s0_ - 2 / H0_ * (swirl + f_ * turning);
}

Real ThermalVortex::perturbation(const Place& p) const
{
    if (amplitude_ == 0) return 0;
    const Real d = p.rho - 0.5;
    return amplitude_ * std::exp(-60 * d * d) * std::sin(6 * pi * d) * std::cos(waves_ * std::atan2(p.d1, p.d0));
}

bool ThermalVortex::scalar_at(const std::string& name, Real t, ScalarFunction& f) const
{
    if (name != "h" && name != "S") return t == 0 && ShallowWaterFields::scalar_at(name, t, f);
    f = [this, t, density = name == "S"](std::span<const Real> x) {
        const Place p = place(x, t);
        const Real e = perturbation(p), h = H0_ * (1 - e);
        return density ? h * (buoyancy(p.rho) + s0_ * e) : h;
    };
    return true;
}

bool ThermalVortex::vector_field(const std::string& name, Real t, VectorFunction& f) const
{
    if (name != "u") return false;
    f = [this, t](std::span<const Real> x, std::span<Scalar> u) {
        const Place p = place(x, t);
        const Real w = speed_over_rho(p.rho), e = std::sqrt(s0_ * H0_) * perturbation(p);
        u[0] = velocity_field_[0] - w * p.d1 + e;
        u[1] = velocity_field_[1] + w * p.d0 + e;
    };
    return true;
}

GeostrophicGyre::GeostrophicGyre(std::shared_ptr<const DecContext> ctx, const Config& params)
    : ShallowWaterFields(std::move(ctx), params)
{
    params.expect_keys({"f", "s0", "H0", "epsilon", "wavenumbers", "tracers"});
    need_dim(*ctx_, params, 2, "geostrophic-gyre");
    const Real f = params.get<Real>("f", 1e-4);
    if (!(f != 0)) throw ConfigError(params.path() + ".f", "must not be zero (the flow is geostrophic)");
    const Real s0 = positive(params, "s0", 9.80616), H0 = positive(params, "H0", 750.0);
    const Real eps = params.get<Real>("epsilon", 1e-4);
    std::array<Real, 2> k{1, 1}, o{};
    if (params.has("wavenumbers")) {
        const Config w = params.child("wavenumbers");
        if (!w.is_sequence() || w.size() != 2) throw ConfigError(w.path(), "expected two whole numbers");
        for (int a = 0; a < 2; ++a) k[a] = w.at(a).as<int>();
    }
    for (int a = 0; a < 2; ++a) {
        k[a] *= (ctx_->periodic()[a] ? 2 : 1) * pi / ctx_->lengths()[a];
        o[a] = ctx_->origin()[a];
    }
    const auto depth = [=](std::span<const Real> x) {
        return H0 * (1 + eps * std::sin(k[0] * (x[0] - o[0])) * std::sin(k[1] * (x[1] - o[1])));
    };
    set("h", depth);
    set("S", [=](std::span<const Real> x) { return s0 * depth(x); });
    set_moisture(params, depth, [s0](std::span<const Real>) { return s0; }, [](std::span<const Real>) { return 0.0; });
    velocity_ = [=](std::span<const Real> x, std::span<Scalar> u) {
        const Real a = s0 * H0 * eps / f, px = k[0] * (x[0] - o[0]), py = k[1] * (x[1] - o[1]);
        u[0] = -a * k[1] * std::sin(px) * std::cos(py);
        u[1] = a * k[0] * std::cos(px) * std::sin(py);
    };
    steady_ = true;
}

} // namespace gemina
