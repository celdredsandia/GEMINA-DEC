#include "gemina/functionals/transport_coefficient.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/sampled_material.hpp"
#include "gemina/ic/scaled_fields.hpp"

namespace gemina {

namespace {

constexpr Real kSmallest = 1e-100;

/// The inverse of a symmetric matrix with the entries xx, xy, xz, yy, yz, zz, or nothing where it is singular.
std::optional<std::array<Real, 6>> inverted(const std::array<Real, 6>& k)
{
    const auto& [a, b, c, d, e, f] = k;
    const std::array<Real, 6> cofactor{d * f - e * e, c * e - b * f, b * e - c * d, a * f - c * c, b * c - a * e, a * d - b * b};
    const Real det = a * cofactor[0] + b * cofactor[1] + c * cofactor[2], size = std::max({std::abs(a), std::abs(d), std::abs(f)});
    if (!(det > 1e-13 * size * size * size)) return std::nullopt;
    std::array<Real, 6> r{};
    std::transform(cofactor.begin(), cofactor.end(), r.begin(), [det](Real v) { return v / det; });
    return r;
}

} // namespace

TransportCoefficient TransportCoefficient::read(const Config& block, const std::string& key, const DecContext& ctx, const Unit& unit)
{
    TransportCoefficient c;
    c.path_ = block.path() + "." + key;
    if (!block.has(key)) return c;
    const Config v = block.child(key);
    if (!v.is_map()) {
        c.value_ = v.as<Real>();
        if (!(c.value_ >= 0)) throw ConfigError(c.path_, "must be nonnegative");
        c.value_ = ctx.scaled(c.value_, unit);
        return c;
    }
    if (!v.has("tensor") && !v.has("parallel") && !v.has("perpendicular")) {
        c.profile_ = make_coefficient_field(v, ctx, unit);
        return c;
    }
    Tensor k{};
    if (v.has("tensor")) {
        v.expect_keys({"tensor", "profile"});
        const auto entries = v.get<std::vector<Real>>("tensor");
        if (entries.size() == 3) k = {entries[0], 0, 0, entries[1], 0, entries[2]};
        else if (entries.size() == 6) std::copy(entries.begin(), entries.end(), k.begin());
        else throw ConfigError(c.path_ + ".tensor", "needs three entries [xx, yy, zz] or six [xx, xy, xz, yy, yz, zz]");
    } else {
        v.expect_keys({"parallel", "perpendicular", "direction", "profile"});
        const Real along = v.get<Real>("parallel"), across = v.get<Real>("perpendicular");
        auto b = v.get<std::vector<Real>>("direction");
        const Real length = b.size() == 3 ? std::hypot(b[0], b[1], b[2]) : 0;
        if (!(length > 0)) throw ConfigError(c.path_ + ".direction", "needs three components that are not all zero");
        for (Real& x : b) x /= length;
        for (int i = 0, n = 0; i < 3; ++i)
            for (int j = i; j < 3; ++j, ++n) k[n] = (i == j ? across : 0) + (along - across) * b[i] * b[j];
    }
    const Real size = std::max({std::abs(k[0]), std::abs(k[3]), std::abs(k[5])});
    c.diagonal_ = std::max({std::abs(k[1]), std::abs(k[2]), std::abs(k[4])}) <= 1e-14 * size;
    if (c.diagonal_) {
        k[1] = k[2] = k[4] = 0;
        if (!(std::min({k[0], k[3], k[5]}) >= 0)) throw ConfigError(c.path_, "the tensor must be positive semidefinite");
    } else if (!(k[0] > 0 && k[0] * k[3] - k[1] * k[1] > 0 && inverted(k))) {
        throw ConfigError(c.path_, "a tensor with entries off the diagonal must be positive definite");
    }
    for (Real& x : k) x = ctx.scaled(x, unit);
    c.tensor_ = k;
    if (v.has("profile")) c.profile_ = make_coefficient_field(v.child("profile"), ctx, Unit::one());
    return c;
}

Real TransportCoefficient::at(std::span<const Real> x) const
{
    if (!profile_) return tensor_ ? 1 : value_;
    const Real v = (*profile_)(x);
    if (!(v >= 0)) throw Error(path_ + ": must be nonnegative, got " + std::to_string(v));
    return std::max(v, kSmallest);
}

declib::MaterialPtr TransportCoefficient::weight(const DecContext& ctx, declib::FieldKind reading, bool inverse) const
{
    return make_weight(ctx, reading, inverse, !diagonal_);
}

declib::MaterialPtr TransportCoefficient::diagonal_weight(const DecContext& ctx, declib::FieldKind reading, bool inverse) const
{
    return make_weight(ctx, reading, inverse, false);
}

declib::MaterialPtr TransportCoefficient::make_weight(const DecContext& ctx, declib::FieldKind reading, bool inverse, bool full) const
{
    if (uniform()) return nullptr;
    const PointFunction factor = [this, inverse](std::span<const Real> x) {
        const Real v = at(x);
        if (inverse && v <= kSmallest) throw Error(path_ + ": must be positive everywhere");
        return inverse ? 1 / v : v;
    };
    if (!tensor_) return sampled_material(ctx, factor, inverse ? InterfaceMean::Harmonic : InterfaceMean::Arithmetic);
    Tensor k = *tensor_;
    if (inverse) {
        const auto r = inverted(k);
        if (!r) throw Error(path_ + ": the tensor must be positive definite");
        k = *r;
    }
    declib::MaterialOptions o;
    o.average = declib::CoefficientAverage::Point;
    o.reading = reading;
    const PointFunction f = sampled_function(ctx, factor, InterfaceMean::Arithmetic);
    if (!full)
        return declib::Material::from_function(ctx.manifold().geometry_ptr(), [k, f](std::span<const Real> x, std::span<Real> v) {
            const Real w = f(x);
            v[0] = std::max(w * k[0], kSmallest);
            v[1] = std::max(w * k[3], kSmallest);
            v[2] = std::max(w * k[5], kSmallest);
        }, 3, o);
    return declib::Material::from_function(ctx.manifold().geometry_ptr(), [k, f](std::span<const Real> x, std::span<Real> v) {
        const Real w = f(x);
        std::transform(k.begin(), k.end(), v.begin(), [w](Real e) { return w * e; });
    }, 6, o);
}

} // namespace gemina
