#include "gemina/discrete/sampled_material.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace gemina {

PointFunction sampled_function(const DecContext& ctx, PointFunction f, InterfaceMean mean)
{
    if (!ctx.keeps_box()) return f;
    const std::vector<Real> low = ctx.origin(), length = ctx.lengths();
    const std::vector<bool> periodic(ctx.periodic().begin(), ctx.periodic().end());
    return [=, f = std::move(f)](std::span<const Real> x) {
        Real sum = 0;
        for (int corner = 0; corner < 8; ++corner) {
            std::array<Real, 3> y{};
            for (std::size_t a = 0; a < 3; ++a) {
                const Real hair = 1e-9 * length[a];
                y[a] = x[a] + ((corner >> a) & 1 ? hair : -hair);
                if (periodic[a]) y[a] -= length[a] * std::floor((y[a] - low[a]) / length[a]);
                else y[a] = std::clamp(y[a], low[a] + hair, low[a] + length[a] - hair);
            }
            const Real value = f(y);
            sum += mean == InterfaceMean::Arithmetic ? value : 1 / value;
        }
        return mean == InterfaceMean::Arithmetic ? sum / 8 : 8 / sum;
    };
}

declib::MaterialPtr sampled_material(const DecContext& ctx, PointFunction f, InterfaceMean mean)
{
    return declib::Material::from_function(ctx.manifold().geometry_ptr(), [f = sampled_function(ctx, std::move(f), mean)](std::span<const Real> x, std::span<Real> v) { v[0] = f(x); });
}

// The box around a point in the reference grid: its ends, its centre and the coefficient as a function of the reference point.
struct CellAverage::Box {
    std::array<Real, 3> lo{}, hi{}, mid{};
    std::function<Real(const std::array<Real, 3>&)> f;
};

namespace {

// Whether @p g jumps between a and b, where it takes the values ga and gb; b - a then closes in on the place. A continuous
// function loses most of its difference within a few halvings.
bool jump_between(const std::function<Real(Real)>& g, Real a, Real b, Real ga, Real gb, Real& where, int halvings)
{
    Real gap = std::abs(gb - ga);
    if (!(gap > 1e-10 * (std::abs(ga) + std::abs(gb)))) return false;
    for (int i = 0; i < halvings; ++i) {
        const Real m = (a + b) / 2, gm = g(m);
        gap = std::max({gap, std::abs(gm - ga), std::abs(gb - gm)}); // the ends of a hump can be nearly equal
        if (std::abs(gm - ga) > std::abs(gb - gm)) b = m, gb = gm;
        else a = m, ga = gm;
        if (std::abs(gb - ga) < 0.3 * gap) return false;
    }
    where = (a + b) / 2;
    return true;
}

// The mean of g over [a, b], with jumps taken where they are: Gauss points on each piece between them.
Real mean_of(const std::function<Real(Real)>& g, Real a, Real b)
{
    constexpr int kSamples = 5;
    const Real hair = 1e-9 * (b - a);
    std::array<Real, kSamples> x{}, v{};
    bool constant = true;
    for (int i = 0; i < kSamples; ++i) {
        x[i] = i == 0 ? a + hair : i == kSamples - 1 ? b - hair : a + (b - a) * i / (kSamples - 1) + hair;
        v[i] = g(x[i]);
        constant = constant && v[i] == v[0];
    }
    if (constant) return v[0];
    std::vector<Real> ends{a};
    for (int i = 0; i + 1 < kSamples; ++i)
        if (Real at = 0; jump_between(g, x[i], x[i + 1], v[i], v[i + 1], at, 26)) ends.push_back(at);
    if (ends.size() == 1) ends.push_back((a + b) / 2);
    ends.push_back(b);
    const Real r = 0.5 / std::sqrt(3.0);
    Real sum = 0;
    for (std::size_t i = 0; i + 1 < ends.size(); ++i) {
        const Real l = ends[i + 1] - ends[i], m = (ends[i] + ends[i + 1]) / 2;
        sum += l / 2 * (g(m - r * l) + g(m + r * l));
    }
    return sum / (b - a);
}

} // namespace

bool CellAverage::applies(const DecContext& ctx, const declib::HodgeOptions& star)
{
    using S = declib::HodgeScheme;
    return ctx.dim() == 3 && ctx.orthogonal() && ctx.uniform_cells() &&
           (star.scheme == S::Diagonal || star.scheme == S::MetricAveraged || star.scheme == S::Collocation);
}

// Finds the box of x and whether f jumps in it.
bool CellAverage::box(std::span<const Real> x, const PointFunction& f, Box& b) const
{
    std::array<Real, 3> xi{};
    if (ctx_->mapped()) ctx_->preimage(x, xi);
    else std::copy(x.begin(), x.end(), xi.begin());
    std::array<Real, 3> low{}, width{};
    std::array<bool, 3> periodic{};
    for (int a = 0; a < 3; ++a) {
        low[a] = ctx_->origin()[a];
        width[a] = ctx_->lengths()[a];
        periodic[a] = ctx_->periodic()[a];
        const Real h = width[a] / ctx_->cells()[a];
        // Midpoints of edges and faces are vertices or cell centres along every axis.
        const Real half = std::round(2 * (xi[a] - low[a]) / h);
        b.mid[a] = low[a] + half * h / 2;
        b.lo[a] = b.mid[a] - h / 2;
        b.hi[a] = b.mid[a] + h / 2;
        if (!periodic[a]) {
            b.lo[a] = std::max(b.lo[a], low[a]);
            b.hi[a] = std::min(b.hi[a], low[a] + width[a]);
        }
    }
    b.f = [this, &f, low, width, periodic](std::array<Real, 3> y) {
        for (int a = 0; a < 3; ++a)
            if (periodic[a]) y[a] -= width[a] * std::floor((y[a] - low[a]) / width[a]);
        if (!ctx_->mapped()) return f(y);
        std::array<Real, 3> p{};
        ctx_->image(y, p);
        return f(p);
    };
    // From the centre towards the faces, edges and corners of the box.
    std::array<Real, 3> centre{};
    for (int a = 0; a < 3; ++a) centre[a] = (b.lo[a] + b.hi[a]) / 2;
    const Real fc = b.f(centre);
    for (int i = 0; i < 27; ++i) {
        const std::array<int, 3> s{i % 3 - 1, i / 3 % 3 - 1, i / 9 - 1};
        const auto at = [&](Real t) {
            std::array<Real, 3> y = centre;
            for (int a = 0; a < 3; ++a) y[a] += s[a] * t * (b.hi[a] - b.lo[a]) / 2;
            return b.f(y);
        };
        const Real end = at(1 - 1e-7);
        Real where = 0;
        if (end != fc && jump_between(at, 0, 1 - 1e-7, fc, end, where, 20)) return true;
    }
    return false;
}

void CellAverage::layered(const PointFunction& f, std::span<const Real> x, std::span<Real> average) const
{
    Box b;
    if (!box(x, f, b)) {
        const Real v = f(x);
        average[0] = average[1] = average[2] = v;
        return;
    }
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        std::array<Real, 3> y{};
        const Real series = mean_of([&](Real s) {
            y[i] = s;
            return 1 / mean_of([&](Real t) {
                y[j] = t;
                return mean_of([&](Real u) { y[k] = u; return b.f(y); }, b.lo[k], b.hi[k]);
            }, b.lo[j], b.hi[j]);
        }, b.lo[i], b.hi[i]);
        average[i] = 1 / series;
    }
}

void CellAverage::conduction(const PointFunction& sigma, const PointFunction& eps, std::span<const Real> x, std::span<Real> average) const
{
    Box b, e;
    const bool jump = box(x, sigma, b), medium = box(x, eps, e);
    if (!jump && !medium) {
        average[0] = average[1] = average[2] = sigma(x);
        return;
    }
    std::array<Real, 3> series{1, 1, 1};
    if (medium) layered(eps, x, series);
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        // On both sides of the face, which an interface can lie in.
        const auto on_face = [&](const Box& c, Real side) {
            std::array<Real, 3> y{};
            y[i] = c.mid[i] + side * 1e-7 * (c.hi[i] - c.lo[i]);
            y[i] = std::clamp(y[i], c.lo[i], c.hi[i]);
            return mean_of([&](Real t) {
                y[j] = t;
                return mean_of([&](Real u) { y[k] = u; return c.f(y); }, c.lo[k], c.hi[k]);
            }, c.lo[j], c.hi[j]);
        };
        average[i] = 0;
        for (const Real side : {-1.0, 1.0}) average[i] += on_face(b, side) * (medium ? series[i] / on_face(e, side) : 1) / 2;
    }
}

declib::MaterialPtr CellAverage::material(std::function<void(std::span<const Real>, std::span<Real>)> averages, declib::FieldKind reading) const
{
    declib::MaterialOptions o;
    o.average = declib::CoefficientAverage::Point;
    o.reading = reading;
    if (!ctx_->mapped() || ctx_->geometry().type != MeshGeometry::Type::Annulus)
        return declib::Material::from_function(ctx_->manifold().geometry_ptr(), std::move(averages), 3, o);
    // The axes of an annulus turn with the angle: R diag(a) R^T in the physical frame.
    return declib::Material::from_function(ctx_->manifold().geometry_ptr(), [ctx = ctx_, averages = std::move(averages)](std::span<const Real> x, std::span<Real> v) {
        std::array<Real, 3> a{}, n{};
        averages(x, a);
        ctx->outward_normal(0, 1, x, n);
        v[0] = a[0] * n[0] * n[0] + a[1] * n[1] * n[1];
        v[1] = (a[0] - a[1]) * n[0] * n[1];
        v[2] = 0;
        v[3] = a[0] * n[1] * n[1] + a[1] * n[0] * n[0];
        v[4] = 0;
        v[5] = a[2];
    }, 6, o);
}

} // namespace gemina
