#include "gemina/ic/layered_spectrum.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>
#include <numbers>
#include <numeric>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/hodge_measures.hpp"

namespace gemina {

namespace {

constexpr Real pi = std::numbers::pi_v<Real>;

// (u, p u') across layers: the 2 x 2 transfer matrix up to a positive factor, and the angle theta with
// tan(theta) = u / (p u') that the start vector has turned to.
struct Transfer {
    std::array<Real, 4> t{1, 0, 0, 1};
    Real theta = 0;

    void cross(const Layer1D& l, Real lambda)
    {
        const Real m = (lambda * l.r - l.q) / l.p; // u'' = -m u
        std::array<Real, 4> s;
        if (m > 0) {
            const Real w = std::sqrt(m), c = std::cos(w * l.height), z = std::sin(w * l.height);
            s = {c, z / (w * l.p), -w * l.p * z, c};
            // The phase of u = A sin(phi), p u' = A w p cos(phi) agrees with theta at multiples of pi / 2.
            theta = rescale(rescale(theta, w * l.p) + w * l.height, 1 / (w * l.p));
        } else {
            // Divided by exp(w h), so that thick layers do not overflow.
            const Real w = std::sqrt(-m), x = w * l.height, e = -std::expm1(-2 * x);
            const Real c = 1 - e / 2, z_over_w = x > 0 ? l.height * e / (2 * x) : l.height;
            s = {c, z_over_w / l.p, -m * l.p * z_over_w, c};
            // The vector turns by less than pi here, so the angle between its ends is the whole turn.
            const Real u = std::sin(theta), v = std::cos(theta);
            const Real u1 = s[0] * u + s[1] * v, v1 = s[2] * u + s[3] * v;
            theta += std::atan2(u1 * v - v1 * u, u1 * u + v1 * v);
        }
        t = {s[0] * t[0] + s[1] * t[2], s[0] * t[1] + s[1] * t[3], s[2] * t[0] + s[3] * t[2], s[2] * t[1] + s[3] * t[3]};
    }

private:
    // The angle b with tan(b) = c tan(a) on the same branch.
    static Real rescale(Real a, Real c)
    {
        const Real turns = std::round(a / pi), rest = a - turns * pi;
        return turns * pi + std::atan2(c * std::sin(rest), std::cos(rest));
    }
};

Transfer cross_all(const std::vector<Layer1D>& layers, Real lambda, Real theta)
{
    Transfer t;
    t.theta = theta;
    for (const Layer1D& l : layers) t.cross(l, lambda);
    return t;
}

// The smallest and the largest angle by which one period turns a vector.
std::pair<Real, Real> turns(const std::vector<Layer1D>& layers, Real lambda)
{
    const Transfer t = cross_all(layers, lambda, 0);
    // In units of p u' where both entries have the same size, T = (rotation by psi)(stretch): the stretch turns
    // vectors by at most alpha, sin(alpha) = (s1 - s2) / (s1 + s2) of its singular values.
    Real unit = 0;
    for (const Layer1D& l : layers) unit = std::max(unit, std::sqrt(l.p * std::max(l.q, lambda * l.r)));
    if (unit == 0) unit = 1;
    const Real a = t.t[0], b = t.t[1] * unit, c = t.t[2] / unit, d = t.t[3];
    const Real e = (a + d) / 2, f = (a - d) / 2, g = (b + c) / 2, h = (b - c) / 2;
    const Real alpha = std::asin(std::min<Real>(1, std::hypot(f, g) / std::hypot(e, h)));
    // The rotation that is less than pi / 2 away from the turn of the start vector (0, 1).
    const Real psi = std::atan2(h, e);
    return {psi + 2 * pi * std::round((t.theta - psi) / (2 * pi)) - alpha,
            psi + 2 * pi * std::round((t.theta - psi) / (2 * pi)) + alpha};
}

// The first lambda in (0, cutoff] where the increasing predicate holds, or nothing.
template <class Reached>
bool first_reached(const Reached& reached, Real cutoff, std::vector<Real>& out)
{
    if (!reached(cutoff)) return false;
    Real lo = 0, hi = cutoff;
    while (true) {
        const Real mid = (lo + hi) / 2;
        if (mid <= lo || mid >= hi || hi - lo <= 1e-15 * hi) break;
        (reached(mid) ? hi : lo) = mid;
    }
    out.push_back((lo + hi) / 2);
    return true;
}

bool essential(BoundaryType t) { return t == BoundaryType::Essential; }

} // namespace

std::vector<Real> layered_eigenvalues(const std::vector<Layer1D>& layers, const AxisBoundary& boundary, Real cutoff)
{
    std::vector<Real> out;
    const bool no_q = std::all_of(layers.begin(), layers.end(), [](const Layer1D& l) { return l.q == 0; });
    const bool constant = no_q && (boundary.periodic() || (!essential(boundary.low) && !essential(boundary.high)));
    if (constant) out.push_back(0);
    if (boundary.periodic()) {
        for (int j = constant ? 1 : 0;; ++j) {
            const int m = (j + 1) / 2;
            const auto reached = [&](Real l) {
                const auto [least, most] = turns(layers, l);
                return (j % 2 ? most : least) >= 2 * pi * m;
            };
            if (!first_reached(reached, cutoff, out)) return out;
        }
    }
    const Real start = essential(boundary.low) ? 0 : pi / 2, end = essential(boundary.high) ? pi : pi / 2;
    for (int j = constant ? 1 : 0;; ++j) {
        const auto reached = [&](Real l) { return cross_all(layers, l, start).theta >= end + j * pi; };
        if (!first_reached(reached, cutoff, out)) return out;
    }
}

namespace {

// Scalar problems -(p u')' + (sum_a s_a k_a^2) u = lambda r u, one per wave vector k of the axes along the layers.
struct ScalarFamily {
    std::vector<Real> p, r;                   // per layer
    std::vector<std::vector<Real>> s;         // per axis along the layers, per layer
    std::vector<AxisBoundary> along;          // conditions of the function along the layers
    AxisBoundary across;                      // and across them
    bool skip_constant = false;               // no solution for k = 0
};

void add_family(const ScalarFamily& f, const std::vector<Real>& heights, const std::vector<Real>& lengths, Real cutoff,
                std::vector<Real>& out)
{
    const std::size_t m = f.s.size(), layers = heights.size();
    std::vector<std::vector<Real>> k(m);
    for (std::size_t a = 0; a < m; ++a) {
        Real least = std::numeric_limits<Real>::max();
        for (std::size_t l = 0; l < layers; ++l) least = std::min(least, f.s[a][l] / f.r[l]);
        k[a] = box_frequencies(f.along[a], lengths[a], std::sqrt(cutoff / least));
        if (k[a].empty()) return;
    }
    std::vector<std::size_t> i(m, 0);
    while (true) {
        std::vector<Layer1D> line(layers);
        Real least = std::numeric_limits<Real>::max();
        for (std::size_t l = 0; l < layers; ++l) {
            line[l] = {heights[l], f.p[l], 0, f.r[l]};
            for (std::size_t a = 0; a < m; ++a) line[l].q += f.s[a][l] * k[a][i[a]] * k[a][i[a]];
            least = std::min(least, line[l].q / line[l].r);
        }
        if (least <= cutoff && !(f.skip_constant && line[0].q == 0))
            for (const Real v : layered_eigenvalues(line, f.across, cutoff))
                if (v > 0) out.push_back(v);
        std::size_t a = 0;
        while (a < m && ++i[a] == k[a].size()) i[a++] = 0;
        if (a == m) return;
    }
}

} // namespace

std::vector<Real> layered_spectrum(const BoxDomain& box, int degree, int count, int axis, const std::vector<Real>& heights,
                                   const LayerWeight& weight)
{
    if (count <= 0) return {};
    const int n = box.dim;
    const unsigned all = (1u << n) - 1u, z = 1u << axis;
    const std::vector<AxisBoundary> dual = hodge_dual(box.boundary);
    std::vector<int> along;
    for (int a = 0; a < n; ++a)
        if (a != axis) along.push_back(a);
    std::vector<Real> lengths;
    for (int a : along) lengths.push_back(box.lengths[static_cast<std::size_t>(a)]);
    const auto conditions = [&](const std::vector<AxisBoundary>& b) {
        std::vector<AxisBoundary> c;
        for (int a : along) c.push_back(b[static_cast<std::size_t>(a)]);
        return c;
    };
    const auto per_layer = [&](const auto& f) {
        std::vector<Real> v(heights.size());
        for (std::size_t l = 0; l < v.size(); ++l) v[l] = f(l);
        return v;
    };

    std::vector<ScalarFamily> families;
    // The coexact family C_j of w_j^{-1} delta w_{j+1} d. False if it does not separate.
    const auto coexact = [&](int j) {
        const auto uz = static_cast<std::size_t>(axis);
        if (j == 0 || j == n - 1) {
            // Functions, or for j = n - 1 the function *(w_n du) with inverse weights and dual conditions.
            const bool star = j != 0;
            const auto w = [&](int a) {
                return per_layer([&](std::size_t l) {
                    return star ? 1 / weight(n - 1, all & ~(1u << a), l) : weight(1, 1u << a, l);
                });
            };
            ScalarFamily f;
            f.p = w(axis);
            f.r = per_layer([&](std::size_t l) { return star ? 1 / weight(n, all, l) : weight(0, 0, l); });
            for (int a : along) f.s.push_back(w(a));
            f.along = conditions(star ? dual : box.boundary);
            f.across = (star ? dual : box.boundary)[uz];
            families.push_back(std::move(f));
            return true;
        }
        // 1-forms in 3D, with x and y along the layers and z across them.
        const unsigned x = 1u << along[0], y = 1u << along[1];
        for (std::size_t l = 0; l < heights.size(); ++l)
            for (auto [d, a, b] : {std::array{1u, x, y}, std::array{2u, z | x, z | y}}) {
                const Real va = weight(static_cast<int>(d), a, l), vb = weight(static_cast<int>(d), b, l);
                if (std::abs(va - vb) > 1e-12 * std::abs(va)) return false;
            }
        const auto w = [&](int d, unsigned mask) { return per_layer([&](std::size_t l) { return weight(d, mask, l); }); };
        const auto inverse = [&](int d, unsigned mask) { return per_layer([&](std::size_t l) { return 1 / weight(d, mask, l); }); };
        // a(z) times a coexact 1-form of the plane, the rotated gradient of a function with dual conditions.
        ScalarFamily te;
        te.p = w(2, z | x);
        te.r = w(1, x);
        te.s = {w(2, x | y), w(2, x | y)};
        te.along = conditions(dual);
        te.across = box.boundary[uz];
        te.skip_constant = true;
        // a(z) times a harmonic 1-form of the plane.
        ScalarFamily harmonic;
        harmonic.p = te.p;
        harmonic.r = te.r;
        harmonic.across = te.across;
        const std::size_t copies = harmonic_masks(conditions(box.boundary), 1).size();
        // a(z) dphi + b(z) phi dz with a function phi of the plane: w_2 du is H(z) dz ^ dphi.
        ScalarFamily tm;
        tm.p = inverse(1, x);
        tm.r = inverse(2, z | x);
        tm.s = {inverse(1, z), inverse(1, z)};
        tm.along = conditions(box.boundary);
        tm.across = dual[uz];
        tm.skip_constant = true;
        families.push_back(std::move(te));
        families.push_back(std::move(tm));
        for (std::size_t c = 0; c < copies; ++c) families.push_back(harmonic);
        return true;
    };
    if (degree > 0 && !coexact(degree - 1)) return {};
    if (degree < n && !coexact(degree)) return {};

    const auto c = static_cast<std::size_t>(count);
    const std::size_t zeros = harmonic_masks(box.boundary, degree).size();
    // Start at the size of the lowest eigenvalue of the slowest family.
    const Real side = *std::max_element(box.lengths.begin(), box.lengths.end());
    Real cutoff = std::numeric_limits<Real>::max();
    for (const ScalarFamily& f : families)
        for (std::size_t l = 0; l < heights.size(); ++l) cutoff = std::min(cutoff, f.p[l] / f.r[l] * std::pow(pi / side, 2));
    for (;; cutoff *= 2) {
        std::vector<Real> out(zeros, 0);
        for (const ScalarFamily& f : families) add_family(f, heights, f.s.empty() ? std::vector<Real>{} : lengths, cutoff, out);
        if (out.size() < c) continue;
        std::sort(out.begin(), out.end());
        out.resize(c);
        return out;
    }
}

namespace {

// f of a symmetric matrix: V f(mu) V^T.
template <class F>
std::vector<Real> matrix_function(int m, const std::vector<Real>& a, const F& f)
{
    const auto [mu, v] = symmetric_eigen(m, a);
    const auto um = static_cast<std::size_t>(m);
    std::vector<Real> out(um * um, 0);
    for (std::size_t e = 0; e < um; ++e)
        for (std::size_t i = 0; i < um; ++i)
            for (std::size_t j = 0; j < um; ++j) out[i * um + j] += f(mu[e]) * v[e][i] * v[e][j];
    return out;
}

// The product of an (l x m) and an (m x r) matrix, row-major.
std::vector<Real> product(std::size_t l, std::size_t m, std::size_t r, const std::vector<Real>& a, const std::vector<Real>& b)
{
    std::vector<Real> c(l * r, 0);
    for (std::size_t i = 0; i < l; ++i)
        for (std::size_t e = 0; e < m; ++e)
            for (std::size_t j = 0; j < r; ++j) c[i * r + j] += a[i * m + e] * b[e * r + j];
    return c;
}

} // namespace

std::vector<Real> plane_wave_spectrum(const BoxDomain& box, int degree, int count,
                                      const std::function<std::vector<Real>(int j)>& weight)
{
    if (count <= 0) return {};
    const int n = box.dim, k = degree;
    if (!std::all_of(box.boundary.begin(), box.boundary.end(), [](const AxisBoundary& b) { return b.periodic(); }))
        throw Error("plane_wave_spectrum: needs a periodic box");
    const auto size = [n](int j) { return static_cast<std::size_t>(binomial(n, j)); };
    const std::size_t m = size(k);
    const auto extremes = [&](int j, const std::vector<Real>& w) {
        const auto mu = symmetric_eigen(static_cast<int>(size(j)), w).first;
        return std::pair{mu.front(), mu.back()};
    };
    const std::vector<Real> mass = weight(k);
    const auto root = matrix_function(static_cast<int>(m), mass, [](Real x) { return std::sqrt(x); });
    const auto inverse_root = matrix_function(static_cast<int>(m), mass, [](Real x) { return 1 / std::sqrt(x); });
    const auto [mass_least, mass_most] = extremes(k, mass);
    // lambda >= slowest |q|^2.
    Real slowest = std::numeric_limits<Real>::max();
    std::vector<Real> upper, lower_inverse;
    if (k < n) {
        upper = weight(k + 1);
        slowest = std::min(slowest, extremes(k + 1, upper).first / mass_most);
    }
    if (k > 0) {
        const auto lower = weight(k - 1);
        slowest = std::min(slowest, mass_least / extremes(k - 1, lower).second);
        lower_inverse = matrix_function(static_cast<int>(size(k - 1)), lower, [](Real x) { return 1 / x; });
    }
    // q ^ on j-forms: a (j+1)-form matrix; its transpose on (j+1)-forms.
    const auto wedge = [&](int j, const std::array<Real, 3>& q, bool transpose) {
        const std::size_t rows = size(j + 1), cols = size(j);
        std::vector<Real> d(rows * cols, 0);
        const auto masks = basis_masks(n, j);
        for (std::size_t c = 0; c < cols; ++c)
            for (int b = 0; b < n; ++b)
                if (const int s = wedge_sign(b, masks[c])) {
                    const auto r = static_cast<std::size_t>(component_index(n, masks[c] | (1u << b)));
                    d[transpose ? c * rows + r : r * cols + c] = s * q[static_cast<std::size_t>(b)];
                }
        return d;
    };
    // The symbol M^{-1/2} (D^T W D + M D' W'^{-1} D'^T M) M^{-1/2}.
    const auto symbol = [&](const std::array<Real, 3>& q) {
        std::vector<Real> a(m * m, 0);
        const auto add = [&](std::size_t inner, const std::vector<Real>& left, const std::vector<Real>& middle) {
            // left W left^T, with left of size m x inner
            const auto lw = product(m, inner, inner, left, middle);
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t j = 0; j < m; ++j)
                    for (std::size_t e = 0; e < inner; ++e) a[i * m + j] += lw[i * inner + e] * left[j * inner + e];
        };
        if (k < n) add(size(k + 1), product(m, m, size(k + 1), inverse_root, wedge(k, q, true)), upper);
        if (k > 0) add(size(k - 1), product(m, m, size(k - 1), root, wedge(k - 1, q, false)), lower_inverse);
        return symmetric_eigen(static_cast<int>(m), a).first;
    };
    const auto c = static_cast<std::size_t>(count);
    const Real side = *std::max_element(box.lengths.begin(), box.lengths.end());
    for (Real cutoff = slowest * std::pow(2 * pi / side, 2);; cutoff *= 2) {
        std::vector<Real> out;
        const Real qmax = std::sqrt(cutoff / slowest);
        std::array<int, 3> last{};
        for (std::size_t a = 0; a < static_cast<std::size_t>(n); ++a)
            last[a] = static_cast<int>(qmax * box.lengths[a] / (2 * pi) * (1 + 1e-12));
        for (int i0 = -last[0]; i0 <= last[0]; ++i0)
            for (int i1 = -last[1]; i1 <= last[1]; ++i1)
                for (int i2 = -last[2]; i2 <= last[2]; ++i2) {
                    std::array<Real, 3> q{Real(i0), Real(i1), Real(i2)};
                    for (std::size_t a = 0; a < 3; ++a) q[a] = a < static_cast<std::size_t>(n) ? q[a] * 2 * pi / box.lengths[a] : 0;
                    if (i0 == 0 && i1 == 0 && i2 == 0) {
                        out.insert(out.end(), m, 0);
                        continue;
                    }
                    for (const Real v : symbol(q))
                        if (v <= cutoff) out.push_back(v);
                }
        if (out.size() < c) continue;
        std::sort(out.begin(), out.end());
        out.resize(c);
        return out;
    }
}

} // namespace gemina
