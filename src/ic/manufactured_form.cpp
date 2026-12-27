#include "gemina/ic/manufactured_form.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <numeric>
#include <iterator>
#include <numbers>
#include <stdexcept>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

constexpr Real pi = std::numbers::pi_v<Real>;

bool same(Real a, Real b) { return std::abs(a - b) <= 1e-10 * std::max<Real>(1, std::max(std::abs(a), std::abs(b))); }

} // namespace

// ---------------------------------------------------------------- basis

int binomial(int n, int k) noexcept
{
    if (k < 0 || k > n) return 0;
    int r = 1;
    for (int i = 1; i <= k; ++i) r = r * (n - k + i) / i;
    return r;
}

int degree_of(unsigned mask) noexcept { return std::popcount(mask); }

std::vector<unsigned> basis_masks(int n, int k)
{
    // Lexicographic order of the sorted axis tuples.
    std::vector<std::vector<int>> tuples;
    for (unsigned m = 0; m < (1u << n); ++m) {
        if (degree_of(m) != k) continue;
        std::vector<int> t;
        for (int a = 0; a < n; ++a)
            if (has_axis(m, a)) t.push_back(a);
        tuples.push_back(t);
    }
    std::sort(tuples.begin(), tuples.end());
    std::vector<unsigned> masks;
    for (const auto& t : tuples) {
        unsigned m = 0;
        for (int a : t) m |= 1u << a;
        masks.push_back(m);
    }
    return masks;
}

int component_index(int n, unsigned mask)
{
    const auto masks = basis_masks(n, degree_of(mask));
    const auto it = std::find(masks.begin(), masks.end(), mask);
    if (it == masks.end()) throw Error("component_index: axis mask out of range");
    return static_cast<int>(it - masks.begin());
}

int wedge_sign(int b, unsigned mask) noexcept
{
    if (has_axis(mask, b)) return 0;
    const int below = std::popcount(mask & ((1u << b) - 1u));
    return below % 2 ? -1 : 1;
}

int star_sign(int n, unsigned mask) noexcept
{
    // The sign of the permutation (A, A^c) of (0, ..., n-1): pairs a in A, c in A^c with c < a.
    int inversions = 0;
    for (int a = 0; a < n; ++a) {
        if (!has_axis(mask, a)) continue;
        for (int c = 0; c < a; ++c)
            if (!has_axis(mask, c)) ++inversions;
    }
    return inversions % 2 ? -1 : 1;
}

// ---------------------------------------------------------------- boxes

BoundaryType hodge_dual(BoundaryType t) noexcept
{
    if (t == BoundaryType::Essential) return BoundaryType::Natural;
    if (t == BoundaryType::Natural) return BoundaryType::Essential;
    return t;
}

std::vector<AxisBoundary> hodge_dual(const std::vector<AxisBoundary>& b)
{
    std::vector<AxisBoundary> r;
    for (const auto& a : b) r.push_back({hodge_dual(a.low), hodge_dual(a.high)});
    return r;
}

std::vector<AxisBoundary> axis_boundaries(const DecContext& ctx)
{
    std::vector<AxisBoundary> b;
    for (int a = 0; a < ctx.dim(); ++a) {
        if (ctx.periodic()[static_cast<std::size_t>(a)]) {
            b.push_back({});
            continue;
        }
        b.push_back({ctx.boundary(a, 0), ctx.boundary(a, 1)});
    }
    return b;
}

BoxDomain BoxDomain::of(const DecContext& ctx)
{
    BoxDomain box;
    box.dim = ctx.dim();
    box.lengths = ctx.lengths();
    box.origin = ctx.origin();
    box.boundary = axis_boundaries(ctx);
    if (const MeshGeometry& g = ctx.geometry(); g.type == MeshGeometry::Type::Annulus)
        for (std::size_t a = 0; a < 2; ++a) box.origin[a] = g.center[a] - g.radii[1], box.lengths[a] = 2 * g.radii[1];
    return box;
}

// ---------------------------------------------------------------- terms

Real TrigTerm::operator()(int n, const Real* x) const noexcept
{
    Real v = amplitude;
    for (int j = 0; j < n; ++j) v *= std::sin(omega[static_cast<std::size_t>(j)] * x[j] + phase[static_cast<std::size_t>(j)]);
    return v;
}

TrigTerm TrigTerm::derivative(int b) const noexcept
{
    TrigTerm t = *this;
    t.amplitude *= omega[static_cast<std::size_t>(b)];
    t.phase[static_cast<std::size_t>(b)] += pi / 2; // d/dx sin(w x + p) = w sin(w x + p + pi/2)
    return t;
}

// ---------------------------------------------------------------- manufactured forms

ManufacturedForm::ManufacturedForm(int n, int k, std::vector<Real> origin)
    : n_(n), k_(k), origin_(std::move(origin)), comps_(static_cast<std::size_t>(std::max(1, binomial(n, k))))
{
    if (origin_.empty()) origin_.assign(static_cast<std::size_t>(n), 0);
}

bool ManufacturedForm::empty() const noexcept
{
    for (const auto& c : comps_)
        if (!c.empty()) return false;
    return true;
}

namespace {

// The shape of a factor at one face: it vanishes there (sine-type), its derivative vanishes there
// (cosine-type), or nothing is imposed.
enum class Shape { Zero, Flat, Free };

// Frequency and phase of sin(omega x + phase) on [0, L] with the given shapes at x = 0 and x = L; m >= 1
// picks the mode.
void factor(Shape lo, Shape hi, int m, Real L, int variant, int j, Real& omega, Real& phase)
{
    const Real generic = (m + 0.35 + 0.1 * variant) * pi / L;
    const Real p0 = 0.4 + 0.3 * j + 0.2 * variant;
    if (lo != Shape::Free && hi != Shape::Free) {
        omega = (lo == hi ? m : m - 0.5) * pi / L;
        phase = lo == Shape::Zero ? 0 : pi / 2;
    } else if (lo != Shape::Free) {
        omega = generic;
        phase = lo == Shape::Zero ? 0 : pi / 2;
    } else if (hi != Shape::Free) {
        // sin(-omega x + omega L [+ pi/2]): the same shape at x = L.
        omega = -generic;
        phase = generic * L + (hi == Shape::Zero ? 0 : pi / 2);
    } else {
        omega = generic;
        phase = p0;
    }
}

} // namespace

ManufacturedForm ManufacturedForm::separable(const BoxDomain& box, int degree, const std::vector<BoundaryType>& free,
                                             int modes, int variant)
{
    const int n = box.dim;
    ManufacturedForm u(n, degree, box.origin);
    const auto masks = basis_masks(n, degree);
    for (std::size_t i = 0; i < masks.size(); ++i) {
        for (int mode = 0; mode < modes; ++mode) {
            TrigTerm t;
            t.amplitude = (mode == 0 ? 1.0 : 0.5) * (variant == 0 ? 1.0 : 0.7);
            for (int j = 0; j < n; ++j) {
                const auto ju = static_cast<std::size_t>(j);
                const Real L = box.lengths[ju];
                const int m = 1 + static_cast<int>((i + ju) % 2) + mode;
                const AxisBoundary& bc = box.boundary[ju];
                if (bc.periodic()) {
                    // One full period per mode.
                    t.omega[ju] = 2 * pi * (1 + mode) / L;
                    t.phase[ju] = 0.3 + 0.7 * static_cast<Real>(i) + 1.1 * j + 0.4 * mode + 0.5 * variant;
                    continue;
                }
                // Essential: the factor vanishes at the face; natural: its derivative vanishes. A face that is
                // essential for u is natural for the coefficient of dx^A when the axis is in A, and the other way.
                auto shape = [&](BoundaryType kind) {
                    if (std::find(free.begin(), free.end(), kind) != free.end()) return Shape::Free;
                    if (has_axis(masks[i], j)) kind = hodge_dual(kind);
                    return kind == BoundaryType::Essential ? Shape::Zero : Shape::Flat;
                };
                factor(shape(bc.low), shape(bc.high), m, L, variant, j, t.omega[ju], t.phase[ju]);
            }
            u.add(static_cast<int>(i), t);
        }
    }
    return u;
}

ManufacturedForm ManufacturedForm::for_box(const BoxDomain& box, int degree, int modes)
{
    return separable(box, degree, {}, modes, 0);
}

ManufacturedForm ManufacturedForm::exact_solution(const BoxDomain& box, int degree, bool inhomogeneous)
{
    const int n = box.dim;
    const int k = degree;
    ManufacturedForm u = for_box(box, k);
    if (!inhomogeneous) return u;
    bool essential = false, natural = false;
    for (const auto& b : box.boundary)
        for (BoundaryType kind : {b.low, b.high}) {
            essential = essential || kind == BoundaryType::Essential;
            natural = natural || kind == BoundaryType::Natural;
        }
    if (essential && k < n) u = u.combine(1, separable(box, k + 1, {BoundaryType::Essential}, 1, 1).codifferential(), 1);
    if (essential && k >= 1) u = u.combine(1, separable(box, k - 1, {}, 1, 4).d(), 1);
    if (natural && k >= 1) u = u.combine(1, separable(box, k - 1, {BoundaryType::Natural}, 1, 2).d(), 1);
    if (natural && k < n) u = u.combine(1, separable(box, k + 1, {}, 1, 3).codifferential(), 1);
    return u;
}

ManufacturedForm ManufacturedForm::exact_solution(const DecContext& ctx, int degree, bool inhomogeneous)
{
    const BoxDomain box = BoxDomain::of(ctx);
    if (ctx.keeps_box()) return exact_solution(box, degree, inhomogeneous);
    if (!inhomogeneous && !std::all_of(box.boundary.begin(), box.boundary.end(), [](const auto& b) { return b.periodic(); }))
        throw Error("no exact solution with zero boundary data is known on a " + ctx.geometry().name + " mesh with walls");
    if (ctx.geometry().type != MeshGeometry::Type::Sheared) return exact_solution(box, degree, true);
    // sin(q . x + p) = sin(q0 x + p) cos(q1 y) + cos(q0 x + p) sin(q1 y), with q . (s Lx, Ly) a multiple of 2 pi.
    const int n = box.dim;
    ManufacturedForm u(n, degree, box.origin);
    const auto masks = basis_masks(n, degree);
    for (std::size_t i = 0; i < masks.size(); ++i)
        for (int mode = 0; mode < 2; ++mode) {
            const Real phase = 0.3 + 0.7 * static_cast<Real>(i) + 0.4 * mode;
            TrigTerm t;
            t.amplitude = mode == 0 ? 1.0 : 0.5;
            t.omega[0] = 2 * pi * (1 - mode) / box.lengths[0];
            t.omega[1] = 2 * pi * (1 - (1 - mode) * ctx.geometry().shear) / box.lengths[1];
            if (n == 3) {
                t.omega[2] = (box.boundary[2].periodic() ? 2 : 1.35) * pi / box.lengths[2];
                t.phase[2] = 1.1 + phase;
            }
            for (const Real quarter : {pi / 2, 0.0}) {
                t.phase[0] = phase + pi / 2 - quarter;
                t.phase[1] = quarter;
                u.add(static_cast<int>(i), t);
            }
        }
    return u;
}

ManufacturedForm ManufacturedForm::d() const
{
    ManufacturedForm r(n_, std::min(k_ + 1, n_), origin_);
    if (k_ >= n_) return ManufacturedForm(n_, n_, origin_).combine(0, ManufacturedForm(n_, n_, origin_), 0);
    const auto masks = basis_masks(n_, k_);
    for (std::size_t i = 0; i < masks.size(); ++i)
        for (int b = 0; b < n_; ++b) {
            const int s = wedge_sign(b, masks[i]);
            if (!s) continue;
            const int out = component_index(n_, masks[i] | (1u << b));
            for (const auto& t : comps_[i]) {
                TrigTerm dt = t.derivative(b);
                dt.amplitude *= s;
                r.comps_[static_cast<std::size_t>(out)].push_back(dt);
            }
        }
    return r;
}

ManufacturedForm ManufacturedForm::codifferential() const
{
    if (k_ == 0) return ManufacturedForm(n_, 0, origin_); // delta of a 0-form is zero
    ManufacturedForm r(n_, k_ - 1, origin_);
    const auto masks = basis_masks(n_, k_);
    for (std::size_t i = 0; i < masks.size(); ++i)
        for (int b = 0; b < n_; ++b) {
            if (!has_axis(masks[i], b)) continue;
            // i_{e_b} dx^A = (-1)^{position of b in A} dx^{A \ b}.
            const unsigned rest = masks[i] & ~(1u << b);
            const int s = wedge_sign(b, rest);
            const int out = component_index(n_, rest);
            for (const auto& t : comps_[i]) {
                TrigTerm dt = t.derivative(b);
                dt.amplitude *= -s;
                r.comps_[static_cast<std::size_t>(out)].push_back(dt);
            }
        }
    return r;
}

ManufacturedForm ManufacturedForm::star() const
{
    ManufacturedForm r(n_, n_ - k_, origin_);
    const unsigned all = (1u << n_) - 1u;
    const auto masks = basis_masks(n_, k_);
    for (std::size_t i = 0; i < masks.size(); ++i) {
        const int s = star_sign(n_, masks[i]);
        const int out = component_index(n_, all & ~masks[i]);
        for (auto t : comps_[i]) {
            t.amplitude *= s;
            r.comps_[static_cast<std::size_t>(out)].push_back(t);
        }
    }
    return r;
}

ManufacturedForm ManufacturedForm::laplacian() const
{
    ManufacturedForm r(n_, k_, origin_);
    if (k_ > 0) r = r.combine(1, codifferential().d(), 1);
    if (k_ < n_) r = r.combine(1, d().codifferential(), 1);
    return r;
}

ManufacturedForm ManufacturedForm::combine(Real a, const ManufacturedForm& w, Real b) const
{
    if (w.k_ != k_ || w.n_ != n_) throw Error("ManufacturedForm::combine: forms of different degrees");
    ManufacturedForm r(n_, k_, origin_);
    for (std::size_t i = 0; i < comps_.size(); ++i) {
        for (auto t : comps_[i]) {
            t.amplitude *= a;
            r.comps_[i].push_back(t);
        }
        for (auto t : w.comps_.at(i)) {
            t.amplitude *= b;
            r.comps_[i].push_back(t);
        }
    }
    return r;
}

void ManufacturedForm::evaluate(const Real* x, Scalar* out) const
{
    std::array<Real, 3> y{};
    for (int j = 0; j < n_; ++j) y[static_cast<std::size_t>(j)] = x[j] - origin_[static_cast<std::size_t>(j)];
    for (std::size_t i = 0; i < comps_.size(); ++i) {
        Real v = 0;
        for (const auto& t : comps_[i]) v += t(n_, y.data());
        out[i] = v;
    }
}

declib::FormFunction ManufacturedForm::function() const
{
    return [f = *this](std::span<const Real> x, std::span<Scalar> v) { f.evaluate(x.data(), v.data()); };
}

declib::FieldKind form_field_kind(int n, int j) noexcept
{
    return n == 2 && j == 1 ? declib::FieldKind::OneForm : declib::FieldKind::Components;
}

declib::FieldKind ManufacturedForm::field_kind() const noexcept { return form_field_kind(n_, k_); }

// ---------------------------------------------------------------- harmonic forms and spectra

std::vector<unsigned> harmonic_masks(const std::vector<AxisBoundary>& boundary, int k)
{
    const int n = static_cast<int>(boundary.size());
    unsigned must = 0, never = 0;
    for (int a = 0; a < n; ++a) {
        const AxisBoundary& b = boundary[static_cast<std::size_t>(a)];
        if (b.periodic()) continue;
        if (b.low != b.high) return {}; // a mixed axis has no cohomology
        (b.low == BoundaryType::Essential ? must : never) |= 1u << a;
    }
    std::vector<unsigned> out;
    for (unsigned A : basis_masks(n, k))
        if ((A & must) == must && (A & never) == 0) out.push_back(A);
    return out;
}

namespace {

// One 1D eigenfunction sin(omega x + phase).
struct Mode1D {
    Real omega = 0;
    Real phase = 0;
};

// The 1D eigenfunctions with omega <= omega_max, for a factor that vanishes (zero_lo, zero_hi) or is flat at
// each end, or is periodic.
std::vector<Mode1D> modes_1d(bool periodic, bool zero_lo, bool zero_hi, Real L, Real omega_max)
{
    std::vector<Mode1D> out;
    if (periodic) {
        out.push_back({0, pi / 2});
        for (int m = 1; 2 * m * pi / L <= omega_max * (1 + 1e-12); ++m) {
            out.push_back({2 * m * pi / L, pi / 2}); // cos
            out.push_back({2 * m * pi / L, 0});      // sin
        }
        return out;
    }
    const Real shift = zero_lo == zero_hi ? 0 : 0.5;
    const int first = (zero_lo && zero_hi) ? 1 : 0;
    for (int m = first; (m + shift) * pi / L <= omega_max * (1 + 1e-12); ++m)
        out.push_back({(m + shift) * pi / L, zero_lo ? 0 : pi / 2});
    return out;
}

// Every mode with eigenvalue <= cutoff.
std::vector<ExactMode> modes_below(const BoxDomain& box, int k, Real cutoff)
{
    const int n = box.dim;
    const Real omega_max = std::sqrt(cutoff);
    std::vector<ExactMode> out;
    for (unsigned A : basis_masks(n, k)) {
        std::vector<std::vector<Mode1D>> axis(static_cast<std::size_t>(n));
        bool none = false;
        for (int a = 0; a < n; ++a) {
            const auto au = static_cast<std::size_t>(a);
            const AxisBoundary& b = box.boundary[au];
            auto zero = [&](BoundaryType kind) { return (kind == BoundaryType::Essential) != has_axis(A, a); };
            axis[au] = modes_1d(b.periodic(), zero(b.low), zero(b.high), box.lengths[au], omega_max);
            none = none || axis[au].empty();
        }
        if (none) continue;
        std::vector<std::size_t> idx(static_cast<std::size_t>(n), 0);
        while (true) {
            TrigTerm t;
            Real lambda = 0;
            for (std::size_t a = 0; a < static_cast<std::size_t>(n); ++a) {
                t.omega[a] = axis[a][idx[a]].omega;
                t.phase[a] = axis[a][idx[a]].phase;
                lambda += t.omega[a] * t.omega[a];
            }
            if (lambda <= cutoff * (1 + 1e-12)) {
                ExactMode m;
                m.lambda = lambda;
                m.form = ManufacturedForm(n, k, box.origin);
                m.form.add(component_index(n, A), t);
                out.push_back(std::move(m));
            }
            std::size_t a = 0;
            while (a < static_cast<std::size_t>(n) && ++idx[a] == axis[a].size()) idx[a++] = 0;
            if (a == static_cast<std::size_t>(n)) break;
        }
    }
    std::stable_sort(out.begin(), out.end(), [](const ExactMode& x, const ExactMode& y) { return x.lambda < y.lambda; });
    return out;
}

} // namespace

std::vector<Real> box_frequencies(const AxisBoundary& b, Real L, Real omega_max)
{
    std::vector<Real> out;
    for (const Mode1D& m : modes_1d(b.periodic(), b.low == BoundaryType::Essential, b.high == BoundaryType::Essential, L, omega_max))
        out.push_back(m.omega);
    return out;
}

std::vector<ExactMode> exact_modes(const BoxDomain& box, int degree, int count)
{
    if (count <= 0) return {};
    Real lmax = 0;
    for (Real L : box.lengths) lmax = std::max(lmax, L);
    Real cutoff = 4 * (pi / lmax) * (pi / lmax);
    std::vector<ExactMode> all;
    const auto c = static_cast<std::size_t>(count);
    while (true) {
        all = modes_below(box, degree, cutoff);
        // Enough modes, and the eigenspace of mode count-1 is complete below the cutoff.
        if (all.size() > c && !same(all[c - 1].lambda, all.back().lambda)) break;
        cutoff *= 2;
    }
    std::size_t end = c;
    while (end < all.size() && same(all[end].lambda, all[c - 1].lambda)) ++end;
    all.resize(end);
    return all;
}

namespace {

// The eigenvalues <= cutoff of -(r R')'/r + nu^2/r^2 R on r0 < r < r1, with R (zero) or R' vanishing at the ends.
std::vector<Real> radial_eigenvalues(Real nu, bool zero_lo, bool zero_hi, Real r0, Real r1, Real cutoff)
{
    // R = rho sin(a), r R' = rho cos(a) in s = ln r: a' = cos^2 a + (lambda r^2 - nu^2) sin^2 a.
    const Real S = std::log(r1 / r0);
    const int steps = 800 + static_cast<int>(400 * S * std::max(nu, r1 * std::sqrt(cutoff)));
    const Real h = S / steps;
    auto end_angle = [&](Real lambda) {
        auto rate = [&](Real s, Real a) {
            const Real r = r0 * std::exp(s), c = std::cos(a), z = std::sin(a);
            return c * c + (lambda * r * r - nu * nu) * z * z;
        };
        Real a = zero_lo ? 0 : pi / 2;
        for (int i = 0; i < steps; ++i) {
            const Real s = i * h;
            const Real k1 = rate(s, a), k2 = rate(s + h / 2, a + h / 2 * k1), k3 = rate(s + h / 2, a + h / 2 * k2),
                       k4 = rate(s + h, a + h * k3);
            a += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
        }
        return a;
    };
    std::vector<Real> out;
    const Real top = end_angle(cutoff);
    for (int j = zero_hi ? 1 : 0;; ++j) {
        const Real target = (zero_hi ? 0 : pi / 2) + j * pi;
        if (target > top) break;
        if (j == 0 && !zero_lo && nu == 0) { // the constant
            out.push_back(0);
            continue;
        }
        Real lo = 0, hi = cutoff;
        while (hi - lo > 1e-14 * hi) {
            const Real mid = (lo + hi) / 2;
            if (mid <= lo || mid >= hi) break;
            (end_angle(mid) < target ? lo : hi) = mid;
        }
        out.push_back((lo + hi) / 2);
    }
    return out;
}

// The eigenvalues <= cutoff of functions on the annulus or sector of g, for the conditions of a function.
std::vector<Real> annulus_functions(const MeshGeometry& g, const AxisBoundary& radial, const AxisBoundary& angular, Real cutoff)
{
    auto zero = [](BoundaryType b) { return b == BoundaryType::Essential; };
    const Real angle = std::abs(g.angles[1] - g.angles[0]);
    std::vector<Real> out;
    for (const Mode1D& m : modes_1d(angular.periodic(), zero(angular.low), zero(angular.high), angle, g.radii[1] * std::sqrt(cutoff)))
        for (Real l : radial_eigenvalues(m.omega, zero(radial.low), zero(radial.high), g.radii[0], g.radii[1], cutoff)) out.push_back(l);
    return out;
}

// |q|^2 <= cutoff for the wave vectors q of the lattice (Lx, 0), (s Lx, Ly).
std::vector<Real> sheared_functions(Real shear, Real Lx, Real Ly, Real cutoff)
{
    std::vector<Real> out;
    const Real q = std::sqrt(cutoff);
    const int M = static_cast<int>(q * Lx / (2 * pi)) + 1;
    for (int m = -M; m <= M; ++m) {
        const int N = static_cast<int>(q * Ly / (2 * pi) + std::abs(shear * m)) + 1;
        for (int j = -N; j <= N; ++j) {
            const Real a = 2 * pi * m / Lx, b = 2 * pi * (j - shear * m) / Ly;
            if (a * a + b * b <= cutoff) out.push_back(a * a + b * b);
        }
    }
    return out;
}

} // namespace

std::vector<Real> exact_spectrum(const DecContext& ctx, int degree, int count)
{
    if (count <= 0) return {};
    const auto c = static_cast<std::size_t>(count);
    const BoxDomain box = BoxDomain::of(ctx);
    if (ctx.keeps_box()) {
        std::vector<Real> out;
        for (const auto& m : exact_modes(box, degree, count)) out.push_back(m.lambda);
        out.resize(c);
        return out;
    }
    const MeshGeometry& g = ctx.geometry();
    const bool annulus = g.type == MeshGeometry::Type::Annulus;
    if (!annulus && g.type != MeshGeometry::Type::Sheared) return {};
    const std::vector<AxisBoundary> plane{box.boundary[0], box.boundary[1]};
    const std::vector<AxisBoundary> dual = hodge_dual(plane);

    // The spectra of 0-, 1- and 2-forms of the plane.
    auto plane_spectra = [&](Real cutoff) {
        std::array<std::vector<Real>, 3> s;
        if (annulus) {
            s[0] = annulus_functions(g, plane[0], plane[1], cutoff);
            s[2] = annulus_functions(g, dual[0], dual[1], cutoff);
            s[1].assign(harmonic_masks(plane, 1).size(), 0);
            for (const auto& f : {s[0], s[2]}) std::copy_if(f.begin(), f.end(), std::back_inserter(s[1]), [](Real l) { return l > 0; });
        } else {
            s[0] = s[2] = sheared_functions(g.shear, box.lengths[0], box.lengths[1], cutoff);
            s[1] = s[0];
            s[1].insert(s[1].end(), s[0].begin(), s[0].end());
        }
        return s;
    };
    // The third axis: its forms of degree j vanish on essential (j = 0) or natural (j = 1) faces.
    auto third_axis = [&](int j, Real cutoff) {
        const AxisBoundary& b = box.boundary[2];
        const BoundaryType zero = j == 0 ? BoundaryType::Essential : BoundaryType::Natural;
        std::vector<Real> out;
        for (const Mode1D& m : modes_1d(b.periodic(), b.low == zero, b.high == zero, box.lengths[2], std::sqrt(cutoff)))
            out.push_back(m.omega * m.omega);
        return out;
    };

    for (Real cutoff = std::pow(pi / *std::max_element(box.lengths.begin(), box.lengths.end()), 2);; cutoff *= 2) {
        const auto s = plane_spectra(cutoff);
        std::vector<Real> all;
        if (box.dim == 2) {
            all = s[static_cast<std::size_t>(degree)];
        } else {
            for (int j = 0; j <= 1; ++j) {
                if (degree - j < 0 || degree - j > 2) continue;
                for (Real a : s[static_cast<std::size_t>(degree - j)])
                    for (Real b : third_axis(j, cutoff))
                        if (a + b <= cutoff) all.push_back(a + b);
            }
        }
        if (all.size() < c) continue;
        std::sort(all.begin(), all.end());
        all.resize(c);
        return all;
    }
}

std::vector<std::pair<int, int>> eigenspaces(const std::vector<Real>& lambdas)
{
    std::vector<std::pair<int, int>> out;
    int i = 0;
    const int n = static_cast<int>(lambdas.size());
    while (i < n) {
        int j = i + 1;
        while (j < n && same(lambdas[static_cast<std::size_t>(j)], lambdas[static_cast<std::size_t>(i)])) ++j;
        out.emplace_back(i, j);
        i = j;
    }
    return out;
}

std::vector<int> pair_eigenvalues(const std::vector<Real>& values, const std::vector<Real>& exact, Real target)
{
    // An eigenvalue equal to the target (0 of a harmonic form) counts as above it, whatever its round-off.
    Real scale = std::abs(target);
    for (const Real v : values) scale = std::max(scale, std::abs(v));
    const Real edge = target - 1e-9 * scale;
    std::vector<int> order(values.size()), out(values.size(), -1);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int i, int j) {
        return values[static_cast<std::size_t>(i)] < values[static_cast<std::size_t>(j)];
    });
    const auto above = std::partition_point(order.begin(), order.end(), [&](int i) { return values[static_cast<std::size_t>(i)] < edge; });
    const int first = static_cast<int>(std::lower_bound(exact.begin(), exact.end(), edge) - exact.begin());
    for (auto it = order.begin(); it != order.end(); ++it) {
        const int j = first + static_cast<int>(it - above);
        if (j >= 0 && j < static_cast<int>(exact.size())) out[static_cast<std::size_t>(*it)] = j;
    }
    return out;
}

} // namespace gemina
