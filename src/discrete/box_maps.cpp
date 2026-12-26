#include "box_maps.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace gemina::detail {

namespace {

constexpr Real two_pi = 2 * std::numbers::pi_v<Real>;

/// SplitMix64: @p x to a well mixed 64-bit number.
std::uint64_t mix(std::uint64_t x)
{
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

/// A number in [-1, 1) that depends on its arguments only.
Real noise(std::uint64_t seed, std::uint64_t vertex, std::uint64_t component)
{
    const std::uint64_t bits = mix(mix(mix(seed) ^ vertex) ^ component);
    return static_cast<Real>(bits >> 11) * 0x1p-52 - 1;
}

} // namespace

Real stretched(const MeshGeometry& g, const ReferenceBox& box, int axis, Real x)
{
    const auto i = static_cast<std::size_t>(axis);
    const Real s = (x - box.origin[i]) / box.lengths[i];
    return x + box.lengths[i] * g.amplitudes[i] * std::sin(two_pi * s);
}

Real stretched_derivative(const MeshGeometry& g, const ReferenceBox& box, int axis, Real x)
{
    const auto i = static_cast<std::size_t>(axis);
    const Real s = (x - box.origin[i]) / box.lengths[i];
    return 1 + two_pi * g.amplitudes[i] * std::cos(two_pi * s);
}

void box_map(const MeshGeometry& g, const ReferenceBox& box, std::span<const Real> xi, std::span<Real> x)
{
    const std::size_t n = xi.size();
    std::array<Real, 3> s{};
    for (std::size_t a = 0; a < n; ++a) s[a] = (xi[a] - box.origin[a]) / box.lengths[a];
    for (std::size_t a = 0; a < n; ++a) x[a] = xi[a];
    if (g.type == MeshGeometry::Type::Sheared) {
        x[0] += box.lengths[0] * g.shear * s[1];
    } else if (g.shape == MeshGeometry::Shape::Product) {
        Real p = g.amplitude;
        for (std::size_t a = 0; a < n; ++a) p *= std::sin(two_pi * s[a]);
        for (std::size_t a = 0; a < n; ++a) x[a] += box.lengths[a] * p;
    } else {
        for (std::size_t a = 0; a < n; ++a) x[a] += box.lengths[a] * g.amplitude * std::sin(two_pi * s[(a + 1) % n]);
    }
}

void box_jacobian(const MeshGeometry& g, const ReferenceBox& box, std::span<const Real> xi, std::span<Real> J)
{
    const std::size_t n = xi.size();
    std::array<Real, 3> s{};
    for (std::size_t a = 0; a < n; ++a) s[a] = (xi[a] - box.origin[a]) / box.lengths[a];
    // The derivatives in the coordinates s of the unit box, then the lengths.
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = 0; b < n; ++b) J[a * n + b] = a == b ? 1 : 0;
    if (g.type == MeshGeometry::Type::Sheared) {
        J[1] = g.shear;
    } else if (g.shape == MeshGeometry::Shape::Product) {
        for (std::size_t b = 0; b < n; ++b) {
            Real d = g.amplitude * two_pi;
            for (std::size_t c = 0; c < n; ++c) d *= c == b ? std::cos(two_pi * s[c]) : std::sin(two_pi * s[c]);
            for (std::size_t a = 0; a < n; ++a) J[a * n + b] += d;
        }
    } else {
        for (std::size_t a = 0; a < n; ++a)
            J[a * n + (a + 1) % n] += g.amplitude * two_pi * std::cos(two_pi * s[(a + 1) % n]);
    }
    for (std::size_t a = 0; a < n; ++a)
        for (std::size_t b = 0; b < n; ++b) J[a * n + b] *= box.lengths[a] / box.lengths[b];
}

std::vector<Real> rough_vertices(const MeshGeometry& g, const ReferenceBox& box)
{
    const int n = static_cast<int>(box.cells.size());
    std::array<declib::stag::AxisGrid, 3> axes{};
    std::array<int, 3> N{0, 0, 0};
    for (int a = 0; a < n; ++a) {
        axes[a] = box.axis(a);
        N[a] = axes[a].N;
    }
    std::vector<Real> x;
    x.reserve(static_cast<std::size_t>(n) * (N[0] + 1) * (N[1] + 1) * (N[2] + 1));
    std::array<int, 3> i{};
    for (i[2] = 0; i[2] <= N[2]; ++i[2])
        for (i[1] = 0; i[1] <= N[1]; ++i[1])
            for (i[0] = 0; i[0] <= N[0]; ++i[0]) {
                // The last plane of a periodic axis is the first one shifted.
                std::uint64_t vertex = 0;
                for (int a = n; a-- > 0;) {
                    const int j = box.periodic[static_cast<std::size_t>(a)] && i[a] == N[a] ? 0 : i[a];
                    vertex = vertex * static_cast<std::uint64_t>(N[a] + 1) + static_cast<std::uint64_t>(j);
                }
                for (int a = 0; a < n; ++a) {
                    const auto& ax = axes[a];
                    const bool wall = !box.periodic[static_cast<std::size_t>(a)] && (i[a] == 0 || i[a] == N[a]);
                    Real shift = 0;
                    if (!wall) {
                        const Real h = std::min(ax.vertex(i[a]) - ax.vertex(i[a] - 1), ax.vertex(i[a] + 1) - ax.vertex(i[a]));
                        shift = g.amplitude * h * noise(g.seed, vertex, static_cast<std::uint64_t>(a));
                    }
                    x.push_back(ax.vertex(i[a]) + shift);
                }
            }
    return x;
}

} // namespace gemina::detail
