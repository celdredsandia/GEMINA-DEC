#include "gemina/discrete/grid_jacobian.hpp"

#include <cmath>

namespace gemina {

Matrix3 grid_jacobian(const DecContext& ctx, std::span<const Real> x)
{
    using Map = MeshGeometry::Type;
    Matrix3 F{};
    if (!ctx.mapped() || ctx.geometry().type == Map::Rough || ctx.geometry().type == Map::PerturbedLine) {
        for (int a = 0; a < 3; ++a) F[a][a] = 1;
        return F;
    }
    std::array<Real, 3> xi{}, low{}, high{};
    ctx.preimage(x, xi);
    for (int b = 0; b < 3; ++b) {
        const Real step = 1e-5 * ctx.lengths()[b];
        std::array<Real, 3> p = xi;
        p[b] = xi[b] - step;
        ctx.image(p, low);
        p[b] = xi[b] + step;
        ctx.image(p, high);
        for (int a = 0; a < 3; ++a) F[a][b] = (high[a] - low[a]) / (2 * step);
    }
    return F;
}

std::array<Real, 3> face_normal(const DecContext& ctx, int axis, int side, std::span<const Real> x)
{
    // The gradient of the coordinate across the face: the product of the tangents along the other two.
    const Matrix3 F = grid_jacobian(ctx, x);
    const int b = (axis + 1) % 3, c = (axis + 2) % 3;
    std::array<Real, 3> n{};
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        n[i] = F[j][b] * F[k][c] - F[k][b] * F[j][c];
    }
    Real along = 0;
    for (int i = 0; i < 3; ++i) along += n[i] * F[i][axis];
    const Real size = std::hypot(n[0], n[1], n[2]) * ((along > 0) == (side == 1) ? 1 : -1);
    for (Real& v : n) v /= size;
    return n;
}

} // namespace gemina
