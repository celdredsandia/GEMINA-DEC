#include "gemina/discrete/wall_velocity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>

#include <petscdmstag.h>
#include <petscvec.h>

#include "gemina/core/errors.hpp"

#define GEMINA_PETSC(call) PetscCallAbort(PETSC_COMM_WORLD, (call))

namespace gemina {

namespace {

using Index = std::array<PetscInt, 3>;

/// The entries of a local vector of a DMStag by element and slot.
class LocalArray {
public:
    LocalArray(DM dm, int dim, Vec v, bool write) : dm_(dm), dim_(dim), v_(v), write_(write)
    {
        GEMINA_PETSC(write_ ? DMStagVecGetArray(dm_, v_, &array_) : DMStagVecGetArrayRead(dm_, v_, &array_));
    }
    ~LocalArray() { GEMINA_PETSC(write_ ? DMStagVecRestoreArray(dm_, v_, &array_) : DMStagVecRestoreArrayRead(dm_, v_, &array_)); }
    LocalArray(const LocalArray&) = delete;
    LocalArray& operator=(const LocalArray&) = delete;

    PetscScalar& operator()(const Index& i, PetscInt slot) const
    {
        if (dim_ == 1) return static_cast<PetscScalar**>(array_)[i[0]][slot];
        if (dim_ == 2) return static_cast<PetscScalar***>(array_)[i[1]][i[0]][slot];
        return static_cast<PetscScalar****>(array_)[i[2]][i[1]][i[0]][slot];
    }

private:
    DM dm_;
    int dim_;
    Vec v_;
    bool write_;
    void* array_ = nullptr;
};

/// The element location that holds the dual cells across the primal edges along @p a, the dual faces normal to it.
DMStagStencilLocation edge_location(int dim, int a)
{
    if (dim == 1) return DMSTAG_ELEMENT;
    if (dim == 2) return a == 0 ? DMSTAG_DOWN : DMSTAG_LEFT;
    return a == 0 ? DMSTAG_BACK_DOWN : a == 1 ? DMSTAG_BACK_LEFT : DMSTAG_DOWN_LEFT;
}

template <int Dim>
bool read_axes(const declib::Geometry& geometry, std::array<declib::stag::AxisGrid, 3>& grid)
{
    const auto* box = dynamic_cast<const declib::stag::RectilinearGeometry<Dim>*>(&geometry);
    for (int a = 0; box && a < Dim; ++a) grid[a] = box->axis(a);
    return box != nullptr;
}

/// The positions of the points along each axis of a rectilinear geometry.
std::array<declib::stag::AxisGrid, 3> axis_grids(const declib::Geometry& geometry, int dim)
{
    std::array<declib::stag::AxisGrid, 3> grid;
    if (!(dim == 1 ? read_axes<1>(geometry, grid) : dim == 2 ? read_axes<2>(geometry, grid) : read_axes<3>(geometry, grid)))
        throw Error("close_slip_walls: the mesh has no rectilinear reference grid");
    return grid;
}

/// det(J) and the row @p a of its cofactors, so that (J^{-1})_{ac} = cofactor[c] / det. @p J is row-major, n x n.
Real cofactors(const Real* J, int n, int a, std::array<Real, 3>& cofactor)
{
    const auto at = [&](int r, int c) { return J[r * n + c]; };
    if (n == 1) cofactor = {1, 0, 0};
    else if (n == 2) cofactor = a == 0 ? std::array<Real, 3>{at(1, 1), -at(0, 1), 0} : std::array<Real, 3>{-at(1, 0), at(0, 0), 0};
    else {
        const int b = (a + 1) % 3, c = (a + 2) % 3; // the cross product of the other two columns
        for (int r = 0; r < 3; ++r) {
            const int s = (r + 1) % 3, q = (r + 2) % 3;
            cofactor[r] = at(s, b) * at(q, c) - at(q, b) * at(s, c);
        }
    }
    Real det = 0;
    for (int r = 0; r < n; ++r) det += at(r, a) * cofactor[r];
    return det;
}

} // namespace

void close_slip_walls(declib::Form& X, const DecContext& ctx, int velocity_order, bool carrier, const declib::LinearOperator* read)
{
    const declib::FormSpace& space = X.space();
    // On the primal complex the normal values lie on the walls.
    if (space.cells().complex != declib::Complex::Dual || !X.has_exterior_values()) return;
    const int n = ctx.dim();
    const bool vector = space.type().bundle.kind() == declib::BundleKind::Tangent;
    const auto* map = dynamic_cast<const declib::MappedGeometry*>(&ctx.manifold().geometry());
    const auto grid = axis_grids(ctx.reference_manifold().geometry(), n);

    const DM dm = space.dm();
    Index first{}, count{1, 1, 1};
    GEMINA_PETSC(DMStagGetGhostCorners(dm, &first[0], &first[1], &first[2], &count[0], &count[1], &count[2]));
    for (int b = n; b < 3; ++b) first[b] = 0, count[b] = 1;
    // The values inside as the scheme reads them; those beyond the walls it takes as they are.
    std::optional<declib::Form> seen;
    if (read) {
        seen.emplace(read->range()->zeros());
        read->apply(X, *seen);
    }
    const LocalArray inside(dm, n, seen ? seen->local_vec() : X.local_vec(), false), outside(dm, n, X.exterior_vec_mut(), true);

    for (int a = 0; a < n; ++a) {
        if (ctx.periodic()[a]) continue;
        const int components = vector ? n : 1;
        std::array<PetscInt, 3> slots{};
        for (int c = 0; c < components; ++c)
            GEMINA_PETSC(DMStagGetLocationSlot(dm, vector ? DMSTAG_ELEMENT : edge_location(n, a), c, &slots[c]));

        // A vector lies at the cell centres. A flux lies on the dual face across a primal edge along a: at a centre
        // along a, and around a vertex along the other axes, where the walls cut the outermost faces into halves
        // (their inner part is in X, the outer one in its exterior values).
        const auto centred = [&](int b) { return vector || b == a; };
        const auto beyond = [&](int b, PetscInt i) {
            return b < n && !ctx.periodic()[b] && (i < 0 || i > grid[b].N - (centred(b) ? 1 : 0));
        };
        const auto cut = [&](int b, PetscInt i) {
            return b < n && !ctx.periodic()[b] && !centred(b) && (i == 0 || i == grid[b].N);
        };
        const auto position = [&](int b, PetscInt i) {
            const declib::stag::AxisGrid& g = grid[b];
            const int j = static_cast<int>(i);
            if (centred(b)) return g.centre(j);
            // The centre of the whole face, where DecLib++ takes the Jacobian of cut ones too.
            return Real(0.5) * (g.centre(j - 1) + g.centre(j));
        };
        // What DecLib++ interpolates along a, up to a factor that is the same along a line, as a sum over the
        // components of factor[c] times the stored values.
        const auto factors = [&](const Index& i, std::array<Real, 9>& J) {
            std::array<Real, 3> factor{1, 0, 0};
            if (vector) factor = {a == 0 ? Real(1) : 0, a == 1 ? Real(1) : 0, a == 2 ? Real(1) : 0};
            if (!map) return factor;
            std::array<Real, 3> xi{};
            for (int b = 0; b < n; ++b) xi[b] = position(b, i[b]);
            declib::stag::grid_jacobian(*map, std::span<const Real>(xi.data(), n), std::span<Real>(J.data(), n * n));
            std::array<Real, 3> cofactor{};
            const Real det = cofactors(J.data(), n, a, cofactor);
            if (!vector) return std::array<Real, 3>{carrier ? Real(1) : 1 / det, 0, 0};
            for (int c = 0; c < n; ++c) factor[c] = carrier ? cofactor[c] : cofactor[c] / det;
            return factor;
        };

        const declib::stag::AxisGrid& axis = grid[a];
        for (int side = 0; side < 2; ++side) {
            // The wall lies between the points -1 and 0, or N - 1 and N.
            const PetscInt wall = side == 0 ? 0 : axis.N;
            const Real x_wall = axis.vertex(static_cast<int>(wall));
            const auto segments = ctx.segments(a, side);
            const auto slip = [&](const Index& i) {
                std::array<Real, 3> s{}, x{}, normal{};
                for (int b = 0; b < n; ++b)
                    s[b] = std::clamp((position(b, i[b]) - ctx.origin()[b]) / ctx.lengths()[b], Real(0), Real(1));
                ctx.face_point(a, side, s, x, normal);
                for (const BoundarySegment* segment : segments)
                    if (segment->contains(std::span<const Real>(x.data(), n))) return segment->type == BoundaryType::SlipWall;
                return true;
            };
            // Order 6 interpolates the product terms with order 4: both have to vanish.
            for (int order = std::min(velocity_order, 4); order <= velocity_order; order += 2) {
                const PetscInt begin = wall - order / 2;
                if (begin < first[a] || begin + order > first[a] + count[a]) continue; // the wall is not on this process
                const int last = side == 0 ? 0 : order - 1; // the outermost point
                std::array<Real, 6> weight{};
                for (int q = 0; q < order; ++q) {
                    const Real xq = axis.centre(static_cast<int>(begin) + q);
                    weight[q] = 1;
                    for (int r = 0; r < order; ++r) {
                        const Real xr = axis.centre(static_cast<int>(begin) + r);
                        if (r != q) weight[q] *= (x_wall - xr) / (xq - xr);
                    }
                }
                const int b0 = a == 0 ? 1 : 0, b1 = a == 2 ? 1 : 2;
                for (PetscInt j1 = first[b1]; j1 < first[b1] + count[b1]; ++j1)
                    for (PetscInt j0 = first[b0]; j0 < first[b0] + count[b0]; ++j0) {
                        Index i{};
                        i[b0] = j0;
                        i[b1] = j1;
                        i[a] = begin + last;
                        if (!slip(i)) continue;
                        const bool out = beyond(b0, j0) || beyond(b1, j1), half = cut(b0, j0) || cut(b1, j1);
                        std::array<Real, 9> J{};
                        Scalar sum = 0;
                        for (int q = 0; q < order; ++q) {
                            i[a] = begin + q;
                            const auto factor = factors(i, J);
                            const bool exterior = out || beyond(a, i[a]);
                            for (int c = 0; c < components; ++c) {
                                Scalar v = exterior ? outside(i, slots[c]) : inside(i, slots[c]);
                                if (!exterior && half) v += outside(i, slots[c]);
                                sum += weight[q] * factor[c] * v;
                            }
                        }
                        // Take the sum away at the outermost point: along the column a of J, which leaves the other
                        // reference components of a vector as they are.
                        i[a] = begin + last;
                        const auto factor = factors(i, J);
                        if (!vector) {
                            outside(i, slots[0]) -= sum / (weight[last] * factor[0]);
                            continue;
                        }
                        Real along = 0;
                        for (int c = 0; c < n; ++c) along += factor[c] * (map ? J[c * n + a] : Real(c == a));
                        for (int c = 0; c < n; ++c)
                            outside(i, slots[c]) -= sum / (weight[last] * along) * (map ? J[c * n + a] : Real(c == a));
                    }
            }
        }
    }
}

} // namespace gemina
