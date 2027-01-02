#include "boundary_faces.hpp"

#include <utility>

#include "entry_formulas.hpp"

namespace gemina::detail {

declib::Form segment_faces(const DecContext& ctx, const declib::SpacePtr& F, const BoundarySegment& segment)
{
    const int n = ctx.dim();
    const auto side = declib::BoundaryRegion::face(segment.axis, segment.side == 0 ? declib::Side::Low : declib::Side::High);
    declib::Form ones = F->zeros(), mask = F->zeros();
    ones.fill(1);
    declib::boundary_projection(F, {side})->apply(ones, mask);
    mask.scale(-1).axpy(1, ones);
    const auto segments = ctx.segments(segment.axis, segment.side);
    if (segments.size() < 2 && !segment.bounded) return mask;
    // The fraction of the area of each face inside the segment, rounded. With A_b the flux of e_b through the face and
    // I_b the flux of e_b times the indicator, the fraction is sum_b I_b A_b / sum_b A_b^2 (exact
    // for a plane face; on a rectilinear face only b = axis contributes).
    const std::vector<declib::Form> area = unit_fluxes(*F, n);
    std::vector<declib::Form> inside;
    for (int b = 0; b < n; ++b)
        inside.push_back(F->from_function(
            [&](std::span<const Real> x, std::span<Scalar> v) {
                const BoundarySegment* first = nullptr;
                for (const auto* s : segments)
                    if (s->contains(x)) {
                        first = s;
                        break;
                    }
                for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b && first == &segment) ? 1 : 0;
            },
            declib::FieldKind::NMinusOneForm));
    std::vector<const declib::Form*> in{&mask};
    for (const auto* list : {&std::as_const(inside), &area})
        for (const auto& v : *list) in.push_back(&v);
    return evaluated_form(in, [&](const std::vector<declib::Expr>& x) {
        return formula("faces of a segment", x, F, [n](const std::vector<declib::StencilValue>& v) {
            namespace sm = declib::stencil_math;
            auto num = v[1] * v[1 + n], den = v[1 + n] * v[1 + n];
            for (int b = 1; b < n; ++b) {
                num += v[1 + b] * v[1 + n + b];
                den += v[1 + n + b] * v[1 + n + b];
            }
            const auto zero = v[0].stencil()->constant(0);
            return sm::select(-den, zero, sm::select(num - 0.5 * den, v[0], zero));
        });
    });
}

declib::Form open_faces(const DecContext& ctx, const declib::SpacePtr& F)
{
    declib::Form open = F->zeros();
    for (const auto& s : ctx.boundary_segments())
        if (s.type == BoundaryType::Transmissive || s.type == BoundaryType::Inflow) open.axpy(1, segment_faces(ctx, F, s));
    return open;
}

declib::Form wall_faces(const DecContext& ctx, const declib::SpacePtr& F)
{
    declib::Form ones = F->zeros(), walls = F->zeros();
    ones.fill(1);
    declib::boundary_projection(F, ctx.boundary_regions())->apply(ones, walls);
    walls.scale(-1).axpy(1, ones).axpy(-1, open_faces(ctx, F));
    return walls;
}

} // namespace gemina::detail
