/**
 * @file boundary_faces.hpp
 * @brief Masks of the faces of a mesh that lie in parts of its boundary (internal).
 */
#pragma once

#include "declib/declib.hpp"
#include "gemina/discrete/dec_context.hpp"

namespace gemina::detail {

/// 1 on the faces of the flux space @p F (on primal cells) in the boundary segment @p segment of @p ctx, 0 on the others. A face belongs
/// to the first segment of its side whose box holds the centre of the face.
[[nodiscard]] declib::Form segment_faces(const DecContext& ctx, const declib::SpacePtr& F, const BoundarySegment& segment);

/// 1 on the faces of @p F in `transmissive` and `inflow` segments, 0 on the others.
[[nodiscard]] declib::Form open_faces(const DecContext& ctx, const declib::SpacePtr& F);

/// 1 on the faces of @p F on closed parts of the boundary (walls), 0 on the others.
[[nodiscard]] declib::Form wall_faces(const DecContext& ctx, const declib::SpacePtr& F);

} // namespace gemina::detail
