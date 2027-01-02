/**
 * @file face_strain.hpp
 * @brief The faces between two cells, and the symmetric gradient of a cell vector field on them.
 */
#pragma once

#include <memory>
#include <vector>

#include <declib/operators/composed.hpp>
#include <declib/operators/interior_product.hpp>
#include <declib/operators/velocity_gradient.hpp>

#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/discrete/face_mean.hpp"

namespace gemina {

/**
 * @brief Two-point operators between cells and the faces between them, and
 *        the geometry of the faces.
 *
 * The cells are those of a density space C (twisted n-forms on primal
 * cells) and the faces those of the flux space F (twisted (n-1)-forms).
 * d : F -> C is the exterior derivative, and its transpose takes cell
 * values to their jumps across the faces, with the orientation of the face.
 * On a mapped grid (DecContext::mapped()) the reference manifold gives the
 * axis and the orientation of a face.
 */
struct FaceGeometry {
    int n = 1;                   ///< dimension
    bool mapped = false;         ///< the mesh is mapped
    declib::SpacePtr C;          ///< densities
    declib::SpacePtr M;          ///< cell vector fields (straight vector 0-forms)
    declib::SpacePtr F;          ///< fluxes
    std::shared_ptr<const declib::InteriorProduct> ip;    ///< the centered interior product M x C -> F
    std::shared_ptr<const declib::VelocityGradient> grad; ///< d_j w_a at component a n + j of the cells
    declib::OpPtr d;             ///< F -> C
    declib::OpPtr jump;          ///< the transpose of d: cell values to their jumps across the faces
    declib::OpPtr mean;          ///< C -> F: the face mean of cell values
    declib::OpPtr meanT;         ///< its transpose
    std::unique_ptr<declib::Form> mask; ///< 1 on the faces inside the domain, 0 on its boundary
    std::unique_ptr<declib::Form> open; ///< 1 on the faces of open sides (transmissive, inflow), 0 on the others

    std::vector<declib::Expr> beside; ///< per axis: 1 in the cells beside an open side normal to it, 0 in the others; empty without open sides

    declib::Expr volume;         ///< per cell: |c|
    declib::Expr width;          ///< per cell: the smallest width
    declib::Expr inside;         ///< per face: the values of mask
    declib::Expr mean_width;     ///< per face: the mean of width over its two cells
    declib::Expr mean_volume;    ///< per face: the mean of |c| over its two cells
    declib::Expr distance;       ///< per face: the distance between its two cells
    declib::Expr weight;         ///< per face: |f| / distance inside the domain, 0 on its boundary
    declib::Expr orientation;    ///< per face: the sign of its orientation against +e_b, b the axis normal to it
    std::vector<declib::Expr> axis;      ///< per axis: 1 on the faces normal to it, 0 elsewhere
    std::vector<declib::Expr> area;      ///< per axis: the flux of e_b through the face, in its own orientation
    std::vector<declib::Expr> normal;    ///< per axis: the entries of the unit normal, along +xi_b
    std::vector<declib::Expr> direction; ///< per axis: the entries of the unit vector from the cell behind to the
                                         ///< cell ahead along +xi_b

    /// @brief Build the operators and the geometry for the cells of @p densities and the vector fields @p vectors.
    /// @throws declib::Error from DecLib++.
    void build(const DecContext& ctx, const declib::SpacePtr& vectors, const declib::SpacePtr& densities);
};

/**
 * @brief The symmetric gradient of a cell vector field on the faces, as
 *        nodes of an expression graph, and its transpose.
 *
 * On a face with unit normal n and unit vector t between the centers of its
 * two cells (both e_b on a rectilinear face normal to b),
 *
 *     psi = sym(G) n,   G = Gbar + (D - Gbar t) t^T,
 *
 * with D_a the compact difference of w_a over the face and Gbar the face
 * mean of the cell-centered declib::VelocityGradient. On a rectilinear face
 * psi_b = d_b w_b and psi_k = (d_b w_k + d_k w_b) / 2, the normal
 * derivatives from the two cells beside the face, so the sum of |psi|^2 over
 * the faces of every axis counts each entry of the symmetric gradient once,
 * and no odd-even mode has a zero gradient.
 *
 * **Boundary faces** (Walls). `Inside` leaves them to the caller, whose
 * weights are zero there. `Slip` (rectilinear meshes) makes the strain and
 * its transpose consistent with a wall that lets nothing through and exerts no
 * stress along it: w_b = 0 on a wall normal to b, so d_b w_b on the wall
 * face is the difference from the cell beside it over half a cell, with half
 * the volume of that cell (volumes()), the tangential entries are zero there, and the cell-centered
 * gradient is the sum of the face means over the faces of the cell, with
 * w_b = 0 and the tangential components of the cell beside it on the wall. Open faces (transmissive, inflow) have neither
 * strain nor volume with `Slip`. The cell-centered gradient across such a side is the difference to the next cell in the cell beside
 * it, and counts half in the sums of squares (volumes(), divergence_weight()), so that the transpose is right from the second cell on.
 */
class FaceStrain {
public:
    /// @brief The treatment of the boundary faces (see the class).
    enum class Walls { Inside, Slip };

    /// @brief Build the coefficients on the faces of @p g, which must outlive this object. Collective.
    /// @throws Error for Walls::Slip on a mapped mesh.
    explicit FaceStrain(const FaceGeometry& g, Walls walls = Walls::Inside);
    /// @brief psi_k, k < n, of the cell vector field @p w (in the space M of the geometry).
    [[nodiscard]] std::vector<declib::Expr> operator()(const declib::Expr& w) const;
    /// @brief The transpose applied to the face fields @p y (n entries), in the space M.
    [[nodiscard]] declib::Expr transpose(const std::vector<declib::Expr>& y) const { return transposed(y, false); }
    /// @brief The part of transpose() that passes through the faces across the axis of an open side, in the cells beside that side: what
    ///        would not be there if the flux through the side were that through the next face inside. Null without open sides.
    [[nodiscard]] declib::Expr transpose_at_sides(const std::vector<declib::Expr>& y) const { return transposed(y, true); }
    /// @brief The volume that each face stands for in a sum of |psi_k|^2: volf inside the domain, and on
    ///        boundary faces 0 (Walls::Inside) or half the cell beside them (Walls::Slip; 0 on open faces).
    [[nodiscard]] const declib::Expr& volumes(std::size_t k) const { return volumes_.at(k); }
    /// @brief The divergence of @p w per cell, the trace of its cell-centered gradient (Walls::Slip only).
    [[nodiscard]] declib::Expr divergence(const declib::Expr& w) const;
    /// @brief The part of its volume that a cell stands for in a sum over squares of divergence(): less than 1 beside open sides. Null
    ///        without open sides.
    [[nodiscard]] const declib::Expr& divergence_weight() const { return divergence_weight_; }
    /// @brief The transpose of divergence(), in the space M.
    [[nodiscard]] declib::Expr divergence_transpose(const declib::Expr& p) const;
    /// @brief transpose_at_sides() of the divergence.
    [[nodiscard]] declib::Expr divergence_transpose_at_sides(const declib::Expr& p) const;

private:
    [[nodiscard]] declib::Expr transposed(const std::vector<declib::Expr>& y, bool at_sides) const;
    /// The gradient of w_a along x_j per cell with slip walls, from the component w_a, and its transpose.
    [[nodiscard]] declib::Expr slip_gradient(std::size_t a, std::size_t j, const declib::Expr& wa) const;
    [[nodiscard]] declib::Expr slip_gradient_transpose(std::size_t a, std::size_t j, const declib::Expr& y) const;

    bool slip_;
    std::size_t n_;
    declib::SpacePtr C_, M_, range_;     // range_: of the velocity gradient
    declib::OpPtr mean_, mean_t_, jump_, d_, grad_, grad_t_;
    std::vector<declib::OpPtr> pick_, put_, pick_g_, put_g_; // components of M and of the gradient <-> C
    declib::Expr scale_;                 // jumps -> differences
    std::vector<declib::Expr> cd_, cg_;  // psi_k = sum_a cd_ka D_a + sum_aj cg_kaj Gbar_aj (empty: zero)
    std::vector<declib::Expr> area_;     // slip walls, a n + j: the area against x_j of a face where w_a passes
    std::vector<declib::Expr> inv_volume_; // slip walls, per axis j: 1 / |c|, twice that beside an open side normal to x_j
    std::vector<declib::Expr> volumes_;  // per k
    declib::Expr divergence_weight_;
    std::vector<declib::Expr> axis_, beside_; // of the geometry
};

} // namespace gemina
