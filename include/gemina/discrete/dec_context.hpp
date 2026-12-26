/**
 * @file dec_context.hpp
 * @brief The discrete setting of a run: DecLib++ topology, geometry and grid mapping.
 */
#pragma once

#include <array>
#include <limits>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/core/scales.hpp"
#include "gemina/core/types.hpp"

namespace gemina {

/// @brief The type of one face of the domain.
enum class BoundaryType {
    Periodic,     ///< The axis is periodic.
    SlipWall,     ///< No normal flux (a conducting wall for Maxwell).
    Transmissive, ///< Outflow: the exterior state is the zero-gradient extrapolation of the interior.
    Inflow,       ///< The exterior state is given by the initial condition (or a segment's own state).
    Essential,    ///< The form's boundary values are prescribed (an elliptic model's Dirichlet face).
    Natural,      ///< The flux is prescribed through the weak form (an elliptic model's Neumann face).
    Mixed,        ///< Segments of different types on one face (see DecContext::segments()).
};

/// @brief YAML name of @p t (`periodic`, `slip-wall`, `transmissive`, `inflow`, `essential`, `natural`, `mixed`).
[[nodiscard]] std::string to_string(BoundaryType t);

/**
 * @brief One segment of a face of the domain: a box in the coordinates
 *        tangential to the face, with its own boundary type.
 *
 * A boundary face of the grid belongs to the first segment of its side
 * whose box contains the face centre; faces in no segment are slip walls.
 */
struct BoundarySegment {
    int axis = 0, side = 0;   ///< The face of the domain (side 0 low, 1 high).
    std::size_t index = 0;    ///< Position in DecContext::boundary_segments().
    BoundaryType type = BoundaryType::SlipWall;
    /// Bounds of the box per axis (the entries of the normal axis are unbounded).
    std::array<Real, 3> lo{-std::numeric_limits<Real>::infinity(), -std::numeric_limits<Real>::infinity(),
                           -std::numeric_limits<Real>::infinity()};
    std::array<Real, 3> hi{std::numeric_limits<Real>::infinity(), std::numeric_limits<Real>::infinity(),
                           std::numeric_limits<Real>::infinity()};
    bool bounded = false;     ///< True when some range is given (the segment does not cover the whole face).
    /// Inflow: an `initial-conditions` block `{name, params}` for the exterior state; null for the run's own.
    Config state;
    /// Inflow: evaluate the exterior state at the stage time (the state's fields must be defined for t > 0).
    bool moving = false;
    std::string path;         ///< Dotted config path, for messages.

    /// @brief True when the point @p x (dim entries) lies in the box.
    [[nodiscard]] bool contains(std::span<const Real> x) const;
};

/**
 * @brief The map of the grid: the identity, or a map of the reference box
 *        (`mesh.lengths`, `mesh.origin`) into physical space (`mesh.geometry`).
 */
struct MeshGeometry {
    enum class Type {
        Rectilinear,  ///< The reference box itself.
        Annulus,      ///< Polar coordinates: axis 0 to the radius, axis 1 to the angle (axis 2 unchanged).
        PerturbedLine ///< The box with the vertices of one grid plane moved alternately along its normal.
    };
    Type type = Type::Rectilinear;
    std::string name = "rectilinear"; ///< YAML name of the type.
    /// Annulus: r = radii[0] + (radii[1] - radii[0]) (xi_0 - o_0) / L_0, from radii[0] > 0.
    std::array<Real, 2> radii{1, 2};
    /// Annulus: theta = angles[0] + (angles[1] - angles[0]) (xi_1 - o_1) / L_1, in radians.
    std::array<Real, 2> angles{0, 0};
    std::array<Real, 2> center{0, 0}; ///< Annulus: the centre of the circles.
    int axis = 1;                     ///< PerturbedLine: normal axis of the moved plane.
    Real position = 0;                ///< PerturbedLine: its coordinate (a vertex plane).
    Real amplitude = 0;               ///< PerturbedLine: the shift, in cell widths along `axis`.
};

/**
 * @brief The DecLib++ manifold of a run, built from the `mesh` section.
 *
 * Keys of the `mesh` section:
 * - `dim` (1, 2 or 3), `cells` (one count per axis),
 * - `lengths` and `origin` (default 1 and 0 per axis),
 * - `periodic` (one boolean, or one per axis; default true),
 * - `grid_mapping`: `twisted-on-primal` (C-grid, the default for fluids) or
 *   `straight-on-primal` (Yee, the default for Maxwell),
 * - `stencil_width` (halo width in cells, default 3, enough for WENO5 with
 *   inflow data),
 * - `boundaries`: the boundary type of each face of a non-periodic axis, a
 *   map with the keys `x-low`, `x-high`, `y-low`, `y-high`, `z-low`,
 *   `z-high` and `default` (for the faces not named: a type name, or one
 *   segment without ranges, such as `{type: inflow, moving: true}`). Types:
 *   `slip-wall` (the default), `transmissive` and `inflow` for the
 *   hyperbolic models, `essential` and `natural` for the elliptic ones (see
 *   BoundaryType). Naming a face of a periodic axis is an error. A face is
 *   either a type name, one segment, or a list of segments; a segment is a
 *   map with `type`, optional ranges of the tangential coordinates (`x`,
 *   `y`, `z`: `[lo, hi]`), and for `inflow` the optional `state` (an
 *   `initial-conditions` block, default the run's) and `moving` (default
 *   false: the exterior state of the initial time; true: the state's fields
 *   at the stage time). See BoundarySegment.
 *
 * - `geometry`: the map of the grid (MeshGeometry), a type name or a map
 *   with `type` and its keys: `rectilinear` (the default); `annulus` with
 *   `radii: [r0, r1]` (0 < r0 < r1), `angles: [a0, a1]` in degrees and
 *   `center` (default the origin), mapping axis 0 to the radius and axis 1
 *   to the angle (a DecLib++ AnalyticGeometry, orthogonal); and
 *   `perturbed-line` with `axis` (default 1), `position` (a vertex plane,
 *   default the middle one) and `amplitude` (in cell widths), which moves
 *   the vertices of that plane alternately by +-amplitude (a degree-1
 *   PolynomialGeometry). On a mapped grid `lengths` and `origin` describe
 *   the reference box, boundary faces keep their reference names (`x-low`
 *   is the inner circle of an annulus) and segment ranges are physical
 *   coordinates of the face centres.
 *
 * Which boundary types a model supports is up to its components: the
 * Lie-Poisson bracket takes `slip-wall`, `transmissive` and `inflow`,
 * Maxwell's conducting walls only `slip-wall`, `hodge-laplacian` only
 * `essential` and `natural` (check_boundary_types()).
 */
class DecContext : public std::enable_shared_from_this<DecContext> {
public:
    /**
     * @brief Build from the `mesh` section. With @p scales every length is divided by the length
     *        scale, and configured() keeps the mesh in the configuration's units.
     * @throws ConfigError on bad or missing keys.
     */
    [[nodiscard]] static std::shared_ptr<const DecContext> create(MPI_Comm comm, const Config& mesh,
                                                                  std::shared_ptr<const Scales> scales = nullptr);

    /// @brief The scales of the solver's variables, or null when it works in the configuration's units.
    [[nodiscard]] const Scales* scales() const noexcept { return scales_.get(); }
    /// @brief The mesh in the configuration's units: this one, unless there are scales().
    [[nodiscard]] std::shared_ptr<const DecContext> configured() const { return configured_ ? configured_ : shared_from_this(); }
    /// @brief The size of @p unit in the configuration's units: 1 without scales().
    [[nodiscard]] Real size(const Unit& unit) const { return scales_ ? scales_->size(unit) : 1; }
    /// @brief The number @p value of the configuration, which has the unit @p unit, in the solver's variables.
    [[nodiscard]] Real scaled(Real value, const Unit& unit) const { return scales_ ? value / scales_->size(unit) : value; }

    /// @brief The communicator of the run.
    [[nodiscard]] MPI_Comm comm() const noexcept { return comm_; }
    /// @brief Spatial dimension.
    [[nodiscard]] int dim() const noexcept { return dim_; }
    /// @brief Halo width in cells (`mesh.stencil_width`).
    [[nodiscard]] int stencil_width() const noexcept { return stencil_width_; }
    /// @brief Cells per axis.
    [[nodiscard]] const std::vector<PetscInt>& cells() const noexcept { return cells_; }
    /// @brief Domain length per axis.
    [[nodiscard]] const std::vector<Real>& lengths() const noexcept { return lengths_; }
    /// @brief Low corner of the domain.
    [[nodiscard]] const std::vector<Real>& origin() const noexcept { return origin_; }
    /// @brief Periodicity per axis.
    [[nodiscard]] const std::vector<bool>& periodic() const noexcept { return periodic_; }
    /// @brief A box in physical coordinates, and the axes along which the fields repeat with its length.
    struct Extent {
        std::vector<Real> origin, lengths;
        std::vector<bool> periodic;
    };
    /// @brief The domain in physical coordinates: origin(), lengths() and periodic(), but on an annulus the
    ///        square around the outer circle, which is not periodic.
    [[nodiscard]] Extent extent() const;
    /**
     * @brief A point of the @p side face of @p axis in physical coordinates, and the unit vector normal to the
     *        face there, towards higher indices.
     * @param s Fractions (0 to 1) of the domain along each axis; the entry of @p axis is not read.
     */
    void face_point(int axis, int side, std::span<const Real> s, std::span<Real> x, std::span<Real> normal) const;
    /**
     * @brief The type of the @p side (0 low, 1 high) face of @p axis:
     *        the type of its segments when they share one and cover the face,
     *        BoundaryType::Mixed otherwise.
     */
    [[nodiscard]] BoundaryType boundary(int axis, int side) const { return boundaries_.at(2 * axis + side); }
    /// @brief The segments of a face, in the order of the configuration (none on a periodic axis).
    [[nodiscard]] std::vector<const BoundarySegment*> segments(int axis, int side) const;
    /// @brief Every segment of every face, indexed by BoundarySegment::index.
    [[nodiscard]] const std::vector<BoundarySegment>& boundary_segments() const noexcept { return segments_; }
    /// @brief True when some segment is `transmissive` or `inflow`.
    [[nodiscard]] bool has_open_boundaries() const noexcept;
    /// @brief True when some segment is `inflow`.
    [[nodiscard]] bool has_inflow() const noexcept;
    /**
     * @brief Refuse the segments whose type is not in @p allowed.
     * @throws ConfigError at the first such segment, naming @p who and the allowed types.
     */
    void check_boundary_types(const std::vector<BoundaryType>& allowed, const std::string& who) const;
    /// @brief The DecLib++ regions of the faces whose boundary() is @p t.
    [[nodiscard]] std::vector<declib::BoundaryRegion> regions(BoundaryType t) const;
    /// @brief The DecLib++ regions of every face of the non-periodic axes.
    [[nodiscard]] std::vector<declib::BoundaryRegion> boundary_regions() const;
    /// @brief Name of a face in `mesh.boundaries` (`x-low`, ...).
    [[nodiscard]] static std::string face_name(int axis, int side);
    /// @brief Cell width along @p axis (of the reference grid on a mapped mesh).
    [[nodiscard]] Real spacing(int axis) const { return lengths_[axis] / static_cast<Real>(cells_[axis]); }
    /// @brief Smallest cell width over all axes; on a mapped mesh the shortest primal edge.
    [[nodiscard]] Real min_spacing() const;
    /// @brief The map of the grid.
    [[nodiscard]] const MeshGeometry& geometry() const noexcept { return geometry_; }
    /// @brief True unless the grid is the rectilinear reference box.
    [[nodiscard]] bool mapped() const noexcept { return geometry_.type != MeshGeometry::Type::Rectilinear; }
    /**
     * @brief The measures of the primal n-cells, as the twisted scalar n-form
     *        whose value on each cell is its volume (the discrete density of 1).
     */
    [[nodiscard]] const declib::Form& cell_volumes() const { return *volumes_; }
    /// @brief The centroids of the primal n-cells: coordinate k of every cell as point values (not integrals) on
    ///        the space of cell_volumes(), for every k < dim().
    [[nodiscard]] const std::vector<declib::Form>& cell_centroids() const noexcept { return *centroids_; }
    /**
     * @brief The smallest width of every primal n-cell, as point values on the space of
     *        cell_volumes(): min_spacing() on a
     *        rectilinear grid; on an annulus min(dr, r_c dtheta[, dz]) with r_c the
     *        centroid radius; on a perturbed-line grid the smallest reference width.
     */
    [[nodiscard]] const declib::Form& cell_widths() const { return *widths_; }
    /**
     * @brief The point one cell beyond the @p side face of @p axis from @p x:
     *        x +- h e_axis on a rectilinear grid, the next reference cell's image
     *        on a mapped one (the radius or angle moved by one cell on an annulus).
     */
    void beyond_face(int axis, int side, std::span<const Real> x, std::span<Real> y) const;
    /// @brief The grid mapping name as given in YAML.
    [[nodiscard]] const std::string& grid_mapping_name() const noexcept { return mapping_name_; }

    /// @brief The DecLib++ manifold.
    [[nodiscard]] const declib::DiscreteManifold& manifold() const noexcept { return *manifold_; }
    /// @brief The DecLib++ manifold, shared.
    [[nodiscard]] const std::shared_ptr<const declib::DiscreteManifold>& manifold_ptr() const noexcept
    {
        return manifold_;
    }
    /**
     * @brief The manifold of the same topology with the rectilinear reference
     *        geometry (the run's own manifold when the mesh is not mapped).
     *        Its spaces share the layout of the run's spaces, so a cochain built on
     *        one can be read entry by entry on the other: reference fluxes of e_a are
     *        nonzero exactly on the faces normal to reference axis a.
     */
    [[nodiscard]] const declib::DiscreteManifold& reference_manifold() const noexcept { return *reference_; }
    /// @brief The (cached) space of forms of type @p type.
    [[nodiscard]] declib::SpacePtr space(const declib::FormType& type) const { return manifold_->space(type); }

private:
    DecContext() = default;
    /// Everything that follows from the parsed mesh: the manifolds, the cell measures and the widths.
    void build_grid(const Config& mesh);

    MPI_Comm comm_ = MPI_COMM_NULL;
    int dim_ = 0;
    std::vector<PetscInt> cells_;
    std::vector<Real> lengths_, origin_;
    std::vector<bool> periodic_;
    std::vector<BoundaryType> boundaries_; // 2 per axis: low, high
    std::vector<BoundarySegment> segments_;
    std::string mapping_name_;
    MeshGeometry geometry_;
    int stencil_width_ = 3;
    std::shared_ptr<const Scales> scales_;
    std::shared_ptr<const DecContext> configured_; // with scales: the mesh in the configuration's units
    Real min_spacing_ = 0;
    std::shared_ptr<const declib::DiscreteManifold> manifold_;
    std::shared_ptr<const declib::DiscreteManifold> reference_;
    std::shared_ptr<const declib::Form> volumes_;
    std::shared_ptr<const std::vector<declib::Form>> centroids_;
    std::shared_ptr<const declib::Form> widths_;
};

/// @brief Parse "straight" or "twisted". @throws ConfigError otherwise.
declib::Orientation parse_orientation(const Config& value);

} // namespace gemina
