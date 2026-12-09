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
#include "gemina/core/types.hpp"

namespace gemina {

/// @brief The type of one face of the domain.
enum class BoundaryType {
    Periodic,     ///< The axis is periodic.
    SlipWall,     ///< No normal flux (a conducting wall for Maxwell).
    Transmissive, ///< Outflow: the exterior state is the zero-gradient extrapolation of the interior.
    Inflow,       ///< The exterior state is given by the initial condition (or a segment's own state).
    Mixed,        ///< Segments of different types on one face (see DecContext::segments()).
};

/// @brief YAML name of @p t (`periodic`, `slip-wall`, `transmissive`, `inflow`, `mixed`).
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
 *   `z-high` and `default` (for the faces not named). Types:
 *   `slip-wall` (the default), `transmissive` and `inflow` (see
 *   BoundaryType). Naming a face of a periodic axis is an error. A face is
 *   either a type name, one segment, or a list of segments; a segment is a
 *   map with `type`, optional ranges of the tangential coordinates (`x`,
 *   `y`, `z`: `[lo, hi]`), and for `inflow` the optional `state` (an
 *   `initial-conditions` block, default the run's) and `moving` (default
 *   false: the exterior state of the initial time; true: the state's fields
 *   at the stage time). See BoundarySegment.
 *
 * Which boundary types a model supports is up to its components: the
 * Lie-Poisson bracket takes all three, Maxwell's conducting walls only
 * `slip-wall`.
 */
class DecContext {
public:
    /// @brief Build from the `mesh` section. @throws ConfigError on bad or missing keys.
    [[nodiscard]] static std::shared_ptr<const DecContext> create(MPI_Comm comm, const Config& mesh);

    /// @brief The communicator of the run.
    [[nodiscard]] MPI_Comm comm() const noexcept { return comm_; }
    /// @brief Spatial dimension.
    [[nodiscard]] int dim() const noexcept { return dim_; }
    /// @brief Cells per axis.
    [[nodiscard]] const std::vector<PetscInt>& cells() const noexcept { return cells_; }
    /// @brief Domain length per axis.
    [[nodiscard]] const std::vector<Real>& lengths() const noexcept { return lengths_; }
    /// @brief Low corner of the domain.
    [[nodiscard]] const std::vector<Real>& origin() const noexcept { return origin_; }
    /// @brief Periodicity per axis.
    [[nodiscard]] const std::vector<bool>& periodic() const noexcept { return periodic_; }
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
    /// @brief The DecLib++ regions of the faces whose boundary() is @p t.
    [[nodiscard]] std::vector<declib::BoundaryRegion> regions(BoundaryType t) const;
    /// @brief The DecLib++ regions of every face of the non-periodic axes.
    [[nodiscard]] std::vector<declib::BoundaryRegion> boundary_regions() const;
    /// @brief Name of a face in `mesh.boundaries` (`x-low`, ...).
    [[nodiscard]] static std::string face_name(int axis, int side);
    /// @brief Cell width along @p axis.
    [[nodiscard]] Real spacing(int axis) const { return lengths_[axis] / static_cast<Real>(cells_[axis]); }
    /// @brief Smallest cell width over all axes.
    [[nodiscard]] Real min_spacing() const;
    /// @brief The grid mapping name as given in YAML.
    [[nodiscard]] const std::string& grid_mapping_name() const noexcept { return mapping_name_; }

    /// @brief The DecLib++ manifold.
    [[nodiscard]] const declib::DiscreteManifold& manifold() const noexcept { return *manifold_; }
    /// @brief The DecLib++ manifold, shared.
    [[nodiscard]] const std::shared_ptr<const declib::DiscreteManifold>& manifold_ptr() const noexcept
    {
        return manifold_;
    }
    /// @brief The (cached) space of forms of type @p type.
    [[nodiscard]] declib::SpacePtr space(const declib::FormType& type) const { return manifold_->space(type); }

private:
    DecContext() = default;

    MPI_Comm comm_ = MPI_COMM_NULL;
    int dim_ = 0;
    std::vector<PetscInt> cells_;
    std::vector<Real> lengths_, origin_;
    std::vector<bool> periodic_;
    std::vector<BoundaryType> boundaries_; // 2 per axis: low, high
    std::vector<BoundarySegment> segments_;
    std::string mapping_name_;
    std::shared_ptr<const declib::DiscreteManifold> manifold_;
};

/// @brief Parse "straight" or "twisted". @throws ConfigError otherwise.
declib::Orientation parse_orientation(const Config& value);

} // namespace gemina
