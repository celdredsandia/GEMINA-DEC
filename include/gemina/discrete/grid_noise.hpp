/**
 * @file grid_noise.hpp
 * @brief The share of a field's variance at the scale of the grid.
 */
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "gemina/system/graph.hpp"

namespace gemina {

/**
 * @brief The share of the variance of a scalar field that the shortest waves of the grid carry.
 *
 * Along each axis \f$P_a q = q - \delta_a^4 q / 16\f$, with \f$\delta_a^2\f$ the second difference between neighbouring
 * values, is Shapiro's filter: it removes a wave of two cells, and multiplies one of wavenumber \f$k\f$ by
 * \f$1 - \sin^4(k \Delta x / 2)\f$. The share is
 *
 * \f[ \frac{\sum (q - \prod_a P_a q)^2}{\sum (q - \bar q)^2} \f]
 *
 * over the values of the field, each counted once: 1 for waves of two cells along an axis, 0.32 for waves of three cells,
 * 0.06 for four, 5e-4 for eight and 2e-6 for sixteen. It is a measure in the numbering of the grid, so it works
 * on every mesh. Second differences that need a value beyond a wall are left out. A field that is uniform to
 * round-off, of its own mean or of a given size, has the share 0.
 */
class GridNoise {
public:
    GridNoise() = default;
    /// @brief The filter on the scalar space @p V, with one value per cell or per vertex.
    GridNoise(const declib::SpacePtr& V, int dim);

    /// @brief The part of @p q that the filter removes.
    [[nodiscard]] declib::Expr removed(const declib::Expr& q) const;
    /// @brief The mean width of the cells of the 2D densities @p densities: a vorticity is a sum of terms u / width.
    [[nodiscard]] static Real cell_width(const declib::SpacePtr& densities);
    /// @brief The share of the field @p q of the state @p x, with the graphs of @p nodes under @p key. @p size is that of the
    ///        terms whose sum @p q is, for a field such as a vorticity that can cancel to round-off (0: only the mean of q).
    [[nodiscard]] Real share(const ScalarNodes& nodes, const State& x, const std::string& key,
                             const std::function<declib::Expr(const StateExprs&)>& q, Real size = 0) const;

private:
    std::vector<declib::NaryPtr> second_; // the second difference along each axis
    std::shared_ptr<const declib::Form> one_;
    PetscInt values_ = 0;
};

} // namespace gemina
