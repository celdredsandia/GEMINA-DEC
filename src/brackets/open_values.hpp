#pragma once
/**
 * @file open_values.hpp
 * @brief The upwind values of the Lie-Poisson bracket in the faces of an open side (`open_values: faces`). Internal to it.
 */
#include <memory>

#include <declib/declib.hpp>

namespace gemina::detail {

/**
 * @brief Values in the faces of an open side from the means of the cells on the upwind side.
 *
 * With p_0, p_1, p_2 the densities in the cells counted inward from the side and p_g that of the exterior state one cell beyond it:
 *
 * - leaves(): where the flow leaves, p_0 + psi / 2 with psi the third-order slope (5 (p_0 - p_1) - 2 (p_1 - p_2)) / 3, at most twice
 *   either difference and 0 where they have different signs (Koren's limiter). A falling value keeps at least half of p_0.
 * - enters(): where it enters, (p_g + p_0) / 2 - (p_g - 2 p_0 + p_1) / 6, all of the exterior state. Without limits: these are data.
 *
 * Both give the value times the volume of the cell, like the density of the cell. A constant density is exact, and so are
 * proportional ones (S = s h with constant s).
 */
class OpenValues {
public:
    /// For the densities or the momentum (one or more components per cell) of the space @p V.
    OpenValues(const declib::SpacePtr& V, const declib::Form& cell_volumes, int axis, bool low);

    [[nodiscard]] declib::Expr leaves(const declib::Expr& a) const { return (*leaves_)({a}); }
    [[nodiscard]] declib::Expr enters(const declib::Expr& beyond, const declib::Expr& inside) const { return (*enters_)({beyond, inside}); }

private:
    std::shared_ptr<const declib::StencilOperator> leaves_, enters_;
};

} // namespace gemina::detail
