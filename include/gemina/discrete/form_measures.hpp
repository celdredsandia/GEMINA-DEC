/**
 * @file form_measures.hpp
 * @brief Cell measures of a form space, and the L1, L2 and maximum norms of forms of any degree.
 *
 * A k-cochain value \f$\alpha_\sigma\f$ is an integral over the cell
 * \f$\sigma\f$; its density is \f$\alpha_\sigma / |\sigma|\f$ (with the
 * cell's orientation sign, so a 0-form's density is its point value). The
 * norms give each density the volume \f$|\sigma|\,|\sigma^*|\f$ of the cell
 * and its dual, as the diagonal Hodge star does, so they approximate the
 * continuous \f$L^p\f$ norms of the form's components for every degree:
 * \f$\|e\|_1 = \sum |e_\sigma|\, |\sigma^*|\f$,
 * \f$\|e\|_2^2 = \sum e_\sigma^2\, |\sigma^*| / |\sigma|\f$ and
 * \f$\|e\|_\infty = \max |e_\sigma| / |\sigma|\f$.
 *
 * The measures are the de Rham maps of \f$\sum_I dx^I\f$ (every cell spans
 * one index set), which are the cell measures on rectilinear grids only.
 */
#pragma once

#include <vector>

#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"

namespace gemina {

/// @brief Measures and norms of the forms of one space.
class FormMeasures {
public:
    /**
     * @brief The measures of @p space and of its dual cells.
     * @throws Error if the dual space's layout differs from the space's.
     */
    explicit FormMeasures(declib::SpacePtr space);

    /// @brief True if the measures are cell measures: on rectilinear meshes.
    [[nodiscard]] static bool available(const DecContext& ctx) { return !ctx.mapped(); }

    /// @brief The fiber rank of the space.
    [[nodiscard]] int rank() const noexcept { return rank_; }

    /// @brief \f$\|e\|_1\f$.
    [[nodiscard]] Real l1(const declib::Form& e) const;
    /// @brief \f$\|e\|_2\f$.
    [[nodiscard]] Real l2(const declib::Form& e) const;
    /// @brief \f$\|e\|_\infty\f$.
    [[nodiscard]] Real linf(const declib::Form& e) const;
    /// @brief The energy \f$\tfrac12 \|u\|_2^2\f$.
    [[nodiscard]] Real energy(const declib::Form& u) const;

    /// @brief \f$\|e\|_1\f$ of each fiber component (they sum to l1()).
    [[nodiscard]] std::vector<Real> fiber_l1(const declib::Form& e) const;
    /// @brief \f$\|e\|_2\f$ of each fiber component (their squares sum to the square of l2()).
    [[nodiscard]] std::vector<Real> fiber_l2(const declib::Form& e) const;
    /// @brief \f$\|e\|_\infty\f$ of each fiber component (the largest is linf()).
    [[nodiscard]] std::vector<Real> fiber_linf(const declib::Form& e) const;

    /// @brief The densities \f$u_\sigma / |\sigma|\f$ (signed measures).
    [[nodiscard]] declib::Form density(const declib::Form& u) const;
    /// @brief The minimum of each fiber component of @p f.
    [[nodiscard]] std::vector<Real> component_min(const declib::Form& f) const;
    /// @brief The maximum of each fiber component of @p f.
    [[nodiscard]] std::vector<Real> component_max(const declib::Form& f) const;

private:
    declib::SpacePtr space_;
    int rank_ = 1;
    declib::Form measure_;      // signed |sigma|
    declib::Form abs_measure_;  // |sigma|
    declib::Form dual_measure_; // |sigma*|, in the layout of the space
    declib::Form weight_;       // |sigma*| / |sigma|
};

} // namespace gemina
