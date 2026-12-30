/**
 * @file balanced_coriolis.hpp
 * @brief The Coriolis force of a collocated momentum with the means over the faces that the pressure force has (internal).
 */
#pragma once

#include <array>
#include <memory>

#include "declib/declib.hpp"

namespace gemina::detail {

/**
 * @brief The force \f$-f \hat z\times\rho u\f$ on the momentum in the cells of a 2D grid, balanced with the pressure force.
 *
 * In lie-poisson the pressure force on a cell is the mean of the forces on the two faces across each axis. A Coriolis force
 * in the cell itself cancels it for smooth fields only: a disturbance of the density in a balanced flow leaves
 * a force that grows with its wave number, and lets it grow. Here the axis k of the force has the same mean. With \f$\phi_f\f$ the flux of
 * the mean velocity through the face f, \f$a_k\f$ the mean of the two \f$\phi_f\f$ across the axis k, \f$\rho_c\f$ the mass in the cell and
 * \f$|c|\f$ its area,
 * \f[ \psi_f = \overline{(f\rho/|c|)\,a_2}\ (k = 1),\qquad \psi_f = -\overline{(f\rho/|c|)\,a_1}\ (k = 2), \f]
 * and the force on the momentum is the transpose of \f$u\mapsto\phi\f$ on \f$\psi\f$. Its work
 * \f$\sum_c (f\rho/|c|)(a_1 a_2 - a_2 a_1)\f$ is zero in every cell. For a uniform velocity a cell away from walls gets the exact force
 * of its neighbours' mean mass. No flux passes the walls. With velocities of order 4 on the faces the pressure force has their weights,
 * and \f$\phi\f$ is the flux of these velocities. The means of the mass stay those of two cells.
 */
class BalancedCoriolis {
public:
    /// @param U velocities, @param M momenta, @param C densities (cell integrals), @param f the Coriolis parameter at the cells, of the type of C,
    /// @param periodic the periodic axes (the others have walls on both sides), @param velocity_order that of the transport, 2 or 4.
    BalancedCoriolis(const declib::SpacePtr& U, const declib::SpacePtr& M, const declib::SpacePtr& C, const declib::Form& f,
                     const std::array<bool, 2>& periodic, int velocity_order = 2);

    /// @brief The force for the density @p rho and the velocity @p u.
    [[nodiscard]] declib::Expr operator()(const declib::Expr& rho, const declib::Expr& u) const;

private:
    std::shared_ptr<const declib::StencilOperator> flux_, faces_, force_;
    // With another order than 2: u -> phi, its transpose, and the layout and the signs of M.
    std::unique_ptr<declib::Form> volume_;
    declib::OpPtr velocity_, velocity_transpose_, to_momentum_;
    declib::Expr signs_;
};

} // namespace gemina::detail
