/**
 * @file collocation.hpp
 * @brief Quadrature and collocation polynomials on [0, 1].
 */
#pragma once

#include <vector>

#include "gemina/core/types.hpp"

namespace gemina {

/// @brief Nodes and weights of a quadrature rule on [0, 1].
struct QuadratureRule {
    std::vector<Real> nodes;
    std::vector<Real> weights;
};

/// @brief Gauss-Legendre rule with @p q points on [0, 1] (exact to degree 2q - 1).
[[nodiscard]] QuadratureRule gauss_legendre(int q);

/// @brief Gauss-Lobatto rule with @p q points on [0, 1], q = 2..5 (exact to degree 2q - 3).
[[nodiscard]] QuadratureRule gauss_lobatto(int q);

/**
 * @brief The Lagrange basis on a set of nodes, with exact integrals.
 *
 * l_j(c_m) = delta_jm; integral(j, tau) is the integral of l_j from 0 to tau.
 */
class LagrangeBasis {
public:
    explicit LagrangeBasis(std::vector<Real> nodes);
    [[nodiscard]] std::size_t size() const noexcept { return nodes_.size(); }
    [[nodiscard]] const std::vector<Real>& nodes() const noexcept { return nodes_; }
    /// @brief l_j(tau).
    [[nodiscard]] Real value(std::size_t j, Real tau) const;
    /// @brief Integral of l_j over [0, tau].
    [[nodiscard]] Real integral(std::size_t j, Real tau) const;

private:
    std::vector<Real> nodes_;
    std::vector<std::vector<Real>> coeffs_; // monomial coefficients of each l_j
};

} // namespace gemina
