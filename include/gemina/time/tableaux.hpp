/**
 * @file tableaux.hpp
 * @brief Explicit Runge-Kutta tableaux, in Butcher and (for SSP methods) Shu-Osher form.
 */
#pragma once

#include <optional>
#include <string>
#include <vector>

#include "gemina/core/types.hpp"

namespace gemina {

/**
 * @brief Shu-Osher form u^(i) = sum_{k<i} (alpha_ik u^(k) + dt beta_ik F(u^(k))), u^(0) = u^n, u^{n+1} = u^(s).
 *
 * Row i (1-based stage) is stored at index i-1 and has i entries (k = 0..i-1).
 * With all coefficients non-negative the method is a convex combination of
 * forward Euler steps, which is what makes it strong-stability preserving.
 */
struct ShuOsher {
    std::vector<std::vector<Real>> alpha; ///< alpha[i-1][k], k < i.
    std::vector<std::vector<Real>> beta;  ///< beta[i-1][k], k < i.
};

/// @brief An explicit Runge-Kutta method.
struct Tableau {
    std::string name;                  ///< YAML name.
    int stages = 0;                    ///< Number of stages s.
    int order = 0;                     ///< Order for nonlinear problems.
    int linear_order = 0;              ///< Order for linear autonomous problems (>= order).
    std::vector<std::vector<Real>> A;  ///< Butcher matrix (s x s, strictly lower triangular).
    std::vector<Real> b;               ///< Weights.
    std::vector<Real> c;               ///< Nodes (row sums of A).
    std::optional<ShuOsher> shu_osher; ///< Present for SSP methods; used for stepping.
    Real ssp_coefficient = 0;          ///< SSP coefficient C (0 if not SSP).
    Real imaginary_stability = 0;      ///< Largest y with |R(iy')| <= 1 for all |y'| <= y.
    std::string description;           ///< One line for --list-components.
};

/// @brief The Butcher form of a Shu-Osher method with @p stages stages.
[[nodiscard]] std::vector<std::vector<Real>> shu_osher_to_butcher(const ShuOsher& so, std::vector<Real>& b);

/// @brief For each stage i of the Butcher matrix @p A the numbers \f$(A^m \mathbf 1)_i\f$, m = 0..@p order: what
///        System::begin_stage() takes.
[[nodiscard]] std::vector<std::vector<Real>> stage_powers(const std::vector<std::vector<Real>>& A, int order);

/**
 * @brief Look up a tableau by YAML name.
 *
 * Names: `euler`, `ssprk2`, `ssprk3`, `ssprk43`, `ssprk104`, `rk4`, the
 * optimal SSP families of Ketcheson `ssprk<s>2` (s = 3..10, C = s - 1) and
 * `ssprk<s>3` (s = 9, 16, 25, C = s - sqrt(s)), and the Kinnmark-Gray family
 * `kinnmark-gray-s<stages>-p<order>` for stages 3..5 and linear order 2 or 3
 * (order <= stages).
 * @throws ConfigError if @p name is unknown.
 */
[[nodiscard]] Tableau tableau(const std::string& name);

/// @brief Names of all tableaux.
[[nodiscard]] std::vector<std::string> tableau_names();

/// @brief The stability polynomial coefficients R(z) = sum_k r_k z^k of @p t (r_k = b A^{k-1} 1).
[[nodiscard]] std::vector<Real> stability_polynomial(const Tableau& t);

} // namespace gemina
