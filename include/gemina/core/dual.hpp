/**
 * @file dual.hpp
 * @brief Dual numbers for forward differentiation of per-entry kernels: Dual (one direction, first
 *        order) and HyperDual (two directions and their mixed second-order part).
 *
 * Kernels written as templates over the number type run in Real for values, in Dual for Jacobian
 * columns and in HyperDual for second derivatives (point_nodes()). Comparisons are left to the
 * caller: branch on value(x), so that every type takes the same branch.
 */
#pragma once

#include <cmath>

#include "gemina/core/types.hpp"

namespace gemina {

/// @brief A first-order dual number v + d e, e^2 = 0.
struct Dual {
    Real v = 0; ///< value
    Real d = 0; ///< derivative along the direction
    constexpr Dual() = default;
    constexpr Dual(Real value, Real derivative = 0) : v(value), d(derivative) {} // NOLINT: constants mix in
};

/// @brief A second-order dual number in two directions: v + a e1 + b e2 + ab e1 e2, e1^2 = e2^2 = 0.
struct HyperDual {
    Real v = 0, a = 0, b = 0, ab = 0;
    constexpr HyperDual() = default;
    constexpr HyperDual(Real value, Real da = 0, Real db = 0, Real dab = 0) : v(value), a(da), b(db), ab(dab) {} // NOLINT
};

/// @brief The value of a number of any of the three types.
[[nodiscard]] constexpr Real value(Real x) noexcept { return x; }
/// @copydoc value(Real)
[[nodiscard]] constexpr Real value(const Dual& x) noexcept { return x.v; }
/// @copydoc value(Real)
[[nodiscard]] constexpr Real value(const HyperDual& x) noexcept { return x.v; }

/// @brief f(x) for a function with value @p f0, first derivative @p f1 and second derivative @p f2 at value(x).
[[nodiscard]] constexpr Real compose(Real, Real f0, Real, Real) noexcept { return f0; }
/// @copydoc compose(Real, Real, Real, Real)
[[nodiscard]] constexpr Dual compose(const Dual& x, Real f0, Real f1, Real) noexcept { return {f0, f1 * x.d}; }
/// @copydoc compose(Real, Real, Real, Real)
[[nodiscard]] constexpr HyperDual compose(const HyperDual& x, Real f0, Real f1, Real f2) noexcept
{
    return {f0, f1 * x.a, f1 * x.b, f1 * x.ab + f2 * x.a * x.b};
}

/// @brief f(x, y) for a function with value @p f, first derivatives @p fx, @p fy and second
///        derivatives @p fxx, @p fxy, @p fyy at (value(x), value(y)).
[[nodiscard]] constexpr Real compose(Real, Real, Real f, Real, Real, Real, Real, Real) noexcept { return f; }
/// @copydoc compose(Real, Real, Real, Real, Real, Real, Real, Real)
[[nodiscard]] constexpr Dual compose(const Dual& x, const Dual& y, Real f, Real fx, Real fy, Real, Real, Real) noexcept
{
    return {f, fx * x.d + fy * y.d};
}
/// @copydoc compose(Real, Real, Real, Real, Real, Real, Real, Real)
[[nodiscard]] constexpr HyperDual compose(const HyperDual& x, const HyperDual& y, Real f, Real fx, Real fy, Real fxx,
                                          Real fxy, Real fyy) noexcept
{
    return {f, fx * x.a + fy * y.a, fx * x.b + fy * y.b,
            fx * x.ab + fy * y.ab + fxx * x.a * x.b + fxy * (x.a * y.b + x.b * y.a) + fyy * y.a * y.b};
}

// Dual arithmetic.
constexpr Dual operator+(const Dual& x, const Dual& y) noexcept { return {x.v + y.v, x.d + y.d}; }
constexpr Dual operator-(const Dual& x, const Dual& y) noexcept { return {x.v - y.v, x.d - y.d}; }
constexpr Dual operator-(const Dual& x) noexcept { return {-x.v, -x.d}; }
constexpr Dual operator*(const Dual& x, const Dual& y) noexcept { return {x.v * y.v, x.v * y.d + x.d * y.v}; }
constexpr Dual operator/(const Dual& x, const Dual& y) noexcept
{
    const Real q = x.v / y.v;
    return {q, (x.d - q * y.d) / y.v};
}
constexpr Dual operator+(const Dual& x, Real c) noexcept { return {x.v + c, x.d}; }
constexpr Dual operator+(Real c, const Dual& x) noexcept { return {c + x.v, x.d}; }
constexpr Dual operator-(const Dual& x, Real c) noexcept { return {x.v - c, x.d}; }
constexpr Dual operator-(Real c, const Dual& x) noexcept { return {c - x.v, -x.d}; }
constexpr Dual operator*(const Dual& x, Real c) noexcept { return {x.v * c, x.d * c}; }
constexpr Dual operator*(Real c, const Dual& x) noexcept { return {c * x.v, c * x.d}; }
constexpr Dual operator/(const Dual& x, Real c) noexcept { return {x.v / c, x.d / c}; }
constexpr Dual operator/(Real c, const Dual& x) noexcept { return Dual(c) / x; }

// HyperDual arithmetic.
constexpr HyperDual operator+(const HyperDual& x, const HyperDual& y) noexcept
{
    return {x.v + y.v, x.a + y.a, x.b + y.b, x.ab + y.ab};
}
constexpr HyperDual operator-(const HyperDual& x, const HyperDual& y) noexcept
{
    return {x.v - y.v, x.a - y.a, x.b - y.b, x.ab - y.ab};
}
constexpr HyperDual operator-(const HyperDual& x) noexcept { return {-x.v, -x.a, -x.b, -x.ab}; }
constexpr HyperDual operator*(const HyperDual& x, const HyperDual& y) noexcept
{
    return {x.v * y.v, x.v * y.a + x.a * y.v, x.v * y.b + x.b * y.v, x.v * y.ab + x.a * y.b + x.b * y.a + x.ab * y.v};
}
constexpr HyperDual operator/(const HyperDual& x, const HyperDual& y) noexcept
{
    // q = x / y from x = q y: the value rounds as a plain division.
    const Real q = x.v / y.v, qa = (x.a - q * y.a) / y.v, qb = (x.b - q * y.b) / y.v;
    return {q, qa, qb, (x.ab - q * y.ab - qa * y.b - qb * y.a) / y.v};
}
constexpr HyperDual operator+(const HyperDual& x, Real c) noexcept { return {x.v + c, x.a, x.b, x.ab}; }
constexpr HyperDual operator+(Real c, const HyperDual& x) noexcept { return {c + x.v, x.a, x.b, x.ab}; }
constexpr HyperDual operator-(const HyperDual& x, Real c) noexcept { return {x.v - c, x.a, x.b, x.ab}; }
constexpr HyperDual operator-(Real c, const HyperDual& x) noexcept { return {c - x.v, -x.a, -x.b, -x.ab}; }
constexpr HyperDual operator*(const HyperDual& x, Real c) noexcept { return {x.v * c, x.a * c, x.b * c, x.ab * c}; }
constexpr HyperDual operator*(Real c, const HyperDual& x) noexcept { return {c * x.v, c * x.a, c * x.b, c * x.ab}; }
constexpr HyperDual operator/(const HyperDual& x, Real c) noexcept { return {x.v / c, x.a / c, x.b / c, x.ab / c}; }
constexpr HyperDual operator/(Real c, const HyperDual& x) noexcept { return HyperDual(c) / x; }

constexpr Dual& operator+=(Dual& x, const Dual& y) noexcept { return x = x + y; }
constexpr Dual& operator-=(Dual& x, const Dual& y) noexcept { return x = x - y; }
constexpr Dual& operator*=(Dual& x, const Dual& y) noexcept { return x = x * y; }
constexpr HyperDual& operator+=(HyperDual& x, const HyperDual& y) noexcept { return x = x + y; }
constexpr HyperDual& operator-=(HyperDual& x, const HyperDual& y) noexcept { return x = x - y; }
constexpr HyperDual& operator*=(HyperDual& x, const HyperDual& y) noexcept { return x = x * y; }

// Elementary functions (value-based branches for abs).
inline Dual sqrt(const Dual& x)
{
    const Real s = std::sqrt(x.v);
    return compose(x, s, 0.5 / s, 0);
}
inline HyperDual sqrt(const HyperDual& x)
{
    const Real s = std::sqrt(x.v);
    return compose(x, s, 0.5 / s, -0.25 / (s * x.v));
}
inline Dual exp(const Dual& x)
{
    const Real e = std::exp(x.v);
    return compose(x, e, e, e);
}
inline HyperDual exp(const HyperDual& x)
{
    const Real e = std::exp(x.v);
    return compose(x, e, e, e);
}
inline Dual log(const Dual& x) { return compose(x, std::log(x.v), 1 / x.v, 0); }
inline HyperDual log(const HyperDual& x) { return compose(x, std::log(x.v), 1 / x.v, -1 / (x.v * x.v)); }
inline Dual abs(const Dual& x) { return x.v < 0 ? -x : x; }
inline HyperDual abs(const HyperDual& x) { return x.v < 0 ? -x : x; }

} // namespace gemina
