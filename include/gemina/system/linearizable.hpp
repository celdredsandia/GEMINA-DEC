/**
 * @file linearizable.hpp
 * @brief Systems that provide the linearization of their tendency, for implicit integrators.
 */
#pragma once

#include <string>

#include <declib/operators/derivative_quality.hpp>
#include <declib/operators/multi_operator.hpp>
#include <declib/operators/nonlinear_operator.hpp>
#include <declib/solvers/linear_solver.hpp>

#include "gemina/system/system.hpp"

namespace gemina {

/**
 * @brief How LinearizableSystem::linearization() relates to the derivative of the tendency.
 *
 * - `Exact`: the derivative of rhs() with respect to x.
 * - `Piecewise`: the derivative wherever rhs() is differentiable; rhs() is
 *   piecewise linear in x (an upwind switch on a prescribed velocity is
 *   fixed, so this is the class of tendencies with limiters that switch
 *   between linear branches).
 * - `Approximate`: a Picard linearization (a WENO reconstruction frozen at
 *   x, for instance). It satisfies J(x) x = f(t, x) for tendencies that are
 *   homogeneous of degree one, but is not the derivative.
 *
 * Newton's method converges quadratically for `Exact` and `Piecewise`;
 * implicit integrators use an `Approximate` linearization as a
 * preconditioner of a Jacobian-free Newton-Krylov solve.
 */
enum class LinearizationQuality { Exact, Piecewise, Approximate };

/// @brief The name of @p q (`exact`, `piecewise`, `approximate`).
[[nodiscard]] constexpr const char* to_string(LinearizationQuality q) noexcept
{
    switch (q) {
    case LinearizationQuality::Exact: return "exact";
    case LinearizationQuality::Piecewise: return "piecewise";
    case LinearizationQuality::Approximate: return "approximate";
    }
    return "unknown";
}

/**
 * @brief The LinearizationQuality of a tendency whose first derivative has
 *        DecLib++'s quality @p q (ComposedOperator::derivative_quality()).
 *
 * DerivativeQuality::None (no derivative at all) maps to `Approximate`:
 * the graph's approximate Jacobian is then the linearization.
 */
[[nodiscard]] constexpr LinearizationQuality linearization_quality_of(declib::DerivativeQuality q) noexcept
{
    switch (q) {
    case declib::DerivativeQuality::Exact: return LinearizationQuality::Exact;
    case declib::DerivativeQuality::Piecewise: return LinearizationQuality::Piecewise;
    default: return LinearizationQuality::Approximate;
    }
}

/// @brief The DecLib++ Linearization that gives a Jacobian of quality @p q.
[[nodiscard]] constexpr declib::Linearization linearization_of(LinearizationQuality q) noexcept
{
    switch (q) {
    case LinearizationQuality::Exact: return declib::Linearization::Exact;
    case LinearizationQuality::Piecewise: return declib::Linearization::Piecewise;
    default: return declib::Linearization::Approximate;
    }
}

/**
 * @brief A System whose tendency f(t, x) has a linearization J(t, x) ~ df/dx.
 *
 * An optional interface: implicit integrators find it with dynamic_cast and
 * refuse (Integrator::check()) a system that does not implement it. Explicit
 * integrators never use it. The adjoint integrators of the
 * PDE-constrained optimization plan need the same operator and its
 * transpose (MultiOperator::apply_transpose()).
 */
class LinearizableSystem {
public:
    virtual ~LinearizableSystem() = default;

    /**
     * @brief The linearization of rhs() at (@p t, @p x), as a block operator
     *        on the state space.
     *
     * The operator may hold @p x by reference (DecLib++'s Jacobians do), so
     * @p x must outlive every use of it; assemble or apply it before @p x
     * changes.
     */
    [[nodiscard]] virtual declib::MultiOpPtr linearization(Real t, const State& x) const = 0;

    /// @brief How linearization() relates to the derivative of rhs().
    [[nodiscard]] virtual LinearizationQuality linearization_quality() const = 0;

    /**
     * @brief A linearization that stays sparse once assembled, for Picard
     *        iterations and preconditioners: linearization() unless that is
     *        dense (dense_linearization()).
     *
     * Graph-based systems give the graph's Linearization::Approximate: the
     * exact derivative of every node except those whose exact derivative
     * couples every degree of freedom (an interior product with the
     * domain-mean WENO epsilon), which keep their frozen weights.
     */
    [[nodiscard]] virtual declib::MultiOpPtr approximate_linearization(Real t, const State& x) const
    {
        return linearization(t, x);
    }

    /**
     * @brief True when linearization() couples every degree of freedom (a
     *        dependence on a domain-wide quantity, such as the domain-mean
     *        epsilon of the WENO5 preset), so that it is dense once assembled:
     *        solvers apply it matrix-free and assemble
     *        approximate_linearization() instead. False by default.
     */
    [[nodiscard]] virtual bool dense_linearization() const { return false; }

    /// @brief True when rhs() is linear in x (affine is not enough: rhs(t, 0) must be 0).
    [[nodiscard]] virtual bool linear() const = 0;

    /// @brief True when rhs() and linearization() do not depend on t.
    [[nodiscard]] virtual bool autonomous() const = 0;

    /**
     * @brief The kernel of the linearization, for steady solves of singular
     *        operators (the constants of a periodic Laplacian). Empty by default.
     */
    [[nodiscard]] virtual declib::NullSpace null_space() const { return {}; }
    /**
     * @brief Why this system cannot give its linearization, or empty when it
     *        can. A system that builds its tendency from components (a
     *        MetriplecticSystem) can give it only when every component has an
     *        expression graph. Empty by default.
     */
    [[nodiscard]] virtual std::string linearization_obstacle() const { return {}; }
};

/// @brief @p system as a LinearizableSystem that can give its linearization, or null.
[[nodiscard]] inline const LinearizableSystem* as_linearizable(const System& system)
{
    const auto* lin = dynamic_cast<const LinearizableSystem*>(&system);
    return lin && lin->linearization_obstacle().empty() ? lin : nullptr;
}

/// @brief Why @p system has no linearization (linearization_obstacle(), or that it does not provide one).
[[nodiscard]] inline std::string linearization_obstacle(const System& system)
{
    const auto* lin = dynamic_cast<const LinearizableSystem*>(&system);
    return lin ? lin->linearization_obstacle() : "the model does not provide the linearization of its tendency";
}

} // namespace gemina
