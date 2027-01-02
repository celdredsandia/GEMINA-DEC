/**
 * @file velocity_fields.hpp
 * @brief Prescribed velocity fields with their flow maps, and exact solutions of
 *        \f$\partial_t \alpha + L_X \alpha = 0\f$ by pullback.
 *
 * The exact solution of the advection equation is the pushforward of the
 * initial form by the flow \f$\phi_t\f$ of \f$X\f$:
 * \f$\alpha(t) = \psi_t^* \alpha_0\f$ with \f$\psi_t = \phi_t^{-1}\f$. In
 * components, with \f$y = \psi_t(x)\f$,
 * \f$\alpha(t)_I(x) = \sum_J \alpha_{0,J}(y)\, \det(\partial y_J / \partial x_I)\f$,
 * the sum over increasing index sets \f$J\f$ of size \f$k\f$ and the
 * determinant that of the \f$k \times k\f$ minor of the Jacobian of
 * \f$\psi_t\f$ with rows \f$J\f$ and columns \f$I\f$. Bundle-valued forms
 * also map their fiber values (see pullback()).
 */
#pragma once

#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/form_fields.hpp"

namespace gemina {

/// @brief A velocity field \f$X(x, t)\f$ on the domain, with its inverse flow map where it is known.
class VelocityField {
public:
    virtual ~VelocityField() = default;

    /// @brief Registry name (`uniform`, `solid-body`, `vortex`, `deformation`, `compressible`).
    [[nodiscard]] virtual std::string name() const = 0;

    /// @brief Write \f$X(x, t)\f$ into @p u (length n).
    virtual void velocity(std::span<const Real> x, Real t, std::span<Real> u) const = 0;

    /// @brief True if \f$X\f$ does not depend on time.
    [[nodiscard]] virtual bool steady() const = 0;

    /// @brief The factor \f$g(t)\f$ if \f$X(x, t) = g(t) X(x, 0)\f$, else nothing. Such a field is discretized once.
    [[nodiscard]] virtual std::optional<Real> time_factor(Real) const { return std::nullopt; }

    /// @brief An upper bound of \f$\sum_a |X^a|\f$ over the domain at time @p t (GEMINA-DEC's CFL speed).
    [[nodiscard]] virtual Real max_speed(Real t) const = 0;

    /// @brief True if \f$\nabla \cdot X = 0\f$.
    [[nodiscard]] virtual bool divergence_free() const = 0;

    /**
     * @brief A potential \f$A\f$ of the flux of \f$X\f$ at time @p t, if one is known.
     *
     * In 2D the stream function (one value) with \f$X = (\partial_y A, -\partial_x A)\f$, in 3D a vector potential (three
     * values) with \f$X = \nabla \times A\f$. The discrete flux \f$dA\f$ is then divergence-free to round-off on every mesh.
     * @return False if none is known (@p A is not written).
     */
    virtual bool potential(std::span<const Real>, Real, std::span<Real>) const { return false; }

    /// @brief True if potential() is a function on a box that is periodic along the axes of the mesh.
    [[nodiscard]] virtual bool potential_periodic() const { return false; }

    /**
     * @brief The inverse flow map \f$y = \psi_t(x)\f$ and its Jacobian, if known at time @p t.
     *
     * @p J is row-major, \f$J_{ab} = \partial y_a / \partial x_b\f$. Points
     * may land outside the domain; profiles are periodic on periodic axes.
     * @return False if the flow map is not known at @p t.
     */
    virtual bool inverse_flow(std::span<const Real> x, Real t, std::span<Real> y, std::span<Real> J) const = 0;

    /// @brief True if inverse_flow() succeeds at every time.
    [[nodiscard]] virtual bool flow_known_at_all_times() const { return true; }
};

/**
 * @brief Build a velocity field from the model's `velocity` block.
 *
 * `type` selects the field (defaults in brackets; c is the domain centre, L
 * the shortest side):
 * - `uniform`: `value` (one number per axis). \f$X = u\f$.
 * - `solid-body` (2D, 3D): `angular_velocity` [\f$2\pi\f$], `center` [c],
 *   `axis` (3D) [0, 0, 1]. Rotation about the centre (and axis); not
 *   periodic, so keep the solution inside the inscribed ball.
 * - `vortex` (2D, 3D): `angular_velocity` [\f$2\pi\f$], `center` [c],
 *   `axis` (3D) [0, 0, 1], `inner_radius` [0.2 L], `outer_radius`
 *   [0.45 L, at most L/2]. Rotation at the angular velocity
 *   \f$\omega S(r)\f$ with S a smooth step from 1 inside the inner radius to
 *   0 outside the outer one: rigid inside, compactly supported, so periodic
 *   and smooth everywhere.
 * - `deformation` (2D, 3D): `period` [1]. LeVeque's swirling flows scaled to
 *   the domain and modulated by \f$\cos(\pi t / T)\f$; the flow returns to
 *   the identity at multiples of T, the only times its flow map is known.
 * - `compressible`: `epsilon` [0.5], `speed` [1], `axis` [0].
 *   \f$X = U (1 + \epsilon \sin(2\pi \xi_a))\, e_a\f$ with \f$\xi_a\f$ the
 *   normalized coordinate; every point returns after
 *   \f$P = L_a / (|U| \sqrt{1 - \epsilon^2})\f$, the only times its flow map
 *   is known.
 *
 * The block's other keys (`type`, `representation`) are left to the caller,
 * which passes them in @p other_keys.
 * @throws ConfigError for an unknown field, unknown keys or values that do not fit.
 */
[[nodiscard]] std::unique_ptr<VelocityField> make_velocity(const Config& velocity, const DecContext& ctx,
                                                           const std::vector<std::string>& other_keys = {});

/// @brief Names of the velocity fields, for `--list-components` and messages.
[[nodiscard]] std::vector<std::string> velocity_field_names();

/// @brief How the flow acts on the fiber values of a bundle-valued form.
enum class FiberTransform {
    Identity,  ///< Scalar and trivial bundles: each component is advected on its own.
    Tangent,   ///< Vectors are pushed forward: \f$v \mapsto D\phi_t\, v = J^{-1} v\f$.
    Cotangent, ///< Covectors are pushed forward: \f$\omega \mapsto \omega \circ D\psi_t = J^T \omega\f$.
};

/// @brief The fiber transform of forms of @p type.
[[nodiscard]] FiberTransform fiber_transform(const declib::FormType& type);

/**
 * @brief The components of the exact \f$\alpha(t)\f$ for the initial form @p profile of type @p type.
 *
 * Each fiber component is pulled back by \f$\psi_t\f$ as a scalar form, then
 * the fiber transform is applied at \f$x\f$: the identity for scalar and
 * trivial bundles, \f$J^{-1}\f$ for the tangent bundle and \f$J^T\f$ for the
 * cotangent bundle, with \f$J = D\psi_t(x)\f$ (times
 * \f$\operatorname{sign}\det J\f$ for twisted fibers). Values are ordered as
 * declib::FormFunction: basis k-form I, fiber component c at index
 * \f$I r + c\f$.
 *
 * @return Nothing if the flow map of @p X is not known at @p t. The function
 *         refers to @p profile and @p X, which must outlive it.
 */
[[nodiscard]] std::optional<declib::FormFunction> pullback(const FormProfile& profile, const declib::FormType& type,
                                                           int dim, const VelocityField& X, Real t);

} // namespace gemina
