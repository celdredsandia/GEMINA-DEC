/**
 * @file lie_poisson.hpp
 * @brief The Lie-Poisson bracket for a momentum density and advected forms.
 */
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "gemina/ic/initial_condition.hpp"
#include "gemina/system/bracket.hpp"

namespace gemina {

/**
 * @brief `lie-poisson`: the Lie-Poisson bracket of a momentum density m and
 *        every advected quantity of the model, with optional Coriolis force.
 *
 * m is a twisted n-form with straight cotangent fibers (a momentum density
 * on the primal cells under `twisted-on-primal`), and u = dH/dm a straight
 * vector-valued 0-form collocated with it. For a gradient (w, B_a) the action is
 *
 *     m_t = -(K_m w - K_m^+ w) + sum_a T_a^+ B_a - rho f x w,
 *     a_t = -T_a w,
 *
 * where T_a w = d i_w a + i_w d a is the Lie derivative of a in the direction
 * w and K_m w = d i_w m, both linear in w with their upwind sides and WENO
 * weights frozen at the prepared state and gradient (prepare()), and ^+ is
 * the pairing adjoint. Every block appears with its negative adjoint, so
 * <a, J b> = -<b, J a> exactly for every reconstruction, and the transport
 * of each quantity is exactly cancelled in the energy budget by its diamond
 * term T_a^+ B_a.
 *
 * Momentum advection (`momentum_advection`):
 * - `adjoint-fiber` (default): L_w m = K_m w - K_m^+ w, DecLib++'s LieFiber::Adjoint.
 * - `velocity-gradient`: the Lie derivative with the velocity-gradient fiber
 *   term, K w = K_m w + G(w)^T m, applied as 1/2 (K - K^+), which is skew too.
 *
 * Every variable of the model other than m that is a scalar k-form is
 * advected: the Hamiltonian's active quantities and the passive tracers.
 *
 * YAML: `transport` (scheme block, see make_transport_scheme(); default
 * upwind), `per_variable` (map from a variable name to its own scheme block),
 * `momentum_advection`, `coriolis` (2D: f, a number or a scalar profile; 3D:
 * the vector 2 Omega), `density` (the variable whose density multiplies the
 * Coriolis force; default h, else rho).
 *
 * Needs a periodic mesh.
 *
 * Statistics: `mass_<a>` (the total of every advected density).
 */
class LiePoissonBracket final : public PoissonBracket {
public:
    LiePoissonBracket(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~LiePoissonBracket() override;

    [[nodiscard]] std::string name() const override { return "lie-poisson"; }
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    void prepare(const State& x, const Gradient& frozen) const override;
    void apply(const State& x, const Gradient& a, State& xdot) const override;
    void statistics(const State& x, StatsRow& row) const override;

    /// @brief The transport T_a w of variable @p var in direction @p w, with the prepared weights (for tests).
    void transport(std::size_t var, const declib::Form& w, declib::Form& out) const;
    /// @brief The diamond term T_a^+ B of variable @p var (for tests).
    void diamond(std::size_t var, const declib::Form& B, declib::Form& out) const;

private:
    struct Quantity;
    void coriolis(const State& x, const declib::Form& w, declib::Form& mdot) const;
    void fiber_gradient(const declib::Form& w, declib::Form& out) const;
    void fiber_gradient_adjoint(const declib::Form& v, declib::Form& out) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Config transport_, per_variable_;
    bool velocity_gradient_ = false;
    int coriolis_kind_ = 0; // 0 none, 2 = f in 2D, 3 = 2 Omega in 3D
    std::unique_ptr<ScalarField> f_profile_;
    Real f_value_ = 0;
    std::array<Real, 3> two_omega_{0, 0, 0};
    std::string density_name_;

    std::size_t im_ = 0, irho_ = 0;
    declib::SpacePtr U_, M_;
    std::vector<Quantity> quantities_;
    // Frozen copies the linearizations hold by reference.
    std::unique_ptr<declib::Form> u_frozen_, m_frozen_;
    declib::OpPtr Km_, KmT_;           // K_m and its pairing adjoint
    declib::OpPtr G_;                  // velocity gradient (velocity-gradient option)
    std::unique_ptr<declib::Form> f_;  // Coriolis parameter at the cell centers (2D)
    mutable std::unique_ptr<declib::Form> tmpM_, tmpM2_, gradw_;
};

} // namespace gemina
