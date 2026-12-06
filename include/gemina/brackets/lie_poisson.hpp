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

namespace declib {
class LieDerivative;
}

namespace gemina {

/**
 * @brief `lie-poisson`: the Lie-Poisson bracket of a momentum density m and
 *        every advected quantity of the model, with optional Coriolis force.
 *
 * m is a twisted n-form with straight cotangent fibers (a momentum density
 * on the primal cells under `twisted-on-primal`), and u = dH/dm a straight
 * vector-valued 0-form collocated with it. For a gradient (w, B_a) the action is
 *
 *     m_t = -A w + sum_a T_a^+ B_a - rho f x w,
 *     a_t = -T_a w,
 *
 * where T_a w = L_w a and A w = L_w m are DecLib++'s Lie derivatives
 * (declib::LieDerivative), linearized in the direction w with their upwind
 * sides and WENO weights frozen at the prepared state and gradient
 * (LieDerivative::vector_field_jacobian(), see prepare()), and ^+ is the
 * pairing adjoint. Every block appears with its negative adjoint, so
 * <a, J b> = -<b, J a> exactly for every reconstruction, and the transport
 * of each quantity is exactly cancelled in the energy budget by its diamond
 * term T_a^+ B_a. At w = u, T_a u = L_u a and A u = L_u m, the Lie
 * derivatives DecLib++ applies.
 *
 * Momentum advection (`momentum_advection`):
 * - `adjoint-fiber` (default): LieFiber::Adjoint, A = K_m - K_m^+ with
 *   K_m w = d i_w m, which is skew already.
 * - `velocity-gradient`: LieFiber::Gradient, A = K_m + (grad w)^T m, applied
 *   as its skew part 1/2 (A - A^+).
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
 * Periodic and bounded meshes. On a bounded mesh the forms must live on the
 * primal cells (`twisted-on-primal`) and the adjoint fiber term needs
 * `velocity_order: 2`. No boundary data are set yet, so the exterior acts as
 * empty (zero density and zero B_a): the bracket is still exactly skew and
 * conserves energy, but a fluid drains through the boundary. Walls and
 * inflow/outflow data are future work.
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
    [[nodiscard]] const Quantity& quantity(std::size_t var) const;
    void momentum_advection(const declib::Form& w, declib::Form& out) const;
    void coriolis(const State& x, const declib::Form& w, declib::Form& mdot) const;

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
    // Frozen copies the Lie derivatives and their linearizations hold by reference.
    std::unique_ptr<declib::Form> u_frozen_, m_frozen_;
    std::shared_ptr<const declib::LieDerivative> Lm_; // L_u on m, with the chosen fiber term
    declib::OpPtr A_, AT_;                            // w -> L_w m (frozen) and its pairing adjoint
    std::unique_ptr<declib::Form> f_;                 // Coriolis parameter at the cell centers (2D)
    mutable std::unique_ptr<declib::Form> tmpM_, tmpM2_;
};

} // namespace gemina
