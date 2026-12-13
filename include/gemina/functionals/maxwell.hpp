/**
 * @file maxwell.hpp
 * @brief The Maxwell Hamiltonian of linear media, with perfectly conducting
 *        walls and an optional internal energy.
 */
#pragma once

#include <memory>

#include "gemina/ic/scalar_field.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

/**
 * @brief `maxwell`: H = 1/2 <D, P star_{1/eps} D> + 1/2 <B, star_{1/mu} B>.
 *
 * E = dH/dD = P star_{1/eps} D (straight 1-form) and H = dH/dB = star_{1/mu} B
 * (twisted 1-form), with DecLib++'s material Hodge stars. P zeroes E on the
 * boundary edges of the non-periodic axes, which makes those walls perfect
 * electric conductors (tangential E = 0). The same mask is the constraint
 * (constrain()) that keeps D zero on the wall edges, so the system advances
 * with P J P, which stays skew: energy is still conserved exactly. Walls need
 * `mesh.grid_mapping: straight-on-primal` (the Yee layout), where E lives on
 * primal edges and D on their dual faces.
 *
 * YAML: `epsilon` and `mu` (default 1), each a number or a scalar profile
 * block (see make_scalar_field()) for a spatially varying medium.
 *
 * Initial conditions supply the physical fields `E` and `H`; the
 * Hamiltonian discretizes D = eps E and B = mu H as face fluxes. An exact
 * solution of the initial condition is used for errors only in a uniform
 * medium.
 *
 * **Internal energy.** With an `internal_energy` block the state gains the
 * entropy density s, a twisted 3-form (on the dual cells, one per primal
 * vertex, in the Yee layout), and the energy gains
 *
 *     U = sum_i V_i u(s_i / V_i),   u(s) = c T0 exp(s / c),
 *
 * over the dual cells of volume V_i: a medium with the constant volumetric
 * heat capacity c (`heat_capacity`, default 1) whose temperature
 * T = du/ds = T0 exp(s / c) is positive for any s, with s = 0 at
 * T = T0 (`reference_temperature`, default 1). The gradient in s is T, a
 * straight 0-form at the primal vertices; the field equations do not see
 * U, so it matters only to metric brackets such as `dissipative-em`. The
 * initial temperature is the initial condition's scalar `T` when it has
 * one, else T0; s has no exact solution (exact_variable() is false).
 *
 * Statistics: `electric_energy`, `magnetic_energy`, and with an internal
 * energy `internal_energy`, `min_T`, `max_T`.
 */
class MaxwellHamiltonian final : public Hamiltonian {
public:
    /// @brief Build from the `hamiltonian` block. @throws ConfigError unless dim is 3.
    MaxwellHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~MaxwellHamiltonian() override;

    [[nodiscard]] std::vector<std::string> required_variables() const override;
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    [[nodiscard]] Real value(const State& x) const override;
    void gradient(const State& x, Gradient& g) const override;
    [[nodiscard]] int polynomial_degree() const override { return thermal_ ? -1 : 2; }
    void statistics(const State& x, StatsRow& row) const override;
    [[nodiscard]] Real max_wavespeed(const State& x) const override;
    [[nodiscard]] bool separable(const std::vector<std::size_t>& group) const override;
    void partial_gradient(const State& x, const std::vector<std::size_t>& vars, Gradient& g) const override;
    bool discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const override;
    [[nodiscard]] bool exact_variable(std::size_t var) const override { return !(thermal_ && var == is_); }

    /// @brief True when the energy has an internal energy (and the state an entropy density s).
    [[nodiscard]] bool has_internal_energy() const noexcept { return thermal_; }

    /// @brief True when some axis has perfectly conducting walls.
    [[nodiscard]] bool has_walls() const noexcept { return projection_ != nullptr; }
    /// @brief Zero D (and its gradient E) on the wall edges.
    void constrain(declib::MultiForm& v, const std::vector<std::size_t>& vars) const override;
    [[nodiscard]] bool has_constraint() const override { return wall_mask_ != nullptr; }
    /// @brief constrain() as a graph: the wall mask on D, a diagonal operator.
    [[nodiscard]] std::vector<declib::Expr> constraint_expression(const StateExprs& v,
                                                                  const std::vector<std::size_t>& vars) const override;
    /**
     * @brief The energy as a scalar expression:
     *        1/2 <D, P star_(1/eps) D> + 1/2 <B, star_(1/mu) B> (P the wall
     *        projection, the identity in a periodic box), plus the internal
     *        energy c T0 sum_i |V_i| exp(s_i / (c V_i)) as value-wise nodes
     *        on s when there is one.
     */
    [[nodiscard]] std::optional<declib::ScalarExpr> expression(const StateExprs& x) const override;

private:
    struct Coefficient {
        Real value = 1;
        std::unique_ptr<ScalarField> profile;
        [[nodiscard]] Real operator()(std::span<const Real> x) const { return profile ? (*profile)(x) : value; }
    };
    Coefficient read_coefficient(const Config& block, const std::string& key) const;
    std::shared_ptr<const declib::Material> material(const Coefficient& c) const;
    void electric(const State& x, declib::Form& E) const;
    void magnetic(const State& x, declib::Form& H) const;
    /// Internal energy and the temperature gradient (into @p g if non-null); also min/max T.
    Real internal(const State& x, declib::Form* g, Real* min_T = nullptr, Real* max_T = nullptr) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Coefficient eps_, mu_;
    std::size_t iD_ = 0, iB_ = 0, is_ = 0;
    bool thermal_ = false;
    Real heat_capacity_ = 1, T0_ = 1;
    std::unique_ptr<declib::Form> volume_; // signed dual-cell volumes in the layout of s
    Vec s_sign_ = nullptr;                 // pairing signs of s
    declib::OpPtr starE_, starH_, projection_;
    std::shared_ptr<const declib::TopologicalPairing> pairD_, pairB_;
    std::unique_ptr<declib::Form> E_, H_;
    std::unique_ptr<declib::Form> wall_mask_; // 0 on wall edges, 1 elsewhere (layout shared by D and E)
    declib::OpPtr wall_mask_D_;               // the mask as a diagonal operator on the space of D
    std::unique_ptr<declib::Form> abs_volume_, inv_cV_; // |V_i| and 1 / (c V_i) in the layout of s
    Real speed_ = 1;
};

} // namespace gemina
