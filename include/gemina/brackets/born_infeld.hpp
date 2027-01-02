/**
 * @file born_infeld.hpp
 * @brief The Born-Infeld (Maxwell) Poisson bracket in the fields D and B.
 */
#pragma once

#include "gemina/discrete/absorbing_boundary.hpp"
#include "gemina/system/bracket.hpp"

namespace gemina {

/**
 * @brief `born-infeld`: {A, G} = <dA/dD, d (dG/dB)> - <dG/dD, d (dA/dB)>.
 *
 * State: the electric displacement D (twisted 2-form) and the magnetic flux
 * B (straight 2-form), in 3D. With E = dH/dD (straight 1-form) and
 * H = dH/dB (twisted 1-form) the equations are
 *
 *     D_t = d H,    B_t = -d E,
 *
 * so dB and dD (the free charge) are constant to round-off, because d d = 0.
 * The bracket does not depend on the state or on the Hamiltonian: linear
 * media and nonlinear electrodynamics use the same bracket.
 *
 * On faces that are `transmissive` or `inflow` in `mesh.boundaries` boundary_expression() lets waves leave, and sets the
 * waves that enter, by the first-order absorbing condition (AbsorbingBoundary). It needs the `maxwell` energy.
 *
 * Statistics: `max_divB` (largest |dB|) and `charge_drift` (largest change
 * of dD since the start). On a non-periodic axis the walls carry a surface
 * charge that changes in time, so `charge_drift` is taken over the dual
 * cells away from the walls and open faces.
 */
class BornInfeldBracket final : public PoissonBracket {
public:
    /// @brief Build from its block (no keys besides `type`). @throws ConfigError unless dim is 3.
    BornInfeldBracket(std::shared_ptr<const DecContext> ctx, const Config& block);

    [[nodiscard]] std::string name() const override { return "born-infeld"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    /// @brief Builds the condition on the open faces. @throws ConfigError unless @p H is the `maxwell` energy.
    void bind_energy(const Hamiltonian& H) override;
    /// @brief D_t = d a_B, B_t = -d a_D as expressions.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& frozen,
                                                       const GradientExprs& a) const override;
    /// @brief The tendency of D through the open faces, or an empty list without any.
    [[nodiscard]] std::vector<declib::Expr> boundary_expression(const StateExprs& x, const GradientExprs& frozen) const override;
    [[nodiscard]] bool reads_inflow_source() const override { return true; }
    void set_inflow_source(std::size_t segment, const InitialCondition& source, Real t) const override { open_->set_incoming(segment, source, t); }
    /// @brief The condition on the open faces, or null without any.
    [[nodiscard]] const AbsorbingBoundary* open_faces() const noexcept { return open_.get(); }
    [[nodiscard]] bool state_independent() const override { return true; }
    [[nodiscard]] std::vector<std::vector<std::size_t>> partition() const override;
    void initialized(const State& x) override;
    void statistics(const State& x, StatsRow& row) const override;

private:
    std::shared_ptr<const DecContext> ctx_;
    std::size_t iD_ = 0, iB_ = 0;
    declib::OpPtr dE_, dH_, divD_, divB_;
    const VariableSet* vars_ = nullptr;
    std::unique_ptr<AbsorbingBoundary> open_;
    std::unique_ptr<declib::Form> divD0_;
    std::unique_ptr<declib::Form> interior_; // 1 on dual cells away from walls, 0 at walls (null if periodic)
};

} // namespace gemina
