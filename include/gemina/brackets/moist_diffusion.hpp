/**
 * @file moist_diffusion.hpp
 * @brief Heat conduction and vapour diffusion as a metric bracket of moist shallow water.
 */
#pragma once

#include <memory>
#include <string>

#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"

namespace gemina {

class MoistShallowWaterEntropy;
class ShallowWaterCells;
struct CellPairs;

/**
 * @brief `moist-diffusion`: conduction of heat and diffusion of vapour
 *        between neighbouring cells, for the curl form and the Lie-Poisson
 *        form alike.
 *
 * With pi = dH/dS, beta[A] = (dA/dS) / pi, the temperature
 * T = pi / (dS/dS) and [.] the difference over an edge between two cells,
 * the bracket is a sum over the edges, of length |f| and with the distance l
 * between the two cells,
 *
 *     (A, G) = sum_e (|f| / l) ( h_e kappa T_1 T_2 [beta[A]] [beta[G]]
 *                                + h_e D q0 H0 / (2 L) [dA/dQv] [dG/dQv] ),
 *
 * with h_e the mean depth of the two cells. Both forces vanish on the
 * energy (beta[H] = 1, dH/dQv = -L), so energy, vapour and h are conserved
 * and entropy never falls. The fluxes are exact on every edge: T_1 T_2 [1/T] = -[T]
 * and dS/dQv is linear in the mixing ratio, so
 *
 *     S_t  = (1 / pi) div(h kappa grad T),     Qv_t = div(h D grad q_v),
 *
 * heat conduction down the temperature, and Fick's law. At uniform depth
 * grad T = T (alpha / g) grad s, so conduction diffuses the buoyancy s with
 * the diffusivity kappa alpha T / (g pi).
 *
 * The entropy does not depend on cloud and rain, so they have no diffusive
 * force and do not diffuse. Nothing passes through a wall.
 *
 * Needs the `moist-thermal-shallow-water` Hamiltonian, the entropy
 * `moist-shallow-water` and pi > 0 (checked at the start). An explicit
 * integrator needs a step below about l^2 / (4 max(D, kappa alpha T / (g pi)))
 * in two dimensions.
 *
 * YAML: `conductivity` (kappa) and `vapour_diffusivity` (D), both >= 0 with
 * default 0, at least one positive.
 *
 * Statistics: `entropy_production_moist-diffusion`, (S, S) at the state, and
 * the ranges over the cells of what the bracket evens out: `min_temperature`
 * and `max_temperature` of T, `min_vapour` and `max_vapour` of q_v.
 */
class MoistDiffusionBracket final : public MetricBracket {
public:
    /// @brief Build from the bracket's block. @throws ConfigError on bad keys.
    MoistDiffusionBracket(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~MoistDiffusionBracket() override;

    [[nodiscard]] std::string name() const override { return "moist-diffusion"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_entropy(const Entropy& S) override;
    void adjust_initial_state(State& x) const override;
    /// @brief The tendency above, linear in @p dS, with exact derivatives.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    void statistics(const State& x, StatsRow& row) const override;

private:
    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Real kappa_ = 0, diffusivity_ = 0;
    std::size_t iv_ = 0;
    const MoistShallowWaterEntropy* S_ = nullptr;
    std::unique_ptr<ShallowWaterCells> cells_;
    std::unique_ptr<CellPairs> edges_;
    ScalarNodes stats_;
};

} // namespace gemina
