/**
 * @file curl_form.hpp
 * @brief The curl-form (vector-invariant) bracket for a velocity 1-form and densities, on TRiSK operators.
 */
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "gemina/ic/scalar_field.hpp"
#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"

namespace gemina {

class MoistShallowWaterEntropy;

/**
 * @brief `curl-form`: the Poisson bracket of a velocity 1-form v, a mass
 *        density h and every other density of the model, with optional
 *        Coriolis force, in 2D.
 *
 * v is a straight 1-form (the circulation of the velocity along the edges
 * of the straight complex), h and the other densities twisted 2-forms (cell
 * integrals). For a gradient (F, B_h, B_a), F = dH/dv the mass flux, the action is
 *
 *     h_t = -d F,
 *     a_t = -d (sigma_a F),
 *     v_t = -Q(q) F - d B_h - sum_a sigma_a d B_a,
 *
 * with
 *
 * - the potential vorticity q = (d v + f) / (R h), f the Coriolis 2-form and
 *   R DecLib++'s declib::TriskR;
 * - Q(q) the energy-conserving potential vorticity flux of declib::TriskQ
 *   with centered edge values, which is skew for every q, and with q = 1
 *   satisfies d Q(1) = R d;
 * - sigma_a the edge value of a / h, the same diagonal matrix in the flux
 *   and in the gradient term.
 *
 * So <a, J b> = -<b, J a> exactly, and mass and the total of every density
 * are conserved. For densities a = c h with one constant c, a_t = c h_t and
 * q = 1 stays 1.
 *
 * Edge values (`transport.buoyancy`), used for S and for the passive densities:
 * - `ratio-of-means` (default): sigma = mean(a / |c|) / mean(h / |c|) over
 *   the two cells of the edge. With the thermal shallow water energy the
 *   gradient terms are then the discrete pressure force d(S h / 2) / h_e, and
 *   a state at rest with uniform S h over a flat bottom is steady to round-off.
 * - `mean-of-ratios`: sigma = mean(a / h), which conserves sum a^2 / h
 *   exactly in the semi-discrete system.
 * - `entropy-conserving`: mean(a / h) for every density but S, and for S the
 *   mean corrected to MoistShallowWaterEntropy::entropy_conserving_buoyancy(),
 *   which together conserve the total entropy of moist shallow water exactly
 *   in the semi-discrete system. Needs the entropy `moist-shallow-water`.
 *
 * YAML: `coriolis` (f, a number or a scalar profile; default 0), `transport`
 * (`buoyancy`).
 *
 * Both grid mappings; periodic rectilinear meshes only. The whole bracket is
 * one expression graph with exact first and second derivatives.
 *
 * Statistics: `mass_<a>` for every density, `total_vorticity` (sum of
 * d v + f), `potential_enstrophy` (sum of q^2 R h / 2) and, with a variable
 * S, `buoyancy_variance` (sum of S^2 / h). Diagnostic fields:
 * `potential_vorticity` and `relative_vorticity`, twisted 0-forms.
 */
class CurlFormBracket final : public PoissonBracket {
public:
    /// @brief Build from the bracket's block. @throws ConfigError on bad keys or a mesh it does not support.
    CurlFormBracket(std::shared_ptr<const DecContext> ctx, const Config& block);

    [[nodiscard]] std::string name() const override { return "curl-form"; }
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    void bind_entropy(const Entropy& S) override;
    /// @brief The bracket as expressions. It is linear in @p a and does not read @p frozen: its
    ///        coefficients q and sigma_a depend on the state only.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& frozen,
                                                       const GradientExprs& a) const override;
    void statistics(const State& x, StatsRow& row) const override;
    [[nodiscard]] std::vector<std::pair<std::string, declib::Form>> diagnostic_fields(const State& x) const override;

private:
    /// A density of the model other than h.
    struct Density {
        std::size_t index = 0;
        std::string name;
    };
    [[nodiscard]] declib::Expr absolute_vorticity(const StateExprs& x) const;  ///< d v + f, a straight 2-form
    [[nodiscard]] declib::Expr potential_vorticity(const StateExprs& x) const; ///< q, a twisted 0-form
    /// Edge values of the density @p q over h, as twisted (first) and straight (second) 1-forms.
    [[nodiscard]] std::pair<declib::Expr, declib::Expr> edge_ratio(const Density& q, const StateExprs& x) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    enum class EdgeValues { RatioOfMeans, MeanOfRatios, EntropyConserving } edge_values_ = EdgeValues::RatioOfMeans;
    const MoistShallowWaterEntropy* entropy_ = nullptr; // edge_values_ EntropyConserving
    std::unique_ptr<ScalarField> f_profile_;
    Real f_value_ = 0;

    std::size_t iv_ = 0, ih_ = 0;
    std::vector<Density> densities_;
    declib::OpPtr dv_, dF_, dB_;          // d on straight 1-forms, twisted 1-forms and straight 0-forms
    declib::OpPtr R_, to_vertices_, star_vorticity_; // R; straight 2-forms -> twisted 0-forms, values and star
    declib::NaryPtr Q_;                   // (q, F, v) -> Q(q) F
    declib::OpPtr to_centers_, to_twisted_; // densities -> straight 0-forms and straight -> twisted 1-forms, value by value
    declib::BilinearPtr mean_twisted_, mean_straight_; // (1, w) -> the signed mean of w over the cells of an edge
    std::unique_ptr<declib::Form> f_, inv_vol_, one_straight_, one_twisted_, sign_twisted_, sign_straight_;
    ScalarNodes stats_;
    mutable declib::ComposedPtr vorticity_graph_; // the diagnostic fields
};

} // namespace gemina
