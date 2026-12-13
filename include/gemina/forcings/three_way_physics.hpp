/**
 * @file three_way_physics.hpp
 * @brief Moist physics of the moist thermal shallow water equations (vapour, cloud, rain).
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/system/forcing.hpp"

namespace gemina {

class ThermalShallowWaterHamiltonian;

/**
 * @brief `three-way-physics`: condensation, evaporation and rain formation
 *        between the water densities Qv, Qc and Qr, with the latent heating
 *        of the entropy density S (DIMSWE's ThreeWayPhysics, unchanged).
 *
 * With h the depth, s = S/h, q_i = Q_i/h and b the topography of the
 * Hamiltonian, cell by cell:
 *
 *     q_sat = q0 H0 / (h + b) exp(20 (1 - s/g)),  gamma_v = 1 / (1 + 20 q_sat beta2 / g),  beta2 = g L,
 *     Dqv = max(0, gamma_v (qv - q_sat) / tau)                          (condensation),
 *     Dqc = min(qc / tau, max(0, gamma_v (q_sat - qv) / tau))           (evaporation),
 *     Dqr = min(max(0, gamma_r (qc - qprecip) / tau), max(0, qc / tau - Dqc))  (rain),
 *     Qv_t = h (Dqc - Dqv),  Qc_t = h (Dqv - Dqc - Dqr),  Qr_t = h Dqr,  S_t = h beta2 (Dqc - Dqv).
 *
 * The three water tendencies cancel cell by cell, so the total water
 * Qv + Qc + Qr is conserved to round-off. DIMSWE sets the relaxation time
 * tau to the time step of the forcing.
 *
 * YAML: `tau` (required), `gamma_r` (default 0.001), `qprecip` (1e-4), `L`
 * (10), `g` (9.80616), `q0` (0.002), `H0` (750), `initial_relative_humidity`
 * (unset). Needs the `moist-thermal-shallow-water` Hamiltonian.
 *
 * `initial_relative_humidity` r sets the initial vapour from the discrete
 * cell means, Qv_i = r h_i q_sat(h_i/|V_i| + b_i, S_i/h_i), in place of the
 * cell integral of the initial condition's h qv: then the physics starts at
 * exactly the requested saturation (with r = 1 no cell is supersaturated by
 * truncation error and nothing condenses in the first step).
 *
 * Statistics: `total_water`; `equivalent_buoyancy` = sum (S - beta2 Qv),
 * which the physics conserves cell by cell (S_t = beta2 Qv_t) and the
 * brackets conserve as totals, so it is conserved to round-off;
 * `total_cloud` and `total_rain`.
 */
class ThreeWayPhysics final : public Forcing {
public:
    /// @brief Build from the forcing's block. @throws ConfigError on bad parameters.
    ThreeWayPhysics(std::shared_ptr<const DecContext> ctx, const Config& block);

    [[nodiscard]] std::string name() const override { return "three-way-physics"; }
    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"h", "S", "Qv", "Qc", "Qr"}; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    /// @brief The physics as value-wise expressions of h, S, Qv and Qc (one fused chain per tendency).
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH) const override;
    void adjust_initial_state(State& x) const override;
    void statistics(Real t, const State& x, StatsRow& row) const override;

private:
    /// q_sat(h / |c| + b, S / h) as a value-wise node.
    [[nodiscard]] declib::Expr saturation(const declib::Expr& h, const declib::Expr& S) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Real tau_ = 0, gamma_r_ = 1e-3, qprecip_ = 1e-4, L_ = 10, g_ = 9.80616, q0_ = 0.002, H0_ = 750;
    Real initial_rh_ = -1; // < 0: keep the initial condition's vapour
    std::size_t ih_ = 0, iS_ = 0, iv_ = 0, ic_ = 0, ir_ = 0;
    const ThermalShallowWaterHamiltonian* H_ = nullptr;
    ScalarNodes stats_; // the totals as scalar graphs
};

} // namespace gemina
