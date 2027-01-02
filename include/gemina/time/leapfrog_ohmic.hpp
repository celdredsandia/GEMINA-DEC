/**
 * @file leapfrog_ohmic.hpp
 * @brief Störmer-Verlet for Maxwell's equations in conductors.
 */
#pragma once

#include <memory>
#include <string>

#include "gemina/discrete/absorbing_boundary.hpp"
#include "gemina/functionals/electric_step.hpp"
#include "gemina/time/integrator.hpp"
#include "gemina/time/staggered.hpp"

namespace gemina {

/**
 * @brief `leapfrog-ohmic`: Störmer-Verlet with half steps of B, whose step of D solves the conduction together with the
 *        curl of H.
 *
 *     B^(n+1/2) = B^n - dt/2 d E^n,
 *     D' = d H^(n+1/2) - J_ext - sigma star E   over dt, H and J_ext frozen at the middle,
 *     B^(n+1) = B^(n+1/2) - dt/2 d E^(n+1).
 *
 * For the terms `model` and `dissipative-em` (DissipativeEM::advance_electric()), which take the
 * lost field energy to the entropy. A split step (`exact-ohmic`) loses E in each step of a good conductor, and with it the diffusion of
 * B; here E tends to curl H / sigma, so B diffuses. With z = sigma dt / eps and a frequency w of the lossless equations:
 *
 * - `conduction: midpoint` (default), the semi-implicit Yee step. Stable for w dt < 2 as without losses, for any z. The field
 *   energy with <B^(n+1/2), B^(n-1/2)> for the magnetic part, plus the internal energy, is conserved to round-off
 *   (`shadow_energy`). Second order uniformly in z for fields that vary slowly; where z > 2 the parts of E that do not belong to
 *   the diffusion decay with alternating signs, by (1 - z/2) / (1 + z/2) in a step.
 * - `conduction: exact` solves D' = a - r D exactly, r = sigma / eps, so that these parts decay as exp(-z). It is the
 *   midpoint step with a permittivity (z/2) coth(z/2) times as large, so it is stable wherever that one is; but for large z this
 *   permittivity holds E half a step behind curl H / sigma, and the diffusion of B is of first order in dt.
 *
 * With open faces the step of D takes the waves that leave, -K E (AbsorbingBoundary), in the same implicit way, and those that
 * enter at the middle of the step; then it needs no conductor, and the limit w dt < 2 stays. `shadow_energy` falls by
 * dt E^T K E in a step without incoming waves, E the mean of the ends.
 *
 * The other losses are implicit in the same way. Magnetization relaxation belongs to the step of D. Polarization relaxation is a
 * loss of B: then D takes the half steps and B the whole one (DissipativeEM::advance_magnetic()), and `shadow_energy` has the product
 * <D^(n+1/2), D^(n-1/2)>. Heat conduction leaves the fields alone and advances the temperatures with the heat of the losses
 * (HeatStep). Not covered: losses of both fields at once, and the thermoelectric effect.
 *
 * Forcings that depend on the time alone take part at the middle of the step, as in the staggered methods.
 */
class LeapfrogOhmic final : public Integrator {
public:
    /// @brief Build from the method's block, with the key `conduction`. @throws ConfigError on other keys or values.
    explicit LeapfrogOhmic(const Config& block);
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "leapfrog-ohmic"; }
    [[nodiscard]] Real stability_hint() const override { return 2; }
    [[nodiscard]] bool uses_tendency() const override { return false; }
    void check(const System& system, const std::string& path) const override;
    /// @brief Adds `shadow_energy`, the energy that the step conserves but for what crosses open faces, with `conduction: midpoint` and no forcing.
    void state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const override;

private:
    /// The step of D without a conductor: the source @p a and the waves that leave.
    void radiate(const DecContext& ctx, const MaxwellHamiltonian& H, const AbsorbingBoundary& open, const declib::Form& a, Real dt, declib::Form& D);

    std::unique_ptr<ElectricStep> field_; // of radiate()
    declib::ComposedPtr graph_;
    Conduction how_ = Conduction::Midpoint;
    std::unique_ptr<State> fB_, fD_; // the tendencies of the two groups
    bool valid_ = false;             // fB_ is that of the recorded state
    StepKey key_;
};

/// @brief Register `leapfrog-ohmic`.
void register_leapfrog_ohmic();

} // namespace gemina
