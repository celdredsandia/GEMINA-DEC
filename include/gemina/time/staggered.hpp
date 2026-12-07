/**
 * @file staggered.hpp
 * @brief Staggered (Yee-type) integrators for partitioned systems x_0' = f_0(x_1), x_1' = f_1(x_0).
 *
 * Group 0 is advanced by "kicks" (x_0 += c dt f_0(x_1)) and group 1 by
 * "drifts" (x_1 += d dt f_1(x_0)). For Maxwell, group 0 is B and group 1 is D.
 * Every method here keeps the caller's state synchronized: after a step both
 * groups are at the same time level. Methods that internally hold a
 * half-step-offset group restart themselves when the time, the step or the
 * state changes behind their back.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/system/metriplectic.hpp"
#include "gemina/time/integrator.hpp"

namespace gemina {

/// @brief The PartitionedSystem behind @p system. @throws ConfigError (naming @p path) if it has none.
const PartitionedSystem& require_partitioned(const System& system, const std::string& method, const std::string& path);

/**
 * @brief Remembers the state an integrator left behind, so the next step can
 *        tell whether it continues the same trajectory.
 *
 * Holds a reference on the state's vector, so the vector cannot be freed and
 * its address reused while the key lives.
 */
class StepKey {
public:
    StepKey() = default;
    StepKey(const StepKey&) = delete;
    StepKey& operator=(const StepKey&) = delete;
    ~StepKey();
    /// @brief Record that @p x was left at time @p t by steps of @p dt on @p system.
    void record(const System& system, const State& x, Real t, Real dt);
    /// @brief True when @p x is the state recorded, untouched, at time @p t, with the same @p dt and @p system.
    [[nodiscard]] bool matches(const System& system, const State& x, Real t, Real dt) const;
    /// @brief True when @p x is the state recorded, untouched, on @p system (whatever the time and step).
    [[nodiscard]] bool matches_state(const System& system, const State& x) const;
    /// @brief Forget the recorded state.
    void clear();

private:
    Vec vec_ = nullptr;
    PetscObjectState state_ = 0;
    const System* system_ = nullptr;
    Real t_ = 0, dt_ = 0;
};

/// @brief A splitting method: a sequence of kicks and drifts with their coefficients.
struct SplittingScheme {
    std::string name;
    std::string description;
    int order = 2;
    /// @brief (group, coefficient) pairs, applied in order; group 0 = kick, 1 = drift.
    std::vector<std::pair<int, Real>> substeps;
    /// @brief Largest stable omega dt on the harmonic oscillator.
    Real stability = 0;
    /**
     * @brief Coefficients of the conserved quadratic form (empty unless the scheme is symmetric).
     *
     * On a linear system the scheme conserves exactly
     * 1/2 <x_0, beta(L_0) x_0>_H + 1/2 <x_1, gamma(L_1) x_1>_H with
     * L_g = -dt^2 f_g f_{1-g} and <u, v>_H = <u, dH(v)>; shadow_kick holds
     * beta_k and shadow_drift gamma_k, lowest power first (see shadow_polynomials()).
     */
    std::vector<Real> shadow_kick, shadow_drift;
};

/**
 * @brief The polynomials of the quadratic form a kick-drift sequence conserves on q' = p, p' = -q.
 *
 * The step matrix [[a, b], [c, d]] on (q, p) (q drifted, p kicked) at h =
 * omega dt has det 1. A symmetric sequence has a = d, and then
 * Q = -c(h)/h q^2 + b(h)/h p^2 is invariant. Returns false (and leaves the
 * outputs empty) when a != d. @p kick receives the coefficients of b(h)/h and
 * @p drift those of -c(h)/h, as polynomials in h^2; both start with 1.
 */
bool shadow_polynomials(const std::vector<std::pair<int, Real>>& substeps, std::vector<Real>& kick,
                        std::vector<Real>& drift);

/// @brief Coefficients a_1..a_m of a symmetric composition of a symmetric second-order method.
struct CompositionTable {
    std::string name;
    std::string description;
    int order = 4;
    std::vector<Real> weights;
};

/// @brief Names of the symmetric composition tables (yoshida4, suzuki4, yoshida6, kahan-li6, kahan-li8).
[[nodiscard]] std::vector<std::string> composition_table_names();
/// @brief The symmetric composition table @p name. @throws Error if unknown.
[[nodiscard]] CompositionTable composition_table(const std::string& name);
/// @brief Names of the splitting schemes (stormer-verlet, the compositions of it, blanes-moan-prk4/6).
[[nodiscard]] std::vector<std::string> splitting_scheme_names();
/// @brief The splitting scheme @p name. @throws Error if unknown.
[[nodiscard]] SplittingScheme splitting_scheme(const std::string& name);
/// @brief Largest omega dt (searched up to @p upper) for which the kick-drift sequence is stable on q' = p, p' = -q.
[[nodiscard]] Real oscillator_stability(const std::vector<std::pair<int, Real>>& substeps, Real upper = 8);

/**
 * @brief A kick-drift splitting method on a partitioned system.
 *
 * The last kick of a step and the first kick of the next use the same x_1,
 * so the tendency is reused (first same as last): Störmer-Verlet costs one
 * evaluation of each group per step.
 */
class SplittingIntegrator final : public Integrator {
public:
    explicit SplittingIntegrator(SplittingScheme scheme);
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return scheme_.name; }
    [[nodiscard]] Real stability_hint() const override { return scheme_.stability; }
    void check(const System& system, const std::string& path) const override;
    /// @brief Adds `shadow_energy` on linear systems when the scheme is symmetric.
    void state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const override;
    /// @brief The conserved quadratic form at @p x for step @p dt. @throws Error if the system is not linear.
    [[nodiscard]] Real shadow_energy(const System& system, const State& x, Real dt) const;
    /// @brief The scheme.
    [[nodiscard]] const SplittingScheme& scheme() const noexcept { return scheme_; }

private:
    SplittingScheme scheme_;
    std::unique_ptr<State> f_[2];
    bool valid_[2] = {false, false};
    StepKey key_;
};

/**
 * @brief A symmetric composition of any symmetric one-step integrator:
 *        x <- Phi_{a_m dt} ... Phi_{a_1 dt} x.
 *
 * Used to raise the order of the energy-conserving methods; compositions of
 * Störmer-Verlet are SplittingIntegrators instead, which fuse adjacent kicks.
 */
class SymmetricComposition final : public Integrator {
public:
    SymmetricComposition(CompositionTable table, std::unique_ptr<Integrator> base);
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return table_.name + "(" + base_->name() + ")"; }
    void check(const System& system, const std::string& path) const override { base_->check(system, path); }
    void statistics(StatsRow& row) const override { base_->statistics(row); }

private:
    CompositionTable table_;
    std::unique_ptr<Integrator> base_;
};

/**
 * @brief Staggered Adams-Bashforth of order 3 or 4.
 *
 * Internally x_1 lives at integer and x_0 at half-integer times:
 * x_1^{n+1} = x_1^n + dt sum_k beta_k f_1(x_0^{n+1/2-k}),
 * x_0^{n+3/2} = x_0^{n+1/2} + dt sum_k beta_k f_0(x_1^{n+1-k}),
 * and the caller's x_0^{n+1} is extrapolated back from x_0^{n+3/2} with the
 * same history. Two evaluations per step. The history is started with
 * half-steps of a sixth-order composition, backward and forward from the
 * initial time.
 */
class StaggeredAdamsBashforth final : public Integrator {
public:
    explicit StaggeredAdamsBashforth(int order);
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "staggered-ab"; }
    [[nodiscard]] Real stability_hint() const override;
    void check(const System& system, const std::string& path) const override;
    /// @brief Coefficients beta_k (k = 0 newest).
    [[nodiscard]] const std::vector<Real>& beta() const noexcept { return beta_; }
    /// @brief Coefficients gamma_k of the synchronizing extrapolation.
    [[nodiscard]] const std::vector<Real>& gamma() const noexcept { return gamma_; }

private:
    void start(const PartitionedSystem& ps, const State& x, Real dt);

    int order_;
    std::vector<Real> beta_, gamma_;
    std::unique_ptr<State> y_;        // (x_0^{n+1/2}, x_1^n)
    std::vector<State> h0_, h1_;      // f_0(x_1^{n-k}), f_1(x_0^{n+1/2-k}), newest first
    StepKey key_;
};

/**
 * @brief Fourth-order modified-equation leapfrog for linear partitioned systems.
 *
 * Leapfrog with the third derivatives added from the equation itself
 * (Lax-Wendroff / Cauchy-Kowalevski): x_1^{n+1} = x_1^n + dt (A_1 + dt^2/24 A_1 A_0 A_1) x_0^{n+1/2},
 * and likewise for x_0. Six evaluations per step. On an oscillator it is
 * leapfrog with omega dt replaced by h (1 - h^2/24), h = omega dt.
 */
class ModifiedEquationLeapfrog final : public Integrator {
public:
    ModifiedEquationLeapfrog() = default;
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "leapfrog-me4"; }
    [[nodiscard]] Real stability_hint() const override;
    void check(const System& system, const std::string& path) const override;
    /**
     * @brief Adds `shadow_energy` = 1/2 <x_1^n, x_1^n>_H + 1/2 <x_0^{n+1/2}, x_0^{n-1/2}>_H,
     *        from the internal half-step state (or the one the next step would start from).
     */
    void state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const override;

private:
    void allocate(const State& x);
    /// x_0^{1/2} from the synchronized @p x, by the Taylor series a fresh start uses (written to group 0 of @p y).
    void start_half_step(const PartitionedSystem& ps, const State& x, Real dt, State& y) const;

    std::unique_ptr<State> y_, a_, b_, c_;
    StepKey key_;
};

/// @brief Register stormer-verlet, leapfrog, composition, staggered-ab and leapfrog-me4.
void register_staggered_integrators();

} // namespace gemina
