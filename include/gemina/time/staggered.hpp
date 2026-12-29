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
     * @brief Whether a forcing is taken at the other group's time instead of the middle of its substep.
     *
     * With the times as unknowns, (x_g, t_g)' = (f_g(x_{1-g}) + r_g(t_{1-g}), 1) is again a partitioned system, so a
     * splitting keeps its order. In a composition of Störmer-Verlet steps the middle of the substep does too.
     */
    bool forcing_at_other_time = false;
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
/// @brief @p scheme with the roles of the groups exchanged (kicks become drifts and drifts kicks).
[[nodiscard]] SplittingScheme swap_groups(SplittingScheme scheme);
/// @brief Largest omega dt (searched up to @p upper) for which the kick-drift sequence is stable on q' = p, p' = -q.
[[nodiscard]] Real oscillator_stability(const std::vector<std::pair<int, Real>>& substeps, Real upper = 8);

/**
 * @brief A kick-drift splitting method on a partitioned system.
 *
 * The last kick of a step and the first kick of the next use the same x_1,
 * so the tendency is reused (first same as last): Störmer-Verlet costs one
 * evaluation of each group per step.
 *
 * By default the scheme's kicks (its outer, half-step substeps for
 * Störmer-Verlet) act on group 0. Given @p half_steps, the name of a
 * variable, they act on that variable's group instead: for Maxwell,
 * `half_steps: D` gives drift-kick-drift Störmer-Verlet with half steps of D.
 */
class SplittingIntegrator final : public Integrator {
public:
    /// @param half_steps_path the config path of `half_steps`, for errors.
    explicit SplittingIntegrator(SplittingScheme scheme, std::string half_steps = "", std::string half_steps_path = "");
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return scheme_.name; }
    [[nodiscard]] Real stability_hint() const override { return scheme_.stability; }
    void check(const System& system, const std::string& path) const override;
    /// @brief Adds `shadow_energy` on linear systems when the scheme is symmetric.
    void state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const override;
    /// @brief The conserved quadratic form at @p x for step @p dt. @throws Error if the system is not linear.
    [[nodiscard]] Real shadow_energy(const System& system, const State& x, Real dt) const;
    /// @brief The scheme, in terms of group 0 (kicks) and group 1 (drifts).
    [[nodiscard]] const SplittingScheme& scheme() const noexcept { return scheme_; }

private:
    /// The scheme as applied to @p system: swapped when the half-step variable is in group 1.
    [[nodiscard]] const SplittingScheme& active(const System& system) const;

    SplittingScheme scheme_, swapped_;
    std::string half_steps_, half_steps_path_;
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
 * @brief The Yee scheme: leapfrog with one group stored half a step ahead.
 *
 * The run's state holds x_f^n and x_h^{n+1/2}, where x_h is the half-step
 * group (group 0 by default, B for Maxwell; or the group of the variable
 * named by `half_steps`) and x_f the other:
 * x_f^{n+1} = x_f^n + dt f_f(x_h^{n+1/2}), x_h^{n+3/2} = x_h^{n+1/2} + dt f_h(x_f^{n+1}).
 * Two evaluations per step, no synchronization. On a fresh start (or when
 * the time, the step or the state changed behind its back) the state is
 * taken as synchronized and x_h is first moved half a step forward. So
 * after a step, x_h and the statistics computed from it (energy, error_B)
 * are dt/2 ahead of the run's time; the conserved `shadow_energy` accounts
 * for the offset.
 *
 * With order 4 (linear systems only) the tendencies are those of the
 * modified-equation leapfrog, f_g -> (1 - dt^2/24 L_g) f_g with
 * L_g = -f_g f_{1-g} (six evaluations per step), and a fresh start moves x_h
 * forward by the third-order Taylor series in the equation's derivatives.
 * Time-only forcings keep order 4 through their time derivatives (see
 * ModifiedEquationLeapfrog).
 */
class YeeIntegrator final : public Integrator {
public:
    /// @param half_steps_path the config path of `half_steps`, for errors.
    explicit YeeIntegrator(std::string half_steps = "", std::string half_steps_path = "", int order = 2);
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "yee"; }
    [[nodiscard]] Real stability_hint() const override;
    void check(const System& system, const std::string& path) const override;
    /// @brief Adds `shadow_energy` = 1/2 <x_f^n, x_f^n>_H + 1/2 <x_h^{n+1/2}, x_h^{n-1/2}>_H on linear systems.
    void state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const override;

private:
    [[nodiscard]] std::size_t half_group(const System& system) const;

    std::string half_steps_, half_steps_path_;
    int order_ = 2;
    std::unique_ptr<State> f_;
    StepKey key_;
};

/**
 * @brief Fourth-order Störmer-Verlet: the fourth-order Yee scheme split into
 *        half steps, with a synchronized state (linear systems only).
 *
 * With x_h the half-step group (group 0, or that of `half_steps`), x_f the
 * other, W_g = 1 - dt^2/24 L_g and C = 1 - dt^2/8 L_h:
 * x_h^{n+1/2} = C x_h^n + dt/2 W_h f_h(x_f^n),
 * x_f^{n+1} = x_f^n + dt W_f f_f(x_h^{n+1/2}),
 * C x_h^{n+1} = x_h^{n+1/2} + dt/2 W_h f_h(x_f^{n+1}).
 * The staggered values are exactly those of the fourth-order Yee scheme,
 * and C x_h^n is their average (x_h^{n+1/2} + x_h^{n-1/2}) / 2, which is
 * x_h(t^n) + dt^2/8 x_h'' + O(dt^4); without C the synchronized x_h would be
 * only second order. C is inverted by fixed-point iteration, which converges
 * for omega dt < 2 sqrt(2), the method's stability limit here.
 * With a time-only forcing x' = f(x) + r(t) the half steps are the Taylor
 * series in the forced equation, forward from t^n and back from t^{n+1}
 * (whose terms in r, r', r'' join the right side of the C equation), and
 * x_f takes the forced midpoint update of ModifiedEquationLeapfrog, so the
 * method stays fourth order.
 * Statistics: `solver_iterations` of the last step's inversion.
 */
class StormerVerlet4 final : public Integrator {
public:
    /// @param half_steps_path the config path of `half_steps`, for errors.
    explicit StormerVerlet4(std::string half_steps = "", std::string half_steps_path = "");
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "stormer-verlet-4"; }
    [[nodiscard]] Real stability_hint() const override;
    void check(const System& system, const std::string& path) const override;
    void statistics(StatsRow& row) const override;
    /// @brief Adds `shadow_energy` = 1/2 <x_f, x_f>_H + 1/2 <x_h^{n+1/2}, x_h^{n-1/2}>_H.
    void state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const override;

private:
    [[nodiscard]] std::size_t half_group(const System& system) const;

    std::string half_steps_, half_steps_path_;
    int iterations_ = 0;
};

/**
 * @brief Fourth-order modified-equation leapfrog for linear partitioned systems.
 *
 * Leapfrog with the third derivatives added from the equation itself
 * (Lax-Wendroff / Cauchy-Kowalevski): x_1^{n+1} = x_1^n + dt (A_1 + dt^2/24 A_1 A_0 A_1) x_0^{n+1/2},
 * and likewise for x_0. Six evaluations per step. On an oscillator it is
 * leapfrog with omega dt replaced by h (1 - h^2/24), h = omega dt.
 *
 * Time-only forcings (Forcing::staggered()) x' = f(x) + r(t) keep the
 * order: each update gets h (r + h^2/24 (f_u f_v r_u + f_u r_v' + r_u'')) at
 * the midpoint of its interval, from the forcing's time derivatives
 * (Forcing::derivative()), and the Taylor series of the start and the
 * output synchronization take the forcing's terms too.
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
    /// x_0^{1/2} from the synchronized @p x at time @p t, by the Taylor series a fresh start uses (@p y = x with it).
    void start_half_step(const PartitionedSystem& ps, const State& x, Real t, Real dt, State& y) const;

    std::unique_ptr<State> y_;
    StepKey key_;
};

/// @brief Register stormer-verlet, yee, composition and leapfrog-me4.
void register_staggered_integrators();

} // namespace gemina
