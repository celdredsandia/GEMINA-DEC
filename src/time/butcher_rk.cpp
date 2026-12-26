#include "gemina/time/butcher_rk.hpp"

#include <algorithm>

namespace gemina {

namespace {

/// The tendency outside a step is that without the limiter, also after an exception.
class EulerSteps {
public:
    explicit EulerSteps(const System& system) : system_(system) {}
    ~EulerSteps() { system_.set_euler_step(0); }
    EulerSteps(const EulerSteps&) = delete;
    EulerSteps& operator=(const EulerSteps&) = delete;
    void set(Real dt) const { system_.set_euler_step(dt); }

private:
    const System& system_;
};

} // namespace

ButcherRK::ButcherRK(Tableau tableau, bool close_energy)
    : tableau_(std::move(tableau)), powers_(stage_powers(tableau_.A, tableau_.order)), close_energy_(close_energy)
{
    if (!tableau_.shu_osher) return;
    // u^(i) = sum_k alpha_ik (u^(k) + dt beta_ik / alpha_ik F(u^(k)))
    const auto& so = *tableau_.shu_osher;
    std::vector<Real> step(so.alpha.size(), 0.0);
    for (std::size_t i = 0; i < so.alpha.size(); ++i)
        for (std::size_t k = 0; k <= i; ++k) {
            const Real alpha = so.alpha[i][k], beta = so.beta[i][k];
            if (alpha < 0 || beta < 0 || (beta > 0 && alpha == 0)) return;
            if (beta > 0) step[k] = std::max(step[k], beta / alpha);
        }
    euler_ = std::move(step);
}

void ButcherRK::check(const System& system, const std::string& path) const
{
    if (!close_energy_) return;
    const auto target = metriplectic_target(system);
    const std::string key = name() + ".close_energy";
    if (!target.system || !target.system->can_close_energy())
        throw ConfigError(path, key + ": velocity is for the shallow water models");
    if (!target.terms.at(0)) throw ConfigError(path, key + ": velocity needs the 'model' term in its group");
    if (system.variables().context().has_open_boundaries())
        throw ConfigError(path, key + ": velocity is not possible with open boundaries, through which energy flows");
}

void ButcherRK::statistics(StatsRow& row) const
{
    if (close_energy_) row.add("energy_closure", closure_, Unit::one());
}

void ButcherRK::add_work(Real dt, const State& u, Real t)
{
    if (!force_) {
        force_ = std::make_unique<State>(u.space_ptr()->zeros());
        grad_ = std::make_unique<Gradient>(sys_->variables().make_gradient());
    }
    sys_->rhs_terms(t, u, *force_, forcing_terms_);
    sys_->energy_gradient(u, *grad_);
    work_ += dt * sys_->pair(*force_, *grad_);
    if (tape_) sys_->record_work(dt, *force_, *grad_, *target_);
}

void ButcherRK::allocate(const State& x)
{
    if (!k_.empty() && k_[0].space().same_type_as(x.space())) return;
    k_.clear();
    u_.clear();
    const int s = tableau_.stages;
    for (int i = 0; i < s; ++i) k_.push_back(x.space_ptr()->zeros());
    if (tableau_.shu_osher)
        for (int i = 0; i <= s; ++i) u_.push_back(x.space_ptr()->zeros());
    y_ = std::make_unique<State>(x.space_ptr()->zeros());
}

void ButcherRK::step(const System& system, State& x, Real t, Real dt)
{
    allocate(x);
    const Recording recording(system, tape_);
    Real target = 0;
    if (close_energy_) {
        const auto of = metriplectic_target(system);
        if (!of.system) throw Error(name() + ".close_energy needs a metriplectic model");
        sys_ = of.system;
        forcing_terms_ = of.brackets_only ? std::vector<bool>{} : sys_->forcing_terms(of.terms);
        target = sys_->energy(x);
        if (tape_) {
            if (!target_) target_ = std::make_unique<declib::Form>(sys_->make_number());
            sys_->record_energy(x, *target_);
        }
    }
    work_ = 0;
    if (tableau_.shu_osher) step_shu_osher(system, x, t, dt);
    else step_butcher(system, x, t, dt);
    if (!close_energy_) return;
    closure_ = sys_->close_energy(target + work_, x, target_.get());
    system.constrain(t + dt, x);
}

void ButcherRK::step_butcher(const System& system, State& x, Real t, Real dt)
{
    const int s = tableau_.stages;
    for (int i = 0; i < s; ++i) {
        assign(tape_, *y_, x);
        for (int j = 0; j < i; ++j)
            if (tableau_.A[i][j] != 0) axpy(tape_, *y_, dt * tableau_.A[i][j], k_[j]);
        const Real ti = t + tableau_.c[i] * dt;
        system.begin_stage(t, dt, powers_[i]);
        system.constrain(ti, *y_);
        system.rhs(ti, *y_, k_[i]);
    }
    system.end_stage();
    for (int i = 0; i < s; ++i)
        if (tableau_.b[i] != 0) axpy(tape_, x, dt * tableau_.b[i], k_[i]);
    system.constrain(t + dt, x);
}

void ButcherRK::step_shu_osher(const System& system, State& x, Real t, Real dt)
{
    const auto& so = *tableau_.shu_osher;
    const int s = tableau_.stages;
    const EulerSteps euler(system);
    assign(tape_, u_[0], x);
    for (int i = 1; i <= s; ++i) {
        // F(u^(i-1)) is needed from here on; earlier ones are stored.
        const Real ti = t + tableau_.c[i - 1] * dt;
        system.begin_stage(t, dt, powers_[i - 1]);
        system.constrain(ti, u_[i - 1]);
        if (close_energy_ && !forcing_terms_.empty()) add_work(dt * tableau_.b[i - 1], u_[i - 1], ti);
        if (steps_by_euler()) euler.set(euler_[i - 1] * dt);
        system.rhs(ti, u_[i - 1], k_[i - 1]);
        clear(tape_, u_[i]);
        for (int k = 0; k < i; ++k) {
            if (so.alpha[i - 1][k] != 0) axpy(tape_, u_[i], so.alpha[i - 1][k], u_[k]);
            if (so.beta[i - 1][k] != 0) axpy(tape_, u_[i], dt * so.beta[i - 1][k], k_[k]);
        }
    }
    system.end_stage();
    assign(tape_, x, u_[s]);
    system.constrain(t + dt, x);
}

} // namespace gemina
