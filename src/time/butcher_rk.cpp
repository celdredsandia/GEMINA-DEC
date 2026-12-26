#include "gemina/time/butcher_rk.hpp"

#include <algorithm>

#include <petscvec.h>

namespace gemina {

namespace {

/// y = x (same space).
void assign(State& y, const State& x) { VecCopy(x.global_vec(), y.global_vec()); }

/// y += a x.
void axpy(State& y, Real a, const State& x) { VecAXPY(y.global_vec(), a, x.global_vec()); }

} // namespace

ButcherRK::ButcherRK(Tableau tableau) : tableau_(std::move(tableau)), powers_(stage_powers(tableau_.A, tableau_.order))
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
    if (tableau_.shu_osher) step_shu_osher(system, x, t, dt);
    else step_butcher(system, x, t, dt);
}

void ButcherRK::step_butcher(const System& system, State& x, Real t, Real dt)
{
    const int s = tableau_.stages;
    for (int i = 0; i < s; ++i) {
        assign(*y_, x);
        for (int j = 0; j < i; ++j)
            if (tableau_.A[i][j] != 0) axpy(*y_, dt * tableau_.A[i][j], k_[j]);
        const Real ti = t + tableau_.c[i] * dt;
        system.begin_stage(t, dt, powers_[i]);
        system.constrain(ti, *y_);
        system.rhs(ti, *y_, k_[i]);
    }
    system.end_stage();
    for (int i = 0; i < s; ++i)
        if (tableau_.b[i] != 0) axpy(x, dt * tableau_.b[i], k_[i]);
    system.constrain(t + dt, x);
}

void ButcherRK::step_shu_osher(const System& system, State& x, Real t, Real dt)
{
    const auto& so = *tableau_.shu_osher;
    const int s = tableau_.stages;
    assign(u_[0], x);
    for (int i = 1; i <= s; ++i) {
        // F(u^(i-1)) is needed from here on; earlier ones are stored.
        const Real ti = t + tableau_.c[i - 1] * dt;
        system.begin_stage(t, dt, powers_[i - 1]);
        system.constrain(ti, u_[i - 1]);
        if (steps_by_euler()) system.set_euler_step(euler_[i - 1] * dt);
        system.rhs(ti, u_[i - 1], k_[i - 1]);
        VecZeroEntries(u_[i].global_vec());
        for (int k = 0; k < i; ++k) {
            if (so.alpha[i - 1][k] != 0) axpy(u_[i], so.alpha[i - 1][k], u_[k]);
            if (so.beta[i - 1][k] != 0) axpy(u_[i], dt * so.beta[i - 1][k], k_[k]);
        }
    }
    system.end_stage();
    assign(x, u_[s]);
    system.constrain(t + dt, x);
}

} // namespace gemina
