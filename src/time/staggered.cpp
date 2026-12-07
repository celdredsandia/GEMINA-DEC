#include "gemina/time/staggered.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>

#include <petscvec.h>

#include "gemina/time/energy_conserving.hpp"

namespace gemina {

namespace {

/// y_g += a f_g over the variables of a group.
void group_axpy(State& y, const std::vector<std::size_t>& idx, Real a, const State& f)
{
    for (const std::size_t i : idx) y[i].axpy(a, f[i]);
}

/// y_g = x_g over the variables of a group.
void group_assign(State& y, const std::vector<std::size_t>& idx, const State& x)
{
    for (const std::size_t i : idx) VecCopy(x[i].global_vec(), y[i].global_vec());
}

/// Solve the small dense system M c = r by Gaussian elimination with partial pivoting.
std::vector<Real> solve_dense(std::vector<std::vector<Real>> M, std::vector<Real> r)
{
    const std::size_t n = r.size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t piv = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(M[i][k]) > std::abs(M[piv][k])) piv = i;
        std::swap(M[k], M[piv]);
        std::swap(r[k], r[piv]);
        for (std::size_t i = k + 1; i < n; ++i) {
            const Real f = M[i][k] / M[k][k];
            for (std::size_t j = k; j < n; ++j) M[i][j] -= f * M[k][j];
            r[i] -= f * r[k];
        }
    }
    std::vector<Real> c(n);
    for (std::size_t k = n; k-- > 0;) {
        Real s = r[k];
        for (std::size_t j = k + 1; j < n; ++j) s -= M[k][j] * c[j];
        c[k] = s / M[k][k];
    }
    return c;
}

/// Weights w_k (k = 0..p-1) with sum_k w_k (-k)^m = integral of s^m over [lo, hi], m = 0..p-1.
std::vector<Real> backward_weights(int p, Real lo, Real hi)
{
    std::vector<std::vector<Real>> M(p, std::vector<Real>(p));
    std::vector<Real> r(p);
    for (int m = 0; m < p; ++m) {
        for (int k = 0; k < p; ++k) M[m][k] = std::pow(static_cast<Real>(-k), m);
        r[m] = (std::pow(hi, m + 1) - std::pow(lo, m + 1)) / (m + 1);
    }
    return solve_dense(std::move(M), std::move(r));
}

/// Kick-drift sequence of a symmetric composition of Störmer-Verlet with weights a.
std::vector<std::pair<int, Real>> compose_verlet(const std::vector<Real>& a)
{
    std::vector<std::pair<int, Real>> seq;
    seq.emplace_back(0, a.front() / 2);
    for (std::size_t i = 0; i < a.size(); ++i) {
        seq.emplace_back(1, a[i]);
        seq.emplace_back(0, i + 1 < a.size() ? (a[i] + a[i + 1]) / 2 : a[i] / 2);
    }
    return seq;
}

/// Alternate kicks (outer) and drifts (inner): kick b_1, drift a_1, ..., drift a_m, kick b_{m+1}.
std::vector<std::pair<int, Real>> interleave(const std::vector<Real>& kicks, const std::vector<Real>& drifts)
{
    std::vector<std::pair<int, Real>> seq;
    for (std::size_t i = 0; i < drifts.size(); ++i) {
        seq.emplace_back(0, kicks[i]);
        seq.emplace_back(1, drifts[i]);
    }
    seq.emplace_back(0, kicks.back());
    return seq;
}

/// A palindrome from its first half and its center.
std::vector<Real> mirror(std::vector<Real> half, std::optional<Real> center)
{
    std::vector<Real> out = half;
    if (center) out.push_back(*center);
    out.insert(out.end(), half.rbegin(), half.rend());
    return out;
}

} // namespace

// ---------------------------------------------------------------- partitioned systems

const PartitionedSystem& require_partitioned(const System& system, const std::string& method, const std::string& path)
{
    const auto* ps = dynamic_cast<const PartitionedSystem*>(&system);
    if (!ps) throw ConfigError(path, method + " needs a partitioned system (two groups, each driven by the other)");
    if (!ps->is_partitioned()) throw ConfigError(path, method + " needs a partitioned system: " + ps->partition_obstacle());
    return *ps;
}

namespace {

/// The PartitionedSystem behind a system that check() accepted.
const PartitionedSystem& partitioned(const System& system)
{
    const auto* ps = dynamic_cast<const PartitionedSystem*>(&system);
    if (!ps || !ps->is_partitioned()) throw Error("staggered integrator: the system is not partitioned");
    return *ps;
}

/// Group (0 or 1) of the variable @p name, or -1 when it is in neither.
int group_of_variable(const System& system, const PartitionedSystem& ps, const std::string& name)
{
    if (!system.variables().contains(name)) return -1;
    const std::size_t i = system.variables().index(name);
    for (int g = 0; g < 2; ++g)
        if (std::find(ps.group(g).begin(), ps.group(g).end(), i) != ps.group(g).end()) return g;
    return -1;
}

/// Check that @p name (if given) names a variable of one of the groups.
void check_half_steps(const System& system, const PartitionedSystem& ps, const std::string& name, const std::string& path)
{
    if (name.empty() || group_of_variable(system, ps, name) >= 0) return;
    std::string vars;
    for (int g = 0; g < 2; ++g)
        for (const std::size_t i : ps.group(g)) vars += (vars.empty() ? "" : ", ") + system.variables()[i].name;
    throw ConfigError(path, "'" + name + "' is not a variable of the partitioned system (" + vars + ")");
}

/// The metriplectic system behind a linear partitioned @p system, whose shadow energy is defined; else null.
const MetriplecticSystem* shadow_target(const System& system)
{
    const auto* ps = dynamic_cast<const PartitionedSystem*>(&system);
    if (!ps || !ps->is_partitioned() || !ps->is_linear()) return nullptr;
    const MetriplecticTarget target = metriplectic_target(system);
    return target.brackets_only ? target.system : nullptr;
}

/// <u_g, dH(v_g)>, the symmetric bilinear form of the (quadratic) Hamiltonian on group g.
Real group_form(const MetriplecticSystem& ms, const PartitionedSystem& ps, std::size_t g, const State& u, const State& v)
{
    State ug = u.space_ptr()->zeros(), vg = u.space_ptr()->zeros();
    group_assign(ug, ps.group(g), u);
    group_assign(vg, ps.group(g), v);
    Gradient dH = ms.variables().make_gradient();
    ms.energy_gradient(vg, dH);
    return ms.pair(ug, dH);
}

/// Group g of @p out = p(L_g) v_g with L_g = -dt^2 f_g f_{1-g}, by Horner's rule (coefficients lowest power first).
void apply_polynomial(const PartitionedSystem& ps, std::size_t g, const std::vector<Real>& coef, Real dt, const State& v,
                      State& out)
{
    const auto& G = ps.group(g);
    State w = v.space_ptr()->zeros(), tmp = v.space_ptr()->zeros(), lw = v.space_ptr()->zeros();
    group_axpy(w, G, coef.back(), v);
    for (std::size_t k = coef.size() - 1; k-- > 0;) {
        ps.group_tendency(1 - g, w, tmp);
        ps.group_tendency(g, tmp, lw);
        for (const std::size_t i : G) VecScale(lw[i].global_vec(), -dt * dt);
        group_axpy(lw, G, coef[k], v);
        group_assign(w, G, lw);
    }
    group_assign(out, G, w);
}

} // namespace

// ---------------------------------------------------------------- StepKey

StepKey::~StepKey() { clear(); }

void StepKey::clear()
{
    if (vec_) VecDestroy(&vec_);
    vec_ = nullptr;
    system_ = nullptr;
}

void StepKey::record(const System& system, const State& x, Real t, Real dt)
{
    Vec v = x.global_vec();
    if (v != vec_) {
        clear();
        PetscObjectReference(reinterpret_cast<PetscObject>(v));
        vec_ = v;
    }
    state_ = x.state();
    system_ = &system;
    t_ = t;
    dt_ = dt;
}

bool StepKey::matches(const System& system, const State& x, Real t, Real dt) const
{
    return matches_state(system, x) && dt == dt_ && std::abs(t - t_) <= 1e-8 * std::abs(dt);
}

bool StepKey::matches_state(const System& system, const State& x) const
{
    return vec_ && vec_ == x.global_vec() && system_ == &system && x.state() == state_;
}

// ---------------------------------------------------------------- tables

std::vector<std::string> composition_table_names() { return {"yoshida4", "suzuki4", "yoshida6", "kahan-li6", "kahan-li8"}; }

CompositionTable composition_table(const std::string& name)
{
    if (name == "yoshida4") {
        const Real w1 = 1 / (2 - std::cbrt(2.0)), w0 = -std::cbrt(2.0) * w1;
        return {name, "Yoshida (1990) triple jump, 3 stages, order 4", 4, {w1, w0, w1}};
    }
    if (name == "suzuki4") {
        const Real p = 1 / (4 - std::cbrt(4.0));
        return {name, "Suzuki (1990) fractal, 5 stages, order 4", 4, {p, p, 1 - 4 * p, p, p}};
    }
    if (name == "yoshida6") {
        const Real w1 = -1.17767998417887, w2 = 0.235573213359357, w3 = 0.784513610477560;
        const Real w0 = 1 - 2 * (w1 + w2 + w3);
        return {name, "Yoshida (1990) solution A, 7 stages, order 6", 6, mirror({w3, w2, w1}, w0)};
    }
    if (name == "kahan-li6") {
        return {name,
                "Kahan-Li (1997) s9odr6a, 9 stages, order 6",
                6,
                mirror({.39216144400731413928, .33259913678935943860, -.70624617255763935981, .082213596293550800230},
                       .79854399093482996340)};
    }
    if (name == "kahan-li8") {
        return {name,
                "Kahan-Li (1997) s15odr8, 15 stages, order 8",
                8,
                mirror({.74167036435061295345, -.40910082580003159400, .19075471029623837995, -.57386247111608226666,
                        .29906418130365592384, .33462491824529818378, .31529309239676659663},
                       -.79688793935291635402)};
    }
    throw Error("unknown composition table '" + name + "'");
}

std::vector<std::string> splitting_scheme_names()
{
    std::vector<std::string> names{"stormer-verlet"};
    for (const auto& n : composition_table_names()) names.push_back(n);
    names.push_back("blanes-moan-prk4");
    names.push_back("blanes-moan-prk6");
    return names;
}

SplittingScheme splitting_scheme(const std::string& name)
{
    SplittingScheme s;
    s.name = name;
    if (name == "stormer-verlet") {
        s.description = "Störmer-Verlet: half kick, drift, half kick; order 2";
        s.order = 2;
        s.substeps = compose_verlet({1.0});
    } else if (name == "blanes-moan-prk4") {
        s.description = "Blanes-Moan (2002) partitioned RK, 6 stages, order 4";
        s.order = 4;
        s.substeps = interleave(
            mirror({0.0792036964311957, 0.353172906049774, -0.0420650803577195}, 0.2193769557534996),
            mirror({0.209515106613362, -0.143851773179818, 0.434336666566456}, std::nullopt));
    } else if (name == "blanes-moan-prk6") {
        s.description = "Blanes-Moan (2002) partitioned RK, 10 stages, order 6";
        s.order = 6;
        s.substeps = interleave(mirror({0.0502627644003922, 0.413514300428344, 0.0450798897943977, -0.188054853819569,
                                        0.54196067845078},
                                       -0.7255255585086897),
                                mirror({0.148816447901042, -0.132385865767784, 0.067307604692185, 0.432666402578175,
                                        -0.016404589403618},
                                       std::nullopt));
    } else {
        const CompositionTable t = composition_table(name);
        s.description = t.description + ", composing Störmer-Verlet";
        s.order = t.order;
        s.substeps = compose_verlet(t.weights);
    }
    s.stability = oscillator_stability(s.substeps);
    shadow_polynomials(s.substeps, s.shadow_kick, s.shadow_drift);
    return s;
}

bool shadow_polynomials(const std::vector<std::pair<int, Real>>& substeps, std::vector<Real>& kick,
                        std::vector<Real>& drift)
{
    kick.clear();
    drift.clear();
    // Entries of the step matrix on (q, p) as polynomials in h, lowest power first.
    using Poly = std::vector<Real>;
    auto axpy_h = [](Poly& y, Real c, const Poly& x) { // y += c h x
        if (y.size() < x.size() + 1) y.resize(x.size() + 1, 0.0);
        for (std::size_t i = 0; i < x.size(); ++i) y[i + 1] += c * x[i];
    };
    Poly a{1}, b{0}, c{0}, d{1};
    for (const auto& [g, coef] : substeps) {
        if (g == 1) { // q += coef h p
            axpy_h(a, coef, c);
            axpy_h(b, coef, d);
        } else { // p -= coef h q
            axpy_h(c, -coef, a);
            axpy_h(d, -coef, b);
        }
    }
    a.resize(std::max(a.size(), d.size()), 0.0);
    d.resize(a.size(), 0.0);
    for (std::size_t i = 0; i < a.size(); ++i)
        if (std::abs(a[i] - d[i]) > 1e-12 * std::max<Real>(1, std::abs(a[i]))) return false;
    // b and c are odd in h: b/h and -c/h are polynomials in h^2.
    for (std::size_t i = 1; i < b.size(); i += 2) kick.push_back(b[i]);
    for (std::size_t i = 1; i < c.size(); i += 2) drift.push_back(-c[i]);
    while (kick.size() > 1 && kick.back() == 0) kick.pop_back();
    while (drift.size() > 1 && drift.back() == 0) drift.pop_back();
    return true;
}

SplittingScheme swap_groups(SplittingScheme scheme)
{
    for (auto& [g, coef] : scheme.substeps) g = 1 - g;
    scheme.stability = oscillator_stability(scheme.substeps);
    shadow_polynomials(scheme.substeps, scheme.shadow_kick, scheme.shadow_drift);
    return scheme;
}

Real oscillator_stability(const std::vector<std::pair<int, Real>>& substeps, Real upper)
{
    // q' = p (drift moves q), p' = -q (kick moves p); stable while |trace| < 2 (det = 1).
    auto unstable = [&](Real h) {
        Real a = 1, b = 0, c = 0, d = 1; // [q; p] <- [[a b]; [c d]] [q; p]
        for (const auto& [g, coef] : substeps) {
            if (g == 1) { // q += coef h p
                a += coef * h * c;
                b += coef * h * d;
            } else { // p -= coef h q
                c -= coef * h * a;
                d -= coef * h * b;
            }
        }
        return std::abs(a + d) >= 2;
    };
    const Real dh = 1e-3;
    for (Real h = dh; h <= upper; h += dh) {
        if (!unstable(h)) continue;
        Real lo = h - dh, hi = h;
        for (int it = 0; it < 60; ++it) {
            const Real mid = 0.5 * (lo + hi);
            (unstable(mid) ? hi : lo) = mid;
        }
        return lo;
    }
    return upper;
}

// ---------------------------------------------------------------- SplittingIntegrator

SplittingIntegrator::SplittingIntegrator(SplittingScheme scheme, std::string half_steps, std::string half_steps_path)
    : scheme_(std::move(scheme)), swapped_(swap_groups(scheme_)), half_steps_(std::move(half_steps)),
      half_steps_path_(std::move(half_steps_path))
{
}

void SplittingIntegrator::check(const System& system, const std::string& path) const
{
    const auto& ps = require_partitioned(system, scheme_.name, path);
    check_half_steps(system, ps, half_steps_, half_steps_path_.empty() ? path : half_steps_path_);
}

const SplittingScheme& SplittingIntegrator::active(const System& system) const
{
    if (half_steps_.empty()) return scheme_;
    return group_of_variable(system, partitioned(system), half_steps_) == 1 ? swapped_ : scheme_;
}

void SplittingIntegrator::step(const System& system, State& x, Real t, Real dt)
{
    (void)t;
    const auto& ps = partitioned(system);
    if (!f_[0] || !f_[0]->space().same_type_as(x.space())) {
        for (auto& f : f_) f = std::make_unique<State>(x.space_ptr()->zeros());
        valid_[0] = valid_[1] = false;
    }
    // A cached tendency of the last step is reusable only if nobody touched x since.
    if (!key_.matches_state(system, x)) valid_[0] = valid_[1] = false;
    for (const auto& [g, coef] : active(system).substeps) {
        if (!valid_[g]) {
            ps.group_tendency(static_cast<std::size_t>(g), x, *f_[g]);
            valid_[g] = true;
        }
        group_axpy(x, ps.group(g), coef * dt, *f_[g]);
        valid_[1 - g] = false;
    }
    key_.record(system, x, t + dt, dt);
}

Real SplittingIntegrator::shadow_energy(const System& system, const State& x, Real dt) const
{
    const MetriplecticSystem* ms = shadow_target(system);
    if (!ms) throw Error(scheme_.name + ": the shadow energy needs a linear partitioned system");
    const SplittingScheme& s = active(system);
    if (s.shadow_kick.empty()) throw Error(scheme_.name + ": the scheme is not symmetric, it has no shadow energy");
    const auto& ps = partitioned(system);
    State y = x.space_ptr()->zeros();
    apply_polynomial(ps, 0, s.shadow_kick, dt, x, y);
    apply_polynomial(ps, 1, s.shadow_drift, dt, x, y);
    return 0.5 * group_form(*ms, ps, 0, x, y) + 0.5 * group_form(*ms, ps, 1, x, y);
}

void SplittingIntegrator::state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const
{
    (void)t;
    if (!shadow_target(system) || active(system).shadow_kick.empty()) return;
    row.add("shadow_energy", shadow_energy(system, x, dt));
}

// ---------------------------------------------------------------- YeeIntegrator

YeeIntegrator::YeeIntegrator(std::string half_steps, std::string half_steps_path)
    : half_steps_(std::move(half_steps)), half_steps_path_(std::move(half_steps_path))
{
}

void YeeIntegrator::check(const System& system, const std::string& path) const
{
    const auto& ps = require_partitioned(system, name(), path);
    check_half_steps(system, ps, half_steps_, half_steps_path_.empty() ? path : half_steps_path_);
}

std::size_t YeeIntegrator::half_group(const System& system) const
{
    if (half_steps_.empty()) return 0;
    return group_of_variable(system, partitioned(system), half_steps_) == 1 ? 1 : 0;
}

void YeeIntegrator::step(const System& system, State& x, Real t, Real dt)
{
    const auto& ps = partitioned(system);
    const std::size_t h = half_group(system), f = 1 - h;
    if (!f_ || !f_->space().same_type_as(x.space())) f_ = std::make_unique<State>(x.space_ptr()->zeros());
    if (!key_.matches(system, x, t, dt)) {
        // A synchronized state: move x_h to t + dt/2.
        ps.group_tendency(h, x, *f_);
        group_axpy(x, ps.group(h), dt / 2, *f_);
    }
    ps.group_tendency(f, x, *f_);
    group_axpy(x, ps.group(f), dt, *f_);
    ps.group_tendency(h, x, *f_);
    group_axpy(x, ps.group(h), dt, *f_);
    key_.record(system, x, t + dt, dt);
}

void YeeIntegrator::state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const
{
    const MetriplecticSystem* ms = shadow_target(system);
    if (!ms) return;
    const auto& ps = partitioned(system);
    const std::size_t h = half_group(system), f = 1 - h;
    State k = x.space_ptr()->zeros();
    ps.group_tendency(h, x, k); // f_h(x_f^n)
    // x_h^{n+1/2} and x_h^{n-1/2}: the state continues a run (x_h already half a step ahead) or is synchronized.
    State hp = x.copy(), hm = x.copy();
    if (key_.matches(system, x, t, dt)) {
        group_axpy(hm, ps.group(h), -dt, k);
    } else {
        group_axpy(hp, ps.group(h), dt / 2, k);
        group_axpy(hm, ps.group(h), -dt / 2, k);
    }
    row.add("shadow_energy", 0.5 * group_form(*ms, ps, f, x, x) + 0.5 * group_form(*ms, ps, h, hp, hm));
}

// ---------------------------------------------------------------- SymmetricComposition

SymmetricComposition::SymmetricComposition(CompositionTable table, std::unique_ptr<Integrator> base)
    : table_(std::move(table)), base_(std::move(base))
{
}

void SymmetricComposition::step(const System& system, State& x, Real t, Real dt)
{
    Real tt = t;
    for (const Real a : table_.weights) {
        base_->step(system, x, tt, a * dt);
        tt += a * dt;
    }
}

// ---------------------------------------------------------------- StaggeredAdamsBashforth

StaggeredAdamsBashforth::StaggeredAdamsBashforth(int order)
    : order_(order), beta_(backward_weights(order, -0.5, 0.5)), gamma_(backward_weights(order, 0.0, 0.5))
{
    if (order < 3 || order > 4) throw Error("staggered Adams-Bashforth order must be 3 or 4");
}

Real StaggeredAdamsBashforth::stability_hint() const
{
    // Roots of (z - 1)^2 + (omega dt)^2 z beta(z)^2 on the unit disk (Ghrist, Fornberg and Driscoll 2000).
    return order_ == 3 ? 12.0 / 7.0 : 4.0 / 3.0;
}

void StaggeredAdamsBashforth::check(const System& system, const std::string& path) const
{
    (void)require_partitioned(system, name(), path);
}

void StaggeredAdamsBashforth::start(const PartitionedSystem& ps, const State& x, Real dt)
{
    const int p = order_;
    if (!y_ || !y_->space().same_type_as(x.space())) {
        y_ = std::make_unique<State>(x.space_ptr()->zeros());
        h0_.clear();
        h1_.clear();
        for (int k = 0; k < p; ++k) {
            h0_.push_back(x.space_ptr()->zeros());
            h1_.push_back(x.space_ptr()->zeros());
        }
    }
    const auto& sys = dynamic_cast<const System&>(ps);
    // Half-steps of a sixth-order composition, split finely enough to be
    // stable wherever the staggered method itself is.
    SplittingIntegrator starter(splitting_scheme("yoshida6"));
    const int sub = std::max(1, static_cast<int>(std::ceil(0.5 * stability_hint() / (0.9 * starter.stability_hint()))));
    auto half_step = [&](State& z, Real sign) {
        for (int i = 0; i < sub; ++i) starter.step(sys, z, 0.0, sign * 0.5 * dt / sub);
    };

    // Forward: x_0^{1/2}, and f_1 of it.
    State z = x.copy();
    half_step(z, +1);
    *y_ = x.copy();
    group_assign(*y_, ps.group(0), z);
    ps.group_tendency(1, z, h1_[0]);
    ps.group_tendency(0, x, h0_[0]);
    // Backward: x_0 at 1/2 - k and x_1 at -k.
    z = x.copy();
    for (int j = 1; j <= 2 * p - 3; ++j) {
        half_step(z, -1);
        if (j % 2 == 1) ps.group_tendency(1, z, h1_[(j + 1) / 2]);
        else ps.group_tendency(0, z, h0_[j / 2]);
    }
}

void StaggeredAdamsBashforth::step(const System& system, State& x, Real t, Real dt)
{
    const auto& ps = partitioned(system);
    if (!key_.matches(system, x, t, dt)) start(ps, x, dt);
    const int p = order_;
    State& y = *y_;
    // x_1^{n+1}
    for (int k = 0; k < p; ++k) group_axpy(y, ps.group(1), dt * beta_[k], h1_[k]);
    std::rotate(h0_.rbegin(), h0_.rbegin() + 1, h0_.rend());
    ps.group_tendency(0, y, h0_[0]);
    // The caller's x_0^{n+1}, then x_0^{n+3/2}.
    group_assign(x, ps.group(1), y);
    group_assign(x, ps.group(0), y);
    for (int k = 0; k < p; ++k) {
        group_axpy(y, ps.group(0), dt * beta_[k], h0_[k]);
        group_axpy(x, ps.group(0), dt * (beta_[k] - gamma_[k]), h0_[k]);
    }
    std::rotate(h1_.rbegin(), h1_.rbegin() + 1, h1_.rend());
    ps.group_tendency(1, y, h1_[0]);
    key_.record(system, x, t + dt, dt);
}

// ---------------------------------------------------------------- ModifiedEquationLeapfrog

Real ModifiedEquationLeapfrog::stability_hint() const
{
    // Leapfrog with omega dt replaced by h (1 - h^2/24): stable while |h (1 - h^2/24)| < 2.
    Real lo = 2, hi = 8;
    for (int it = 0; it < 80; ++it) {
        const Real mid = 0.5 * (lo + hi);
        (mid * (mid * mid / 24 - 1) < 2 ? lo : hi) = mid;
    }
    return lo;
}

void ModifiedEquationLeapfrog::check(const System& system, const std::string& path) const
{
    const std::string method = name();
    const auto& ps = require_partitioned(system, method, path);
    if (!ps.is_linear()) throw ConfigError(path, "leapfrog-me4 needs a linear system (state-independent bracket, quadratic Hamiltonian)");
}

void ModifiedEquationLeapfrog::allocate(const State& x)
{
    if (y_ && y_->space().same_type_as(x.space())) return;
    y_ = std::make_unique<State>(x.space_ptr()->zeros());
    a_ = std::make_unique<State>(x.space_ptr()->zeros());
    b_ = std::make_unique<State>(x.space_ptr()->zeros());
    c_ = std::make_unique<State>(x.space_ptr()->zeros());
}

void ModifiedEquationLeapfrog::start_half_step(const PartitionedSystem& ps, const State& x, Real dt, State& y) const
{
    // x_0^{1/2} by Taylor series to third order, derivatives from the equation.
    const auto& G0 = ps.group(0);
    State a = x.space_ptr()->zeros(), b = x.space_ptr()->zeros(), c = x.space_ptr()->zeros();
    y = x.copy();
    ps.group_tendency(0, x, a); // A0 x1
    ps.group_tendency(1, a, b); // A1 A0 x1
    ps.group_tendency(0, b, c); // A0 A1 A0 x1
    group_axpy(y, G0, dt / 2, a);
    group_axpy(y, G0, dt * dt * dt / 48, c);
    ps.group_tendency(1, x, b); // A1 x0
    ps.group_tendency(0, b, c); // A0 A1 x0
    group_axpy(y, G0, dt * dt / 8, c);
}

void ModifiedEquationLeapfrog::state_statistics(const System& system, const State& x, Real t, Real dt,
                                                StatsRow& row) const
{
    const MetriplecticSystem* ms = shadow_target(system);
    if (!ms) return;
    const auto& ps = partitioned(system);
    // B^{n+1/2}: the internal state if it continues this trajectory, else what the next step starts from.
    State yp = x.space_ptr()->zeros();
    if (y_ && key_.matches(system, x, t, dt)) group_assign(yp, ps.group(0), *y_);
    else start_half_step(ps, x, dt, yp);
    // B^{n-1/2} = B^{n+1/2} - dt (q1 + dt^2/24 A0 A1 q1), q1 = A0 x_1^n: the kick that produced B^{n+1/2}.
    State ym = yp.copy(), q1 = x.space_ptr()->zeros(), r = x.space_ptr()->zeros(), q3 = x.space_ptr()->zeros();
    ps.group_tendency(0, x, q1);
    ps.group_tendency(1, q1, r);
    ps.group_tendency(0, r, q3);
    group_axpy(ym, ps.group(0), -dt, q1);
    group_axpy(ym, ps.group(0), -dt * dt * dt / 24, q3);
    row.add("shadow_energy", 0.5 * group_form(*ms, ps, 1, x, x) + 0.5 * group_form(*ms, ps, 0, yp, ym));
}

void ModifiedEquationLeapfrog::step(const System& system, State& x, Real t, Real dt)
{
    const auto& ps = partitioned(system);
    allocate(x);
    State &y = *y_, &a = *a_, &b = *b_, &c = *c_;
    const auto& G0 = ps.group(0);
    const auto& G1 = ps.group(1);
    const Real dt2 = dt * dt, dt3 = dt2 * dt;
    if (!key_.matches(system, x, t, dt)) start_half_step(ps, x, dt, y);
    // x_1^{n+1} = x_1^n + dt (w + dt^2/24 A1 A0 w), w = A1 x_0^{n+1/2}.
    ps.group_tendency(1, y, a); // w
    ps.group_tendency(0, a, b); // P = A0 w
    ps.group_tendency(1, b, c); // Q = A1 P
    group_axpy(y, G1, dt, a);
    group_axpy(y, G1, dt3 / 24, c);
    // x_0^{n+3/2} = x_0^{n+1/2} + dt (q1 + dt^2/24 q3), q1 = A0 x_1^{n+1}, q3 = A0 A1 q1.
    ps.group_tendency(0, y, a); // q1
    ps.group_tendency(1, a, c); // A1 q1
    ps.group_tendency(0, c, c); // q3 (reads group 1 of c, writes group 0)
    group_assign(x, G1, y);
    group_assign(x, G0, y);
    group_axpy(x, G0, dt / 2, a);
    group_axpy(x, G0, -dt2 / 8, b);
    group_axpy(x, G0, -dt3 / 24, c);
    group_axpy(y, G0, dt, a);
    group_axpy(y, G0, dt3 / 24, c);
    key_.record(system, x, t + dt, dt);
}

// ---------------------------------------------------------------- registration

void register_staggered_integrators()
{
    auto& reg = IntegratorRegistry::instance();
    reg.add(
        "stormer-verlet",
        [](const Config& block) {
            block.expect_keys({"half_steps"});
            return std::make_unique<SplittingIntegrator>(splitting_scheme("stormer-verlet"),
                                                         block.get<std::string>("half_steps", ""),
                                                         block.path() + ".half_steps");
        },
        "Störmer-Verlet for partitioned systems, synchronized state; key half_steps (a variable, default the first "
        "group); order 2, stable for omega dt < 2");
    reg.add(
        "yee",
        [](const Config& block) {
            block.expect_keys({"half_steps"});
            return std::make_unique<YeeIntegrator>(block.get<std::string>("half_steps", ""),
                                                   block.path() + ".half_steps");
        },
        "Yee scheme: leapfrog with one group stored half a step ahead; key half_steps (a variable, default the first "
        "group); order 2, stable for omega dt < 2");
    reg.add(
        "composition",
        [](const Config& block) -> std::unique_ptr<Integrator> {
            block.expect_keys({"table", "base", "energy-conserving"});
            const auto table = block.get<std::string>("table", "yoshida4");
            const auto base = block.get<std::string>("base", "stormer-verlet");
            const auto names = splitting_scheme_names();
            if (std::find(names.begin() + 1, names.end(), table) == names.end())
                throw ConfigError(block.child("table").path(),
                                  "unknown table '" + table +
                                      "' (yoshida4, suzuki4, yoshida6, kahan-li6, kahan-li8, blanes-moan-prk4, blanes-moan-prk6)");
            if (base == "stormer-verlet") {
                if (block.has("energy-conserving"))
                    throw ConfigError(block.child("energy-conserving").path(), "only used with base: energy-conserving");
                return std::make_unique<SplittingIntegrator>(splitting_scheme(table));
            }
            if (base == "energy-conserving") {
                if (table.rfind("blanes-moan", 0) == 0)
                    throw ConfigError(block.child("table").path(),
                                      table + " is a partitioned scheme, not a composition; use base: stormer-verlet");
                return std::make_unique<SymmetricComposition>(
                    composition_table(table), make_energy_conserving(block.child_or_empty("energy-conserving")));
            }
            throw ConfigError(block.child("base").path(), "base must be stormer-verlet or energy-conserving");
        },
        "symmetric compositions and splittings to order 8; keys table, base (stormer-verlet | energy-conserving)");
    reg.add(
        "staggered-ab",
        [](const Config& block) {
            block.expect_keys({"order"});
            const int order = block.get<int>("order", 3);
            if (order < 3 || order > 4) throw ConfigError(block.child("order").path(), "must be 3 or 4");
            return std::make_unique<StaggeredAdamsBashforth>(order);
        },
        "staggered Adams-Bashforth for partitioned systems; key order (3 or 4)");
    reg.add(
        "leapfrog-me4",
        [](const Config& block) {
            block.expect_keys({});
            return std::make_unique<ModifiedEquationLeapfrog>();
        },
        "fourth-order modified-equation leapfrog for linear partitioned systems");
}

} // namespace gemina
