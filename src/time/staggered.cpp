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

/// Group g of @p out = W_g f_g(src) = f_g(src) + dt^2/24 f_g f_{1-g} f_g(src), the modified-equation tendency.
void me_tendency(const PartitionedSystem& ps, std::size_t g, Real dt, const State& src, State& out)
{
    State a = src.space_ptr()->zeros(), b = src.space_ptr()->zeros(), c = src.space_ptr()->zeros();
    ps.group_tendency(g, src, a);
    ps.group_tendency(1 - g, a, b);
    ps.group_tendency(g, b, c);
    group_assign(out, ps.group(g), a);
    group_axpy(out, ps.group(g), dt * dt / 24, c);
}

/// Group h of @p out = v_h + coef f_h(f_{1-h}(v_h)), that is (1 - coef L_h) v_h.
void shift_by_l(const PartitionedSystem& ps, std::size_t h, Real coef, const State& v, State& out)
{
    State a = v.space_ptr()->zeros(), b = v.space_ptr()->zeros();
    ps.group_tendency(1 - h, v, a);
    ps.group_tendency(h, a, b);
    group_assign(out, ps.group(h), v);
    group_axpy(out, ps.group(h), coef, b);
}

/// Group h of @p y = x_h^{1/2} from the synchronized @p x by the third-order Taylor series in the equation.
void taylor_half_step(const PartitionedSystem& ps, std::size_t h, Real dt, const State& x, State& y)
{
    const std::size_t f = 1 - h;
    State a = x.space_ptr()->zeros(), b = x.space_ptr()->zeros(), c = x.space_ptr()->zeros(),
          r = x.space_ptr()->zeros();
    ps.group_tendency(h, x, a); // f_h(x_f)
    ps.group_tendency(f, a, b);
    ps.group_tendency(h, b, c); // f_h f_f f_h(x_f)
    group_assign(r, ps.group(h), x);
    group_axpy(r, ps.group(h), dt / 2, a);
    group_axpy(r, ps.group(h), dt * dt * dt / 48, c);
    ps.group_tendency(f, x, b); // f_f(x_h)
    ps.group_tendency(h, b, c); // f_h f_f(x_h)
    group_axpy(r, ps.group(h), dt * dt / 8, c);
    group_assign(y, ps.group(h), r);
}

/// Euclidean norm of a group.
Real group_norm(const State& x, const std::vector<std::size_t>& idx)
{
    Real s = 0;
    for (const std::size_t i : idx) {
        const Real n = x[i].norm2();
        s += n * n;
    }
    return std::sqrt(s);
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
    // Each group's clock, for the forcings: a substep moves group g over [clock_g, clock_g + coef dt].
    Real clock[2] = {t, t};
    const bool forced = ps.forced();
    std::unique_ptr<State> before;
    if (forced) before = std::make_unique<State>(x.space_ptr()->zeros());
    for (const auto& [g, coef] : active(system).substeps) {
        if (!valid_[g]) {
            ps.group_tendency(static_cast<std::size_t>(g), x, *f_[g]);
            valid_[g] = true;
        }
        if (forced) VecCopy(x.global_vec(), before->global_vec());
        group_axpy(x, ps.group(g), coef * dt, *f_[g]);
        if (forced) ps.forcing_substep(static_cast<std::size_t>(g), clock[g] + coef * dt / 2, coef * dt, *before, x);
        clock[g] += coef * dt;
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

YeeIntegrator::YeeIntegrator(std::string half_steps, std::string half_steps_path, int order)
    : half_steps_(std::move(half_steps)), half_steps_path_(std::move(half_steps_path)), order_(order)
{
    if (order != 2 && order != 4) throw Error("yee: order must be 2 or 4");
}

Real YeeIntegrator::stability_hint() const { return order_ == 2 ? 2 : ModifiedEquationLeapfrog().stability_hint(); }

void YeeIntegrator::check(const System& system, const std::string& path) const
{
    const auto& ps = require_partitioned(system, name(), path);
    check_half_steps(system, ps, half_steps_, half_steps_path_.empty() ? path : half_steps_path_);
    if (order_ == 4 && !ps.is_linear())
        throw ConfigError(path, "yee with order 4 needs a linear system (state-independent bracket, quadratic Hamiltonian)");
    if (order_ == 4 && ps.forced())
        throw ConfigError(path, "yee with order 4 does not take forcings (its modified-equation correction assumes an "
                                "autonomous system); use order 2 or a composition");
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
    if (order_ == 4) {
        if (!key_.matches(system, x, t, dt)) {
            const State x0 = x.copy();
            taylor_half_step(ps, h, dt, x0, x);
        }
        me_tendency(ps, f, dt, x, *f_);
        group_axpy(x, ps.group(f), dt, *f_);
        me_tendency(ps, h, dt, x, *f_);
        group_axpy(x, ps.group(h), dt, *f_);
        key_.record(system, x, t + dt, dt);
        return;
    }
    // With forcings, each update is completed by the forcings at the midpoint of the interval it covers.
    const bool forced = ps.forced();
    std::unique_ptr<State> before;
    if (forced) before = std::make_unique<State>(x.space_ptr()->zeros());
    auto update = [&](std::size_t g, Real start, Real length) {
        ps.group_tendency(g, x, *f_);
        if (forced) VecCopy(x.global_vec(), before->global_vec());
        group_axpy(x, ps.group(g), length, *f_);
        if (forced) ps.forcing_substep(g, start + length / 2, length, *before, x);
    };
    if (!key_.matches(system, x, t, dt)) update(h, t, dt / 2); // a synchronized state: move x_h to t + dt/2
    update(f, t, dt);
    update(h, t + dt / 2, dt);
    key_.record(system, x, t + dt, dt);
}

void YeeIntegrator::state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const
{
    const MetriplecticSystem* ms = shadow_target(system);
    if (!ms) return;
    const auto& ps = partitioned(system);
    const std::size_t h = half_group(system), f = 1 - h;
    State k = x.space_ptr()->zeros();
    if (order_ == 4) {
        // x_h^{n+1/2}, and x_h^{n-1/2} = x_h^{n+1/2} - dt W_h f_h(x_f^n), the kick that produced it.
        State hp = x.copy();
        if (!key_.matches(system, x, t, dt)) taylor_half_step(ps, h, dt, x, hp);
        me_tendency(ps, h, dt, x, k);
        State hm = hp.copy();
        group_axpy(hm, ps.group(h), -dt, k);
        row.add("shadow_energy", 0.5 * group_form(*ms, ps, f, x, x) + 0.5 * group_form(*ms, ps, h, hp, hm));
        return;
    }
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

// ---------------------------------------------------------------- StormerVerlet4

StormerVerlet4::StormerVerlet4(std::string half_steps, std::string half_steps_path)
    : half_steps_(std::move(half_steps)), half_steps_path_(std::move(half_steps_path))
{
}

Real StormerVerlet4::stability_hint() const { return 2 * std::sqrt(2.0); }

void StormerVerlet4::check(const System& system, const std::string& path) const
{
    const auto& ps = require_partitioned(system, "stormer-verlet", path);
    check_half_steps(system, ps, half_steps_, half_steps_path_.empty() ? path : half_steps_path_);
    if (!ps.is_linear())
        throw ConfigError(path, "stormer-verlet with order 4 needs a linear system (state-independent bracket, "
                                "quadratic Hamiltonian)");
    if (ps.forced())
        throw ConfigError(path, "stormer-verlet with order 4 does not take forcings (its modified-equation correction "
                                "assumes an autonomous system); use order 2 or a composition");
}

std::size_t StormerVerlet4::half_group(const System& system) const
{
    if (half_steps_.empty()) return 0;
    return group_of_variable(system, partitioned(system), half_steps_) == 1 ? 1 : 0;
}

void StormerVerlet4::statistics(StatsRow& row) const { row.add("solver_iterations", iterations_); }

void StormerVerlet4::step(const System& system, State& x, Real t, Real dt)
{
    (void)t;
    const auto& ps = partitioned(system);
    const std::size_t h = half_group(system), f = 1 - h;
    const auto& H = ps.group(h);
    const Real c8 = dt * dt / 8;
    State k = x.space_ptr()->zeros();
    // x_h^{n+1/2} = C x_h^n + dt/2 W_h f_h(x_f^n)
    me_tendency(ps, h, dt, x, k);
    shift_by_l(ps, h, c8, x, x);
    group_axpy(x, H, dt / 2, k);
    // x_f^{n+1}
    me_tendency(ps, f, dt, x, k);
    group_axpy(x, ps.group(f), dt, k);
    // C x_h^{n+1} = r = x_h^{n+1/2} + dt/2 W_h f_h(x_f^{n+1}): z <- r - dt^2/8 f_h f_f z.
    me_tendency(ps, h, dt, x, k);
    State r = x.copy();
    group_axpy(r, H, dt / 2, k);
    const Real rnorm = group_norm(r, H);
    State z = r.copy(), znew = r.copy();
    iterations_ = 0;
    for (;;) {
        shift_by_l(ps, h, c8, z, znew); // z + c8 f_h f_f z
        // znew_h = r_h - (znew_h - z_h) = r_h - c8 f_h f_f z
        for (const std::size_t i : H) {
            VecAYPX(znew[i].global_vec(), -1.0, z[i].global_vec()); // znew = z - znew = -c8 f_h f_f z
            VecAXPY(znew[i].global_vec(), 1.0, r[i].global_vec());
        }
        ++iterations_;
        State diff = znew.copy();
        diff.axpy(-1, z);
        const Real change = group_norm(diff, H);
        group_assign(z, H, znew);
        if (change <= 1e-14 * rnorm) break;
        if (iterations_ >= 200 || !std::isfinite(change))
            throw Error("stormer-verlet (order 4): the synchronization did not converge in 200 iterations; it needs "
                        "omega dt < 2 sqrt(2), reduce the time step");
    }
    group_assign(x, H, z);
}

void StormerVerlet4::state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const
{
    (void)t;
    const MetriplecticSystem* ms = shadow_target(system);
    if (!ms) return;
    const auto& ps = partitioned(system);
    const std::size_t h = half_group(system), f = 1 - h;
    // x_h^{n+-1/2} = C x_h^n +- dt/2 W_h f_h(x_f^n).
    State avg = x.copy(), k = x.space_ptr()->zeros();
    shift_by_l(ps, h, dt * dt / 8, x, avg);
    me_tendency(ps, h, dt, x, k);
    State hp = avg.copy(), hm = avg.copy();
    group_axpy(hp, ps.group(h), dt / 2, k);
    group_axpy(hm, ps.group(h), -dt / 2, k);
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
    if (ps.forced())
        throw ConfigError(path, "leapfrog-me4 does not take forcings (its modified-equation correction assumes an "
                                "autonomous system); use yee, stormer-verlet or a composition");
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
        [](const Config& block) -> std::unique_ptr<Integrator> {
            block.expect_keys({"half_steps", "order"});
            const int order = block.get<int>("order", 2);
            const auto half = block.get<std::string>("half_steps", "");
            if (order == 4) return std::make_unique<StormerVerlet4>(half, block.path() + ".half_steps");
            if (order != 2) throw ConfigError(block.path() + ".order", "must be 2 or 4");
            return std::make_unique<SplittingIntegrator>(splitting_scheme("stormer-verlet"), half,
                                                         block.path() + ".half_steps");
        },
        "Störmer-Verlet for partitioned systems, synchronized state; keys half_steps (a variable, default the first "
        "group) and order (2, or 4 for linear systems); stable for omega dt < 2 (order 4: 2 sqrt 2)");
    reg.add(
        "yee",
        [](const Config& block) {
            block.expect_keys({"half_steps", "order"});
            const int order = block.get<int>("order", 2);
            if (order != 2 && order != 4) throw ConfigError(block.path() + ".order", "must be 2 or 4");
            return std::make_unique<YeeIntegrator>(block.get<std::string>("half_steps", ""),
                                                   block.path() + ".half_steps", order);
        },
        "Yee scheme: leapfrog with one group stored half a step ahead; keys half_steps (a variable, default the first "
        "group) and order (2, or 4 for linear systems: modified-equation tendencies)");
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
        "leapfrog-me4",
        [](const Config& block) {
            block.expect_keys({});
            return std::make_unique<ModifiedEquationLeapfrog>();
        },
        "fourth-order modified-equation leapfrog for linear partitioned systems");
}

} // namespace gemina
