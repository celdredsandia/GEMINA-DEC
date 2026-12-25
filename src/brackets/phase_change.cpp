#include "gemina/brackets/phase_change.hpp"

#include <algorithm>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/brackets/step_limiter.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"
#include "gemina/functionals/shallow_water.hpp"
#include "shallow_water_metric.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

// Far below any mixing ratio: the limiters below are quotients that stay defined at saturation.
constexpr Real tiny = 1e-30;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("phase-change: PETSc error");
}


} // namespace

PhaseChangeBracket::PhaseChangeBracket(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "condensation", "rain_evaporation", "coupling", "initial_relative_humidity"});
    const auto add = [this, &block](const char* key, const char* variable, bool condenses) {
        const Config b = block.child_or_empty(key);
        if (b.is_null()) return;
        b.expect_keys({"tau"});
        if (!b.has("tau"))
            throw ConfigError(b.path() + ".tau", "missing (the relaxation time in seconds, or 0 with saturation-adjustment)");
        Reaction r{key, variable, condenses, 0, ctx_->scaled(b.get<Real>("tau", 0.0), Unit::time())};
        if (!(r.tau >= 0)) throw ConfigError(b.path() + ".tau", "must not be negative");
        reactions_.push_back(std::move(r));
    };
    add("condensation", "Qc", true);
    add("rain_evaporation", "Qr", false);
    if (reactions_.empty()) throw ConfigError(path_, "phase-change needs a reaction: condensation, rain_evaporation or both");
    if (const Config c = block.child_or_empty("coupling"); !c.is_null()) {
        c.expect_keys({"reactions", "condensation", "rain_evaporation"});
        coupling_ = c.get<Real>("reactions", 0.0);
        if (!(coupling_ >= -1 && coupling_ <= 1)) throw ConfigError(c.path() + ".reactions", "must be in [-1, 1]");
        if (coupling_ != 0 && reactions_.size() < 2)
            throw ConfigError(c.path() + ".reactions", "needs both condensation and rain_evaporation");
        for (const char* key : {"condensation", "rain_evaporation"}) {
            const Real t = c.get<Real>(key, 0.0);
            if (t == 0) continue;
            const auto r = std::find_if(reactions_.begin(), reactions_.end(), [key](const Reaction& q) { return q.key == key; });
            if (r == reactions_.end()) throw ConfigError(c.path() + "." + key, std::string("needs the reaction ") + key);
            r->bulk = ctx_->scaled(t, Unit::time());
        }
        if (!advance_obstacle().empty())
            for (const auto& r : reactions_)
                if (r.tau == 0) throw ConfigError(path_ + "." + r.key + ".tau", "must be positive with a coupling");
    }
    if (block.has("initial_relative_humidity")) {
        initial_rh_ = block.get<Real>("initial_relative_humidity", 1.0);
        if (!(initial_rh_ >= 0)) throw ConfigError(path_ + ".initial_relative_humidity", "must be 0 or more");
    }
}

PhaseChangeBracket::~PhaseChangeBracket() = default;

void PhaseChangeBracket::bind(const VariableSet& vars, const Hamiltonian& H)
{
    H_ = dynamic_cast<const ThermalShallowWaterHamiltonian*>(&H);
    if (!H_ || !H_->moist()) throw ConfigError(path_, "phase-change needs the moist-thermal-shallow-water Hamiltonian");
    size_ = vars.size();
    ih_ = vars.index("h");
    iS_ = vars.index("S");
    iv_ = vars.index("Qv");
    for (auto& r : reactions_) r.index = vars.index(r.variable);
    space_ = vars.space("h");
    cells_ = std::make_unique<ShallowWaterCells>();
    cells_->bind(vars, H, path_, "phase-change");
    divergence_.reset();
    if (std::none_of(reactions_.begin(), reactions_.end(), [](const Reaction& r) { return r.bulk != 0; })) return;
    if (ctx_->mapped()) throw ConfigError(path_ + ".coupling", "the coupling to the flow needs a rectilinear mesh (mesh.geometry: rectilinear)");
    ctx_->check_boundary_types({BoundaryType::SlipWall}, "the coupling of phase-change to the flow");
    try {
        divergence_ = std::make_unique<CellDivergence>(*ctx_, vars);
    } catch (const declib::Error& e) {
        throw ConfigError(path_ + ".coupling", e.what());
    }
}

void PhaseChangeBracket::bind_entropy(const Entropy& S) { S_ = &moist_entropy(&S, path_, "phase-change"); }

std::string PhaseChangeBracket::tendency_obstacle() const
{
    for (const auto& r : reactions_)
        if (r.tau == 0)
            return path_ + "." + r.key +
                   ".tau is 0, an instantaneous reaction without a rate: name phase-change in a split group of its own "
                   "with method saturation-adjustment, or give a positive time";
    return {};
}

std::string PhaseChangeBracket::step_obstacle() const { return bounded_ && caps_ ? std::string{} : tendency_obstacle(); }

std::string PhaseChangeBracket::advance_obstacle() const
{
    const bool bulk = std::any_of(reactions_.begin(), reactions_.end(), [](const Reaction& r) { return r.bulk != 0; });
    return coupling_ != 0 || bulk ? path_ + ".coupling needs an integrator that takes the tendency of phase-change" : std::string{};
}

std::vector<PhaseChangeBracket::Rate> PhaseChangeBracket::rates(const StateExprs& x, const GradientExprs& dH,
                                                                const GradientExprs& dS) const
{
    const SaturationCurve& curve = S_->saturation();
    const Real L = H_->latent_energy();
    const declib::Expr& h = x.at(ih_);
    const declib::Expr pi = cells_->point_values(dH.at(iS_));
    const declib::Expr qv = vw::divide(x.at(iv_), h), s = vw::divide(x.at(iS_), h), q_sat = curve(pi, s);
    const bool uniform = curve.family == SaturationCurve::Family::ZerroukatAllen; // the mobility is one number
    declib::Expr mobility;
    if (!uniform) mobility = S_->reaction_mobility(q_sat, qv);
    // dS/dQv + L beta, without the parts of dS that are zero.
    declib::Expr common, beta;
    if (dS.at(iS_)) common = L * vw::divide(cells_->point_values(dS.at(iS_)), pi);
    if (dS.at(iS_) && divergence_) beta = vw::divide(cells_->point_values(dS.at(iS_)), pi);
    if (dS.at(iv_)) {
        const declib::Expr v = cells_->point_values(dS.at(iv_));
        common = common ? common + v : v;
    }
    // div u[dS] - beta div u, and what t div u adds to q_sat - q_v per t.
    declib::Expr strain, drift;
    if (divergence_) {
        const declib::Expr div = (*divergence_)(*cells_, x, dH);
        strain = (*divergence_)(*cells_, x, dS);
        if (beta) strain = strain ? strain - vw::multiply(beta, div) : -vw::multiply(beta, div);
        drift = uniform ? vw::multiply(q_sat, div)
                        : vw::multiply(mobility, vw::multiply(L * vw::divide(curve.entropy_slope(s), pi), div));
    }
    std::vector<Rate> out;
    std::vector<declib::Expr> Lambda;
    for (const auto& r : reactions_) {
        Rate rate;
        rate.N = common;
        if (dS.at(r.index)) {
            const declib::Expr v = cells_->point_values(dS.at(r.index));
            rate.N = common ? common - v : -v;
        }
        if (r.bulk != 0 && strain) rate.N = rate.N ? rate.N - (L * r.bulk) * strain : -((L * r.bulk) * strain);
        Lambda.emplace_back();
        if (r.tau > 0) {
            // m = min(1, q / deficit), and where the deficit is 0: 1 for a phase that condenses, else 0.
            // How far the cell is below saturation, 0 above it. At a tie a minimum takes the derivative of its first
            // argument: here and in `available` that keeps the derivatives of m zero in a saturated cell without
            // cloud, where they would be 1 / tiny.
            if (r.bulk != 0) rate.shift = r.bulk * drift;
            const declib::Expr saturated = rate.shift ? q_sat + rate.shift : q_sat;
            const declib::Expr deficit = saturated - vw::min(saturated, qv);
            declib::Expr available = vw::min(deficit, vw::max(vw::divide(x.at(r.index), h), 0.0)), wanted = deficit;
            if (r.condenses && r.bulk != 0) {
                // The flow can condense more than the vapour there is.
                const declib::Expr surplus = qv - vw::min(qv, saturated);
                available = available + vw::min(surplus, vw::max(qv, 0.0));
                wanted = wanted + surplus;
            }
            // How J changes with the distance to saturation, or with the water where there is less than the reaction would take.
            const declib::Expr open = vw::step(available - wanted);
            const declib::Expr wet = r.condenses ? open : vw::multiply(open, vw::plus(-vw::step(-deficit), 1.0));
            rate.slope = vw::multiply(h, wet) * (1 / r.tau);
            rate.depletion = vw::multiply(h, vw::plus(-open, 1.0)) * (1 / r.tau);
            const declib::Expr m = vw::divide(r.condenses ? vw::plus(available, tiny) : available, vw::plus(wanted, tiny));
            Lambda.back() = uniform ? vw::multiply(h, m) * (curve.q0 * curve.H0 / (2 * L * r.tau))
                                    : vw::multiply(vw::multiply(h, m), mobility) * (1 / r.tau);
            if (rate.N) rate.J = vw::multiply(Lambda.back(), rate.N);
        }
        out.push_back(std::move(rate));
    }
    if (coupling_ != 0) {
        // c sqrt(Lambda_1 Lambda_2), at most, with a derivative that stays finite where one of them is 0.
        const declib::Expr both = vw::multiply(Lambda[0], Lambda[1]);
        const declib::Expr cross = coupling_ * vw::divide(both, vw::sqrt(vw::plus(both, tiny)));
        std::vector<declib::Expr> slopes{out[0].slope, out[1].slope};
        for (std::size_t k = 0; k < 2; ++k) {
            if (!out[1 - k].N) continue;
            const declib::Expr J = vw::multiply(cross, out[1 - k].N);
            out[k].J = out[k].J ? out[k].J + J : J;
            // The mobilities of the reactions are h m_r / tau_r over one number, and so is the slope of the cross term.
            const declib::Expr m = vw::divide(cross, vw::plus(Lambda[0] + Lambda[1], tiny));
            slopes[k] = out[k].slope + vw::multiply(m, out[0].slope + out[1].slope);
        }
        for (std::size_t k = 0; k < 2; ++k) out[k].slope = slopes[k];
    }
    return out;
}

std::vector<declib::Expr> PhaseChangeBracket::expression(const StateExprs& x, const GradientExprs& dH,
                                                         const GradientExprs& dS, const StateExprs& poisson) const
{
    (void)poisson;
    const declib::Expr pi = cells_->point_values(dH.at(iS_));
    const Real L = H_->latent_energy();
    const auto rate = rates(x, dH, dS);
    std::vector<declib::Expr> out(x.size());
    declib::Expr vapour, pressure;
    for (std::size_t k = 0; k < reactions_.size(); ++k) {
        declib::Expr J = rate[k].J;
        if (bounded_) {
            // Inside a step the rate that limit_step() found takes the place of J.
            const auto parameter = [](const std::shared_ptr<declib::Form>& f, const std::string& name) {
                return declib::Expr::parameter(std::shared_ptr<const declib::Form>(f), name);
            };
            const declib::Expr inside = parameter(limited_[k], "rate of " + reactions_[k].key);
            J = J ? vw::multiply(parameter(free_, "outside a step"), J) + inside : inside;
        }
        if (!J) continue;
        vapour = vapour ? vapour + J : J;
        out[reactions_[k].index] = -J;
        if (reactions_[k].bulk == 0) continue;
        const declib::Expr p = (L * reactions_[k].bulk) * J;
        pressure = pressure ? pressure + p : p;
    }
    if (vapour) {
        out[iv_] = vapour;
        out[iS_] = L * vw::divide(vapour, pi);
    }
    if (pressure) {
        divergence_->transpose(*cells_, x, -pressure, out);
        out[iS_] = out[iS_] + vw::divide(vw::multiply(pressure, (*divergence_)(*cells_, x, dH)), pi);
    }
    return out;
}

void PhaseChangeBracket::bind_poisson(const std::vector<const PoissonBracket*>& brackets)
{
    const auto keeps = [&brackets](std::size_t i) {
        return std::any_of(brackets.begin(), brackets.end(), [i](const auto* b) { return b->limits_steps() && b->keeps_positive(i); });
    };
    bounded_ = keeps(iv_) && std::all_of(reactions_.begin(), reactions_.end(), [&keeps](const Reaction& r) { return keeps(r.index); });
    if (!bounded_) return;
    keeps_buoyancy_ = keeps(iS_);
    caps_ = std::any_of(brackets.begin(), brackets.end(), [](const auto* b) { return b->limits_steps() && b->caps_sources(); });
    dt_ = std::make_unique<declib::Form>(space_->zeros());
    number_ = std::make_unique<declib::Form>(space_->zeros());
    capped_ = std::make_unique<declib::Form>(space_->zeros());
    free_ = std::make_shared<declib::Form>(space_->zeros());
    free_->fill(1);
    limited_.clear();
    for (std::size_t k = 0; k < reactions_.size(); ++k) limited_.push_back(std::make_shared<declib::Form>(space_->zeros()));
}

bool PhaseChangeBracket::step_sweep(int sweep, Real dt) const
{
    if (!bounded_) return false;
    dt_->fill(dt);
    free_->fill(sweep < 0 ? 1 : 0);
    if (sweep < 0)
        for (const auto& f : limited_) f->fill(0);
    return true;
}

void PhaseChangeBracket::limit_step(const State& Y, const Gradient& dH, const Gradient& dS, const State& budget,
                                    const State& end) const
{
    std::vector<std::size_t> water{iv_};
    for (const auto& r : reactions_) water.push_back(r.index);
    if (!limiter_graph_) build_limiter_graph(Y, dH, dS, water);
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < size_; ++i) in.push_back(&Y[i]);
    for (std::size_t i = 0; i < size_; ++i) in.push_back(&dS[i]);
    for (std::size_t i = 0; i < size_; ++i) in.push_back(&dH[i]);
    for (const std::size_t i : water) in.push_back(&budget[i]);
    for (const std::size_t i : water) in.push_back(&end[i]);
    in.push_back(&budget[ih_]);
    in.push_back(&budget[iS_]);
    in.push_back(dt_.get());
    std::vector<declib::Form*> out;
    for (const auto& f : limited_) out.push_back(f.get());
    out.push_back(number_.get());
    out.push_back(capped_.get());
    limiter_graph_->apply(in, out);
}

declib::Expr PhaseChangeBracket::condensate(const declib::Expr& pi, const declib::Expr& s, const declib::Expr& qv,
                                            const declib::Expr& shift) const
{
    // F = q_v - e - q_sat(s - (L / pi) e) - shift falls with e and is concave, so Newton's iterates approach its root from above.
    constexpr int iterations = 6;
    const SaturationCurve& q_sat = S_->saturation();
    const declib::Expr heating = vw::divide(H_->latent_energy(), pi);
    // q_sat of ideal-gas-like has a pole at s = 0: no more than half of the buoyancy goes into the reaction.
    const bool ideal = q_sat.family == SaturationCurve::Family::IdealGasLike;
    const declib::Expr most = ideal ? 0.5 * vw::divide(vw::max(s, 0.0), heating) : declib::Expr{};
    declib::Expr e;
    for (int k = 0; k < iterations; ++k) {
        const declib::Expr se = e ? s - vw::multiply(heating, e) : s;
        const declib::Expr qe = q_sat(pi, se);
        declib::Expr F = e ? qv - e - qe : qv - qe;
        if (shift) F = F - shift;
        const declib::Expr step = vw::divide(F, vw::plus(vw::multiply(vw::multiply(heating, q_sat.log_slope(pi, se)), qe), 1.0));
        e = e ? e + step : step;
        if (ideal) e = vw::min(e, most);
    }
    return e;
}

void PhaseChangeBracket::build_limiter_graph(const State& Y, const Gradient& dH, const Gradient& dS,
                                             const std::vector<std::size_t>& water) const
{
    StateExprs x;
    GradientExprs b, s;
    for (std::size_t i = 0; i < size_; ++i) x.push_back(declib::Expr::argument(Y[i].space_ptr(), "x" + std::to_string(i)));
    for (std::size_t i = 0; i < size_; ++i) s.push_back(declib::Expr::argument(dS[i].space_ptr(), "dS" + std::to_string(i)));
    for (std::size_t i = 0; i < size_; ++i) b.push_back(declib::Expr::argument(dH[i].space_ptr(), "dH" + std::to_string(i)));
    const declib::Expr dt = declib::Expr::argument(dt_->space_ptr(), "dt");
    // left: what transport and diffusion leave; end: the state after the step that the sweep starts from.
    std::vector<declib::Expr> left, end;
    for (const std::size_t i : water) left.push_back(declib::Expr::argument(Y[i].space_ptr(), "budget" + std::to_string(i)));
    for (const std::size_t i : water) end.push_back(declib::Expr::argument(Y[i].space_ptr(), "end" + std::to_string(i)));
    const declib::Expr h1 = declib::Expr::argument(Y[ih_].space_ptr(), "budget of h"),
                       S1 = declib::Expr::argument(Y[iS_].space_ptr(), "budget of S");
    std::vector<declib::Expr> leaves = x;
    for (const auto* more : {&s, &b, &left, &end}) leaves.insert(leaves.end(), more->begin(), more->end());
    leaves.insert(leaves.end(), {h1, S1, dt});

    const std::size_t n = reactions_.size();
    const declib::Expr pi = cells_->point_values(b[iS_]), heating = vw::divide(H_->latent_energy(), pi);
    const auto rate = rates(x, b, s);
    // The cell that transport and diffusion leave, and how fast its distance to saturation falls with the vapour formed.
    declib::Expr qv = vw::divide(left[0], h1), buoyancy = vw::divide(S1, h1);
    const SaturationCurve& q_sat = S_->saturation();
    const declib::Expr qs = q_sat(pi, buoyancy);
    const declib::Expr response = vw::plus(vw::multiply(vw::multiply(heating, q_sat.log_slope(pi, buoyancy)), qs), 1.0);
    const auto positive = [](const declib::Expr& a) { return vw::max(a, 0.0); };
    std::vector<declib::Expr> F; // the vapour that each reaction forms in the step
    for (const auto& r : rate) F.push_back(vw::multiply(dt, or_zero(r.J, space_)));
    if (caps_) F = settled(rate, F, left, end, h1, response, dt);

    declib::Expr stopped;
    const auto stop = [&stopped](const declib::Expr& c) { stopped = stopped ? vw::max(stopped, c) : c; };
    if (caps_ && coupling_ == 0) {
        // Between nothing and the equilibrium, one after the other: the second one starts from what the first one makes of
        // the cell. No more than there is: evaporation takes its water, condensation vapour and its latent energy, from S.
        const declib::Expr zero = or_zero({}, space_);
        for (std::size_t k = 0; k < n; ++k) {
            const declib::Expr saturation = -vw::multiply(h1, condensate(pi, buoyancy, qv, rate[k].shift));
            declib::Expr room = vw::min(saturation, positive(left[k + 1]));
            if (!reactions_[k].condenses) {
                room = positive(room);
            } else {
                room = vw::max(room, -positive(left[0]));
                if (keeps_buoyancy_) room = vw::max(room, -vw::divide(positive(S1), heating));
            }
            if (reactions_[k].tau == 0) {
                F[k] = room;
            } else {
                const declib::Expr past = vw::multiply(room, F[k] - saturation);
                stop(vw::plus(-vw::step(-past), 1.0));
                F[k] = vw::max(vw::min(F[k], vw::max(room, zero)), vw::min(room, zero));
            }
            const declib::Expr formed = vw::divide(F[k], h1);
            qv = qv + formed;
            buoyancy = buoyancy + vw::multiply(heating, formed);
        }
    } else {
        // Factors in [0, 1]. The share of what the reactions take from a phase that is there:
        const auto share = [&positive](const declib::Expr& there, const declib::Expr& taken) {
            return vw::min(vw::divide(positive(there), vw::plus(taken, tiny)), 1.0);
        };
        declib::Expr condensing;
        for (const auto& f : F) condensing = condensing ? condensing + positive(-f) : positive(-f);
        declib::Expr vapour = share(left[0], condensing);
        if (keeps_buoyancy_) vapour = vw::min(vapour, share(S1, vw::multiply(heating, condensing)));
        std::vector<declib::Expr> factor;
        for (std::size_t k = 0; k < n; ++k) {
            const declib::Expr evaporates = vw::step(F[k]);
            factor.push_back(vw::multiply(evaporates, share(left[k + 1], positive(F[k]))) +
                             vw::multiply(vw::plus(-evaporates, 1.0), vapour));
        }
        // Coupled reactions keep one matrix, so they take the smaller factor of the two.
        if (coupling_ != 0) factor[0] = factor[1] = vw::min(factor[0], factor[1]);
        if (caps_) {
            // One factor for both, so that sum_r J_r (q_r - q_v), the entropy production, does not change its sign within
            // the step to first order.
            declib::Expr work, formed;
            for (std::size_t k = 0; k < n; ++k) {
                const declib::Expr w = vw::multiply(F[k], rate[k].shift ? qs + rate[k].shift - qv : qs - qv);
                work = work ? work + w : w;
                formed = formed ? formed + F[k] : F[k];
            }
            const declib::Expr cap = vw::min(
                vw::divide(vw::plus(vw::multiply(positive(work), h1), tiny * tiny),
                           vw::plus(vw::multiply(vw::multiply(formed, formed), response), tiny * tiny)), 1.0);
            stop(vw::multiply(vw::step(work), vw::plus(-vw::step(vw::plus(cap, -1.0)), 1.0)));
            for (auto& f : factor) f = vw::min(f, cap);
        }
        for (std::size_t k = 0; k < n; ++k) F[k] = vw::multiply(factor[k], F[k]);
    }

    declib::Expr number;
    for (const auto& r : reactions_) {
        if (r.tau == 0) continue;
        const declib::Expr c = vw::multiply(dt, response) * (1 / r.tau);
        number = number ? vw::max(number, c) : c;
    }
    std::vector<declib::Expr> out;
    for (const auto& f : F) out.push_back(vw::divide(f, dt));
    out.push_back(or_zero(number, space_));
    out.push_back(or_zero(stopped, space_));
    limiter_graph_ = declib::ComposedOperator::create(out, leaves, "limits of the phase changes");
}

std::vector<declib::Expr> PhaseChangeBracket::settled(const std::vector<Rate>& rate, const std::vector<declib::Expr>& F,
                                                      const std::vector<declib::Expr>& left, const std::vector<declib::Expr>& end,
                                                      const declib::Expr& h1, const declib::Expr& response, const declib::Expr& dt) const
{
    // F_r = dt J_r is that of the middle of the step, which holds half of the F'_r that the sweep starts from. With
    // a_r = (dt / 2) dJ_r / d(q_sat - q_v) and c_r = (dt / 2) dJ_r / dq_r the sweep takes the solution G of
    //   G_r = F_r - a_r sum_s (G_s - F'_s) - c_r (G_r - F'_r),
    // the same as F where it settles. The matrix is a diagonal plus one of rank 1.
    const declib::Expr half = vw::divide(0.5 * dt, h1), formed = end[0] - left[0];
    std::vector<declib::Expr> y = F, z(F.size());
    declib::Expr top, bottom;
    for (std::size_t k = 0; k < F.size(); ++k) {
        if (!rate[k].slope) continue;
        const declib::Expr a = vw::multiply(vw::multiply(half, response), rate[k].slope), c = vw::multiply(half, rate[k].depletion);
        const declib::Expr one_c = vw::plus(c, 1.0);
        y[k] = vw::divide(F[k] + vw::multiply(a, formed) + vw::multiply(c, left[k + 1] - end[k + 1]), one_c);
        z[k] = vw::divide(a, one_c);
        top = top ? top + y[k] : y[k];
        bottom = bottom ? bottom + z[k] : z[k];
    }
    if (!top) return y;
    const std::vector<declib::Expr> alone = y;
    const declib::Expr sum = vw::divide(top, vw::plus(bottom, 1.0));
    for (std::size_t k = 0; k < F.size(); ++k)
        if (z[k]) y[k] = y[k] - vw::multiply(z[k], sum);
    if (F.size() < 2 || coupling_ != 0 || !z[0] || !z[1]) return y;
    // Where one reaction runs out of water the other one takes its place: solve for each with the other one as far as it goes.
    // Without that this changes nothing.
    const auto possible = [&](std::size_t k) {
        const declib::Expr e = vw::min(y[k], vw::max(left[k + 1], 0.0));
        return reactions_[k].condenses ? vw::max(e, -vw::max(left[0], 0.0)) : vw::max(e, 0.0);
    };
    for (std::size_t k = 0; k < 2; ++k)
        y[k] = vw::divide(alone[k] - vw::multiply(z[k], possible(1 - k)), vw::plus(z[k], 1.0));
    return y;
}

void PhaseChangeBracket::adjust_initial_state(State& x) const
{
    cells_->check_temperature(*ctx_, x, path_, "phase-change");
    if (S_->saturation().family == SaturationCurve::Family::IdealGasLike) cells_->check_buoyancy(*ctx_, x, path_, "phase-change");
    if (initial_rh_ < 0) return;
    // Qv = r h q_sat(pi, S / h), a graph of h and S.
    StateExprs v(size_);
    v[ih_] = declib::Expr::argument(x[ih_].space_ptr(), "h");
    v[iS_] = declib::Expr::argument(x[iS_].space_ptr(), "S");
    const declib::Expr q = S_->saturation()(H_->buoyancy_gradient(v), vw::divide(v[iS_], v[ih_]));
    const auto G = declib::ComposedOperator::create({vw::multiply(v[ih_], q) * initial_rh_}, {v[ih_], v[iS_]}, "initial vapour");
    G->apply(std::vector<const declib::Form*>{&x[ih_], &x[iS_]}, std::vector<declib::Form*>{&x[iv_]});
}

void PhaseChangeBracket::advance(State& x, Real dt, int iterations) const
{
    if (const std::string why = advance_obstacle(); !why.empty()) throw ConfigError(path_ + ".coupling", "has no step of its own");
    auto& G = steps_[iterations];
    if (!G) {
        const SaturationCurve& q_sat = S_->saturation();
        const Real L = H_->latent_energy();
        StateExprs v;
        for (std::size_t i = 0; i < size_; ++i) v.push_back(declib::Expr::argument(x[i].space_ptr(), "x" + std::to_string(i)));
        std::vector<declib::Expr> args = v;
        const declib::Expr h = v[ih_], pi = H_->buoyancy_gradient(v);
        const declib::Expr kappa = vw::divide(q_sat.alpha * L / q_sat.g, pi); // d ln q_sat / de
        for (const auto& r : reactions_) {
            args.push_back(declib::Expr::argument(x[ih_].space_ptr(), "tau/dt of " + r.key));
            const declib::Expr one_r = vw::plus(args.back(), 1.0);
            const declib::Expr qv = vw::divide(v[iv_], h), qs = q_sat(pi, vw::divide(v[iS_], h));
            const bool ideal = q_sat.family == SaturationCurve::Family::IdealGasLike;
            const declib::Expr s = vw::divide(v[iS_], h), heating = vw::divide(L, pi);
            declib::Expr e;
            for (int k = 0; k < iterations; ++k) {
                // F = q_v - (1 + tau/dt) e - q_sat(e), which falls with e and is concave.
                // d ln q_sat / de is one number for zerroukat-allen.
                const declib::Expr se = ideal && e ? s - vw::multiply(heating, e) : s;
                const declib::Expr slope = ideal ? vw::multiply(heating, q_sat.log_slope(pi, se)) : kappa;
                const declib::Expr qe = !e ? qs : ideal ? q_sat(pi, se) : vw::multiply(qs, vw::exp(vw::multiply(kappa, e)));
                const declib::Expr F = e ? qv - vw::multiply(one_r, e) - qe : qv - qe;
                const declib::Expr step = vw::divide(F, one_r + vw::multiply(slope, qe));
                e = e ? e + step : step;
            }
            // The mass that condenses: no more evaporates than there is.
            const declib::Expr water = v[r.index];
            declib::Expr E = vw::max(vw::multiply(h, e), -vw::divide(vw::max(water, 0.0), one_r));
            if (!r.condenses) E = vw::min(E, 0.0);
            v[iv_] = v[iv_] - E;
            v[r.index] = water + E;
            v[iS_] = v[iS_] - L * vw::divide(E, pi);
        }
        std::vector<declib::Expr> out{v[iS_], v[iv_]};
        for (const auto& r : reactions_) out.push_back(v[r.index]);
        G = declib::ComposedOperator::create(out, args, "phase changes, backward Euler");
    }
    if (ratios_.empty())
        for (std::size_t k = 0; k < reactions_.size(); ++k) ratios_.push_back(x[ih_].space().zeros());
    for (std::size_t k = 0; k < reactions_.size(); ++k) ratios_[k].fill(reactions_[k].tau / dt);
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < size_; ++i) in.push_back(&x[i]);
    for (const auto& r : ratios_) in.push_back(&r);
    std::vector<declib::Form> next;
    next.reserve(2 + reactions_.size());
    next.push_back(x[iS_].space().zeros());
    next.push_back(x[iv_].space().zeros());
    for (const auto& r : reactions_) next.push_back(x[r.index].space().zeros());
    std::vector<declib::Form*> out;
    for (auto& f : next) out.push_back(&f);
    G->apply(in, out);
    check(VecCopy(next[0].global_vec(), x[iS_].global_vec()));
    check(VecCopy(next[1].global_vec(), x[iv_].global_vec()));
    for (std::size_t k = 0; k < reactions_.size(); ++k) check(VecCopy(next[2 + k].global_vec(), x[reactions_[k].index].global_vec()));
}

void PhaseChangeBracket::statistics(const State& x, StatsRow& row) const
{
    if (bounded_) {
        PetscReal number = 0;
        PetscScalar capped = 0;
        check(VecMax(number_->global_vec(), nullptr, &number));
        check(VecSum(capped_->global_vec(), &capped));
        row.add("max_reaction_number", number, Unit::one());
        row.add("capped_cells", PetscRealPart(capped), Unit::one());
    }
    if (!tendency_obstacle().empty()) return;
    row.add("entropy_production_phase-change", stats_(x, "entropy production", [this](const StateExprs& v) {
                // N_r[S] J_r at the state, with the entropy gradient of the graph of S.
                const auto S = declib::ComposedFunctional::create(*S_->expression(v), v, "entropy");
                GradientExprs dS;
                for (std::size_t j = 0; j < v.size(); ++j) dS.push_back(S->gradient_expression(static_cast<int>(j)));
                declib::ScalarExpr total;
                const auto energy = declib::ComposedFunctional::create(*H_->expression(v), v, "energy");
                GradientExprs dH;
                for (std::size_t j = 0; j < v.size(); ++j) dH.push_back(energy->gradient_expression(static_cast<int>(j)));
                for (const auto& r : rates(v, dH, dS))
                    total = total + declib::sum_of(vw::multiply(r.N, r.J));
                return total;
            }), S_->unit() / Unit::time());
}

} // namespace gemina
