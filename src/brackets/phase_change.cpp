#include "gemina/brackets/phase_change.hpp"

#include <algorithm>
#include <array>
#include <cmath>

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
                                                                const GradientExprs& dS, bool in_stage) const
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
    // Without a coupling to the flow the switches of a stage go by the force.
    const bool by_force = in_stage && !divergence_;
    std::vector<Rate> out;
    // The distance of each reaction to saturation, the water it has, and its switch m_r.
    std::vector<declib::Expr> distances, waters, switches;
    for (const auto& r : reactions_) {
        Rate rate;
        rate.N = common;
        if (dS.at(r.index)) {
            const declib::Expr v = cells_->point_values(dS.at(r.index));
            rate.N = common ? common - v : -v;
        }
        if (r.bulk != 0 && strain) rate.N = rate.N ? rate.N - (L * r.bulk) * strain : -((L * r.bulk) * strain);
        if (r.tau > 0 && in_stage && r.bulk == 0 && (coupling_ == 0 || by_force)) {
            // The force is the distance to saturation, m times it the smaller of that and the water: the same rate at the state's
            // own gradient, without a quotient whose derivatives grow without bound towards saturation. A phase that only
            // evaporates has its sign cut off by the caller, after settled(): a fast reaction ends so close to a distance of 0
            // that the iteration would jump over a kink there.
            const declib::Expr distance = uniform ? (curve.q0 * curve.H0 / (2 * L)) * rate.N : vw::multiply(mobility, rate.N);
            const declib::Expr water = vw::max(vw::divide(x.at(r.index), h), 0.0);
            const declib::Expr open = vw::step(water - distance);
            rate.J = vw::multiply(h, vw::min(distance, water)) * (1 / r.tau);
            rate.slope = vw::multiply(h, open) * (1 / r.tau);
            rate.depletion = vw::multiply(h, vw::plus(-open, 1.0)) * (1 / r.tau);
            rate.distance = distance;
            distances.push_back(distance);
            waters.push_back(water);
        } else if (r.tau > 0) {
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
            if (rate.N)
                rate.J = uniform ? vw::multiply(vw::multiply(h, m), rate.N) * (curve.q0 * curve.H0 / (2 * L * r.tau))
                                 : vw::multiply(vw::multiply(vw::multiply(h, m), mobility), rate.N) * (1 / r.tau);
            distances.push_back(deficit);
            waters.push_back(vw::max(vw::divide(x.at(r.index), h), 0.0));
            switches.push_back(m);
        }
        out.push_back(std::move(rate));
    }
    if (coupling_ != 0) {
        // c h min(m_1, m_2) k / sqrt(tau_1 tau_2) times the force of the other reaction. min(m_1, m_2) is at most sqrt(m_1 m_2), so the matrix
        // stays positive, and it ends linearly where one of the waters runs out.
        const Real c = coupling_ / std::sqrt(reactions_[0].tau * reactions_[1].tau);
        const declib::Expr least = vw::min(waters[0], waters[1]);
        // How far a is the smaller one of a and b, from 0 to 1 with their squares, 1 at a = b = 0.
        const auto smaller = [](const declib::Expr& a, const declib::Expr& b) {
            const declib::Expr bb = vw::plus(vw::multiply(b, b), tiny);
            return vw::divide(bb, vw::multiply(a, a) + bb);
        };
        const declib::Expr first = smaller(waters[0], waters[1]);
        for (std::size_t k = 0; k < 2; ++k) {
            const declib::Expr &N = out[1 - k].N, &distance = distances[1 - k];
            if (!N) continue;
            declib::Expr J;
            if (by_force) {
                J = c * vw::multiply(h, vw::max(vw::min(distance, least), 0.0));
            } else {
                const declib::Expr m = vw::multiply(h, vw::min(switches[0], switches[1]));
                J = uniform ? (c * curve.q0 * curve.H0 / (2 * L)) * vw::multiply(m, N) : c * vw::multiply(vw::multiply(m, mobility), N);
            }
            out[k].J = out[k].J ? out[k].J + J : J;
            out[k].cross = J;
            // How the rates change, for settled(). A minimum changes with its smallest argument. With slopes that jump from one
            // argument to the other a fast pair of reactions would go back and forth between two states, so they pass over smoothly.
            const declib::Expr scale = c * h, own = (1 / reactions_[k].tau) * h, d = vw::max(distance, 0.0);
            const declib::Expr alone = smaller(d, waters[k]), open = smaller(d, least), dry = vw::multiply(scale, vw::plus(-open, 1.0));
            out[k].slope = vw::multiply(own, alone);
            out[k].depletion = vw::multiply(own, vw::plus(-alone, 1.0));
            // Above saturation there is no cross term.
            out[k].cross_slope = vw::multiply(scale, vw::multiply(open, vw::plus(-vw::step(-distance), 1.0)));
            out[k].cross_depletion = {vw::multiply(dry, first), vw::multiply(dry, vw::plus(-first, 1.0))};
        }
    }
    return out;
}

std::vector<declib::Expr> PhaseChangeBracket::expression(const StateExprs& x, const GradientExprs& dH,
                                                         const GradientExprs& dS, const StateExprs& poisson) const
{
    (void)poisson;
    std::vector<declib::Expr> J;
    for (const auto& r : rates(x, dH, dS, false)) J.push_back(r.J);
    return tendency(x, dH, J);
}

std::vector<declib::Expr> PhaseChangeBracket::tendency(const StateExprs& x, const GradientExprs& dH,
                                                       const std::vector<declib::Expr>& rate) const
{
    const declib::Expr pi = cells_->point_values(dH.at(iS_));
    const Real L = H_->latent_energy();
    std::vector<declib::Expr> out(x.size());
    declib::Expr vapour, pressure;
    for (std::size_t k = 0; k < reactions_.size(); ++k) {
        const declib::Expr& J = rate[k];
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
    number_ = std::make_shared<declib::Form>(space_->zeros());
    capped_ = std::make_shared<declib::Form>(space_->zeros());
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

std::vector<declib::Expr> PhaseChangeBracket::stage_expression(StageGraph& stage, const StateExprs& x, const GradientExprs& b,
                                                               const GradientExprs& s, const StateExprs& budget) const
{
    const declib::ScalarExpr& dt = stage.dt();
    // left: what transport and diffusion leave; end: the state after the step that the sweep starts from.
    std::vector<declib::Expr> left{budget.at(iv_)}, end{stage.end().at(iv_)};
    for (const auto& r : reactions_) {
        left.push_back(budget.at(r.index));
        end.push_back(stage.end().at(r.index));
    }
    const declib::Expr &h1 = budget.at(ih_), &S1 = budget.at(iS_);

    const std::size_t n = reactions_.size();
    const declib::Expr pi = cells_->point_values(b[iS_]), heating = vw::divide(H_->latent_energy(), pi);
    auto rate = rates(x, b, s, true);
    // The cell that transport and diffusion leave, and how fast its distance to saturation falls with the vapour formed.
    declib::Expr qv = vw::divide(left[0], h1), buoyancy = vw::divide(S1, h1);
    const SaturationCurve& q_sat = S_->saturation();
    const declib::Expr qs = q_sat(pi, buoyancy);
    const declib::Expr response = vw::plus(vw::multiply(vw::multiply(heating, q_sat.log_slope(pi, buoyancy)), qs), 1.0);
    const auto positive = [](const declib::Expr& a) { return vw::max(a, 0.0); };
    std::vector<declib::Expr> F; // the vapour that each reaction forms in the step
    for (const auto& r : rate) F.push_back(dt * or_zero(r.J, space_));
    const bool inside = caps_ && coupling_ != 0 && !divergence_ && !stage.euler(); // the reactions take small steps in the cells
    if (caps_ && coupling_ != 0 && !inside) {
        // The cross term ends when one of the waters does: it acts for the part of the time to saturation, or of the step, that they last.
        const declib::Expr formed = F[0] + F[1];
        const auto part = [&positive](const declib::Expr& there, const declib::Expr& taken) {
            return vw::min(vw::divide(positive(there), vw::plus(positive(taken), tiny)) + vw::step(-taken), 1.0);
        };
        const declib::Expr time = divergence_ ? declib::Expr{} : part(-vw::multiply(h1, condensate(pi, buoyancy, qv, {})), formed);
        const auto lasts = [&](std::size_t k) { return part(left[k + 1], time ? vw::multiply(time, F[k]) : F[k]); };
        // With c < 0 a water can feed its own growth, from almost nothing if the reactions are fast. The middle of a step that
        // resolves this has less than twice the water of its start, and more does not count.
        const auto grown = [&](std::size_t k) { return part(2.0 * left[k + 1], x.at(reactions_[k].index)); };
        const std::vector<declib::Expr> g{grown(0), grown(1)};
        const declib::Expr share = vw::multiply(vw::min(lasts(0), lasts(1)), vw::min(g[0], g[1])), rest = vw::plus(share, -1.0);
        for (std::size_t k = 0; k < n; ++k) {
            if (!rate[k].cross) continue;
            F[k] = F[k] + vw::multiply(rest, dt * rate[k].cross);
            rate[k].slope = rate[k].slope + vw::multiply(share, rate[k].cross_slope);
            for (std::size_t l = 0; l < n; ++l)
                rate[k].cross_depletion[l] = vw::multiply(vw::multiply(share, vw::step(vw::plus(g[l], -1.0))), rate[k].cross_depletion[l]);
        }
    }
    // A forward Euler step has the rate of its start.
    if (inside)
        F = coupled(rate[0].distance, {x.at(ih_), x.at(reactions_[0].index), x.at(reactions_[1].index)}, left, end, h1,
                    -condensate(pi, buoyancy, qv, {}), response, dt);
    else if (caps_ && !stage.euler()) F = settled(rate, F, left, end, h1, response, dt);
    else if (!caps_)
        // Rain takes no vapour; with a cross term it can grow by what evaporates from the cloud.
        for (std::size_t k = 0; k < n; ++k)
            if (!reactions_[k].condenses) F[k] = coupling_ == 0 ? positive(F[k]) : vw::max(F[k], -positive(F[0]));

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
    } else if (caps_) {
        // Coupled reactions. The entropy depends on the vapour that they form together, not on where it comes from. So each
        // takes no more than its water, and one factor keeps their sum between nothing and saturation.
        F[0] = vw::min(F[0], positive(left[1]));
        F[1] = vw::min(F[1], positive(left[2]));
        // Rain takes no vapour; with a cross term it can grow by what evaporates from the cloud.
        F[1] = vw::max(F[1], -positive(F[0]));
        const declib::Expr formed = F[0] + F[1];
        declib::Expr least = -positive(left[0]), most;
        if (keeps_buoyancy_) least = vw::max(least, -vw::divide(positive(S1), heating));
        if (!divergence_) {
            const declib::Expr saturation = -vw::multiply(h1, condensate(pi, buoyancy, qv, {}));
            least = vw::max(least, vw::min(saturation, 0.0));
            most = positive(saturation);
        }
        // The factor that brings a sum beyond @p end back to it.
        const auto back = [&](const declib::Expr& sum, const declib::Expr& end) {
            return vw::min(vw::divide(end, vw::max(sum, tiny)) + vw::step(-sum), 1.0);
        };
        declib::Expr factor = back(-formed, -least);
        if (most) {
            factor = vw::min(factor, back(formed, most));
            stop(vw::plus(-vw::step(vw::plus(factor, -1.0)), 1.0));
        } else {
            // With a saturation value of its own for each reaction: sum_r J_r (q_r - q_v), the entropy production, does not
            // change its sign within the step to first order.
            declib::Expr work;
            for (std::size_t k = 0; k < n; ++k) {
                const declib::Expr w = vw::multiply(F[k], rate[k].shift ? qs + rate[k].shift - qv : qs - qv);
                work = work ? work + w : w;
            }
            const declib::Expr cap = vw::min(
                vw::divide(vw::plus(vw::multiply(positive(work), h1), tiny * tiny),
                           vw::plus(vw::multiply(vw::multiply(formed, formed), response), tiny * tiny)), 1.0);
            stop(vw::multiply(vw::step(work), vw::plus(-vw::step(vw::plus(cap, -1.0)), 1.0)));
            factor = vw::min(factor, cap);
        }
        for (auto& f : F) f = vw::multiply(factor, f);
    } else {
        // Factors in [0, 1]. The share of what the reactions take from a phase that is there, 1 where they take nothing:
        const auto share = [&positive](const declib::Expr& there, const declib::Expr& taken) {
            return vw::min(vw::divide(positive(there), vw::plus(taken, tiny)) + vw::step(-taken), 1.0);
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
        for (std::size_t k = 0; k < n; ++k) F[k] = vw::multiply(factor[k], F[k]);
    }

    declib::Expr number;
    for (const auto& r : reactions_) {
        if (r.tau == 0) continue;
        const declib::Expr c = (1 / r.tau) * dt * response;
        number = number ? vw::max(number, c) : c;
    }
    stage.watch(or_zero(number, space_), number_);
    stage.watch(or_zero(stopped, space_), capped_);
    for (auto& f : F) f = (1.0 / dt) * f;
    return tendency(x, b, F);
}

std::vector<declib::Expr> PhaseChangeBracket::coupled(const declib::Expr& distance, const std::vector<declib::Expr>& middle,
                                                      const std::vector<declib::Expr>& left, const std::vector<declib::Expr>& end,
                                                      const declib::Expr& h1, const declib::Expr& saturation,
                                                      const declib::Expr& response, const declib::ScalarExpr& dt) const
{
    // The rates of the middle of a step longer than the reactions can have several solutions with c < 0, where one water grows out of
    // the other, and a sweep would go from one to the next. So the amounts are those of the reactions alone in the cell, by implicit
    // steps of (1/2, 4, all the rest) times the time T of the reactions, from what the sweep knows without them. No amount of the sweep
    // before comes in, so there is nothing to settle.
    constexpr int steps = 3;
    constexpr Real first = 0.5, growth = 8;
    const Real gamma = 1 - 1 / std::sqrt(2.0);
    const std::array<Real, 2> k{1 / reactions_[0].tau, 1 / reactions_[1].tau};
    const Real T = 1 / (k[0] + k[1]), c = coupling_ * std::sqrt(k[0] * k[1]);
    using Pair = std::array<declib::Expr, 2>;
    const auto positive = [](const declib::Expr& a) { return vw::max(a, 0.0); };
    const auto off = [](const declib::Expr& a) { return vw::plus(-a, 1.0); };
    declib::Form ones = space_->zeros();
    ones.fill(1);
    const declib::Expr one = declib::Expr::constant(std::move(ones), "1"), length = dt * one;

    // Start from the middle of the transport, which gives order 2, and for a long step from its end, since the reactions follow it.
    const declib::Expr square = vw::multiply(length, length), late = vw::divide(square, vw::plus(square, T * T));
    const auto start = [&](const declib::Expr& mid, const declib::Expr& after) { return mid + vw::multiply(late, after - mid); };
    const declib::Expr h = start(middle[0], h1);
    Pair q;
    for (std::size_t r = 0; r < 2; ++r)
        q[r] = positive(vw::divide(start(middle[r + 1] + 0.5 * (left[r + 1] - end[r + 1]), left[r + 1]), h));
    // The distance d to saturation falls by `response` per vapour formed.
    declib::Expr d = start(distance + 0.5 * vw::multiply(response, vw::divide(end[0] - left[0], h)), vw::multiply(response, saturation));
    declib::Expr vapour = vw::divide(positive(left[0]), h);

    // Each reaction takes no more than its water, rain no vapour but what evaporates from the cloud, and both stop at saturation.
    const auto bounded = [&](Pair g) {
        g[0] = vw::min(g[0], q[0]);
        g[1] = vw::max(vw::min(g[1], q[1]), -positive(g[0]));
        const declib::Expr formed = g[0] + g[1], room = vw::divide(d, response);
        const auto back = [](const declib::Expr& sum, const declib::Expr& most) {
            return vw::min(vw::divide(most, vw::max(sum, tiny)) + vw::step(-sum), 1.0);
        };
        const declib::Expr factor = vw::min(back(formed, positive(room)), back(-formed, vw::min(vapour, positive(-room))));
        return Pair{vw::multiply(factor, g[0]), vw::multiply(factor, g[1])};
    };
    const auto rates = [&](const declib::Expr& far, const Pair& water) {
        const declib::Expr cross = c * positive(vw::min(far, vw::min(water[0], water[1])));
        return Pair{k[0] * vw::min(far, water[0]) + cross, k[1] * positive(vw::min(far, water[1])) + cross};
    };

    Pair total;
    declib::Expr rest = length;
    Real next = first * T;
    for (int n = 0; n < steps; ++n, next *= growth) {
        const declib::Expr dt_n = n + 1 < steps ? vw::min(rest, next) : rest;
        if (n + 1 < steps) rest = rest - dt_n;
        // -dJ_r / dG_s, by the smallest of the arguments of each minimum.
        const declib::Expr dry = vw::step(d), less = off(vw::step(q[1] - q[0])); // q_0 > q_1
        const Pair open{vw::step(q[0] - d), vw::multiply(dry, vw::step(q[1] - d))};
        const declib::Expr both = vw::multiply(open[0], open[1]), scarce = c * (dry - both);
        const declib::Expr a0 = vw::multiply(response, k[0] * open[0] + c * both), a1 = vw::multiply(response, k[1] * open[1] + c * both);
        const declib::Expr on0 = vw::multiply(scarce, off(less)), on1 = vw::multiply(scarce, less);
        const declib::Expr z = gamma * dt_n;
        // A water that grows with its own amount is taken explicitly.
        const declib::Expr m00 = vw::plus(positive(vw::multiply(z, a0 + k[0] * off(open[0]) + on0)), 1.0),
                           m11 = vw::plus(positive(vw::multiply(z, a1 + k[1] * (dry - open[1]) + on1)), 1.0),
                           m01 = vw::multiply(z, a0 + on1), m10 = vw::multiply(z, a1 + on0);
        const declib::Expr det = vw::max(vw::multiply(m00, m11) - vw::multiply(m01, m10), 1.0);
        const auto solve = [&](const Pair& f) {
            return Pair{vw::divide(vw::multiply(m11, f[0]) - vw::multiply(m01, f[1]), det),
                        vw::divide(vw::multiply(m00, f[1]) - vw::multiply(m10, f[0]), det)};
        };
        // The two-stage Rosenbrock method ROS2: order 2 with any matrix, L-stable.
        const Pair k1 = solve(rates(d, q)), u = bounded({vw::multiply(dt_n, k1[0]), vw::multiply(dt_n, k1[1])});
        const Pair f = rates(d - vw::multiply(response, u[0] + u[1]), {positive(q[0] - u[0]), positive(q[1] - u[1])});
        const Pair k2 = solve({f[0] - 2.0 * k1[0], f[1] - 2.0 * k1[1]});
        const Pair g = bounded({vw::multiply(dt_n, 1.5 * k1[0] + 0.5 * k2[0]), vw::multiply(dt_n, 1.5 * k1[1] + 0.5 * k2[1])});
        for (std::size_t r = 0; r < 2; ++r) {
            total[r] = total[r] ? total[r] + g[r] : g[r];
            if (n + 1 < steps) q[r] = positive(q[r] - g[r]);
        }
        if (n + 1 == steps) break;
        d = d - vw::multiply(response, g[0] + g[1]);
        vapour = positive(vapour + g[0] + g[1]);
    }
    return {vw::multiply(h, total[0]), vw::multiply(h, total[1])};
}

std::vector<declib::Expr> PhaseChangeBracket::settled(const std::vector<Rate>& rate, const std::vector<declib::Expr>& F,
                                                      const std::vector<declib::Expr>& left, const std::vector<declib::Expr>& end,
                                                      const declib::Expr& h1, const declib::Expr& response, const declib::ScalarExpr& dt) const
{
    // F_r = dt J_r is that of the middle of the step, which holds half of the F'_r that the sweep starts from. With
    // a_r = (dt / 2) dJ_r / d(q_sat - q_v) and c_r = (dt / 2) dJ_r / dq_r the sweep takes the solution G of
    //   G_r = F_r - a_r sum_s (G_s - F'_s) - c_r (G_r - F'_r),
    // the same as F where it settles. The matrix is a diagonal plus one of rank 1, without a cross term.
    const declib::Expr half = (0.5 * dt) * vw::divide(1.0, h1), formed = end[0] - left[0];
    std::vector<declib::Expr> y = F, z(F.size());
    // What reaction k can form at most and at least.
    const auto possible = [&](std::size_t k) {
        const declib::Expr e = vw::min(y[k], vw::max(left[k + 1], 0.0));
        return reactions_[k].condenses ? vw::max(e, -vw::max(left[0], 0.0)) : vw::max(e, 0.0);
    };
    if (coupling_ != 0) {
        // The same with a full matrix: G = F' + (1 + M)^-1 (F - F'), M_kl = a_k + c_kl, c_kl = (dt / 2) dJ_k / dq_l. A water that grows with
        // its own amount (c_kk < 0) is left to the iteration.
        std::vector<declib::Expr> own(2), other(2), before(2), rest(2);
        for (std::size_t k = 0; k < 2; ++k) {
            const declib::Expr a = vw::multiply(vw::multiply(half, response), rate[k].slope);
            const bool cross = rate[k].cross_depletion.size() == 2;
            const declib::Expr c = vw::max(vw::multiply(half, cross ? rate[k].depletion + rate[k].cross_depletion[k] : rate[k].depletion), 0.0);
            own[k] = vw::plus(a + c, 1.0);
            other[k] = cross ? a + vw::multiply(half, rate[k].cross_depletion[1 - k]) : a;
            before[k] = left[k + 1] - end[k + 1];
            rest[k] = F[k] - before[k];
        }
        const declib::Expr det = vw::max(vw::multiply(own[0], own[1]) - vw::multiply(other[0], other[1]), 1.0);
        for (std::size_t k = 0; k < 2; ++k)
            y[k] = before[k] + vw::divide(vw::multiply(own[1 - k], rest[k]) - vw::multiply(other[k], rest[1 - k]), det);
        // Where one of them cannot go as far, the other one follows its equation with that.
        // Rain takes no vapour, but can grow by what evaporates from the cloud.
        const declib::Expr cloud = possible(0), rain = vw::max(vw::min(y[1], vw::max(left[2], 0.0)), -vw::max(cloud, 0.0));
        const std::vector<declib::Expr> beyond{y[0] - cloud, y[1] - rain};
        for (std::size_t k = 0; k < 2; ++k)
            y[k] = y[k] + vw::divide(vw::multiply(other[k], beyond[1 - k]), vw::max(own[k], 1.0));
        return y;
    }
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
    if (F.size() < 2 || !z[0] || !z[1]) return y;
    // Where one reaction runs out of water the other one takes its place: solve for each with the other one as far as it goes.
    // Without that this changes nothing.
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
                for (const auto& r : rates(v, dH, dS, false))
                    total = total + declib::sum_of(vw::multiply(r.N, r.J));
                return total;
            }), S_->unit() / Unit::time());
}

} // namespace gemina
