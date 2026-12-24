#include "gemina/brackets/phase_change.hpp"

#include <algorithm>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/brackets/step_limiter.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"
#include "gemina/functionals/shallow_water.hpp"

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
    block.expect_keys({"type", "condensation", "rain_evaporation", "initial_relative_humidity"});
    const auto add = [this, &block](const char* key, const char* variable, bool condenses) {
        const Config b = block.child_or_empty(key);
        if (b.is_null()) return;
        b.expect_keys({"tau"});
        if (!b.has("tau"))
            throw ConfigError(b.path() + ".tau", "missing (the relaxation time in seconds, or 0 with saturation-adjustment)");
        Reaction r{key, variable, condenses, 0, b.get<Real>("tau", 0.0)};
        if (!(r.tau >= 0)) throw ConfigError(b.path() + ".tau", "must not be negative");
        reactions_.push_back(std::move(r));
    };
    add("condensation", "Qc", true);
    add("rain_evaporation", "Qr", false);
    if (reactions_.empty()) throw ConfigError(path_, "phase-change needs a reaction: condensation, rain_evaporation or both");
    if (block.has("initial_relative_humidity")) {
        initial_rh_ = block.get<Real>("initial_relative_humidity", 1.0);
        if (!(initial_rh_ >= 0)) throw ConfigError(path_ + ".initial_relative_humidity", "must be 0 or more");
    }
}

void PhaseChangeBracket::bind(const VariableSet& vars, const Hamiltonian& H)
{
    H_ = dynamic_cast<const ThermalShallowWaterHamiltonian*>(&H);
    if (!H_ || !H_->moist()) throw ConfigError(path_, "phase-change needs the moist-thermal-shallow-water Hamiltonian");
    size_ = vars.size();
    ih_ = vars.index("h");
    iS_ = vars.index("S");
    iv_ = vars.index("Qv");
    for (auto& r : reactions_) r.index = vars.index(r.variable);
    const auto hspace = vars.space("h");
    to_h_ = declib::layout_identity(vars.dual_space("h"), hspace);
    // The pairing of a density with a point value carries one sign for all its cells.
    Vec s = declib::TopologicalPairing::signs(*hspace);
    PetscReal least = 0;
    check(VecMin(s, nullptr, &least));
    if (least < 0) {
        sign_ = std::make_unique<declib::Form>(hspace->zeros());
        check(VecCopy(s, sign_->global_vec()));
    }
    check(VecDestroy(&s));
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

declib::Expr PhaseChangeBracket::point_values(const declib::Expr& e) const
{
    const declib::Expr v = (*to_h_)(e);
    return sign_ ? vw::multiply(v, declib::Expr::constant(sign_->copy(), "pairing signs of h")) : v;
}

std::vector<PhaseChangeBracket::Rate> PhaseChangeBracket::rates(const StateExprs& x, const declib::Expr& pi,
                                                                const GradientExprs& dS) const
{
    const SaturationCurve& q_sat = S_->saturation();
    const Real L = H_->latent_energy();
    const declib::Expr& h = x.at(ih_);
    const declib::Expr qv = vw::divide(x.at(iv_), h);
    // How far the cell is below saturation, 0 above it.
    const declib::Expr deficit = vw::max(q_sat(pi, vw::divide(x.at(iS_), h)) - qv, 0.0);
    // dS/dQv + L beta, without the parts of dS that are zero.
    declib::Expr common;
    if (dS.at(iS_)) common = L * vw::divide(point_values(dS.at(iS_)), pi);
    if (dS.at(iv_)) common = common ? common + point_values(dS.at(iv_)) : point_values(dS.at(iv_));
    std::vector<Rate> out;
    for (const auto& r : reactions_) {
        Rate rate;
        rate.N = common;
        if (dS.at(r.index)) rate.N = common ? common - point_values(dS.at(r.index)) : -point_values(dS.at(r.index));
        if (rate.N && r.tau > 0) {
            // m = min(1, q / deficit), and where the deficit is 0: 1 for a phase that condenses, else 0.
            const declib::Expr available = vw::min(vw::max(vw::divide(x.at(r.index), h), 0.0), deficit);
            const declib::Expr m = vw::divide(r.condenses ? vw::plus(available, tiny) : available, vw::plus(deficit, tiny));
            rate.J = vw::multiply(vw::multiply(h, m), rate.N) * (q_sat.q0 * q_sat.H0 / (2 * L * r.tau));
        }
        out.push_back(std::move(rate));
    }
    return out;
}

std::vector<declib::Expr> PhaseChangeBracket::expression(const StateExprs& x, const GradientExprs& dH,
                                                         const GradientExprs& dS, const StateExprs& poisson) const
{
    (void)poisson;
    const declib::Expr pi = point_values(dH.at(iS_));
    const auto rate = rates(x, pi, dS);
    std::vector<declib::Expr> out(x.size());
    declib::Expr vapour;
    for (std::size_t k = 0; k < reactions_.size(); ++k) {
        if (!rate[k].J) continue;
        const declib::Expr J =
            bounded_ ? vw::multiply(declib::Expr::parameter(std::shared_ptr<const declib::Form>(theta_[k]), "limiter of " + reactions_[k].key),
                                    rate[k].J)
                     : rate[k].J;
        vapour = vapour ? vapour + J : J;
        out[reactions_[k].index] = -J;
    }
    if (vapour) {
        out[iv_] = vapour;
        out[iS_] = H_->latent_energy() * vw::divide(vapour, pi);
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
    dt_ = std::make_unique<declib::Form>(to_h_->range()->zeros());
    for (std::size_t k = 0; k < reactions_.size(); ++k) {
        theta_.push_back(std::make_shared<declib::Form>(to_h_->range()->zeros()));
        theta_.back()->fill(1);
    }
}

bool PhaseChangeBracket::step_sweep(int sweep, Real dt) const
{
    if (!bounded_) return false;
    sweep_ = sweep;
    dt_->fill(dt);
    if (sweep < 0)
        for (const auto& f : theta_) f->fill(1);
    return true;
}

void PhaseChangeBracket::limit_step(const State& Y, const Gradient& dH, const Gradient& dS, const State& budget) const
{
    std::vector<std::size_t> water{iv_};
    for (const auto& r : reactions_) water.push_back(r.index);
    if (!limiter_graph_) {
        StateExprs x;
        GradientExprs s;
        for (std::size_t i = 0; i < size_; ++i) x.push_back(declib::Expr::argument(Y[i].space_ptr(), "x" + std::to_string(i)));
        for (std::size_t i = 0; i < size_; ++i) s.push_back(declib::Expr::argument(dS[i].space_ptr(), "dS" + std::to_string(i)));
        const declib::Expr b = declib::Expr::argument(dH[iS_].space_ptr(), "dH/dS");
        const declib::Expr dt = declib::Expr::argument(dt_->space_ptr(), "dt");
        std::vector<declib::Expr> left;
        for (const std::size_t i : water) left.push_back(declib::Expr::argument(Y[i].space_ptr(), "budget" + std::to_string(i)));
        // The share of what the reactions take from a phase that is there.
        const auto share = [](const declib::Expr& there, const declib::Expr& taken) {
            return vw::min(vw::divide(vw::max(there, 0.0), vw::plus(taken, tiny)), 1.0);
        };
        const auto rate = rates(x, point_values(b), s);
        declib::Expr condensing;
        for (const auto& r : rate) {
            const declib::Expr c = vw::max(-(vw::multiply(dt, or_zero(r.J, dt_->space_ptr()))), 0.0);
            condensing = condensing ? condensing + c : c;
        }
        const declib::Expr vapour = share(left[0], condensing);
        std::vector<declib::Expr> out;
        for (std::size_t k = 0; k < rate.size(); ++k) {
            const declib::Expr J = vw::multiply(dt, or_zero(rate[k].J, dt_->space_ptr()));
            const declib::Expr evaporates = vw::step(J);
            out.push_back(vw::multiply(evaporates, share(left[k + 1], vw::max(J, 0.0))) +
                          vw::multiply(vw::plus(-evaporates, 1.0), vapour));
        }
        std::vector<declib::Expr> leaves = x;
        leaves.insert(leaves.end(), s.begin(), s.end());
        leaves.insert(leaves.end(), left.begin(), left.end());
        leaves.push_back(b);
        leaves.push_back(dt);
        limiter_graph_ = declib::ComposedOperator::create(out, leaves, "limits of the phase changes");
    }
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < size_; ++i) in.push_back(&Y[i]);
    for (std::size_t i = 0; i < size_; ++i) in.push_back(&dS[i]);
    for (const std::size_t i : water) in.push_back(&budget[i]);
    in.push_back(&dH[iS_]);
    in.push_back(dt_.get());
    std::vector<declib::Form> next;
    next.reserve(theta_.size());
    for (const auto& f : theta_) next.push_back(f->space().zeros());
    std::vector<declib::Form*> out;
    for (auto& f : next) out.push_back(&f);
    limiter_graph_->apply(in, out);
    for (std::size_t k = 0; k < theta_.size(); ++k) {
        Vec f = theta_[k]->global_vec();
        if (sweep_ < StepLimiter::settle_sweep) check(VecCopy(next[k].global_vec(), f));
        else check(VecPointwiseMin(f, f, next[k].global_vec()));
    }
}

void PhaseChangeBracket::adjust_initial_state(State& x) const
{
    const Real least = stats_(x, "min pi", [this](const StateExprs& v) { return declib::min_of(H_->buoyancy_gradient(v)); });
    if (!(least > 0))
        throw ConfigError(path_, "phase-change needs h / 2 + b > 0 (the temperature must be positive); the initial state has " +
                                     std::to_string(least) + " somewhere: raise the zero level of the topography");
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
            declib::Expr e;
            for (int k = 0; k < iterations; ++k) {
                // F = q_v - (1 + tau/dt) e - q_sat(e), which falls with e and is concave.
                const declib::Expr qe = e ? vw::multiply(qs, vw::exp(vw::multiply(kappa, e))) : qs;
                const declib::Expr F = e ? qv - vw::multiply(one_r, e) - qe : qv - qe;
                const declib::Expr step = vw::divide(F, one_r + vw::multiply(kappa, qe));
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
    if (!tendency_obstacle().empty()) return;
    row.add("entropy_production_phase-change", stats_(x, "entropy production", [this](const StateExprs& v) {
                // N_r[S] J_r at the state, with the entropy gradient of the graph of S.
                const auto S = declib::ComposedFunctional::create(*S_->expression(v), v, "entropy");
                GradientExprs dS;
                for (std::size_t j = 0; j < v.size(); ++j) dS.push_back(S->gradient_expression(static_cast<int>(j)));
                declib::ScalarExpr total;
                for (const auto& r : rates(v, H_->buoyancy_gradient(v), dS))
                    total = total + declib::sum_of(vw::multiply(r.N, r.J));
                return total;
            }));
}

} // namespace gemina
