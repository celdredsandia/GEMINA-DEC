#include "gemina/system/metriplectic.hpp"

#include <algorithm>
#include <cmath>

#include "gemina/core/errors.hpp"

namespace gemina {

MetriplecticSystem::MetriplecticSystem(std::shared_ptr<const DecContext> ctx, const Config& model)
    : ctx_(std::move(ctx)), vars_(ctx_)
{
    model.expect_keys({"type", "poisson_brackets", "metric_brackets", "hamiltonian", "entropy"});

    const Config pb = model.child("poisson_brackets");
    if (!pb.is_sequence() || pb.size() == 0) throw ConfigError(pb.path(), "expected a non-empty list of brackets");
    for (std::size_t i = 0; i < pb.size(); ++i) {
        const Config b = pb.at(i);
        poisson_.push_back(PoissonBracketRegistry::instance().create(b.get<std::string>("type"), b.child("type").path(),
                                                                     ctx_, b));
        for (const auto& v : poisson_.back()->variables()) {
            if (vars_.contains(v.name)) {
                if (!(vars_[vars_.index(v.name)].type == v.type))
                    throw ConfigError(b.path(), "variable '" + v.name + "' is declared with two different form types");
                continue;
            }
            vars_.add(v, b.path());
        }
    }
    const Config mb = model.child_or_empty("metric_brackets");
    if (!mb.is_null()) {
        if (!mb.is_sequence()) throw ConfigError(mb.path(), "expected a list of metric brackets");
        for (std::size_t i = 0; i < mb.size(); ++i) {
            const Config b = mb.at(i);
            metric_.push_back(MetricBracketRegistry::instance().create(b.get<std::string>("type"), b.child("type").path(),
                                                                       ctx_, b));
        }
    }

    const Config hc = model.child("hamiltonian");
    H_ = HamiltonianRegistry::instance().create(hc.get<std::string>("type"), hc.child("type").path(), ctx_, hc);
    for (const auto& name : H_->required_variables())
        if (!vars_.contains(name))
            throw ConfigError(hc.path(), "the Hamiltonian reads '" + name + "', which none of the brackets provides");

    const Config sc = model.child_or_empty("entropy");
    if (!sc.is_null()) {
        S_ = EntropyRegistry::instance().create(sc.get<std::string>("type"), sc.child("type").path(), ctx_, sc);
        for (const auto& name : S_->required_variables())
            if (!vars_.contains(name))
                throw ConfigError(sc.path(), "the entropy reads '" + name + "', which no bracket provides");
    }
    if (!metric_.empty() && !S_) throw ConfigError(model.path(), "metric brackets need an entropy");

    for (auto& b : poisson_) b->bind(vars_);
    for (auto& b : metric_) b->bind(vars_);
    H_->bind(vars_);
    if (S_) S_->bind(vars_);
    (void)vars_.state_space();
    for (std::size_t i = 0; i < vars_.size(); ++i)
        pairings_.push_back(declib::TopologicalPairing::create(vars_.space(vars_[i].name)));
    scratch_dH_ = std::make_unique<Gradient>(vars_.make_gradient());
    for (std::size_t i = 0; i < vars_.size(); ++i) all_.push_back(i);
    scratch_dS_ = std::make_unique<Gradient>(vars_.make_gradient());

    // Partitioned structure for staggered integrators.
    if (poisson_.size() != 1) obstacle_ = "staggered integrators need exactly one Poisson bracket";
    else if (!metric_.empty()) obstacle_ = "staggered integrators do not support metric brackets";
    else if (poisson_[0]->partition().size() != 2)
        obstacle_ = "the bracket '" + poisson_[0]->name() + "' has no partitioned form";
    else {
        groups_ = poisson_[0]->partition();
        if (!H_->separable(groups_[0]) || !H_->separable(groups_[1]))
            obstacle_ = "the Hamiltonian is not separable between the bracket's two groups of variables";
        else
            partitioned_ = true;
    }
    linear_ = partitioned_ && poisson_[0]->state_independent() && H_->polynomial_degree() == 2;
}

void MetriplecticSystem::initialize(const InitialCondition& ic, State& x) const
{
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        if (H_->discretize(i, ic, 0.0, x[i])) continue;
        const ScalarField* f = ic.scalar(vars_[i].name);
        if (!f) throw ConfigError("initial-conditions", "the initial condition does not define '" + vars_[i].name + "'");
        discretize_scalar(*f, x[i], "initial-conditions");
    }
    H_->constrain(x, all_);
    for (const auto& b : poisson_) b->initialized(x);
    H0_ = H_->value(x);
    have_H0_ = true;
}

bool MetriplecticSystem::exact_state(const InitialCondition& ic, Real t, State& x) const
{
    if (!ic.has_exact_solution()) return false;
    for (std::size_t i = 0; i < vars_.size(); ++i)
        if (!H_->discretize(i, ic, t, x[i])) return false;
    H_->constrain(x, all_);
    return true;
}

void MetriplecticSystem::rhs(Real, const State& x, State& xdot) const
{
    H_->gradient(x, *scratch_dH_);
    xdot.fill(0);
    for (const auto& b : poisson_) b->apply(x, *scratch_dH_, xdot);
    if (!metric_.empty()) {
        S_->gradient(x, *scratch_dS_);
        for (const auto& b : metric_) b->apply(x, *scratch_dH_, *scratch_dS_, xdot);
    }
    H_->constrain(xdot, all_);
}

void MetriplecticSystem::rhs_frozen(const State& Y, const Gradient& g, const Gradient* sigma, State& xdot) const
{
    xdot.fill(0);
    for (const auto& b : poisson_) b->apply(Y, g, xdot);
    if (!metric_.empty()) {
        if (!sigma) throw Error("rhs_frozen: metric brackets need the entropy gradient");
        for (const auto& b : metric_) b->apply(Y, g, *sigma, xdot);
    }
    H_->constrain(xdot, all_);
}

Real MetriplecticSystem::energy(const State& x) const { return H_->value(x); }
Real MetriplecticSystem::entropy(const State& x) const { return S_ ? S_->value(x) : 0.0; }
void MetriplecticSystem::energy_gradient(const State& x, Gradient& g) const { H_->gradient(x, g); }

void MetriplecticSystem::entropy_gradient(const State& x, Gradient& g) const
{
    if (S_) S_->gradient(x, g);
    else g.fill(0);
}

int MetriplecticSystem::functional_degree() const
{
    const int h = H_->polynomial_degree();
    if (!S_) return h;
    const int s = S_->polynomial_degree();
    return (h < 0 || s < 0) ? -1 : std::max(h, s);
}

Real MetriplecticSystem::max_wavespeed(Real, const State& x) const { return H_->max_wavespeed(x); }

Real MetriplecticSystem::pair(const State& x, const Gradient& g) const
{
    Real s = 0;
    for (std::size_t i = 0; i < vars_.size(); ++i) s += PetscRealPart((*pairings_[i])(x[i], g[i]));
    return s;
}

Real MetriplecticSystem::poisson_bilinear(const State& x, const Gradient& a, const Gradient& b) const
{
    Gradient pa = a.copy(), pb = b.copy();
    H_->constrain(pa, all_);
    H_->constrain(pb, all_);
    State jb = vars_.make_state();
    for (const auto& br : poisson_) br->apply(x, pb, jb);
    H_->constrain(jb, all_);
    return pair(jb, pa);
}

void MetriplecticSystem::group_tendency(std::size_t g, const State& x, State& xdot) const
{
    if (!partitioned_) throw Error("group_tendency: " + obstacle_);
    H_->partial_gradient(x, groups_.at(1 - g), *scratch_dH_);
    poisson_[0]->apply_group(g, x, *scratch_dH_, xdot);
    H_->constrain(xdot, groups_.at(g));
}

void MetriplecticSystem::statistics(Real, const State& x, StatsRow& row) const
{
    const Real H = H_->value(x);
    row.add("energy", H);
    if (have_H0_) row.add("energy_change", H0_ != 0 ? (H - H0_) / std::abs(H0_) : H - H0_);
    if (S_) row.add("entropy", S_->value(x));
    H_->statistics(x, row);
    if (S_) S_->statistics(x, row);
    for (const auto& b : poisson_) b->statistics(x, row);
    for (const auto& b : metric_) b->statistics(x, row);
}

} // namespace gemina
