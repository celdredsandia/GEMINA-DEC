#include "gemina/system/metriplectic.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <span>

#include "gemina/core/errors.hpp"
#include "gemina/ic/initial_condition.hpp"

namespace gemina {

namespace {

/// A scalar profile read at x + offset.
/// y = where(x): the point at which a shifted field is read.
using PointMap = std::function<void(std::span<const Real> x, std::span<Real> y)>;

class ShiftedField final : public ScalarField {
public:
    ShiftedField(const ScalarField& f, PointMap where) : f_(f), where_(std::move(where)) {}
    [[nodiscard]] Real operator()(std::span<const Real> x) const override
    {
        Real y[3] = {0, 0, 0};
        where_(x, std::span<Real>(y, x.size()));
        return f_(std::span<const Real>(y, x.size()));
    }

private:
    const ScalarField& f_;
    PointMap where_;
};

/// An initial condition read at where(x): the fields one cell beyond an inflow face.
class ShiftedIC final : public InitialCondition {
public:
    ShiftedIC(const InitialCondition& ic, PointMap where) : ic_(ic), where_(std::move(where)) {}
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override
    {
        const auto it = cache_.find(name);
        if (it != cache_.end()) return it->second.get();
        const ScalarField* f = ic_.scalar(name);
        if (!f) return nullptr;
        return (cache_[name] = std::make_unique<ShiftedField>(*f, where_)).get();
    }
    bool scalar_at(const std::string& name, Real t, ScalarFunction& f) const override
    {
        ScalarFunction g;
        if (!ic_.scalar_at(name, t, g)) return false;
        f = [g, where = where_](std::span<const Real> x) {
            Real y[3] = {0, 0, 0};
            where(x, std::span<Real>(y, x.size()));
            return g(std::span<const Real>(y, x.size()));
        };
        return true;
    }
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override
    {
        VectorFunction g;
        if (!ic_.vector_field(name, t, g)) return false;
        f = [g, where = where_](std::span<const Real> x, std::span<Scalar> v) {
            Real y[3] = {0, 0, 0};
            where(x, std::span<Real>(y, x.size()));
            g(std::span<const Real>(y, x.size()), v);
        };
        return true;
    }
    [[nodiscard]] bool has_exact_solution() const override { return false; }

private:
    const InitialCondition& ic_;
    PointMap where_;
    mutable std::map<std::string, std::unique_ptr<ScalarField>> cache_;
};

} // namespace

MetriplecticSystem::MetriplecticSystem(std::shared_ptr<const DecContext> ctx, const Config& model)
    : ctx_(std::move(ctx)), vars_(ctx_)
{
    model.expect_keys({"type", "poisson_brackets", "metric_brackets", "hamiltonian", "entropy", "variables", "forcings"});

    auto add_variable = [this](const StateVariable& v, const std::string& path) {
        if (vars_.contains(v.name)) {
            if (!(vars_[vars_.index(v.name)].type == v.type))
                throw ConfigError(path, "variable '" + v.name + "' is declared with two different form types");
            return;
        }
        vars_.add(v, path);
    };

    const Config pb = model.child("poisson_brackets");
    if (!pb.is_sequence() || pb.size() == 0) throw ConfigError(pb.path(), "expected a non-empty list of brackets");
    for (std::size_t i = 0; i < pb.size(); ++i) {
        const Config b = pb.at(i);
        poisson_.push_back(PoissonBracketRegistry::instance().create(b.get<std::string>("type"), b.child("type").path(),
                                                                     ctx_, b));
        for (const auto& v : poisson_.back()->variables()) add_variable(v, b.path());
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
    for (const auto& v : H_->variables()) add_variable(v, hc.path());

    const Config sc = model.child_or_empty("entropy");
    if (!sc.is_null()) {
        S_ = EntropyRegistry::instance().create(sc.get<std::string>("type"), sc.child("type").path(), ctx_, sc);
        for (const auto& v : S_->variables()) add_variable(v, sc.path());
    }

    // Passive tracers from model.variables.tracers.
    const Config vc = model.child_or_empty("variables");
    vc.expect_keys({"tracers"});
    const Config tracers = vc.child_or_empty("tracers");
    if (!tracers.is_null()) {
        if (!tracers.is_sequence()) throw ConfigError(tracers.path(), "expected a list of tracers");
        const int n = ctx_->dim();
        for (std::size_t i = 0; i < tracers.size(); ++i) {
            const Config t = tracers.at(i);
            t.expect_keys({"name", "degree", "orientation"});
            StateVariable v;
            v.name = t.get<std::string>("name");
            v.type.degree = t.get<int>("degree", n);
            v.type.orientation = t.has("orientation") ? parse_orientation(t.child("orientation"))
                                                      : (v.type.degree == n ? declib::Orientation::Twisted
                                                                            : declib::Orientation::Straight);
            v.role = Role::Inactive;
            if (vars_.contains(v.name)) throw ConfigError(t.child("name").path(), "variable '" + v.name + "' already exists");
            vars_.add(v, t.path());
        }
    }

    for (const auto& name : H_->required_variables())
        if (!vars_.contains(name))
            throw ConfigError(hc.path(), "the Hamiltonian reads '" + name + "', which no bracket or functional provides");
    if (S_)
        for (const auto& name : S_->required_variables())
            if (!vars_.contains(name))
                throw ConfigError(sc.path(), "the entropy reads '" + name + "', which no bracket or functional provides");

    const Config fc = model.child_or_empty("forcings");
    if (!fc.is_null()) {
        if (!fc.is_sequence()) throw ConfigError(fc.path(), "expected a list of forcings");
        for (std::size_t i = 0; i < fc.size(); ++i) {
            const Config f = fc.at(i);
            forcings_.push_back(ForcingRegistry::instance().create(f.get<std::string>("type"), f.child("type").path(),
                                                                   ctx_, f));
            for (const auto& v : forcings_.back()->variables()) {
                if (vars_.contains(v.name))
                    throw ConfigError(f.path(), "the forcing's variable '" + v.name + "' already exists");
                vars_.add(v, f.path());
                accumulators_.push_back(vars_.index(v.name));
            }
            for (const auto& name : forcings_.back()->required_variables())
                if (!vars_.contains(name))
                    throw ConfigError(f.path(), "the forcing reads '" + name + "', which the model does not have");
            for (std::size_t j = 0; j + 1 < forcings_.size(); ++j)
                if (forcings_[j]->name() == forcings_.back()->name())
                    throw ConfigError(f.path(), "forcing '" + forcings_.back()->name() + "' is listed twice");
        }
    }
    term_names_.push_back("model");
    for (const auto& f : forcings_) term_names_.push_back(f->name());
    if (!metric_.empty() && !S_) throw ConfigError(model.path(), "metric brackets need an entropy");

    for (auto& b : poisson_) b->bind(vars_);
    H_->bind(vars_);
    for (auto& b : poisson_) b->bind_energy(*H_);
    for (auto& b : metric_) b->bind(vars_, *H_);
    {
        std::vector<const PoissonBracket*> brackets;
        for (const auto& b : poisson_) brackets.push_back(b.get());
        for (auto& b : metric_) b->bind_poisson(brackets);
    }
    if (S_) S_->bind(vars_);
    for (auto& f : forcings_) f->bind(vars_, *H_);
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

void MetriplecticSystem::discretize_state(const InitialCondition& ic, State& x) const
{
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        if (is_accumulator(i)) {
            x[i].fill(0);
            continue;
        }
        if (H_->discretize(i, ic, 0.0, x[i])) continue;
        const ScalarField* f = ic.scalar(vars_[i].name);
        if (!f) throw ConfigError("initial-conditions", "the initial condition does not define '" + vars_[i].name + "'");
        discretize_scalar(*f, x[i], "initial-conditions");
    }
    H_->constrain(x, all_);
}

bool MetriplecticSystem::discretize_state_at(const InitialCondition& ic, Real t, State& x) const
{
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        if (is_accumulator(i)) {
            x[i].fill(0);
            continue;
        }
        if (H_->discretize(i, ic, t, x[i])) continue;
        InitialCondition::ScalarFunction f;
        if (!ic.scalar_at(vars_[i].name, t, f)) return false;
        declib::Form g = x[i].space().from_function([&f](std::span<const Real> p, std::span<Scalar> v) { v[0] = f(p); });
        x[i].fill(0).axpy(1, g);
    }
    H_->constrain(x, all_);
    return true;
}

void MetriplecticSystem::set_inflow(const Inflow& in, Real t) const
{
    const auto& seg = ctx_->boundary_segments().at(in.segment);
    // Read the state one cell beyond the face (x +- h e_axis, or the next cell's image on a mapped grid).
    ShiftedIC shifted(*in.source, [ctx = ctx_.get(), a = seg.axis, side = seg.side](std::span<const Real> x,
                                                                                    std::span<Real> y) {
        ctx->beyond_face(a, side, x, y);
    });
    if (!inflow_scratch_) {
        inflow_scratch_ = std::make_unique<State>(vars_.make_state());
        inflow_dH_ = std::make_unique<Gradient>(vars_.make_gradient());
    }
    State& g = *inflow_scratch_;
    if (!in.moving) {
        discretize_state(shifted, g);
    } else if (!discretize_state_at(shifted, t, g)) {
        throw ConfigError(seg.path, "a moving inflow needs a state whose fields are defined at every time (the "
                                    "initial condition '" + in.name + "' gives only its initial fields)");
    }
    H_->gradient(g, *inflow_dH_);
    for (const auto& b : poisson_) b->set_inflow_state(in.segment, g, *inflow_dH_);
    // The exterior state enters the time step: a jet faster than anything inside the domain.
    in.speed = H_->max_wavespeed(g);
}

void MetriplecticSystem::update_inflow(Real t) const
{
    if (!any_moving_ || t == inflow_time_) return;
    for (const auto& in : inflows_)
        if (in.moving) set_inflow(in, t);
    inflow_time_ = t;
}

void MetriplecticSystem::initialize(const InitialCondition& ic, State& x) const
{
    discretize_state(ic, x);
    for (const auto& f : forcings_) f->adjust_initial_state(x);
    // Inflow segments: their state one cell beyond the face, at the initial time.
    inflows_.clear();
    inflow_sources_.clear();
    any_moving_ = false;
    for (const auto& seg : ctx_->boundary_segments()) {
        if (seg.type != BoundaryType::Inflow) continue;
        Inflow in;
        in.segment = seg.index;
        in.moving = seg.moving;
        if (seg.state.is_null()) {
            in.source = &ic;
            in.name = "of the run";
        } else {
            in.name = seg.state.get<std::string>("name");
            inflow_sources_.push_back(InitialConditionRegistry::instance().create(
                in.name, seg.state.child("name").path(), ctx_, seg.state.child_or_empty("params")));
            in.source = inflow_sources_.back().get();
        }
        any_moving_ = any_moving_ || in.moving;
        if (in.moving) set_inflow(in, 1.0); // fails now if the state has no fields at later times
        set_inflow(in, 0.0);
        inflows_.push_back(in);
    }
    inflow_time_ = 0;
    for (const auto& b : poisson_) b->initialized(x);
    for (const auto& f : forcings_) f->initialized(x);
    H0_ = H_->value(x);
    have_H0_ = true;
}

bool MetriplecticSystem::exact_state(const InitialCondition& ic, Real t, State& x) const
{
    if (!ic.has_exact_solution()) return false;
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        if (!has_exact_variable(i)) {
            x[i].fill(0);
            continue;
        }
        if (!H_->discretize(i, ic, t, x[i])) return false;
    }
    H_->constrain(x, all_);
    return true;
}

void MetriplecticSystem::rhs(Real t, const State& x, State& xdot) const { rhs_terms(t, x, xdot, all_terms()); }

std::vector<bool> MetriplecticSystem::all_terms() const { return std::vector<bool>(term_names_.size(), true); }

std::vector<bool> MetriplecticSystem::select_terms(const std::vector<std::string>& names, const std::string& path) const
{
    std::vector<bool> on(term_names_.size(), false);
    for (const auto& name : names) {
        const auto it = std::find(term_names_.begin(), term_names_.end(), name);
        if (it == term_names_.end()) {
            std::string known;
            for (const auto& t : term_names_) known += (known.empty() ? "" : ", ") + t;
            throw ConfigError(path, "unknown term '" + name + "' (the model has " + known + ")");
        }
        on[static_cast<std::size_t>(it - term_names_.begin())] = true;
    }
    return on;
}

void MetriplecticSystem::rhs_terms(Real t, const State& x, State& xdot, const std::vector<bool>& terms) const
{
    update_inflow(t);
    xdot.fill(0);
    if (terms.at(0)) {
        H_->gradient(x, *scratch_dH_);
        for (const auto& b : poisson_) {
            b->prepare(x, *scratch_dH_);
            b->apply(x, *scratch_dH_, xdot);
        }
        if (!metric_.empty()) {
            S_->gradient(x, *scratch_dS_);
            for (const auto& b : metric_) b->prepare(x, *scratch_dH_, xdot);
            for (const auto& b : metric_) b->apply(x, *scratch_dH_, *scratch_dS_, xdot);
        }
        for (const auto& b : poisson_) b->open_boundary(x, *scratch_dH_, xdot);
    }
    for (std::size_t i = 0; i < forcings_.size(); ++i)
        if (terms.at(i + 1)) forcings_[i]->apply(t, x, xdot);
    H_->constrain(xdot, all_);
}

void MetriplecticSystem::rhs_frozen(const State& Y, const Gradient& g, const Gradient* sigma, State& xdot) const
{
    xdot.fill(0);
    for (const auto& b : poisson_) {
        b->prepare(Y, g);
        b->apply(Y, g, xdot);
    }
    if (!metric_.empty()) {
        if (!sigma) throw Error("rhs_frozen: metric brackets need the entropy gradient");
        for (const auto& b : metric_) b->prepare(Y, g, xdot);
        for (const auto& b : metric_) b->apply(Y, g, *sigma, xdot);
    }
    for (const auto& b : poisson_) b->open_boundary(Y, g, xdot);
    H_->constrain(xdot, all_);
}

bool MetriplecticSystem::step_sweep(int sweep, Real dt) const
{
    bool any = false;
    for (const auto& b : metric_) any = b->step_sweep(sweep, dt) || any;
    return any;
}

bool MetriplecticSystem::has_local_energy() const { return H_->has_local_energy(); }

Real MetriplecticSystem::restore_local_energy(const State& x0, const Gradient& g, State& x) const
{
    return H_->restore_local_energy(x0, g, x);
}

bool MetriplecticSystem::admissible(const State& x) const
{
    if (!H_->admissible(x)) return false;
    for (const auto& b : metric_)
        if (!b->step_admissible(x)) return false;
    return true;
}

void MetriplecticSystem::state_weights(const State& x, State& w) const { H_->state_weights(x, w); }

bool MetriplecticSystem::boundary_term(const State& x, State& beta) const
{
    beta.fill(0);
    H_->gradient(x, *scratch_dH_);
    bool any = false;
    for (const auto& b : poisson_) any = b->open_boundary(x, *scratch_dH_, beta) || any;
    H_->constrain(beta, all_);
    return any;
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

Real MetriplecticSystem::max_wavespeed(Real t, const State& x) const
{
    Real c = H_->max_wavespeed(x);
    if (!inflows_.empty()) {
        update_inflow(t);
        for (const auto& in : inflows_) c = std::max(c, in.speed);
    }
    return c;
}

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
    H_->gradient(x, *scratch_dH_);
    for (const auto& br : poisson_) {
        br->prepare(x, *scratch_dH_);
        br->apply(x, pb, jb);
    }
    H_->constrain(jb, all_);
    return pair(jb, pa);
}

void MetriplecticSystem::group_tendency(std::size_t g, const State& x, State& xdot) const
{
    if (!brackets_partitioned()) throw Error("group_tendency: " + obstacle_);
    H_->partial_gradient(x, groups_.at(1 - g), *scratch_dH_);
    poisson_[0]->prepare(x, *scratch_dH_);
    poisson_[0]->apply_group(g, x, *scratch_dH_, xdot);
    H_->constrain(xdot, groups_.at(g));
}

void MetriplecticSystem::statistics(Real t, const State& x, StatsRow& row) const
{
    const Real H = H_->value(x);
    row.add("energy", H);
    if (have_H0_) row.add("energy_change", H0_ != 0 ? (H - H0_) / std::abs(H0_) : H - H0_);
    if (S_) row.add("entropy", S_->value(x));
    H_->statistics(x, row);
    if (S_) S_->statistics(x, row);
    for (const auto& b : poisson_) b->statistics(x, row);
    for (const auto& b : metric_) b->statistics(x, row);
    if (ctx_->has_open_boundaries()) {
        update_inflow(t);
        State beta = vars_.make_state();
        if (boundary_term(x, beta)) {
            H_->gradient(x, *scratch_dH_);
            row.add("boundary_energy_rate", pair(beta, *scratch_dH_));
            const int n = ctx_->dim();
            for (std::size_t i = 0; i < vars_.size(); ++i) {
                const auto& t = vars_[i].type;
                if (t.degree != n || t.orientation != declib::Orientation::Twisted ||
                    t.bundle.kind() != declib::BundleKind::Scalar)
                    continue;
                PetscScalar sum;
                VecSum(beta[i].global_vec(), &sum);
                row.add("boundary_mass_rate_" + vars_[i].name, PetscRealPart(sum));
            }
        }
    }
    for (const auto& f : forcings_) f->statistics(t, x, row);
}

bool MetriplecticSystem::forcings_staggered(const std::vector<bool>& terms) const
{
    for (std::size_t i = 0; i < forcings_.size(); ++i)
        if (terms.at(i + 1) && !forcings_[i]->staggered()) return false;
    return true;
}

void MetriplecticSystem::forcing_substep(std::size_t g, Real t, Real h, const State& before, State& x,
                                         const std::vector<bool>& terms) const
{
    for (std::size_t i = 0; i < forcings_.size(); ++i)
        if (terms.at(i + 1)) forcings_[i]->substep(groups_.at(g), t, h, before, x);
}

void MetriplecticSystem::forcing_derivative(Real t, int k, State& out, const std::vector<bool>& terms) const
{
    for (std::size_t i = 0; i < forcings_.size(); ++i)
        if (terms.at(i + 1)) forcings_[i]->derivative(t, k, out);
}

void MetriplecticSystem::forcing_accumulate(std::size_t g, const ForcingInterval& update, State& x,
                                            const std::vector<bool>& terms) const
{
    for (std::size_t i = 0; i < forcings_.size(); ++i)
        if (terms.at(i + 1)) forcings_[i]->accumulate(groups_.at(g), update, x);
}

void Forcing::derivative(Real t, int k, State& out) const
{
    (void)t, (void)k, (void)out;
    throw Error(name() + ": the forcing does not provide the time derivatives that fourth-order staggered methods "
                         "need; use a second-order method or a composition");
}

TermSubsystem::TermSubsystem(const MetriplecticSystem& system, std::vector<bool> terms)
    : sys_(system), terms_(std::move(terms))
{
}

bool TermSubsystem::brackets_only() const noexcept
{
    if (terms_.empty() || !terms_[0]) return false;
    for (std::size_t i = 1; i < terms_.size(); ++i)
        if (terms_[i]) return false;
    return true;
}

std::string TermSubsystem::partition_obstacle() const
{
    if (terms_.empty() || !terms_[0]) return "staggered methods need the 'model' term in their group";
    if (!sys_.brackets_partitioned()) return sys_.partition_obstacle();
    if (!sys_.forcings_staggered(terms_))
        return "the group has a forcing that depends on the state, which staggered methods do not advance";
    return "";
}

MetriplecticTarget metriplectic_target(const System& system)
{
    if (const auto* m = dynamic_cast<const MetriplecticSystem*>(&system)) return {m, !m->has_forcings()};
    if (const auto* v = dynamic_cast<const TermSubsystem*>(&system)) return {&v->base(), v->brackets_only()};
    return {};
}

} // namespace gemina
