#include "gemina/system/metriplectic.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <span>
#include <utility>

#include "gemina/core/errors.hpp"
#include "gemina/ic/scaled_fields.hpp"

namespace gemina {

namespace {

/// @p s as a form of one number.
declib::Expr as_form(const declib::ScalarExpr& s, const declib::SpacePtr& number)
{
    declib::Form one = number->zeros();
    one.fill(1);
    return s * declib::Expr::constant(std::move(one), "1");
}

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

/// An initial condition read at where(x): the fields one cell beyond an inflow face, vectors turned by the angle -turn.
class ShiftedIC final : public InitialCondition {
public:
    ShiftedIC(const InitialCondition& ic, PointMap where, Real turn) : ic_(ic), where_(std::move(where)), turn_(turn) {}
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
        f = [g, where = where_, turn = turn_](std::span<const Real> x, std::span<Scalar> v) {
            Real y[3] = {0, 0, 0};
            where(x, std::span<Real>(y, x.size()));
            g(std::span<const Real>(y, x.size()), v);
            if (turn == 0) return;
            const Real c = std::cos(turn), s = std::sin(turn);
            const Scalar v0 = v[0], v1 = v[1];
            v[0] = c * v0 + s * v1;
            v[1] = c * v1 - s * v0;
        };
        return true;
    }
    [[nodiscard]] bool has_exact_solution() const override { return ic_.has_exact_solution(); }
    [[nodiscard]] int quadrature_order() const override { return ic_.quadrature_order(); }

private:
    const InitialCondition& ic_;
    PointMap where_;
    Real turn_;
    mutable std::map<std::string, std::unique_ptr<ScalarField>> cache_;
};

} // namespace

MetriplecticSystem::MetriplecticSystem(std::shared_ptr<const DecContext> ctx, const Config& model)
    : ctx_(std::move(ctx)), vars_(ctx_)
{
    model.expect_keys({"type", "poisson_brackets", "metric_brackets", "hamiltonian", "entropy", "variables", "forcings"});
    ctx_->check_boundary_types({BoundaryType::SlipWall, BoundaryType::Transmissive, BoundaryType::Inflow}, "a metriplectic model");
    ctx_->check_inflow_grid("a metriplectic model");

    const auto check_scales = [this](const auto& component, const Config& block) {
        if (ctx_->scales() && !component.supports_scales())
            throw ConfigError(block.child("type").path(), "'" + block.get<std::string>("type") +
                                                              "' does not support scaled variables (the scales block) yet");
    };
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
        check_scales(*poisson_.back(), b);
        for (const auto& v : poisson_.back()->variables()) add_variable(v, b.path());
    }
    const Config mb = model.child_or_empty("metric_brackets");
    if (!mb.is_null()) {
        if (!mb.is_sequence()) throw ConfigError(mb.path(), "expected a list of metric brackets");
        for (std::size_t i = 0; i < mb.size(); ++i) {
            const Config b = mb.at(i);
            metric_.push_back(MetricBracketRegistry::instance().create(b.get<std::string>("type"), b.child("type").path(),
                                                                       ctx_, b));
            check_scales(*metric_.back(), b);
            for (const auto& v : metric_.back()->variables()) {
                if (vars_.contains(v.name)) throw ConfigError(b.path(), "the bracket's variable '" + v.name + "' already exists");
                vars_.add(v, b.path());
                accumulators_.push_back(vars_.index(v.name));
            }
        }
    }

    const Config hc = model.child("hamiltonian");
    H_ = HamiltonianRegistry::instance().create(hc.get<std::string>("type"), hc.child("type").path(), ctx_, hc);
    check_scales(*H_, hc);
    for (const auto& v : H_->variables()) add_variable(v, hc.path());

    const Config sc = model.child_or_empty("entropy");
    if (!sc.is_null()) {
        S_ = EntropyRegistry::instance().create(sc.get<std::string>("type"), sc.child("type").path(), ctx_, sc);
        check_scales(*S_, sc);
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
            check_scales(*forcings_.back(), f);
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
    if (S_) {
        S_->bind_energy(*H_);
        S_->bind(vars_);
        for (auto& b : poisson_) b->bind_entropy(*S_);
        for (auto& b : metric_) b->bind_entropy(*S_);
    }
    for (auto& f : forcings_) f->bind(vars_, *H_);
    (void)vars_.state_space();
    for (std::size_t i = 0; i < vars_.size(); ++i) {
        const auto pairing = [](auto p) {
            return [p](const declib::Form& a, const declib::Form& b) { return (*p)(a, b); };
        };
        if (vars_[i].boundary) pairings_.emplace_back(pairing(declib::BoundaryTopologicalPairing::create(vars_.space(i))));
        else pairings_.emplace_back(pairing(declib::TopologicalPairing::create(vars_.space(i))));
    }
    scratch_dH_ = std::make_unique<Gradient>(vars_.make_gradient());
    for (std::size_t i = 0; i < vars_.size(); ++i) all_.push_back(i);
    scratch_dS_ = std::make_unique<Gradient>(vars_.make_gradient());

    // Partitioned structure for staggered integrators.
    if (poisson_.size() != 1) obstacle_ = "staggered integrators need exactly one Poisson bracket";
    else if (poisson_[0]->partition().size() != 2)
        obstacle_ = "the bracket '" + poisson_[0]->name() + "' has no partitioned form";
    else {
        groups_ = poisson_[0]->partition();
        if (!H_->separable(groups_[0]) || !H_->separable(groups_[1]))
            obstacle_ = "the Hamiltonian is not separable between the bracket's two groups of variables";
        else
            partitioned_ = true;
    }
    if (ctx_->has_open_boundaries() && partitioned_)
        open_obstacle_ = "waves leave through the open boundaries at a rate that depends on the field advanced, which this method does not solve; use leapfrog-ohmic";
    linear_ = partitioned_ && poisson_[0]->state_independent() && H_->polynomial_degree_in(groups_[0]) == 2 &&
              H_->polynomial_degree_in(groups_[1]) == 2;
    build_graphs();
}

// ---------------------------------------------------------------------------------------------------------------
// Expression graphs

namespace {

void copy_into(const std::vector<const declib::Form*>& in, std::size_t offset, declib::MultiForm& dst)
{
    for (std::size_t i = 0; i < dst.size(); ++i)
        if (VecCopy(in.at(offset + i)->global_vec(), dst[i].global_vec()))
            throw Error("expression graph: PETSc error in VecCopy");
}

std::vector<declib::Form*> components(declib::MultiForm& v)
{
    std::vector<declib::Form*> out;
    for (std::size_t i = 0; i < v.size(); ++i) out.push_back(&v[i]);
    return out;
}

std::vector<const declib::Form*> components(const declib::MultiForm& v)
{
    std::vector<const declib::Form*> out;
    for (std::size_t i = 0; i < v.size(); ++i) out.push_back(&v[i]);
    return out;
}

bool same_nodes(const std::vector<declib::Expr>& a, const std::vector<declib::Expr>& b)
{
    if (a.size() != b.size()) return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (a[i].node() != b[i].node()) return false;
    return true;
}

std::string join(const std::vector<std::string>& v)
{
    std::string out;
    for (std::size_t i = 0; i < v.size(); ++i) out += (i ? (i + 1 == v.size() ? " and " : ", ") : "") + v[i];
    return out;
}

} // namespace

declib::MultiForm& MetriplecticSystem::scratch(bool gradient) const
{
    scratch_.push_back(std::make_unique<declib::MultiForm>(gradient ? vars_.make_gradient() : vars_.make_state()));
    return *scratch_.back();
}

GradientExprs MetriplecticSystem::functional_gradient(const Functional& F, const declib::ComposedFunctionalPtr& graph,
                                                      const std::string& name,
                                                      const std::vector<std::size_t>* vars) const
{
    const std::size_t m = vars_.size();
    GradientExprs g(m);
    if (graph) {
        for (std::size_t j = 0; j < m; ++j)
            if (!vars || std::find(vars->begin(), vars->end(), j) != vars->end())
                g[j] = graph->gradient_expression(static_cast<int>(j));
        return g;
    }
    declib::MultiForm& xs = scratch(false);
    declib::MultiForm& out = scratch(true);
    const Hamiltonian* H = vars ? dynamic_cast<const Hamiltonian*>(&F) : nullptr;
    std::vector<std::size_t> partial = vars ? *vars : std::vector<std::size_t>{};
    auto nodes = hand_written_nodes(
        name, x_, components(out),
        [&F, H, partial, &xs, &out](const std::vector<const declib::Form*>& in, const std::vector<declib::Form*>&) {
            copy_into(in, 0, xs);
            if (H) {
                out.fill(0);
                H->partial_gradient(xs, partial, out);
            } else {
                F.gradient(xs, out);
            }
        },
        epoch_);
    for (std::size_t j = 0; j < m; ++j)
        if (!vars || std::find(vars->begin(), vars->end(), j) != vars->end()) g[j] = nodes[j];
    return g;
}

MetriplecticSystem::PoissonExprs MetriplecticSystem::poisson_exprs(std::size_t b, const GradientExprs& frozen,
                                                                   const GradientExprs& a) const
{
    const std::size_t m = vars_.size();
    const PoissonBracket& B = *poisson_[b];
    const bool open = ctx_->has_open_boundaries();
    PoissonExprs out;
    out.tendency = B.expression(x_, frozen, a);
    if (!out.tendency.empty()) {
        if (out.tendency.size() != m) throw Error(B.name() + ": expression() must give one entry per state variable");
        if (open) out.boundary = B.boundary_expression(x_, frozen);
        if (!out.boundary.empty()) poisson_open_[b] = 1;
        return out;
    }
    std::vector<declib::Expr> inputs = x_;
    GradientExprs fz(m), az(m);
    for (std::size_t i = 0; i < m; ++i) {
        fz[i] = or_zero(frozen[i], vars_.dual_space(vars_[i].name));
        az[i] = or_zero(a[i], vars_.dual_space(vars_[i].name));
    }
    const bool distinct = !same_nodes(fz, az);
    inputs.insert(inputs.end(), fz.begin(), fz.end());
    if (distinct) inputs.insert(inputs.end(), az.begin(), az.end());
    declib::MultiForm& xs = scratch(false);
    declib::MultiForm& fs = scratch(true);
    declib::MultiForm* as = distinct ? &scratch(true) : &fs;
    declib::MultiForm& tend = scratch(false);
    declib::MultiForm* bdry = open ? &scratch(false) : nullptr;
    std::vector<declib::Form*> outs = components(tend);
    if (bdry)
        for (auto* f : components(*bdry)) outs.push_back(f);
    auto nodes = hand_written_nodes(
        "Poisson bracket '" + B.name() + "'", inputs, outs,
        [this, b, &B, m, distinct, &xs, &fs, as, &tend, bdry](const std::vector<const declib::Form*>& in,
                                                             const std::vector<declib::Form*>&) {
            copy_into(in, 0, xs);
            copy_into(in, m, fs);
            if (distinct) copy_into(in, 2 * m, *as);
            B.prepare(xs, fs);
            tend.fill(0);
            B.apply(xs, *as, tend);
            if (bdry) {
                bdry->fill(0);
                poisson_open_[b] = B.open_boundary(xs, fs, *bdry) ? 1 : 0;
            }
        },
        epoch_);
    out.tendency.assign(nodes.begin(), nodes.begin() + static_cast<std::ptrdiff_t>(m));
    if (bdry) out.boundary.assign(nodes.begin() + static_cast<std::ptrdiff_t>(m), nodes.end());
    return out;
}

StateExprs MetriplecticSystem::metric_exprs(std::size_t k, const GradientExprs& dH, const GradientExprs& dS,
                                            const StateExprs& poisson) const
{
    const std::size_t m = vars_.size();
    const MetricBracket& M = *metric_[k];
    StateExprs e = M.expression(x_, dH, dS, poisson);
    if (!e.empty()) {
        if (e.size() != m) throw Error(M.name() + ": expression() must give one entry per state variable");
        return e;
    }
    std::vector<declib::Expr> inputs = x_;
    for (std::size_t i = 0; i < m; ++i) inputs.push_back(or_zero(dH[i], vars_.dual_space(vars_[i].name)));
    for (std::size_t i = 0; i < m; ++i) inputs.push_back(or_zero(dS[i], vars_.dual_space(vars_[i].name)));
    for (std::size_t i = 0; i < m; ++i) inputs.push_back(or_zero(poisson[i], vars_.space(vars_[i].name)));
    declib::MultiForm& xs = scratch(false);
    declib::MultiForm& hs = scratch(true);
    declib::MultiForm& ss = scratch(true);
    declib::MultiForm& ps = scratch(false);
    declib::MultiForm& out = scratch(false);
    return hand_written_nodes(
        "metric bracket '" + M.name() + "'", inputs, components(out),
        [&M, m, &xs, &hs, &ss, &ps, &out](const std::vector<const declib::Form*>& in, const std::vector<declib::Form*>&) {
            copy_into(in, 0, xs);
            copy_into(in, m, hs);
            copy_into(in, 2 * m, ss);
            copy_into(in, 3 * m, ps);
            M.prepare(xs, hs, ps);
            out.fill(0);
            M.apply(xs, hs, ss, out);
        },
        epoch_);
}

StateExprs MetriplecticSystem::forcing_exprs(std::size_t f) const
{
    const std::size_t m = vars_.size();
    const Forcing& F = *forcings_[f];
    StateExprs e = F.expression(x_, dH_);
    if (!e.empty()) {
        if (e.size() != m) throw Error(F.name() + ": expression() must give one entry per state variable");
        return e;
    }
    declib::MultiForm& xs = scratch(false);
    declib::MultiForm& out = scratch(false);
    return hand_written_nodes(
        "forcing '" + F.name() + "'", x_, components(out),
        [this, &F, &xs, &out](const std::vector<const declib::Form*>& in, const std::vector<declib::Form*>&) {
            copy_into(in, 0, xs);
            out.fill(0);
            F.apply(t_, xs, out);
        },
        epoch_);
}

StateExprs MetriplecticSystem::constrained(const StateExprs& v, const std::vector<std::size_t>& vars) const
{
    if (!H_->has_constraint()) return v;
    {
        StateExprs filled = v;
        for (std::size_t i : vars) filled[i] = or_zero(v[i], vars_.space(vars_[i].name));
        StateExprs e = H_->constraint_expression(filled, vars);
        if (!e.empty()) {
            if (e.size() != v.size())
                throw Error("constraint_expression() of the Hamiltonian must give one entry per state variable");
            return e;
        }
    }
    std::vector<declib::Expr> inputs;
    for (std::size_t i : vars) inputs.push_back(or_zero(v[i], vars_.space(vars_[i].name)));
    declib::MultiForm& s = scratch(false);
    std::vector<declib::Form*> outs;
    for (std::size_t i : vars) outs.push_back(&s[i]);
    auto nodes = hand_written_nodes(
        "constraint of the Hamiltonian", inputs, outs,
        [this, vars, &s](const std::vector<const declib::Form*>& in, const std::vector<declib::Form*>&) {
            s.fill(0);
            for (std::size_t k = 0; k < vars.size(); ++k)
                if (VecCopy(in[k]->global_vec(), s[vars[k]].global_vec()))
                    throw Error("expression graph: PETSc error in VecCopy");
            H_->constrain(s, vars);
        },
        epoch_);
    StateExprs out = v;
    for (std::size_t k = 0; k < vars.size(); ++k) out[vars[k]] = nodes[k];
    return out;
}

StateExprs MetriplecticSystem::bracket_part(const GradientExprs& frozen, const GradientExprs* dS, bool boundary,
                                            bool poisson, const std::vector<bool>& selected) const
{
    const std::size_t m = vars_.size();
    std::vector<PoissonExprs> parts;
    for (std::size_t b = 0; b < poisson_.size(); ++b) parts.push_back(poisson_exprs(b, frozen, frozen));
    StateExprs P(m);
    for (std::size_t i = 0; i < m; ++i) {
        std::vector<declib::Expr> terms;
        for (const auto& p : parts) terms.push_back(p.tendency[i]);
        P[i] = sum_of_terms(terms, vars_.space(vars_[i].name));
    }
    std::vector<StateExprs> metric;
    if (dS)
        for (std::size_t k = 0; k < metric_.size(); ++k)
            if (selected.at(k)) {
                metric.push_back(metric_exprs(k, frozen, *dS, P));
                if (const auto through = metric_[k]->boundary_expression(x_, frozen, metric.back()); !through.empty()) metric.push_back(through);
            }
    StateExprs out(m);
    for (std::size_t i = 0; i < m; ++i) {
        std::vector<declib::Expr> terms;
        if (!boundary) {
            if (poisson)
                for (const auto& p : parts) terms.push_back(p.tendency[i]);
            for (const auto& e : metric) terms.push_back(e[i]);
        }
        if (poisson)
            for (const auto& p : parts)
                if (!p.boundary.empty()) terms.push_back(p.boundary[i]);
        out[i] = sum_of_terms(terms, vars_.space(vars_[i].name));
    }
    return out;
}

const declib::ComposedOperator& MetriplecticSystem::frozen_graph(const std::vector<bool>& metric, bool poisson) const
{
    std::vector<bool> key = metric;
    key.push_back(poisson);
    const auto it = frozen_graphs_.find(key);
    if (it != frozen_graphs_.end()) return *it->second;
    const bool any = std::find(metric.begin(), metric.end(), true) != metric.end();
    const StateExprs y = constrained(bracket_part(g_, any ? &sigma_ : nullptr, false, poisson, metric), all_);
    std::vector<declib::Expr> args = x_;
    args.insert(args.end(), g_.begin(), g_.end());
    if (any) args.insert(args.end(), sigma_.begin(), sigma_.end());
    return *(frozen_graphs_[key] = declib::ComposedOperator::create(y, args, "bracket part at frozen gradients"));
}

void MetriplecticSystem::build_graphs()
{
    const std::size_t m = vars_.size();
    const std::vector<bool> every(metric_.size(), true);
    poisson_open_.assign(poisson_.size(), 0);
    for (std::size_t i = 0; i < m; ++i) {
        x_.push_back(declib::Expr::argument(vars_.space(vars_[i].name), vars_[i].name));
        g_.push_back(declib::Expr::argument(vars_.dual_space(vars_[i].name), "g_" + vars_[i].name));
        sigma_.push_back(declib::Expr::argument(vars_.dual_space(vars_[i].name), "sigma_" + vars_[i].name));
    }
    if (auto e = H_->expression(x_)) Hf_ = declib::ComposedFunctional::create(*e, x_, "energy");
    else hand_written_energy_ = "the Hamiltonian";
    if (S_) {
        if (auto e = S_->expression(x_)) Sf_ = declib::ComposedFunctional::create(*e, x_, "entropy");
        else hand_written_energy_ += hand_written_energy_.empty() ? "the entropy" : " and the entropy";
    }
    dH_ = functional_gradient(*H_, Hf_, "energy gradient", nullptr);
    if (S_) dS_ = functional_gradient(*S_, Sf_, "entropy gradient", nullptr);
    for (const auto& b : poisson_)
        if (b->expression(x_, dH_, dH_).empty()) hand_written_poisson_.push_back("'" + b->name() + "'");
    for (const auto& b : metric_)
        if (b->expression(x_, dH_, dS_, StateExprs(m)).empty())
            hand_written_metric_.push_back("'" + b->name() + "'");
    for (const auto& f : forcings_)
        if (f->expression(x_, dH_).empty()) hand_written_forcing_.push_back("'" + f->name() + "'");
    hand_written_constraint_ = H_->has_constraint() && H_->constraint_expression(x_, all_).empty();

    // The `model` term and the forcings at the state.
    model_ = bracket_part(dH_, S_ ? &dS_ : nullptr, false, true, every);
    for (std::size_t f = 0; f < forcings_.size(); ++f) forcing_terms_.push_back(forcing_exprs(f));

    // The bracket part at frozen gradients (energy-conserving methods).
    (void)frozen_graph(every, true);

    // The boundary term of open faces, and the rates of statistics().
    if (ctx_->has_open_boundaries()) {
        boundary_ = constrained(bracket_part(dH_, nullptr, true, true, every), all_);
        boundary_graph_ = declib::ComposedOperator::create(boundary_, x_, "boundary term");
        declib::ScalarExpr rate;
        for (std::size_t i = 0; i < m; ++i) rate = rate + declib::pair(boundary_[i], dH_[i] ? dH_[i] : zero_expr(vars_.dual_space(vars_[i].name)));
        boundary_energy_rate_ = declib::ComposedFunctional::create(rate, x_, "boundary energy rate");
        const int n = ctx_->dim();
        for (std::size_t i = 0; i < m; ++i) {
            const auto& t = vars_[i].type;
            if (t.degree != n || t.orientation != declib::Orientation::Twisted ||
                t.bundle.kind() != declib::BundleKind::Scalar)
                continue;
            boundary_mass_rates_.emplace_back(
                i, declib::ComposedFunctional::create(declib::sum_of(boundary_[i]), x_, "boundary mass rate"));
        }
    }

    // The groups of a partitioned bracket (staggered integrators).
    if (partitioned_) {
        for (std::size_t g = 0; g < 2; ++g) {
            const auto& other = groups_[1 - g];
            const GradientExprs a = Hf_ ? [&] {
                GradientExprs p(m);
                for (std::size_t j : other) p[j] = dH_[j];
                return p;
            }()
                                        : functional_gradient(*H_, nullptr, "energy gradient of a group", &other);
            StateExprs y(m);
            StateExprs e = poisson_[0]->expression(x_, a, a);
            if (!e.empty()) {
                for (std::size_t i : groups_[g]) y[i] = e[i];
            } else {
                std::vector<declib::Expr> inputs = x_;
                for (std::size_t i = 0; i < m; ++i) inputs.push_back(or_zero(a[i], vars_.dual_space(vars_[i].name)));
                declib::MultiForm& xs = scratch(false);
                declib::MultiForm& as = scratch(true);
                declib::MultiForm& out = scratch(false);
                std::vector<declib::Form*> outs;
                for (std::size_t i : groups_[g]) outs.push_back(&out[i]);
                auto nodes = hand_written_nodes(
                    "Poisson bracket '" + poisson_[0]->name() + "', group " + std::to_string(g), inputs, outs,
                    [this, g, m, &xs, &as, &out](const std::vector<const declib::Form*>& in,
                                                 const std::vector<declib::Form*>&) {
                        copy_into(in, 0, xs);
                        copy_into(in, m, as);
                        poisson_[0]->prepare(xs, as);
                        out.fill(0);
                        poisson_[0]->apply_group(g, xs, as, out);
                    },
                    epoch_);
                for (std::size_t k = 0; k < groups_[g].size(); ++k) y[groups_[g][k]] = nodes[k];
            }
            for (std::size_t i : groups_[g]) y[i] = or_zero(y[i], vars_.space(vars_[i].name));
            y = constrained(y, groups_[g]);
            std::vector<declib::Expr> outs;
            for (std::size_t i : groups_[g]) outs.push_back(y[i]);
            group_graphs_[g] = declib::ComposedOperator::create(outs, x_, "group " + std::to_string(g) + " tendency");
        }
    }
}

const declib::ComposedOperator& MetriplecticSystem::tendency_graph(const std::vector<bool>& selected) const
{
    const std::vector<bool> terms = expand_terms(selected);
    auto it = term_graphs_.find(terms);
    if (it != term_graphs_.end()) return *it->second;
    const std::size_t m = vars_.size();
    // The brackets: all of them, or the Poisson brackets and the metric brackets as selected.
    const std::vector<bool> metric = metric_flags(terms);
    const bool some = std::find(metric.begin(), metric.end(), true) != metric.end();
    const bool all = terms[0] && std::find(metric.begin(), metric.end(), false) == metric.end();
    StateExprs brackets;
    if (all) brackets = model_;
    else if (terms[0] || some) brackets = bracket_part(dH_, S_ ? &dS_ : nullptr, false, terms[0], metric);
    StateExprs y(m);
    for (std::size_t i = 0; i < m; ++i) {
        std::vector<declib::Expr> t;
        if (!brackets.empty()) t.push_back(brackets[i]);
        for (std::size_t f = 0; f < forcings_.size(); ++f)
            if (terms[f + 1]) t.push_back(forcing_terms_[f][i]);
        y[i] = sum_of_terms(t, vars_.space(vars_[i].name));
    }
    y = constrained(y, all_);
    std::string name = "tendency";
    for (std::size_t k = 0; k < terms.size(); ++k)
        if (terms[k] && (k < term_names_.size() || !terms[0])) name += " " + term_name(k);
    auto G = declib::ComposedOperator::create(y, x_, name);
    return *(term_graphs_[terms] = G);
}

std::vector<std::string> MetriplecticSystem::hand_written_components(const std::vector<bool>& selected) const
{
    const std::vector<bool> terms = expand_terms(selected);
    std::vector<std::string> out;
    // Forcings read the energy gradient too (expression(x, dH)).
    bool any = false;
    for (bool t : terms) any = any || t;
    if (any && !hand_written_energy_.empty()) out.push_back(hand_written_energy_);
    if (terms.at(0)) {
        for (const auto& b : hand_written_poisson_) out.push_back("the Poisson bracket " + b);
    }
    for (const auto* b : metric_brackets(terms))
        if (std::find(hand_written_metric_.begin(), hand_written_metric_.end(), "'" + b->name() + "'") !=
            hand_written_metric_.end())
            out.push_back("the metric bracket '" + b->name() + "'");
    for (std::size_t f = 0; f < forcings_.size(); ++f)
        if (terms.at(f + 1) && std::find(hand_written_forcing_.begin(), hand_written_forcing_.end(),
                                         "'" + forcings_[f]->name() + "'") != hand_written_forcing_.end())
            out.push_back("the forcing '" + forcings_[f]->name() + "'");
    if (hand_written_constraint_) out.push_back("the constraint of the Hamiltonian");
    return out;
}

std::string MetriplecticSystem::linearization_obstacle(const std::vector<bool>& terms) const
{
    const auto hw = hand_written_components(terms);
    if (!hw.empty())
        return "the linearization comes from the model's expression graph, and " + join(hw) +
               (hw.size() == 1 ? " has" : " have") + " no expression graph yet";
    return {};
}

LinearizationQuality MetriplecticSystem::linearization_quality(const std::vector<bool>& terms) const
{
    if (!hand_written_components(terms).empty()) return LinearizationQuality::Exact; // none: see linearization_obstacle()
    return linearization_quality_of(tendency_graph(terms).derivative_quality(1));
}

declib::MultiOpPtr MetriplecticSystem::linearization(Real t, const State& x, const std::vector<bool>& terms) const
{
    const std::string why = linearization_obstacle(terms);
    if (!why.empty()) throw Error("linearization: " + why);
    update_inflow(t);
    t_ = t;
    for (std::size_t f = 0; f < forcings_.size(); ++f)
        if (terms.at(f + 1)) forcings_[f]->set_time(t);
    epoch_->next();
    return tendency_graph(terms).jacobian(x, linearization_of(linearization_quality(terms)));
}

declib::MultiOpPtr MetriplecticSystem::approximate_linearization(Real t, const State& x,
                                                                 const std::vector<bool>& terms) const
{
    if (!dense_linearization(terms)) return linearization(t, x, terms);
    const std::string why = linearization_obstacle(terms);
    if (!why.empty()) throw Error("approximate_linearization: " + why);
    update_inflow(t);
    t_ = t;
    for (std::size_t f = 0; f < forcings_.size(); ++f)
        if (terms.at(f + 1)) forcings_[f]->set_time(t);
    epoch_->next();
    return tendency_graph(terms).jacobian(x, declib::Linearization::Approximate);
}

bool MetriplecticSystem::dense_linearization(const std::vector<bool>& terms) const
{
    if (!linearization_obstacle(terms).empty()) return false;
    const auto& G = tendency_graph(terms);
    // An Approximate linearization is already the sparse one.
    return linearization_quality(terms) != LinearizationQuality::Approximate && G.has_dense_jacobian();
}

bool MetriplecticSystem::linear(const std::vector<bool>& terms) const
{
    return linearization_obstacle(terms).empty() && tendency_graph(terms).structure() == declib::Structure::Linear;
}

bool MetriplecticSystem::autonomous(const std::vector<bool>& terms) const
{
    for (std::size_t f = 0; f < forcings_.size(); ++f)
        if (terms.at(f + 1)) return false;
    return !any_moving_;
}

void MetriplecticSystem::evaluate(const declib::ComposedOperator& G, const std::vector<const declib::Form*>& in,
                                  const std::vector<declib::Form*>& out) const
{
    epoch_->next();
    try {
        if (tape_) tape_->apply(G, in, out);
        else G.apply(in, out);
    } catch (const declib::Error& e) {
        throw Error(e.what()); // a point kernel without a value (a state outside the equation of state), on every rank
    }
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
    for (const auto& b : poisson_)
        if (b->reads_inflow_source()) b->set_inflow_source(in.segment, *in.source, in.moving ? t : 0);
    if (std::all_of(poisson_.begin(), poisson_.end(), [](const auto& b) { return b->reads_inflow_source(); })) return;
    // Read the state one cell beyond the face (x +- h e_axis, or the next cell's image on a mapped grid).
    const bool inside = std::any_of(poisson_.begin(), poisson_.end(), [](const auto& b) { return b->reads_state_inside(); });
    const auto beyond = [ctx = ctx_.get(), a = seg.axis, side = seg.side](std::span<const Real> x, std::span<Real> y) {
        ctx->beyond_face(a, side, x, y);
    };
    const bool turned = std::any_of(poisson_.begin(), poisson_.end(), [](const auto& b) { return b->reads_state_inside() && b->velocity_along_mesh(); });
    const ShiftedIC shifted(*in.source, beyond, turned ? ctx_->turn_beyond_face(seg.axis, seg.side) : 0);
    if (!inflow_scratch_) {
        inflow_scratch_ = std::make_unique<State>(vars_.make_state());
        inflow_dH_ = std::make_unique<Gradient>(vars_.make_gradient());
    }
    State& g = *inflow_scratch_;
    const auto discretize = [&](const InitialCondition& ic, State& to) {
        if (!in.moving) {
            discretize_state(ic, to);
        } else if (!discretize_state_at(ic, t, to)) {
            throw ConfigError(seg.path, "a moving inflow needs a state whose fields are defined at every time (the "
                                        "initial condition '" + in.name + "' gives only its initial fields)");
        }
    };
    discretize(shifted, g);
    H_->gradient(g, *inflow_dH_);
    if (inside) {
        if (!inflow_inside_) {
            inflow_inside_ = std::make_unique<State>(vars_.make_state());
            inflow_inside_dH_ = std::make_unique<Gradient>(vars_.make_gradient());
        }
        // Faces that share a source share the state inside.
        const std::pair<const InitialCondition*, Real> now{in.source, in.moving ? t : 0.0};
        if (inflow_inside_of_ != now) {
            discretize(*in.source, *inflow_inside_);
            H_->gradient(*inflow_inside_, *inflow_inside_dH_);
            inflow_inside_of_ = now;
        }
    }
    for (const auto& b : poisson_) {
        if (b->reads_state_inside()) b->set_inflow_states(in.segment, *inflow_inside_, *inflow_inside_dH_, g, *inflow_dH_);
        else b->set_inflow_state(in.segment, g, *inflow_dH_);
    }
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
    for (const auto& b : metric_) b->adjust_initial_state(x);
    for (const auto& f : forcings_) f->adjust_initial_state(x);
    // Inflow segments: their state one cell beyond the face, at the initial time.
    inflows_.clear();
    inflow_sources_.clear();
    inflow_inside_of_ = {};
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
            inflow_sources_.push_back(make_initial_condition(
                in.name, seg.state.child("name").path(), ctx_, seg.state.child_or_empty("params")));
            in.source = inflow_sources_.back().get();
        }
        any_moving_ = any_moving_ || in.moving;
        if (in.moving) set_inflow(in, 1.0); // fails now if the state has no fields at later times
        set_inflow(in, 0.0);
        inflows_.push_back(in);
    }
    inflow_time_ = 0;
    stages_.clear(); // the bounds of a step_limiter may be those of the initial state
    for (const auto& b : poisson_) b->initialized(x);
    for (const auto& f : forcings_) f->initialized(x);
    H0_ = energy(x);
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

std::vector<DiagnosticField> MetriplecticSystem::diagnostic_fields(const State& x) const
{
    std::vector<DiagnosticField> fields;
    for (const auto& b : poisson_)
        for (auto& f : b->diagnostic_fields(x)) fields.push_back(std::move(f));
    return fields;
}

std::vector<bool> MetriplecticSystem::all_terms() const { return std::vector<bool>(term_names_.size(), true); }

std::vector<bool> MetriplecticSystem::expand_terms(std::vector<bool> terms) const
{
    if (terms.size() == term_names_.size()) terms.insert(terms.end(), metric_.size(), terms[0]);
    if (terms.size() != term_names_.size() + metric_.size())
        throw Error("a set of terms has one flag for 'model', one per forcing and, optionally, one per metric bracket");
    return terms;
}

std::vector<bool> MetriplecticSystem::metric_flags(const std::vector<bool>& terms) const
{
    const std::vector<bool> t = expand_terms(terms);
    return {t.begin() + static_cast<std::ptrdiff_t>(term_names_.size()), t.end()};
}

std::vector<bool> MetriplecticSystem::forcing_terms(const std::vector<bool>& terms) const
{
    std::vector<bool> t = expand_terms(terms);
    t[0] = false;
    std::fill(t.begin() + static_cast<std::ptrdiff_t>(term_names_.size()), t.end(), false);
    return t;
}

std::string MetriplecticSystem::term_name(std::size_t i) const
{
    return i < term_names_.size() ? term_names_[i] : metric_.at(i - term_names_.size())->name();
}

std::vector<const MetricBracket*> MetriplecticSystem::metric_brackets(const std::vector<bool>& terms) const
{
    const std::vector<bool> on = metric_flags(terms);
    std::vector<const MetricBracket*> out;
    for (std::size_t k = 0; k < metric_.size(); ++k)
        if (on[k]) out.push_back(metric_[k].get());
    return out;
}

std::string MetriplecticSystem::tendency_obstacle(const std::vector<bool>& terms) const
{
    for (const auto* b : metric_brackets(terms))
        if (const auto why = b->tendency_obstacle(); !why.empty()) return why;
    return {};
}

std::string MetriplecticSystem::step_obstacle(const std::vector<bool>& terms) const
{
    for (const auto* b : metric_brackets(terms))
        if (const auto why = b->step_obstacle(); !why.empty()) return why;
    return {};
}

std::vector<bool> MetriplecticSystem::select_terms(const std::vector<std::string>& names, const std::string& path,
                                                   const std::vector<std::string>& separate) const
{
    const std::size_t nt = term_names_.size();
    std::vector<bool> on(nt + metric_.size(), false);
    const auto named = [](const std::vector<std::string>& list, const std::string& name) {
        return std::find(list.begin(), list.end(), name) != list.end();
    };
    for (const auto& name : names) {
        bool found = false;
        for (std::size_t i = 0; i < nt; ++i)
            if (term_names_[i] == name) on[i] = found = true;
        for (std::size_t k = 0; k < metric_.size(); ++k)
            if (metric_[k]->name() == name) on[nt + k] = found = true;
        if (!found) {
            std::string known;
            for (std::size_t i = 0; i < on.size(); ++i) known += (known.empty() ? "" : ", ") + term_name(i);
            throw ConfigError(path, "unknown term '" + name + "' (the model has " + known + ")");
        }
    }
    if (on[0])
        for (std::size_t k = 0; k < metric_.size(); ++k)
            if (!named(separate, metric_[k]->name())) on[nt + k] = true;
    return on;
}

std::vector<bool> MetriplecticSystem::stage_forcings(const std::vector<bool>& terms) const
{
    std::vector<bool> out(forcings_.size(), false);
    for (std::size_t f = 0; f < forcings_.size(); ++f) out[f] = terms.at(f + 1) && forcings_[f]->limits_to_budget();
    return out;
}

std::vector<bool> MetriplecticSystem::forcings_outside_stage(const std::vector<bool>& terms) const
{
    std::vector<bool> out = forcing_terms(terms);
    if (!limits_steps()) return out;
    const std::vector<bool> inside = stage_forcings(terms);
    for (std::size_t f = 0; f < inside.size(); ++f)
        if (inside[f]) out[f + 1] = false;
    return out;
}

void MetriplecticSystem::rhs_terms(Real t, const State& x, State& xdot, const std::vector<bool>& terms) const
{
    update_inflow(t);
    t_ = t;
    for (std::size_t f = 0; f < forcings_.size(); ++f)
        if (terms.at(f + 1)) forcings_[f]->set_time(t);
    if (tape_)
        for (std::size_t f = 0; f < forcings_.size(); ++f)
            if (terms.at(f + 1) && forcings_[f]->depends_on_time())
                throw Error("a step with the forcing '" + forcings_[f]->name() + "', which depends on time, cannot be recorded");
    if (euler_step_ > 0 && terms.at(0) && limits_steps()) {
        bounded_rhs(x, xdot, terms);
        const std::vector<bool> forced = forcings_outside_stage(terms);
        if (std::find(forced.begin(), forced.end(), true) == forced.end()) return;
        if (!euler_forcing_) euler_forcing_ = std::make_unique<State>(vars_.make_state());
        evaluate(tendency_graph(forced), components(x), components(*euler_forcing_));
        axpy(tape_, xdot, 1, *euler_forcing_);
        return;
    }
    evaluate(tendency_graph(terms), components(x), components(xdot));
}

void MetriplecticSystem::bounded_rhs(const State& x, State& xdot, const std::vector<bool>& terms) const
{
    for (auto* g : {&euler_g_, &euler_sigma_})
        if (!*g) *g = std::make_unique<Gradient>(vars_.make_gradient());
    energy_gradient(x, *euler_g_);
    if (!metric_brackets(terms).empty()) entropy_gradient(x, *euler_sigma_);
    euler_stage(terms).evaluate(euler_step_, x, *euler_g_, *euler_sigma_, xdot);
}

void MetriplecticSystem::rhs_frozen(const State& Y, const Gradient& g, const Gradient* sigma, State& xdot,
                                    const std::vector<bool>& terms) const
{
    const std::vector<bool> metric = metric_flags(terms);
    if (sweep_.start) {
        const bool any = std::find(metric.begin(), metric.end(), true) != metric.end();
        if (any && !sigma) throw Error("rhs_frozen: metric brackets need the entropy gradient");
        if (!sigma && !no_sigma_) no_sigma_ = std::make_unique<Gradient>(vars_.make_gradient());
        bounded_stage(terms).evaluate(sweep_.number, sweep_.dt, *sweep_.start, *sweep_.end, Y, g, sigma ? *sigma : *no_sigma_, xdot);
        return;
    }
    std::vector<const declib::Form*> in = components(Y);
    for (const auto* f : components(g)) in.push_back(f);
    if (std::find(metric.begin(), metric.end(), true) != metric.end()) {
        if (!sigma) throw Error("rhs_frozen: metric brackets need the entropy gradient");
        for (const auto* f : components(*sigma)) in.push_back(f);
    }
    evaluate(frozen_graph(metric, terms.at(0)), in, components(xdot));
}

BoundedStage& MetriplecticSystem::bounded_stage(const std::vector<bool>& terms) const { return stage(terms, BoundedStage::Kind::Sweep); }

BoundedStage& MetriplecticSystem::euler_stage(const std::vector<bool>& terms) const { return stage(terms, BoundedStage::Kind::Euler); }

BoundedStage& MetriplecticSystem::stage(const std::vector<bool>& terms, BoundedStage::Kind kind) const
{
    const std::vector<bool> metric = metric_flags(terms);
    const std::vector<bool> forced = stage_forcings(terms);
    auto& stage = stages_[{kind, metric, forced}];
    if (stage) return *stage;
    return *(stage = std::make_unique<BoundedStage>(
                 vars_,
                 [this, metric, forced](StageGraph& s, const StateExprs& x, const GradientExprs& g, const GradientExprs& sigma) {
                     return stage_exprs(s, x, g, sigma, metric, forced);
                 },
                 [this](const declib::ComposedOperator& G, const auto& in, const auto& out) { evaluate(G, in, out); },
                 [this] {
                     int most = 1;
                     for (const auto& b : poisson_) most = std::max(most, b->stage_substeps());
                     return most;
                 },
                 kind));
}

StateExprs MetriplecticSystem::stage_exprs(StageGraph& stage, const StateExprs& x, const GradientExprs& g, const GradientExprs& sigma,
                                           const std::vector<bool>& metric, const std::vector<bool>& forced) const
{
    namespace vw = declib::valuewise;
    const std::size_t m = vars_.size();
    std::vector<std::vector<declib::Expr>> terms(m);
    const auto add = [&](const StateExprs& part) {
        for (std::size_t i = 0; i < m; ++i)
            if (part.at(i)) terms[i].push_back(part[i]);
    };
    for (const auto& b : poisson_) {
        const StateExprs part = b->limits_steps() ? b->stage_expression(stage, x, g) : b->expression(x, g, g);
        if (part.empty()) throw Error("a step_limiter needs brackets with an expression graph, unlike '" + b->name() + "'");
        add(part);
    }
    StateExprs poisson(m), budget(m), moved(m);
    for (std::size_t i = 0; i < m; ++i) {
        poisson[i] = sum_of_terms(terms[i], vars_.space(vars_[i].name));
        budget[i] = stage.start()[i] + stage.dt() * poisson[i];
        if (stage.traces()[i]) budget[i] = budget[i] - stage.traces()[i];
        moved[i] = vw::abs(stage.start()[i]) + stage.dt() * vw::abs(poisson[i]);
    }
    // Round-off of the sum that makes the next iterate must not take more than there is, so a source is told of
    // a little less: 1e-14 of everything that came or went, and what the transport left for that.
    const auto left = [&] {
        StateExprs out(m);
        for (std::size_t i = 0; i < m; ++i) out[i] = budget[i] - 1e-14 * moved[i];
        return out;
    };
    const auto take = [&](const StateExprs& part) {
        add(part);
        for (std::size_t i = 0; i < m; ++i) {
            if (!part[i]) continue;
            budget[i] = budget[i] + stage.dt() * part[i];
            moved[i] = moved[i] + stage.dt() * vw::abs(part[i]);
        }
    };
    // The forcings come before the metric brackets: phase changes then stop at the saturation of what these leave, and what
    // they read as moved by themselves in the sweep before holds no part of a forcing.
    const bool caps = std::any_of(poisson_.begin(), poisson_.end(), [](const auto& b) { return b->limits_steps() && b->caps_sources(); });
    for (std::size_t f = 0; f < forced.size(); ++f)
        if (forced[f]) take(forcings_[f]->stage_expression(stage, x, g, left(), caps));
    for (std::size_t k = 0; k < metric.size(); ++k) {
        if (!metric[k]) continue;
        StateExprs part;
        if (metric_[k]->limits_to_budget()) {
            part = metric_[k]->stage_expression(stage, x, g, sigma, left());
        } else {
            part = metric_[k]->expression(x, g, sigma, poisson);
        }
        if (part.empty()) throw Error("a step_limiter needs brackets with an expression graph, unlike '" + metric_[k]->name() + "'");
        take(part);
    }
    StateExprs out(m);
    for (std::size_t i = 0; i < m; ++i) out[i] = sum_of_terms(terms[i], vars_.space(vars_[i].name));
    return constrained(out, all_);
}

bool MetriplecticSystem::step_sweep(int sweep, Real dt, const State& x0, const std::vector<bool>& terms, const State* end) const
{
    bool any = false;
    for (const auto* b : metric_brackets(terms)) any = b->step_sweep(sweep, dt) || any;
    if (!limits_steps()) return any;
    sweep_ = sweep < 0 ? Sweep{} : Sweep{&x0, end ? end : &x0, dt, sweep};
    return true;
}

bool MetriplecticSystem::limits_steps() const
{
    return std::any_of(poisson_.begin(), poisson_.end(), [](const auto& b) { return b->limits_steps(); });
}

bool MetriplecticSystem::can_close_energy() const { return H_->can_close_energy(); }

Real MetriplecticSystem::close_energy(Real target, State& x, declib::Form* recorded) const
{
    const Real H = energy(x), scale = std::max(std::abs(H), std::abs(target));
    if (!tape_ || !H_->closes_energy(scale, x)) return H_->close_energy(target - H, scale, x);
    if (!recorded) throw Error("a recorded step needs the energy that it closes to on the tape");
    if (!closure_graph_) {
        std::vector<declib::Expr> leaves = x_, moved;
        leaves.push_back(declib::Expr::argument(recorded->space_ptr(), "target"));
        closed_ = H_->closure_expression(declib::component(leaves.back(), 0) - *H_->expression(x_), x_);
        for (const auto& e : closed_)
            if (e) moved.push_back(e);
        closure_graph_ = declib::ComposedOperator::create(moved, leaves, "energy closure");
    }
    std::vector<declib::Form*> out;
    for (std::size_t i = 0; i < x.size(); ++i)
        if (closed_[i]) out.push_back(&x[i]);
    std::vector<const declib::Form*> in = components(std::as_const(x));
    in.push_back(recorded);
    Real factor = 0;
    tape_->apply(*closure_graph_, in, out, [&] { factor = H_->close_energy(target - H, scale, x); });
    return factor;
}

void MetriplecticSystem::record(StepTape* tape) const
{
    if (tape && ctx_->has_open_boundaries()) throw Error("steps with open boundaries cannot be recorded");
    if (tape && !Hf_) throw Error("steps cannot be recorded: " + hand_written_energy_ + " has no expression graph");
    tape_ = tape;
}

declib::Form MetriplecticSystem::make_number() const
{
    return declib::GlobalSpace::create(vars_.space(vars_[0].name)->manifold_ptr(), 1)->zeros();
}

void MetriplecticSystem::record_energy(const State& x, declib::Form& energy) const
{
    if (!energy_graph_)
        energy_graph_ = declib::ComposedOperator::create(as_form(*H_->expression(x_), energy.space_ptr()), x_, "energy");
    tape_->apply(*energy_graph_, components(x), {&energy});
}

void MetriplecticSystem::record_work(Real dt, const State& force, const Gradient& g, declib::Form& energy) const
{
    if (!power_) power_ = std::make_unique<declib::Form>(make_number());
    if (!work_graph_) {
        declib::ScalarExpr power;
        for (std::size_t i = 0; i < vars_.size(); ++i) {
            const declib::ScalarExpr p = vars_[i].boundary ? declib::boundary_pair(x_[i], g_[i]) : declib::pair(x_[i], g_[i]);
            power = i == 0 ? p : power + p;
        }
        std::vector<declib::Expr> leaves = x_;
        leaves.insert(leaves.end(), g_.begin(), g_.end());
        work_graph_ = declib::ComposedOperator::create(as_form(power, energy.space_ptr()), leaves, "power of the forcings");
    }
    std::vector<const declib::Form*> in = components(force);
    for (const auto* f : components(g)) in.push_back(f);
    tape_->apply(*work_graph_, in, {power_.get()});
    tape_->combine(1, energy, dt, *power_);
}

void MetriplecticSystem::record_gradient(const declib::ComposedFunctionalPtr& F, const GradientExprs& gradient,
                                         declib::ComposedPtr& graph, const State& x, Gradient& g) const
{
    if (!graph) {
        std::vector<declib::Expr> out;
        for (std::size_t i = 0; i < gradient.size(); ++i) out.push_back(or_zero(gradient[i], vars_.dual_space(vars_[i].name)));
        graph = declib::ComposedOperator::create(out, x_, F->name());
    }
    tape_->apply(*graph, components(x), components(g), [&] { F->gradient(x, g); });
}

bool MetriplecticSystem::has_local_energy() const { return H_->has_local_energy(); }

Real MetriplecticSystem::restore_local_energy(const State& x0, const Gradient& g, State& x) const
{
    return H_->restore_local_energy(x0, g, x);
}

bool MetriplecticSystem::admissible(const State& x, const std::vector<bool>& terms) const
{
    if (!H_->admissible(x)) return false;
    for (const auto* b : metric_brackets(terms))
        if (!b->step_admissible(x)) return false;
    return true;
}

void MetriplecticSystem::state_weights(const State& x, State& w) const { H_->state_weights(x, w); }

bool MetriplecticSystem::boundary_term(const State& x, State& beta) const
{
    if (!boundary_graph_) {
        beta.fill(0);
        return false;
    }
    evaluate(*boundary_graph_, components(x), components(beta));
    bool any = false;
    for (std::size_t b = 0; b < poisson_.size(); ++b) any = any || poisson_open_[b] != 0;
    return any;
}

Real MetriplecticSystem::energy(const State& x) const { return Hf_ ? PetscRealPart(Hf_->value(x)) : H_->value(x); }

Real MetriplecticSystem::entropy(const State& x) const
{
    if (!S_) return 0.0;
    return Sf_ ? PetscRealPart(Sf_->value(x)) : S_->value(x);
}

void MetriplecticSystem::energy_gradient(const State& x, Gradient& g) const
{
    if (Hf_ && tape_) record_gradient(Hf_, dH_, energy_gradient_graph_, x, g);
    else if (Hf_) Hf_->gradient(x, g);
    else H_->gradient(x, g);
}

void MetriplecticSystem::entropy_gradient(const State& x, Gradient& g) const
{
    if (!S_) clear(tape_, g);
    else if (tape_ && !Sf_) throw Error("steps cannot be recorded: the entropy has no expression graph");
    else if (tape_) record_gradient(Sf_, dS_, entropy_gradient_graph_, x, g);
    else if (Sf_) Sf_->gradient(x, g);
    else S_->gradient(x, g);
}

int MetriplecticSystem::functional_degree(const std::vector<bool>& terms) const
{
    const int h = H_->polynomial_degree();
    if (!S_ || metric_brackets(terms).empty()) return h;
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
    for (std::size_t i = 0; i < vars_.size(); ++i) s += PetscRealPart(pairings_[i](x[i], g[i]));
    return s;
}

Real MetriplecticSystem::poisson_bilinear(const State& x, const Gradient& a, const Gradient& b) const
{
    Gradient pa = a.copy(), pb = b.copy();
    H_->constrain(pa, all_);
    H_->constrain(pb, all_);
    if (!bilinear_graph_) {
        // J(x; dH(x)) applied to a gradient argument (the leaves g_), without the open faces' term.
        const std::size_t m = vars_.size();
        std::vector<PoissonExprs> parts;
        for (std::size_t k = 0; k < poisson_.size(); ++k) parts.push_back(poisson_exprs(k, dH_, g_));
        StateExprs y(m);
        for (std::size_t i = 0; i < m; ++i) {
            std::vector<declib::Expr> terms;
            for (const auto& p : parts) terms.push_back(p.tendency[i]);
            y[i] = sum_of_terms(terms, vars_.space(vars_[i].name));
        }
        y = constrained(y, all_);
        std::vector<declib::Expr> args = x_;
        args.insert(args.end(), g_.begin(), g_.end());
        bilinear_graph_ = declib::ComposedOperator::create(y, args, "Poisson bracket applied to a gradient");
    }
    State jb = vars_.make_state();
    std::vector<const declib::Form*> in = components(x);
    for (const auto* f : components(pb)) in.push_back(f);
    evaluate(*bilinear_graph_, in, components(jb));
    return pair(jb, pa);
}

Real MetriplecticSystem::metric_bilinear(const State& x, const Gradient& a, const Gradient& b) const
{
    Gradient pa = a.copy(), pb = b.copy();
    H_->constrain(pa, all_);
    H_->constrain(pb, all_);
    if (!metric_bilinear_graph_) {
        // M(x; dH(x)) applied to a gradient argument (the leaves g_), with a zero Poisson tendency.
        const std::size_t m = vars_.size();
        StateExprs zero(m);
        for (std::size_t i = 0; i < m; ++i) zero[i] = zero_expr(vars_.space(vars_[i].name));
        std::vector<StateExprs> parts;
        for (std::size_t k = 0; k < metric_.size(); ++k) parts.push_back(metric_exprs(k, dH_, g_, zero));
        StateExprs y(m);
        for (std::size_t i = 0; i < m; ++i) {
            std::vector<declib::Expr> terms;
            for (const auto& p : parts) terms.push_back(p[i]);
            y[i] = sum_of_terms(terms, vars_.space(vars_[i].name));
        }
        y = constrained(y, all_);
        std::vector<declib::Expr> args = x_;
        args.insert(args.end(), g_.begin(), g_.end());
        metric_bilinear_graph_ = declib::ComposedOperator::create(y, args, "metric brackets applied to a gradient");
    }
    State mb = vars_.make_state();
    std::vector<const declib::Form*> in = components(x);
    for (const auto* f : components(pb)) in.push_back(f);
    evaluate(*metric_bilinear_graph_, in, components(mb));
    return pair(mb, pa);
}

void MetriplecticSystem::group_tendency(std::size_t g, const State& x, State& xdot) const
{
    if (!brackets_partitioned()) throw Error("group_tendency: " + obstacle_);
    std::vector<declib::Form*> out;
    for (std::size_t i : groups_.at(g)) out.push_back(&xdot[i]);
    evaluate(*group_graphs_.at(g), components(x), out);
}

void MetriplecticSystem::statistics(Real t, const State& x, StatsRow& row) const
{
    const Real H = energy(x);
    row.add("energy", H, Unit::energy());
    if (have_H0_) row.add("energy_change", H0_ != 0 ? (H - H0_) / std::abs(H0_) : H - H0_,
                           H0_ != 0 ? Unit::one() : Unit::energy());
    if (S_) row.add("entropy", entropy(x), S_->unit());
    H_->statistics(x, row);
    if (S_) S_->statistics(x, row);
    for (const auto& b : poisson_) b->statistics(x, row);
    for (const auto& b : metric_) b->statistics(x, row);
    if (ctx_->has_open_boundaries()) {
        update_inflow(t);
        State beta = vars_.make_state();
        if (boundary_term(x, beta)) {
            // Scalar nodes of the boundary graph, at the count of boundary_term(): the
            // hand-written nodes are not evaluated again.
            row.add("boundary_energy_rate", PetscRealPart(boundary_energy_rate_->value(x)), Unit::energy() / Unit::time());
            for (const auto& [i, rate] : boundary_mass_rates_)
                row.add("boundary_mass_rate_" + vars_[i].name, PetscRealPart(rate->value(x)), coefficient_unit(vars_[i]) / Unit::time());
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
    : sys_(system), terms_(system.expand_terms(std::move(terms)))
{
}

bool TermSubsystem::brackets_only() const
{
    const std::vector<bool> forcings = sys_.forcing_terms(terms_);
    return std::find(forcings.begin(), forcings.end(), true) == forcings.end();
}

std::string TermSubsystem::partition_obstacle() const
{
    if (terms_.empty() || !terms_[0]) return "staggered methods need the 'model' term in their group";
    if (!sys_.brackets_partitioned()) return sys_.partition_obstacle();
    if (!sys_.open_obstacle().empty()) return sys_.open_obstacle();
    if (!sys_.metric_brackets(terms_).empty()) return MetriplecticSystem::kMetricObstacle;
    if (!sys_.forcings_staggered(terms_))
        return "the group has a forcing that depends on the state, which staggered methods do not advance";
    return "";
}

MetriplecticTarget metriplectic_target(const System& system)
{
    if (const auto* m = dynamic_cast<const MetriplecticSystem*>(&system)) return {m, !m->has_forcings(), m->expand_terms(m->all_terms())};
    if (const auto* v = dynamic_cast<const TermSubsystem*>(&system)) return {&v->base(), v->brackets_only(), v->terms()};
    return {};
}

} // namespace gemina
