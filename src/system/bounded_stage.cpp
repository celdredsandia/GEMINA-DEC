#include "gemina/system/bounded_stage.hpp"

#include <algorithm>
#include <array>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

declib::Expr number(const VariableSet& vars, const char* name)
{
    return declib::Expr::argument(declib::GlobalSpace::create(vars.space(vars[0].name)->manifold_ptr(), 1), name);
}

} // namespace

StageGraph::StageGraph(const VariableSet& vars, int substeps, bool euler)
    : traces_(vars.size()), dt_leaf_(number(vars, "dt")), free_leaf_(number(vars, "free")), dt_(declib::component(dt_leaf_, 0)),
      free_(declib::component(free_leaf_, 0)), not_free_(1.0 - free_), substeps_(substeps), euler_(euler)
{
    for (std::size_t i = 0; i < vars.size(); ++i) {
        start_.push_back(declib::Expr::argument(vars.space(vars[i].name), "start_" + vars[i].name));
        end_.push_back(euler ? start_.back() : declib::Expr::argument(vars.space(vars[i].name), "end_" + vars[i].name));
    }
}

declib::Expr StageGraph::held(const declib::Expr& now, const std::string& name)
{
    if (euler_) return now;
    before_.push_back(declib::Expr::argument(now.space(), name));
    after_.push_back(free_ * now + not_free_ * before_.back());
    return after_.back();
}

declib::Expr StageGraph::decreasing(const declib::SpacePtr& space, const std::string& name,
                                    const std::function<declib::Expr(const declib::Expr&)>& factor)
{
    declib::Form one = space->zeros();
    one.fill(1);
    if (euler_) return factor(declib::Expr::constant(std::move(one), "1"));
    const declib::Expr last = declib::Expr::argument(space, name);
    const declib::Expr now = factor(free_ * declib::Expr::constant(std::move(one), "1") + not_free_ * last);
    before_.push_back(last);
    after_.push_back(now);
    return now;
}

void StageGraph::watch(const declib::Expr& e, std::shared_ptr<declib::Form> into) { watched_.emplace_back(e, std::move(into)); }

BoundedStage::BoundedStage(const VariableSet& vars, Build build, Apply apply, Substeps needed, Kind kind)
    : kind_(kind), vars_(&vars), build_(std::move(build)), apply_(std::move(apply)), needed_(std::move(needed))
{
}

const BoundedStage::Graph& BoundedStage::at(int substeps)
{
    Graph& G = graphs_[substeps];
    if (G.op) return G;
    const bool euler = kind_ == Kind::Euler;
    StageGraph stage(*vars_, substeps, euler);
    StateExprs x;
    GradientExprs g, sigma;
    for (std::size_t i = 0; i < vars_->size(); ++i) {
        const std::string& name = (*vars_)[i].name;
        x.push_back(euler ? stage.start_[i] : declib::Expr::argument(vars_->space(name), name));
        g.push_back(declib::Expr::argument(vars_->dual_space(name), "dH_" + name));
        sigma.push_back(declib::Expr::argument(vars_->dual_space(name), "dS_" + name));
    }
    std::vector<declib::Expr> out = build_(stage, x, g, sigma), leaves;
    out.insert(out.end(), stage.after_.begin(), stage.after_.end());
    for (const auto& [e, into] : stage.watched_) {
        out.push_back(e);
        G.watched.push_back(into);
    }
    using Parts = std::vector<const std::vector<declib::Expr>*>;
    for (const auto* part : euler ? Parts{&stage.start_, &g, &sigma} : Parts{&stage.start_, &stage.end_, &x, &g, &sigma, &stage.before_})
        leaves.insert(leaves.end(), part->begin(), part->end());
    leaves.push_back(stage.dt_leaf_);
    if (!euler) leaves.push_back(stage.free_leaf_);
    if (!dt_) {
        dt_ = std::make_unique<declib::Form>(stage.dt_leaf_.space()->zeros());
        free_ = std::make_unique<declib::Form>(stage.free_leaf_.space()->zeros());
        for (const auto& e : stage.before_) {
            before_.push_back(e.space()->zeros());
            after_.push_back(e.space()->zeros());
        }
    }
    G.op = declib::ComposedOperator::create(out, leaves, euler ? "bounded Euler step" : "bounded stage");
    return G;
}

const declib::ComposedOperator& BoundedStage::graph(int substeps) { return *at(substeps).op; }

std::vector<const declib::Form*> BoundedStage::inputs(bool free, Real dt, const State& start, const State& end, const State& Y,
                                                      const Gradient& g, const Gradient& sigma)
{
    if (kind_ != Kind::Sweep) throw Error("BoundedStage: this one is a forward Euler step");
    (void)at(substeps_); // makes the history
    dt_->fill(dt);
    free_->fill(free ? 1 : 0);
    std::vector<const declib::Form*> in;
    for (const declib::MultiForm* part : std::array<const declib::MultiForm*, 5>{&start, &end, &Y, &g, &sigma})
        for (std::size_t i = 0; i < part->size(); ++i) in.push_back(&(*part)[i]);
    for (const auto& f : before_) in.push_back(&f);
    in.insert(in.end(), {dt_.get(), free_.get()});
    return in;
}

std::vector<const declib::Form*> BoundedStage::inputs(Real dt, const State& start, const State& end, const State& Y,
                                                      const Gradient& g, const Gradient& sigma)
{
    return inputs(true, dt, start, end, Y, g, sigma);
}

std::vector<const declib::Form*> BoundedStage::inputs(Real dt, const State& start, const Gradient& g, const Gradient& sigma)
{
    if (kind_ != Kind::Euler) throw Error("BoundedStage: this one is a sweep");
    (void)at(substeps_); // makes dt
    dt_->fill(dt);
    std::vector<const declib::Form*> in;
    for (const declib::MultiForm* part : std::array<const declib::MultiForm*, 3>{&start, &g, &sigma})
        for (std::size_t i = 0; i < part->size(); ++i) in.push_back(&(*part)[i]);
    in.push_back(dt_.get());
    return in;
}

void BoundedStage::evaluate(int sweep, Real dt, const State& start, const State& end, const State& Y, const Gradient& g,
                            const Gradient& sigma, State& xdot)
{
    if (sweep == 0) substeps_ = 1;
    apply(inputs(sweep < settle_sweep, dt, start, end, Y, g, sigma), xdot);
    std::swap(before_, after_);
}

void BoundedStage::evaluate(Real dt, const State& start, const Gradient& g, const Gradient& sigma, State& xdot)
{
    substeps_ = 1;
    apply(inputs(dt, start, g, sigma), xdot);
}

void BoundedStage::apply(const std::vector<const declib::Form*>& in, State& xdot)
{
    for (;;) {
        const Graph& G = at(substeps_);
        std::vector<declib::Form*> out;
        for (std::size_t i = 0; i < xdot.size(); ++i) out.push_back(&xdot[i]);
        for (auto& f : after_) out.push_back(&f);
        for (const auto& f : G.watched) out.push_back(f.get());
        apply_(*G.op, in, out);
        const int needed = needed_();
        if (needed <= substeps_) break;
        substeps_ = needed; // the same sweep again
    }
}

} // namespace gemina
