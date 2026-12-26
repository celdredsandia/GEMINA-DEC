#include "gemina/system/step_tape.hpp"

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

/// Tangents or covectors of the forms that have one; the others are zero.
using Values = std::map<const declib::Form*, declib::Form>;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("StepTape: PETSc error in a vector operation");
}

void add(Values& values, const declib::Form* to, Real a, const declib::Form& x)
{
    const auto it = values.find(to);
    if (it != values.end()) {
        it->second.axpy(a, x);
        return;
    }
    declib::Form y = x.copy();
    if (a != 1) y.scale(a);
    values.emplace(to, std::move(y));
}

void put(const Values& values, const declib::Form* from, declib::Form& to)
{
    const auto it = values.find(from);
    if (it != values.end()) check(VecCopy(it->second.global_vec(), to.global_vec()));
}

/// Whether one of @p forms has a value.
bool any(const Values& values, const std::vector<const declib::Form*>& forms)
{
    for (const auto* f : forms)
        if (values.count(f)) return true;
    return false;
}

Values seed(const std::vector<const declib::Form*>& state, const State& v)
{
    if (state.empty()) throw Error("StepTape: start() comes before the derivatives");
    if (v.size() != state.size()) throw Error("StepTape: the direction is not a state of the recorded system");
    Values values;
    for (std::size_t i = 0; i < state.size(); ++i) values.emplace(state[i], v[i].copy());
    return values;
}

State read(const Values& values, const std::vector<const declib::Form*>& state, const declib::MultiSpacePtr& space)
{
    State out(space);
    for (std::size_t i = 0; i < state.size(); ++i) put(values, state[i], out[i]);
    return out;
}

} // namespace

void StepTape::start(const State& x)
{
    operations_.clear();
    states_.clear();
    checked_.clear();
    state_.clear();
    space_ = x.space_ptr();
    for (std::size_t i = 0; i < x.size(); ++i) {
        state_.push_back(&x[i]);
        wrote(x[i]);
    }
}

bool StepTape::reads(const declib::Form& f) const
{
    const auto it = states_.find(&f);
    if (it == states_.end()) return false;
    if (it->second != f.state()) throw Error("StepTape: a form that a recorded step reads was changed outside the record");
    return true;
}

void StepTape::combine(Real keep, declib::Form& y, Real a, const declib::Form& x)
{
    const bool old = keep != 0 && reads(y), moves = a != 0 && reads(x);
    if (keep == 0 && a == 1) check(VecCopy(x.global_vec(), y.global_vec()));
    else check(VecAXPBY(y.global_vec(), a, keep, x.global_vec()));
    operations_.emplace_back(Combination{&y, moves ? &x : nullptr, old ? keep : 0, a});
    wrote(y);
}

void StepTape::copy(declib::Form& y, const declib::Form& x, const declib::Form& values)
{
    const bool moves = reads(x);
    check(VecCopy(values.global_vec(), y.global_vec()));
    operations_.emplace_back(Combination{&y, moves ? &x : nullptr, 0, 1});
    wrote(y);
}

void StepTape::clear(declib::Form& y)
{
    check(VecZeroEntries(y.global_vec()));
    operations_.emplace_back(Combination{&y, nullptr, 0, 0});
    wrote(y);
}

void StepTape::apply(const declib::ComposedOperator& G, const std::vector<const declib::Form*>& in,
                     const std::vector<declib::Form*>& out, const std::function<void()>& run)
{
    if (checked_.emplace(&G, true).second) {
        const auto quality = G.derivative_quality(1);
        if (quality != declib::DerivativeQuality::Exact && quality != declib::DerivativeQuality::Piecewise)
            throw Error("StepTape: the graph of '" + G.output_expressions().at(0).name() + "' has a node without a derivative");
    }
    Graph g{G.shared_from_this(), std::make_shared<declib::MultiForm>(G.domains()), {}, {}};
    for (std::size_t j = 0; j < in.size(); ++j) {
        g.in.push_back(reads(*in[j]) ? in[j] : nullptr);
        check(VecCopy(in[j]->global_vec(), (*g.at)[j].global_vec()));
    }
    if (run) run();
    else G.apply(in, out);
    for (auto* f : out) {
        g.out.push_back(f);
        wrote(*f);
    }
    operations_.emplace_back(std::move(g));
}

State StepTape::tangent(const State& v) const
{
    Values dot = seed(state_, v);
    for (const auto& operation : operations_) {
        if (const auto* c = std::get_if<Combination>(&operation)) {
            if (c->keep == 0) dot.erase(c->y);
            else if (const auto it = dot.find(c->y); it != dot.end() && c->keep != 1) it->second.scale(c->keep);
            if (const auto it = dot.find(c->x); it != dot.end()) add(dot, c->y, c->a, it->second);
            continue;
        }
        const Graph& g = std::get<Graph>(operation);
        if (!any(dot, g.in)) {
            for (const auto* f : g.out) dot.erase(f);
            continue;
        }
        declib::MultiForm x(g.op->domains()), y(g.op->ranges());
        for (std::size_t j = 0; j < g.in.size(); ++j) put(dot, g.in[j], x[j]);
        g.op->apply_jacobian(*g.at, x, y, declib::Linearization::Piecewise);
        for (std::size_t i = 0; i < g.out.size(); ++i) dot.insert_or_assign(g.out[i], y[i].copy());
    }
    return read(dot, state_, space_);
}

State StepTape::adjoint(const State& w) const
{
    Values bar = seed(state_, w);
    for (auto operation = operations_.rbegin(); operation != operations_.rend(); ++operation) {
        if (const auto* c = std::get_if<Combination>(&*operation)) {
            const auto it = bar.find(c->y);
            if (it == bar.end()) continue;
            if (c->x) add(bar, c->x, c->a, it->second);
            if (c->keep == 0) bar.erase(it);
            else if (c->keep != 1) it->second.scale(c->keep);
            continue;
        }
        const Graph& g = std::get<Graph>(*operation);
        if (!any(bar, g.out)) continue;
        declib::MultiForm y(g.op->ranges()), z(g.op->domains());
        for (std::size_t i = 0; i < g.out.size(); ++i) {
            put(bar, g.out[i], y[i]);
            bar.erase(g.out[i]);
        }
        g.op->apply_jacobian_transpose(*g.at, y, z, declib::Linearization::Piecewise);
        for (std::size_t j = 0; j < g.in.size(); ++j)
            if (g.in[j]) add(bar, g.in[j], 1, z[j]);
    }
    return read(bar, state_, space_);
}

void assign(StepTape* tape, declib::MultiForm& y, const declib::MultiForm& x)
{
    if (!tape) {
        check(VecCopy(x.global_vec(), y.global_vec()));
        return;
    }
    for (std::size_t i = 0; i < y.size(); ++i) tape->combine(0, y[i], 1, x[i]);
}

void axpy(StepTape* tape, declib::MultiForm& y, Real a, const declib::MultiForm& x)
{
    if (!tape) {
        check(VecAXPY(y.global_vec(), a, x.global_vec()));
        return;
    }
    for (std::size_t i = 0; i < y.size(); ++i) tape->combine(1, y[i], a, x[i]);
}

void clear(StepTape* tape, declib::MultiForm& y)
{
    if (!tape) {
        check(VecZeroEntries(y.global_vec()));
        return;
    }
    for (std::size_t i = 0; i < y.size(); ++i) tape->clear(y[i]);
}

} // namespace gemina
