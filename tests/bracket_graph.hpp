/**
 * @file bracket_graph.hpp
 * @brief Test helpers: a Poisson or metric bracket applied to a gradient through its expression graph.
 */
#pragma once

#include <stdexcept>
#include <vector>

#include <declib/operators/composed.hpp>

#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina::test {

/// @brief @p out += J(x; frozen) a, the bracket's expression() evaluated as a graph of x, frozen and a.
inline void apply_poisson(const PoissonBracket& B, const VariableSet& vars, const State& x, const Gradient& frozen,
                          const Gradient& a, State& out, const declib::ComposedOptions& options = {})
{
    const std::size_t m = vars.size();
    StateExprs xs;
    GradientExprs fs, as;
    for (std::size_t i = 0; i < m; ++i) {
        xs.push_back(declib::Expr::argument(vars.space(vars[i].name), vars[i].name));
        fs.push_back(declib::Expr::argument(vars.dual_space(vars[i].name), "frozen_" + vars[i].name));
        as.push_back(declib::Expr::argument(vars.dual_space(vars[i].name), "a_" + vars[i].name));
    }
    const std::vector<declib::Expr> e = B.expression(xs, fs, as);
    if (e.size() != m) throw std::runtime_error(B.name() + " has no expression");
    std::vector<declib::Expr> y, args = xs;
    for (std::size_t i = 0; i < m; ++i) y.push_back(or_zero(e[i], vars.space(vars[i].name)));
    args.insert(args.end(), fs.begin(), fs.end());
    args.insert(args.end(), as.begin(), as.end());
    const auto G = declib::ComposedOperator::create(y, args, B.name() + " applied to a gradient", options);
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < m; ++i) in.push_back(&x[i]);
    for (std::size_t i = 0; i < m; ++i) in.push_back(&frozen[i]);
    for (std::size_t i = 0; i < m; ++i) in.push_back(&a[i]);
    State r = vars.make_state();
    std::vector<declib::Form*> outs;
    for (std::size_t i = 0; i < m; ++i) outs.push_back(&r[i]);
    G->apply(in, outs);
    out.axpy(1, r);
}

/// @brief @p out += M(x; dH) dS, the bracket's expression() evaluated as a graph of x, dH, dS and @p poisson
///        (prepare() and apply() for a bracket without one).
inline void apply_metric(const MetricBracket& M, const VariableSet& vars, const State& x, const Gradient& dH,
                         const Gradient& dS, const State& poisson, State& out)
{
    const std::size_t m = vars.size();
    StateExprs xs, ps;
    GradientExprs hs, ss;
    for (std::size_t i = 0; i < m; ++i) {
        xs.push_back(declib::Expr::argument(vars.space(vars[i].name), vars[i].name));
        hs.push_back(declib::Expr::argument(vars.dual_space(vars[i].name), "dH_" + vars[i].name));
        ss.push_back(declib::Expr::argument(vars.dual_space(vars[i].name), "dS_" + vars[i].name));
        ps.push_back(declib::Expr::argument(vars.space(vars[i].name), "poisson_" + vars[i].name));
    }
    const std::vector<declib::Expr> e = M.expression(xs, hs, ss, ps);
    if (e.size() != m) {
        M.prepare(x, dH, poisson);
        M.apply(x, dH, dS, out);
        return;
    }
    std::vector<declib::Expr> y, args = xs;
    for (std::size_t i = 0; i < m; ++i) y.push_back(or_zero(e[i], vars.space(vars[i].name)));
    for (const auto* v : {&hs, &ss, &ps}) args.insert(args.end(), v->begin(), v->end());
    const auto G = declib::ComposedOperator::create(y, args, M.name() + " applied to a gradient");
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < m; ++i) in.push_back(&x[i]);
    for (std::size_t i = 0; i < m; ++i) in.push_back(&dH[i]);
    for (std::size_t i = 0; i < m; ++i) in.push_back(&dS[i]);
    for (std::size_t i = 0; i < m; ++i) in.push_back(&poisson[i]);
    State r = vars.make_state();
    std::vector<declib::Form*> outs;
    for (std::size_t i = 0; i < m; ++i) outs.push_back(&r[i]);
    G->apply(in, outs);
    out.axpy(1, r);
}

} // namespace gemina::test
