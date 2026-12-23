/**
 * @file bracket_graph.hpp
 * @brief Test helper: a Poisson bracket applied to a gradient through its expression graph.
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

} // namespace gemina::test
