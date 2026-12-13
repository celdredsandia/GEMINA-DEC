#include "gemina/system/bracket.hpp"

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

std::vector<declib::Expr> frozen_linear_metric(const MetricBracket& M, const VariableSet& vars, const StateExprs& x,
                                               const GradientExprs& dH, const GradientExprs& dS,
                                               const StateExprs& poisson, std::shared_ptr<const GraphEpoch> epoch)
{
    const std::size_t m = vars.size();
    std::vector<declib::Expr> coef;
    for (std::size_t i = 0; i < m; ++i) coef.push_back(x.at(i));
    for (std::size_t i = 0; i < m; ++i) coef.push_back(or_zero(dH.at(i), vars.dual_space(vars[i].name)));
    for (std::size_t i = 0; i < m; ++i) coef.push_back(or_zero(poisson.at(i), vars.space(vars[i].name)));
    std::vector<declib::Expr> args;
    for (std::size_t i = 0; i < m; ++i) args.push_back(or_zero(dS.at(i), vars.dual_space(vars[i].name)));
    // The state, gradient and Poisson part of the last prepare(), the argument, and the outputs.
    struct Scratch {
        State x, p, out, y;
        Gradient h, s;
    };
    auto sc = std::make_shared<Scratch>(Scratch{vars.make_state(), vars.make_state(), vars.make_state(),
                                                vars.make_state(), vars.make_gradient(), vars.make_gradient()});
    auto copy = [](const std::vector<const declib::Form*>& in, std::size_t from, declib::MultiForm& to) {
        for (std::size_t i = 0; i < to.size(); ++i)
            if (VecCopy(in[from + i]->global_vec(), to[i].global_vec())) throw Error("frozen_linear_metric: VecCopy");
    };
    std::vector<declib::Form*> outs;
    for (std::size_t i = 0; i < m; ++i) outs.push_back(&sc->out[i]);
    return frozen_linear_nodes(
        "metric bracket '" + M.name() + "'", coef, args, outs,
        [&M, sc, m, copy](const std::vector<const declib::Form*>& c) {
            copy(c, 0, sc->x);
            copy(c, m, sc->h);
            copy(c, 2 * m, sc->p);
            M.prepare(sc->x, sc->h, sc->p);
        },
        [&M, sc, copy](const std::vector<const declib::Form*>& a, const std::vector<declib::Form*>& out) {
            copy(a, 0, sc->s);
            State& y = sc->y;
            y.fill(0);
            M.apply(sc->x, sc->h, sc->s, y);
            for (std::size_t i = 0; i < out.size(); ++i)
                if (VecCopy(y[i].global_vec(), out[i]->global_vec())) throw Error("frozen_linear_metric: VecCopy");
        },
        std::move(epoch));
}

} // namespace gemina
