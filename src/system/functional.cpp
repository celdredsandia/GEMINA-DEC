#include "gemina/system/functional.hpp"

namespace gemina {

const declib::ComposedFunctional& Functional::graph(const State& x) const
{
    if (!graph_ || !graph_space_ || !graph_space_->same_type_as(x.space())) {
        StateExprs leaves;
        for (std::size_t i = 0; i < x.size(); ++i)
            leaves.push_back(declib::Expr::argument(x.space().component(i), x.space().name(i)));
        auto e = expression(leaves);
        if (!e) throw Error("a functional without an expression graph must override value() and gradient()");
        graph_ = declib::ComposedFunctional::create(*e, leaves, "functional");
        graph_space_ = x.space_ptr();
    }
    return *graph_;
}

Real Functional::value(const State& x) const { return PetscRealPart(graph(x).value(x)); }

void Functional::gradient(const State& x, Gradient& g) const
{
    g.fill(0);
    graph(x).gradient(x, g);
}

} // namespace gemina
