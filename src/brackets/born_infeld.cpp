#include "gemina/brackets/born_infeld.hpp"

#include "gemina/core/errors.hpp"

namespace gemina {

BornInfeldBracket::BornInfeldBracket(std::shared_ptr<const DecContext> ctx, const Config& block) : ctx_(std::move(ctx))
{
    block.expect_keys({"type"});
    if (ctx_->dim() != 3)
        throw ConfigError(block.path(), "born-infeld needs dim 3, the mesh has dim " + std::to_string(ctx_->dim()));
}

std::vector<StateVariable> BornInfeldBracket::variables() const
{
    StateVariable D{"D", declib::FormType{2, declib::Orientation::Twisted, declib::Bundle::scalar()}, Role::Field, "E",
                    ""};
    StateVariable B{"B", declib::FormType{2, declib::Orientation::Straight, declib::Bundle::scalar()}, Role::Field, "H",
                    ""};
    return {D, B};
}

void BornInfeldBracket::bind(const VariableSet& vars)
{
    iD_ = vars.index("D");
    iB_ = vars.index("B");
    dE_ = declib::ExteriorDerivative::create(vars.dual_space("D")); // straight 1-form -> straight 2-form
    dH_ = declib::ExteriorDerivative::create(vars.dual_space("B")); // twisted 1-form -> twisted 2-form
    divD_ = declib::ExteriorDerivative::create(vars.space("D"));
    divB_ = declib::ExteriorDerivative::create(vars.space("B"));

    std::vector<declib::BoundaryRegion> walls;
    for (int a = 0; a < 3; ++a)
        if (!ctx_->periodic()[a]) {
            walls.push_back(declib::BoundaryRegion::face(a, declib::Side::Low));
            walls.push_back(declib::BoundaryRegion::face(a, declib::Side::High));
        }
    if (!walls.empty()) {
        // The dual 3-cells are the cells of the primal vertices: mask them with
        // the boundary projection of straight 0-forms, which shares their layout.
        auto vertices = ctx_->space(declib::FormType{0, declib::Orientation::Straight, declib::Bundle::scalar()});
        const auto charge = divD_->range();
        if (vertices->global_size() == charge->global_size() && vertices->local_size() == charge->local_size()) {
            declib::Form ones = vertices->zeros();
            ones.fill(1);
            declib::Form mask = vertices->zeros();
            declib::boundary_projection(vertices, walls)->apply(ones, mask);
            interior_ = std::make_unique<declib::Form>(charge->zeros());
            VecCopy(mask.global_vec(), interior_->global_vec());
        }
    }
}

void BornInfeldBracket::apply(const State&, const Gradient& a, State& xdot) const
{
    dH_->apply_add(a[iB_], xdot[iD_], 1.0);
    dE_->apply_add(a[iD_], xdot[iB_], -1.0);
}

std::vector<declib::Expr> BornInfeldBracket::expression(const StateExprs& x, const GradientExprs&,
                                                        const GradientExprs& a) const
{
    std::vector<declib::Expr> y(x.size());
    if (a.at(iB_)) y[iD_] = (*dH_)(a[iB_]);
    if (a.at(iD_)) y[iB_] = -(*dE_)(a[iD_]);
    return y;
}

std::vector<std::vector<std::size_t>> BornInfeldBracket::partition() const { return {{iB_}, {iD_}}; }

void BornInfeldBracket::apply_group(std::size_t g, const State&, const Gradient& a, State& xdot) const
{
    if (g == 0) {
        dE_->apply(a[iD_], xdot[iB_]);
        xdot[iB_].scale(-1);
    } else {
        dH_->apply(a[iB_], xdot[iD_]);
    }
}

void BornInfeldBracket::initialized(const State& x)
{
    divD0_ = std::make_unique<declib::Form>(divD_->range()->zeros());
    divD_->apply(x[iD_], *divD0_);
}

void BornInfeldBracket::statistics(const State& x, StatsRow& row) const
{
    declib::Form divB = divB_->range()->zeros();
    divB_->apply(x[iB_], divB);
    row.add("max_divB", divB.norm_max());
    if (divD0_) {
        declib::Form divD = divD_->range()->zeros();
        divD_->apply(x[iD_], divD);
        divD.axpy(-1, *divD0_);
        if (interior_) VecPointwiseMult(divD.global_vec(), interior_->global_vec(), divD.global_vec());
        row.add("charge_drift", divD.norm_max());
    }
}

} // namespace gemina
