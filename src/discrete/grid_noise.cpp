#include "gemina/discrete/grid_noise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

/// Along @p axis the second difference of the values on each stratum, 0 where a neighbour is missing.
declib::NaryPtr second_difference(const declib::SpacePtr& V, int axis, const std::shared_ptr<const declib::Form>& one)
{
    std::array<int, 3> up{0, 0, 0}, down{0, 0, 0};
    up[static_cast<std::size_t>(axis)] = 1;
    down[static_cast<std::size_t>(axis)] = -1;
    // The coefficient is 1 at every value, and read as 0 beyond a wall.
    return declib::StencilOperator::create(
        {V}, V,
        [up, down](declib::Stencil& s) {
            for (const unsigned at : s.range_strata())
                s.assign(at, s.coefficient(0, at, up) * s.coefficient(0, at, down) *
                                 (s.read(0, at, up) - 2.0 * s.read(0, at) + s.read(0, at, down)));
        },
        "second difference", {one});
}

} // namespace

GridNoise::GridNoise(const declib::SpacePtr& V, int dim) 
    : one_(std::make_shared<const declib::Form>(declib::valuewise::constant(V, 1))), values_(V->global_size())
{
    for (int a = 0; a < dim; ++a) second_.push_back(second_difference(V, a, one_));
}

declib::Expr GridNoise::removed(const declib::Expr& q) const
{
    declib::Expr smooth = q;
    for (const auto& D : second_) smooth = smooth - (1.0 / 16) * (*D)({(*D)({smooth})});
    return q - smooth;
}

Real GridNoise::cell_width(const declib::SpacePtr& densities)
{
    PetscScalar area = 0;
    if (VecSum(declib::trisk_cell_measures(densities).global_vec(), &area)) throw Error("grid noise: PETSc error");
    return std::sqrt(std::abs(PetscRealPart(area)) / static_cast<Real>(densities->global_size()));
}

Real GridNoise::share(const ScalarNodes& nodes, const State& x, const std::string& key,
                      const std::function<declib::Expr(const StateExprs&)>& q, Real size) const
{
    namespace vw = declib::valuewise;
    const Real mean = nodes(x, "mean " + key, [&](const StateExprs& v) { return declib::sum_of(q(v)); }) / static_cast<Real>(values_);
    const Real variance = nodes(x, "variance " + key, [&](const StateExprs& v) {
        const declib::Expr f = q(v);
        const declib::ScalarExpr shift = (1.0 / static_cast<Real>(values_)) * declib::sum_of(f);
        const declib::Expr e = f - shift * declib::Expr::constant(one_->copy(), "1");
        return declib::sum_of(vw::multiply(e, e));
    });
    const Real least = 1e-12 * std::max(std::abs(mean), size);
    if (!(variance > least * least * static_cast<Real>(values_))) return 0;
    return nodes(x, "noise " + key, [&](const StateExprs& v) {
        const declib::Expr e = removed(q(v));
        return declib::sum_of(vw::multiply(e, e));
    }) / variance;
}

} // namespace gemina
