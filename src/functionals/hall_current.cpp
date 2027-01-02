#include "gemina/functionals/hall_current.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <vector>

#include "gemina/core/errors.hpp"
#include "gemina/discrete/hodge_options.hpp"
#include "../discrete/entry_formulas.hpp"
#include "gemina/discrete/sampled_material.hpp"
#include "gemina/ic/scaled_fields.hpp"

namespace gemina {

namespace {

/// @brief An operator with the forms and bilinear operators that it refers to.
class Holding final : public declib::LinearOperator {
public:
    Holding(declib::OpPtr op, std::vector<std::shared_ptr<const void>> held) : op_(std::move(op)), held_(std::move(held)) {}
    [[nodiscard]] const declib::SpacePtr& domain() const override { return op_->domain(); }
    [[nodiscard]] const declib::SpacePtr& range() const override { return op_->range(); }
    void apply(const declib::Form& x, declib::Form& y) const override { op_->apply(x, y); }
    void apply_transpose(const declib::Form& y, declib::Form& x) const override { op_->apply_transpose(y, x); }
    [[nodiscard]] Mat assemble(MatType type) const override { return op_->assemble(type); }
    [[nodiscard]] std::string name() const override { return "hall current"; }

private:
    declib::OpPtr op_;
    std::vector<std::shared_ptr<const void>> held_;
};

using Matrix = std::array<std::array<Real, 3>, 3>;

/// The Jacobian of the grid's map at the point @p x of the grid.
Matrix jacobian(const DecContext& ctx, std::span<const Real> x)
{
    Matrix F{};
    if (!ctx.mapped()) {
        for (int a = 0; a < 3; ++a) F[a][a] = 1;
        return F;
    }
    std::array<Real, 3> xi{}, low{}, high{};
    ctx.preimage(x, xi);
    for (int b = 0; b < 3; ++b) {
        const Real step = 1e-5 * ctx.lengths()[b];
        std::array<Real, 3> p = xi;
        p[b] = xi[b] - step;
        ctx.image(p, low);
        p[b] = xi[b] + step;
        ctx.image(p, high);
        for (int a = 0; a < 3; ++a) F[a][b] = (high[a] - low[a]) / (2 * step);
    }
    return F;
}

/// The components of h along the lines of the grid: F^T h.
std::array<Real, 3> lowered(const Matrix& F, const std::array<Real, 3>& h)
{
    std::array<Real, 3> g{};
    for (int i = 0; i < 3; ++i)
        for (int a = 0; a < 3; ++a) g[i] += F[a][i] * h[a];
    return g;
}

/// The diagonal operator with the value @p value(a) on the edges along the axis a.
declib::OpPtr on_axes(const declib::SpacePtr& edges, std::array<Real, 3> value)
{
    declib::Form d = edges->zeros();
    declib::StencilOperator::create(
        {}, edges,
        [value](declib::Stencil& s) {
            for (const unsigned at : s.range_strata()) s.assign(at, s.constant(value[static_cast<std::size_t>(std::countr_zero(at))]));
        },
        "edges of an axis", {}, detail::at_setup())
        ->apply({}, d);
    return declib::diagonal(std::move(d));
}

declib::OpPtr from_star(const DecContext& ctx, const declib::SpacePtr& edges, declib::HodgeOptions star, std::array<Real, 3> h, const PointFunction& factor)
{
    star.sparse_from.fill(declib::Complex::Primal);
    // Well above the largest entry of S, so that S is positive: |F^T h| <= |h| * (the largest stretch).
    Real largest = 0;
    const auto vertices = ctx.space(declib::FormType{0, declib::Orientation::Straight, declib::Bundle::scalar()});
    vertices->from_function([&](std::span<const Real> x, std::span<Scalar> v) {
        const auto g = lowered(jacobian(ctx, x), h);
        v[0] = std::abs(factor(x)) * std::hypot(g[0], g[1], g[2]);
        largest = std::max(largest, PetscRealPart(v[0]));
    });
    MPI_Allreduce(MPI_IN_PLACE, &largest, 1, MPIU_REAL, MPIU_MAX, PETSC_COMM_WORLD);
    const Real d = std::max(6 * largest, Real(1e-20));
    declib::MaterialOptions o;
    o.average = declib::CoefficientAverage::Point;
    o.reading = declib::FieldKind::OneForm;
    const PointFunction f = sampled_function(ctx, factor, InterfaceMean::Arithmetic);
    // On the edge values, a . (h x E) is det[a, Fᵀh, E] without a metric, F the Jacobian of the grid's map. S has the entries above
    // the diagonal of that matrix, taken back to Cartesian ones: F S Fᵀ / det F. Its own diagonal blocks drop out; they keep it positive.
    const auto tensor = declib::Material::from_function(ctx.manifold().geometry_ptr(), [&ctx, h, f, d](std::span<const Real> x, std::span<Real> v) {
        const Real w = f(x);
        const Matrix F = jacobian(ctx, x);
        const Real J = F[0][0] * (F[1][1] * F[2][2] - F[1][2] * F[2][1]) - F[0][1] * (F[1][0] * F[2][2] - F[1][2] * F[2][0]) +
                       F[0][2] * (F[1][0] * F[2][1] - F[1][1] * F[2][0]);
        const std::array<Real, 3> g = lowered(F, h);
        const Matrix S{{{d, -w * g[2], w * g[1]}, {-w * g[2], d, -w * g[0]}, {w * g[1], -w * g[0], d}}};
        for (int i = 0, n = 0; i < 3; ++i)
            for (int j = i; j < 3; ++j, ++n) {
                v[n] = 0;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) v[n] += F[i][a] * S[a][b] * F[j][b] / J;
            }
    }, 6, o);
    const declib::OpPtr M = mass_matrix(edges, star, tensor);
    // K = sum_b D_b M P_b, with P_b the edges along b and D_b the sign of b - a on those along a.
    const declib::OpPtr x = on_axes(edges, {0, -1, -1}) * M * on_axes(edges, {1, 0, 0}), y = on_axes(edges, {1, 0, -1}) * M * on_axes(edges, {0, 1, 0}),
                        z = on_axes(edges, {1, 1, 0}) * M * on_axes(edges, {0, 0, 1});
    return x + y + z;
}

declib::OpPtr from_cup(const declib::SpacePtr& edges, std::array<Real, 3> h, const PointFunction& factor)
{
    const auto along = std::make_shared<declib::Form>(edges->from_vector_field([h, factor](std::span<const Real> x, std::span<Scalar> v) {
        const Real w = factor(x);
        for (int a = 0; a < 3; ++a) v[a] = w * h[a];
    }, declib::FieldKind::OneForm));
    const auto cup = declib::CupProduct::create(declib::CupProduct::Variant::Symmetrized);
    const auto with_h = declib::Wedge::create(edges, edges, cup), volume = declib::Wedge::create(with_h->range(), edges, cup);
    const auto ones = std::make_shared<declib::Form>(volume->range()->zeros());
    ones->fill(1);
    const declib::BilinearPtr back = declib::transpose_right(volume); // f, w -> the covector a -> w . (f ^ a)
    const declib::OpPtr B = back->fix_right(*ones) * with_h->fix_left(*along);
    return std::make_shared<Holding>(0.5 * (B - declib::transpose(B)), std::vector<std::shared_ptr<const void>>{along, ones, with_h, volume, back});
}

} // namespace

HallConductivity HallConductivity::read(const Config& block, const std::string& key, const DecContext& ctx, const Unit& unit)
{
    HallConductivity c;
    if (!block.has(key)) return c;
    const Config v = block.child(key);
    if (!v.is_map()) throw ConfigError(v.path(), "needs a block with value and direction, the axis of the magnetic field");
    v.expect_keys({"value", "direction", "profile"});
    const Real value = v.get<Real>("value");
    if (!std::isfinite(value)) throw ConfigError(v.path() + ".value", "must be finite");
    const auto b = v.get<std::vector<Real>>("direction");
    const Real length = b.size() == 3 ? std::hypot(b[0], b[1], b[2]) : 0;
    if (!(length > 0)) throw ConfigError(v.path() + ".direction", "needs three components that are not all zero");
    for (int a = 0; a < 3; ++a) c.h_[a] = ctx.scaled(value * b[a] / length, unit);
    if (v.has("profile")) c.profile_ = make_coefficient_field(v.child("profile"), ctx, Unit::one());
    return c;
}

declib::OpPtr HallConductivity::matrix(const DecContext& ctx, const declib::SpacePtr& edges, const declib::HodgeOptions& star) const
{
    const PointFunction factor = [profile = profile_](std::span<const Real> x) { return profile ? (*profile)(x) : 1; };
    using S = declib::HodgeScheme;
    using Map = MeshGeometry::Type;
    const bool full = star.scheme == S::MetricAveraged || star.scheme == S::Galerkin || star.scheme == S::Collocation;
    const bool smooth = ctx.geometry().type != Map::Rough && ctx.geometry().type != Map::PerturbedLine; // the map is known at a point
    return full && smooth ? from_star(ctx, edges, star, h_, factor) : from_cup(edges, h_, factor);
}

} // namespace gemina
