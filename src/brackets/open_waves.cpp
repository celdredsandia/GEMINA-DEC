#include "open_waves.hpp"

#include <array>

#include <petscvec.h>

namespace gemina::detail {

namespace {
// Small maps that run several times in a tendency: kernels of their own also with -declib_kernels pernode, which would interpret them.
const declib::ComposedOptions kernels = [] {
    declib::ComposedOptions o;
    o.evaluation = declib::Evaluation::Compiled;
    return o;
}();
} // namespace

OpenWaves::OpenWaves(declib::SpacePtr M, const std::vector<declib::SpacePtr>& densities, const std::vector<declib::SpacePtr>& derivatives,
                     std::size_t density, std::shared_ptr<const declib::Form> normal, const declib::Form& cell_volumes, int axis, bool low,
                     bool inflow)
    : density_(density), inflow_(inflow)
{
    const auto U = normal->space_ptr();
    const auto C = densities.at(density);
    const auto n = static_cast<int>(U->type().bundle.rank());
    const std::vector<std::shared_ptr<const declib::Form>> normals{std::move(normal)};
    inverse_volume_ = std::make_unique<declib::Form>(C->zeros());
    VecCopy(cell_volumes.global_vec(), inverse_volume_->global_vec());
    VecReciprocal(inverse_volume_->global_vec());

    // Where the undisturbed flow is read: in the cell itself, or in the next one inside.
    std::array<int, 3> at{0, 0, 0};
    if (!inflow) at[static_cast<std::size_t>(axis)] = low ? 1 : -1;
    static constexpr std::array<int, 3> here{0, 0, 0};
    const auto normal_part = [&](const declib::SpacePtr& V, const char* name) { // v -> n . v
        return declib::StencilOperator::create({V}, C, [n](declib::Stencil& s) {
            for (const unsigned cell : s.range_strata()) {
                auto out = s.constant(0);
                for (int b = 0; b < n; ++b) out += s.coefficient(0, cell, here, b) * s.read(0, cell, here, b);
                s.assign(cell, out);
            }
        }, name, normals, kernels);
    };
    speed_ = normal_part(U, "velocity through an open side");
    momentum_ = normal_part(M, "momentum through an open side");
    jump_ = declib::StencilOperator::create({U, U}, C, [n, at](declib::Stencil& s) {
        for (const unsigned cell : s.range_strata()) {
            auto out = s.constant(0);
            for (int b = 0; b < n; ++b) out += s.coefficient(0, cell, here, b) * (s.read(0, cell, here, b) - s.read(1, cell, at, b));
            s.assign(cell, out);
        }
    }, "velocity of the waves at an open side", normals, kernels);
    // (m, m_r, u, u_r, a, a_r, B, B_r, ...) -> the pressure of the deviation times the volume, with the means of a and m.
    std::vector<declib::SpacePtr> spaces{M, M, U, U};
    for (std::size_t q = 0; q < densities.size(); ++q)
        spaces.insert(spaces.end(), {densities[q], densities[q], derivatives.at(q), derivatives[q]});
    pressure_ = declib::StencilOperator::create(spaces, C, [n, at, nq = static_cast<int>(densities.size())](declib::Stencil& s) {
        for (const unsigned cell : s.range_strata()) {
            auto beside = s.constant(0), out = s.constant(0);
            const auto term = [&](int a, int b, int k) {
                out += 0.5 * (s.read(a, cell, here, k) + s.read(a + 1, cell, at, k)) * (s.read(b, cell, here, k) - s.read(b + 1, cell, at, k));
            };
            for (int b = 0; b < n; ++b) {
                beside += s.coefficient(0, cell, here, b) * s.coefficient(0, cell, here, b);
                term(0, 2, b);
            }
            for (int q = 0; q < nq; ++q) term(4 + 4 * q, 6 + 4 * q, 0);
            s.assign(cell, beside * out);
        }
    }, "pressure of the waves at an open side", normals, kernels);
    to_velocity_ = declib::StencilOperator::create({C}, U, [n](declib::Stencil& s) {
        for (const unsigned cell : s.range_strata())
            for (int b = 0; b < n; ++b) s.assign(cell, s.coefficient(0, cell, here, b) * s.read(0, cell), b);
    }, "exterior velocity at an open side", normals, kernels);
    to_derivative_ = declib::layout_identity(C, derivatives[density]);
}

std::pair<declib::Expr, declib::Expr> OpenWaves::operator()(const Flow& x, const Flow& r, const declib::Expr& c) const
{
    namespace vw = declib::valuewise;
    std::vector<declib::Expr> args{x.m, r.m, x.u, r.u};
    for (std::size_t q = 0; q < x.a.size(); ++q) args.insert(args.end(), {x.a[q], r.a[q], x.B[q], r.B[q]});
    const declib::Expr inverse_volume = declib::Expr::constant(inverse_volume_->copy(), "1/|cell|");
    const declib::Expr rho = vw::multiply(x.a[density_], inverse_volume), Z = vw::max(vw::multiply(rho, c), 1e-200);
    const declib::Expr u = (*speed_)({x.u}), du = (*jump_)({x.u, r.u}), dp = vw::multiply((*pressure_)(args), inverse_volume);
    const declib::Expr leaves = vw::step(u - c), enters = vw::step(-1.0 * u - c);
    const declib::Expr alpha = inflow_ ? leaves - enters : leaves;
    const auto below = [](const declib::Expr& v, const declib::Expr& no) { // 1 - no for no = H(v)
        const declib::Expr y = vw::step(-1.0 * v);
        return y - vw::multiply(y, no);
    };
    const declib::Expr beta = vw::multiply(below(u - c, leaves), below(-1.0 * u - c, enters));
    const declib::Expr U = vw::multiply(alpha, du) + vw::multiply(beta, vw::divide(dp, Z));
    const declib::Expr P = vw::multiply(alpha, dp) + vw::multiply(beta, vw::multiply(Z, du));
    const declib::Expr mn = vw::multiply((*momentum_)({x.m}), inverse_volume);
    return {(*to_velocity_)({U}), (*to_derivative_)(vw::divide(P - vw::multiply(mn, U), rho))};
}

} // namespace gemina::detail
