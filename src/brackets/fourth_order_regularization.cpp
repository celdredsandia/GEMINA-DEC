#include "gemina/brackets/fourth_order_regularization.hpp"

#include <algorithm>
#include <array>
#include <utility>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "../discrete/entry_formulas.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/functional.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/point_nodes.hpp"

namespace gemina {

namespace vw = declib::valuewise;
namespace sm = declib::stencil_math;

using Values = std::vector<declib::StencilValue>;

// The formulas are split into nodes on purpose: neighbours are read by nodes of one input, and nodes of many inputs
// are per cell. The derivatives of one large stencil of many inputs are kernels of megabytes.
struct FourthOrderRegularization::Ops {
    declib::SpacePtr C, M;           // densities; vectors per cell, in the layout of dH/dm
    std::vector<declib::OpPtr> pick; // component a of a vector per cell
    std::vector<declib::OpPtr> put;  // its transpose
    std::vector<std::shared_ptr<const declib::StencilOperator>> second;        // per axis: the undivided second difference
    std::vector<std::shared_ptr<const declib::StencilOperator>> squared_jumps; // per axis: the mean of the two squared jumps
    declib::Expr volume, sign, sign_m; // cell volumes, and the signs of the pairing of densities and vectors
};

/// Point values per cell at a state: the densities (rho, m by component, s), u and sigma = s / rho, the five
/// coefficients of the energy's second derivative, and the speed.
struct FourthOrderRegularization::Fields {
    std::vector<declib::Expr> q, u;
    declib::Expr rho, sigma, compression, mixed, thermal, floor, speed;
};

namespace {

using Offset = std::array<int, 3>;

Offset along(int axis, int by)
{
    Offset o{0, 0, 0};
    o[static_cast<std::size_t>(axis)] = by;
    return o;
}

declib::Expr value_of(const std::shared_ptr<const declib::StencilOperator>& op, const declib::Expr& e)
{
    return (*op)(std::vector<declib::Expr>{e});
}

/// sum_i a_i b_i per cell.
declib::Expr dot(const std::vector<declib::Expr>& a, const std::vector<declib::Expr>& b)
{
    std::vector<declib::Expr> in = a;
    in.insert(in.end(), b.begin(), b.end());
    return detail::formula("dot product", in, a.front().space(), [k = a.size()](const Values& v) {
        auto sum = v[0] * v[k];
        for (std::size_t i = 1; i < k; ++i) sum += v[i] * v[k + i];
        return sum;
    });
}

} // namespace

FourthOrderRegularization::FourthOrderRegularization(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "strength", "point_jacobians"});
    point_jacobians_ = point_jacobians_of(block);
    strength_ = block.get<Real>("strength", strength_);
    if (!(strength_ >= 0)) throw ConfigError(path_ + ".strength", "must be nonnegative");
    if (ctx_->mapped())
        throw ConfigError(path_, "fourth-order-regularization needs a rectilinear mesh: on a mapped one its second "
                                 "differences do not remove linear fields, and momentum is not conserved");
    const auto& periodic = ctx_->periodic();
    if (!std::all_of(periodic.begin(), periodic.end(), [](bool p) { return p; }))
        throw ConfigError(path_, "fourth-order-regularization needs a mesh that is periodic along every axis");
}

FourthOrderRegularization::~FourthOrderRegularization() = default;

void FourthOrderRegularization::bind(const VariableSet& vars, const Hamiltonian& H)
{
    fluid_ = dynamic_cast<const FluidHamiltonian*>(&H);
    if (!fluid_) throw ConfigError(path_, "needs a fluid Hamiltonian with a mass and an entropy density (compressible-euler)");
    if (!vars.contains("m")) throw ConfigError(path_, "needs the momentum m of the lie-poisson bracket");
    H_ = &H;
    vars_ = &vars;
    im_ = vars.index("m");
    irho_ = vars.index(fluid_->mass_variable());
    is_ = vars.index(fluid_->entropy_variable());
    ops_ = std::make_unique<Ops>();
    auto& o = *ops_;
    o.C = vars.space(fluid_->mass_variable());
    o.M = vars.dual_space("m");
    const auto n = static_cast<std::size_t>(ctx_->dim());
    if (vars.space("m")->local_size() != o.C->local_size() * n)
        throw ConfigError(path_, "m and the densities do not share their cells (use twisted-on-primal)");
    const auto stencil = [&o](const char* name, std::function<declib::StencilValue(declib::Stencil&, unsigned)> f) {
        return declib::StencilOperator::create(
            {o.C}, o.C,
            [f = std::move(f)](declib::Stencil& s) {
                for (const unsigned cell : s.range_strata()) s.assign(cell, f(s, cell));
            },
            name);
    };
    for (std::size_t a = 0; a < n; ++a) {
        std::vector<Scalar> unit(n, 0);
        unit[a] = 1;
        o.pick.push_back(declib::fiber_map(o.M, o.C, unit));
        o.put.push_back(declib::fiber_map(o.C, o.M, unit));
        const Offset up = along(static_cast<int>(a), 1), down = along(static_cast<int>(a), -1);
        o.second.push_back(stencil("second difference", [up, down](declib::Stencil& s, unsigned cell) {
            return s.read(0, cell, up) - 2.0 * s.read(0, cell) + s.read(0, cell, down);
        }));
        o.squared_jumps.push_back(stencil("mean squared jump", [up, down](declib::Stencil& s, unsigned cell) {
            const auto p = s.read(0, cell, up) - s.read(0, cell), q = s.read(0, cell, down) - s.read(0, cell);
            return 0.5 * (p * p + q * q);
        }));
    }
    declib::Form volume = o.C->zeros(), sign = o.C->zeros(), sign_m = o.M->zeros();
    VecCopy(ctx_->cell_volumes().global_vec(), volume.global_vec());
    for (const auto& [V, to] : {std::pair{o.C, &sign}, std::pair{vars.space("m"), &sign_m}}) {
        Vec s = declib::TopologicalPairing::signs(*V);
        VecCopy(s, to->global_vec());
        VecDestroy(&s);
    }
    o.volume = declib::Expr::constant(std::move(volume), "cell volumes");
    o.sign = declib::Expr::constant(std::move(sign), "pairing signs");
    o.sign_m = declib::Expr::constant(std::move(sign_m), "pairing signs of m");
}

declib::Expr FourthOrderRegularization::on_cells(const declib::Expr& e) const
{
    const auto& C = ops_->C;
    return e.space() == C ? e : (*declib::layout_identity(e.space(), C))(e);
}

std::vector<declib::Expr> FourthOrderRegularization::gradient_values(const GradientExprs& a) const
{
    const auto& o = *ops_;
    const auto entry = [&](std::size_t i) { return or_zero(a.at(i), vars_->dual_space((*vars_)[i].name)); };
    std::vector<declib::Expr> out{vw::multiply(on_cells(entry(irho_)), o.sign)};
    const declib::Expr m = vw::multiply(entry(im_), o.sign_m);
    for (const auto& p : o.pick) out.push_back((*p)(m));
    out.push_back(vw::multiply(on_cells(entry(is_)), o.sign));
    return out;
}

FourthOrderRegularization::Fields FourthOrderRegularization::fields(const StateExprs& x) const
{
    const auto& o = *ops_;
    Fields f;
    const auto density = [&o](const declib::Expr& e) { return vw::divide(e, o.volume); };
    f.q.push_back(density(on_cells(x.at(irho_))));
    const declib::Expr m = (*declib::layout_identity(x.at(im_).space(), o.M))(x.at(im_));
    for (const auto& p : o.pick) f.q.push_back(density((*p)(m)));
    f.q.push_back(density(on_cells(x.at(is_))));
    f.rho = f.q.front();
    for (std::size_t a = 0; a < o.pick.size(); ++a) f.u.push_back(vw::divide(f.q[1 + a], f.rho));
    f.sigma = vw::divide(f.q.back(), f.rho);

    const auto th = fluid_->thermodynamics_nodes(x, point_jacobians_);
    if (th.size() != 7) throw Error("fourth-order-regularization: the energy gives no thermodynamics as graph nodes");
    const declib::Expr &rho = th[0], &T = th[1], &c2 = th[2], &heat = th[3], &pT = th[6];
    // d2H (dq, dq) = compression drho^2 + 2 mixed drho dsigma + thermal dsigma^2 + rho |du|^2 per volume, from
    // dT/dsigma = rho T / C at fixed rho, dT/drho = T p_T / (rho C) at fixed sigma, C = rho c_v.
    f.compression = vw::divide(c2, rho);
    f.mixed = detail::formula("mixed coefficient", {T, pT, heat}, o.C, [](const Values& v) { return v[0] * v[1] / v[2]; });
    f.thermal = detail::formula("thermal coefficient", {rho, T, heat}, o.C, [](const Values& v) { return v[0] * v[0] * v[1] / v[2]; });
    // Round-off of an energy density, for uniform states.
    f.floor = 1e-24 * vw::multiply(rho, T);

    declib::Expr speed2 = c2;
    for (const auto& u : f.u)
        for (const auto& J : o.squared_jumps) speed2 = speed2 + value_of(J, u);
    f.speed = vw::sqrt(speed2);
    return f;
}

std::vector<declib::Expr> FourthOrderRegularization::expression(const StateExprs& x, const GradientExprs& dH,
                                                                const GradientExprs& dS, const StateExprs&) const
{
    const auto& o = *ops_;
    const std::size_t n = o.pick.size(), k = n + 2;
    const Fields f = fields(x);
    const auto g = gradient_values(dH), a = gradient_values(dS);
    const declib::Expr &T = g.back(), &as = a.back();

    std::vector<declib::Expr> rate(k); // of the densities
    for (std::size_t axis = 0; axis < n; ++axis) {
        const auto difference = [&](const std::vector<declib::Expr>& v) {
            std::vector<declib::Expr> out;
            for (const auto& e : v) out.push_back(value_of(o.second[axis], e));
            return out;
        };
        const auto Lq = difference(f.q), Lg = difference(g), La = difference(a);
        // The changes of u and sigma that belong to the change Lq of the densities.
        const auto change = [&](const declib::Expr& value, const declib::Expr& dq) {
            return detail::formula("change of a specific value", {f.rho, value, Lq[0], dq}, o.C,
                                   [](const Values& v) { return (v[3] - v[1] * v[2]) / v[0]; });
        };
        std::vector<declib::Expr> du;
        for (std::size_t i = 0; i < n; ++i) du.push_back(change(f.u[i], Lq[1 + i]));
        const declib::Expr internal = detail::formula(
            "second derivative of the internal energy", {f.compression, f.mixed, f.thermal, Lq[0], change(f.sigma, Lq.back())}, o.C,
            [](const Values& v) { return v[0] * v[3] * v[3] + 2.0 * v[1] * v[3] * v[4] + v[2] * v[4] * v[4]; });
        const declib::Expr b = internal + vw::multiply(f.rho, dot(du, du)) + f.floor;
        const declib::Expr work = dot(Lq, Lg); // Lx . L dH
        const declib::Expr psi = detail::formula("switch", {work, b, f.floor}, o.C, [](const Values& v) {
            const auto zero = v[0].stencil()->constant(0), one = v[0].stencil()->constant(1);
            const auto z = (v[0] + v[2]) / v[1];
            const auto t = sm::min(sm::max(10.0 * z, zero), one);
            return sm::select(z - 0.1, 1.0 / sm::max(z, 0.1 * one), 10.0 * t * (3.0 - 2.0 * t));
        });
        const Real scale = strength_ / ctx_->spacing(static_cast<int>(axis));
        // w (Lx . Phi(a)) = nu psi / (T b) (a_s Lx . L dH - T Lx . L a).
        const declib::Expr p = detail::formula(
            "projected force", {f.speed, psi, b, T, as, work, dot(Lq, La)}, o.C, [scale](const Values& v) {
                return scale * v[0] * v[1] / (v[3] * v[2]) * (v[4] * v[5] - v[3] * v[6]);
            });
        const declib::Expr Tp = vw::multiply(T, p);
        for (std::size_t i = 0; i < k; ++i) {
            // (L is its own transpose on a periodic axis.)
            const declib::Expr r = -1.0 * value_of(o.second[axis], vw::multiply(Tp, Lq[i]));
            rate[i] = rate[i] ? rate[i] + r : r;
        }
        rate.back() = rate.back() + vw::multiply(p, work);
    }

    std::vector<declib::Expr> out(vars_->size());
    const auto into = [&](std::size_t i, const declib::Expr& e) {
        const auto& V = vars_->space((*vars_)[i].name);
        out[i] = e.space() == V ? e : (*declib::layout_identity(e.space(), V))(e);
    };
    for (auto& r : rate) r = vw::multiply(o.volume, r);
    declib::Expr m;
    for (std::size_t i = 0; i < n; ++i) {
        const declib::Expr c = (*o.put[i])(rate[1 + i]);
        m = m ? m + c : c;
    }
    into(irho_, rate.front());
    into(im_, m);
    into(is_, rate.back());
    return out;
}

void FourthOrderRegularization::statistics(const State& x, StatsRow& row) const
{
    if (S_) {
        const Real production = stats_(x, "entropy production", [this](const StateExprs& v) {
            const auto energy = declib::ComposedFunctional::create(*H_->expression(v), v, "energy");
            const auto entropy = declib::ComposedFunctional::create(*S_->expression(v), v, "entropy");
            GradientExprs dH, dS;
            for (std::size_t j = 0; j < v.size(); ++j) {
                dH.push_back(energy->gradient_expression(static_cast<int>(j)));
                dS.push_back(entropy->gradient_expression(static_cast<int>(j)));
            }
            // The entropy depends on densities only.
            const auto rate = expression(v, dH, dS, StateExprs(v.size()));
            declib::ScalarExpr sum;
            for (const std::size_t j : {irho_, is_})
                if (dS[j]) sum = sum + declib::sum_of(vw::multiply(vw::multiply(on_cells(dS[j]), ops_->sign), on_cells(rate[j])));
            return sum;
        });
        row.add("entropy_production_fourth-order-regularization", production, S_->unit() / Unit::time());
    }
    const Real speed = stats_(x, "speed", [this](const StateExprs& v) { return declib::max_of(fields(v).speed); });
    Real h = ctx_->spacing(0);
    for (int a = 1; a < ctx_->dim(); ++a) h = std::min(h, ctx_->spacing(a));
    row.add("max_fourth_order_rate", strength_ * speed / h, Unit::one() / Unit::time());
}

} // namespace gemina
