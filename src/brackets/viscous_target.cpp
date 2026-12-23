#include "viscous_regularization_impl.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <utility>

#include <petscvec.h>

#include "bracket_geometry.hpp"
#include "gemina/brackets/lie_poisson.hpp"
#include "gemina/system/functional.hpp"

// `target: guermond-popov` of the viscous regularization: the fluxes at factor 1, the convex limiter and the low-order
// substeps. Every loop over cells or faces is a graph (FormNodes); this file only sequences them. In the comments a
// state is U = (rho, m, E), cell integrals per cell, and a flux y per face changes the cells by d(y).

namespace gemina {

namespace vw = declib::valuewise;
namespace sm = declib::stencil_math;

using detail::accumulate;
using detail::formula;
using Values = std::vector<declib::StencilValue>;

ViscousRegularization::Ops::Ops() = default;
ViscousRegularization::Ops::~Ops() = default;

struct ViscousRegularization::Target {
    FormNodes graphs;
    std::shared_ptr<GraphEpoch> epoch = std::make_shared<GraphEpoch>(); // moves with the sweep
    std::unique_ptr<State> x, poisson, scratch;                         // the point of prepare_target()
    std::unique_ptr<Gradient> dH;
    std::deque<std::vector<declib::Form>> coefficients; // the frozen coefficients of each graph
    std::vector<declib::Form> flux;     // the Lie-Poisson bracket's fluxes F* of (rho, m, E)
    std::unique_ptr<declib::MultiForm> star; // F* and the factor of expanding faces

    // The convex limiter inside a time step (step_sweep()).
    int sweep = -1; // < 0: no step
    Real dt = 0;
    bool started = false; // the following hold the start of a step
    struct Start {
        declib::MultiForm U, low, rem; // per component and cell: the state, the low-order rate, and Poisson rate + d(F*)
        declib::MultiForm flux;        // per component and face: the low-order flux
        declib::MultiForm factor;      // per face: the target factor c_H and the last theta
        declib::MultiForm bounds;      // per cell: sigma_min, the slack of step_admissible(), dt
    };
    std::unique_ptr<Start> start;
    std::unique_ptr<declib::MultiForm> correction; // per component and face: the flux the limiter adds in this sweep
    std::unique_ptr<declib::Form> theta;
};

namespace {

/// Where the graph of fluxes at factor 1 (prepare_target()) puts its outputs.
struct Layout {
    int n = 1;
    enum : std::size_t { nu, factor, r, invT, rT, rho, E, C, cells };
    [[nodiscard]] std::size_t k() const { return static_cast<std::size_t>(n) + 2; }
    [[nodiscard]] std::size_t u(std::size_t a) const { return cells + a; }
    [[nodiscard]] std::size_t uT(std::size_t a) const { return cells + static_cast<std::size_t>(n) + a; }
    [[nodiscard]] std::size_t cH() const { return cells + 2 * static_cast<std::size_t>(n); }
    [[nodiscard]] std::size_t base() const { return cH() + 1; }
    [[nodiscard]] std::size_t Y(std::size_t i) const { return base() + 1 + i; }
    [[nodiscard]] std::size_t L(std::size_t e) const { return Y(k()) + e; }
};

/// The face's secant mobility for the target: from the means of the cells' K^-1 (k (k + 1) / 2), the jumps z of the
/// entropy variables (k) and d of the conservative variables (k), the difference dF of the central and the Lie-Poisson
/// flux (k) and the weight w = |f| W; the k^2 entries of w L and the flux -w L z of the bracket on dS (k).
///
/// The target adds dF to the diffusive flux w [U]. The secant mobility reproduces the sum where it produces entropy
/// (z . d > 0) and is the mean mobility elsewhere.
struct TargetFaceKernel {
    int n = 1;

    void operator()(const Real* in, Real* out) const
    {
        const int k = n + 2, t = k * (k + 1) / 2;
        const Real *z = in + t, *jump = z + k, *dF = jump + k, w = dF[k];
        std::array<Real, 25> L{};
        std::array<Real, 5> d{};
        detail::from_triangle(k, in, L.data());
        for (int i = 0; i < k; ++i) d[i] = jump[i] + (w > 0 ? dF[i] / w : 0);
        detail::secant_update(k, L.data(), z, d.data());
        for (int i = 0; i < k; ++i) {
            Real v = 0;
            for (int j = 0; j < k; ++j) {
                v += L[i * k + j] * z[j];
                out[i * k + j] = w * L[i * k + j];
            }
            out[k * k + i] = -w * v;
        }
    }
};

/// The entropy bound of a cell inside a step, E - |m|^2 / (2 rho) >= U(rho, sigma_min rho), a concave condition on
/// the cell integrals U = (rho, m, E).
struct EntropyBound {
    const FluidHamiltonian* fluid = nullptr;
    int n = 1;

    [[nodiscard]] bool holds(const Real* U, Real volume, Real smin) const
    {
        if (!(U[0] > 0)) return false;
        Real m2 = 0;
        for (int a = 0; a < n; ++a) m2 += U[1 + a] * U[1 + a];
        const Real kinetic = 0.5 * m2 / U[0], internal = U[n + 1] - kinetic, w = 1 / volume;
        const Real bound = volume * fluid->internal_energy(U[0] * w, smin * U[0] * w);
        return internal - bound + 1e-13 * std::abs(internal) +
                   8 * std::numeric_limits<Real>::epsilon() * (std::abs(U[n + 1]) + kinetic) >= 0;
    }
};

/// 1 where the bound holds, 0 elsewhere: inputs U (k), the volume, sigma_min.
struct BoundKernel {
    EntropyBound bound;
    void operator()(const Real* in, Real* out) const
    {
        const int k = bound.n + 2;
        out[0] = bound.holds(in, in[k], in[k + 1]) ? 1 : 0;
    }
};

/// The largest factors in [0, 1] of the antidiffusive fluxes through a cell's two faces along an axis (incidence +1,
/// then -1) for which the low-order state plus 2 n dt times each flux keeps the bound: found by bisection with values
/// of the internal energy only. Inputs: the low-order state (k), the mean S (k) and the difference D (k) of the two
/// fluxes (one of them is zero at a wall), the volume, sigma_min, dt, whether the low-order state keeps the bound, half
/// the number of interior faces and the sum of their incidences.
struct StepLimiterKernel {
    EntropyBound bound;

    void operator()(const Real* in, Real* out) const
    {
        const int k = bound.n + 2;
        const Real *UL = in, *S = in + k, *D = S + k, *rest = D + k;
        const Real volume = rest[0], smin = rest[1], dt = rest[2], share = rest[4], balance = rest[5];
        const bool ok = rest[3] != 0;
        const auto side = [&](Real incidence, Real mean, Real difference) -> Real {
            std::array<Real, 5> P{}, U{};
            bool any = false;
            for (int i = 0; i < k; ++i) {
                P[i] = 2.0 * bound.n * dt * incidence * (mean * S[i] + difference * D[i]);
                any = any || P[i] != 0;
            }
            if (!any) return 1;
            if (!ok) return 0;
            Real t = 1;
            if (P[0] < 0) t = std::min(t, (UL[0] - 1e-12 * std::abs(UL[0])) / (-P[0]));
            t = std::clamp<Real>(t, 0, 1);
            const auto good = [&](Real s) {
                for (int i = 0; i < k; ++i) U[i] = UL[i] + s * P[i];
                return bound.holds(U.data(), volume, smin);
            };
            if (good(t)) return t;
            Real lo = 0, hi = t;
            for (int it = 0; it < 40; ++it) {
                const Real mid = 0.5 * (lo + hi);
                (good(mid) ? lo : hi) = mid;
            }
            return lo;
        };
        out[0] = out[1] = 1;
        if (share > 0.75) {
            out[0] = side(1, 1, 0.5);
            out[1] = side(-1, 1, -0.5);
        } else if (share > 0.25) {
            if (balance > 0) out[0] = side(1, 2, 0);
            else out[1] = side(-1, 2, 0);
        }
    }
};

/// The entropy of a cell from its state U = (rho, m, E) (k), its volume and a guess: the cell integral, and 1 where the
/// equation of state has no such state (the guess is then returned), 0 elsewhere.
struct EntropyOfStateKernel {
    const FluidHamiltonian* fluid = nullptr;
    int n = 1;

    void operator()(const Real* in, Real* out) const
    {
        const Real rho = in[0], volume = in[n + 2], guess = in[n + 3], w = 1 / volume;
        Real m2 = 0, s = std::numeric_limits<Real>::quiet_NaN();
        for (int a = 0; a < n; ++a) m2 += in[1 + a] * in[1 + a];
        if (rho > 0) s = fluid->entropy_at_energy(rho * w, (in[n + 1] - 0.5 * m2 / rho) * w, guess * w) * volume;
        out[1] = std::isfinite(s) ? 0 : 1;
        out[0] = std::isfinite(s) ? s : guess;
    }
};

template <class K>
std::vector<declib::Expr> value_nodes(const std::string& name, const std::vector<declib::Expr>& in, const declib::SpacePtr& V,
                                      std::size_t outputs, K k)
{
    return point_nodes(name, in,
                       PointLayout{std::vector<int>(in.size(), 1), std::vector<declib::SpacePtr>(outputs, V),
                                   std::vector<int>(outputs, 1)},
                       std::make_shared<const ValueKernelOf<K>>(std::move(k)));
}

declib::StencilValue number(const Values& v, Real c) { return v[0].stencil()->constant(c); }

/// 1 on the faces outside the domain, @p theta elsewhere.
declib::Expr inside_or_one(const declib::Expr& inside, const declib::Expr& theta)
{
    return vw::plus(vw::multiply(inside, vw::plus(theta, -1)), 1);
}

Real sum(const declib::Form& f)
{
    PetscScalar s = 0;
    VecSum(f.global_vec(), &s);
    return PetscRealPart(s);
}

Real smallest(const declib::Form& f)
{
    PetscReal m = 0;
    VecMin(f.global_vec(), nullptr, &m);
    return m;
}

declib::MultiForm forms(const declib::SpacePtr& V, std::size_t count)
{
    return declib::MultiForm(declib::MultiFormSpace::create(std::vector<declib::SpacePtr>(count, V)));
}

} // namespace

void ViscousRegularization::bind_target()
{
    auto& o = *ops_;
    const std::size_t k = static_cast<std::size_t>(o.n) + 2;
    o.target = std::make_unique<Target>();
    auto& t = *o.target;
    t.x = std::make_unique<State>(vars_->make_state());
    t.poisson = std::make_unique<State>(vars_->make_state());
    t.scratch = std::make_unique<State>(vars_->make_state());
    t.dH = std::make_unique<Gradient>(vars_->make_gradient());
    t.star = std::make_unique<declib::MultiForm>(forms(o.F, k + 1));
    t.correction = std::make_unique<declib::MultiForm>(forms(o.F, k));
    t.start = std::make_unique<Target::Start>(Target::Start{forms(o.C, k), forms(o.C, k), forms(o.C, k), forms(o.F, k),
                                                            forms(o.F, 2), forms(o.C, 3)});
    t.theta = std::make_unique<declib::Form>(o.F->zeros());
}

std::vector<declib::Expr> ViscousRegularization::central_fluxes(const std::vector<declib::Expr>& u, const declib::Expr& density,
                                                                const declib::Expr& energy, const declib::Expr& pressure) const
{
    // The means of the two cells' Euler fluxes: G(q u) of the cell densities q = rho, m_a, E + p, and the pressure flux.
    const auto& o = *ops_;
    const auto flux = [&](const declib::Expr& q, std::size_t pressure_axis) {
        declib::Expr w;
        for (std::size_t a = 0; a < u.size(); ++a) {
            const declib::Expr v = vw::multiply(q, u[a]);
            accumulate(w, (*o.put[a])(a == pressure_axis ? v + pressure : v));
        }
        return (*o.G)(vw::multiply(w, o.sign_m));
    };
    const std::size_t none = u.size();
    std::vector<declib::Expr> out{flux(density, none)};
    for (std::size_t a = 0; a < u.size(); ++a) out.push_back(flux(vw::multiply(density, u[a]), a));
    out.push_back(flux(energy + pressure, none));
    return out;
}

declib::Expr ViscousRegularization::low_order_budget(const declib::Expr& base) const
{
    // The largest forward-Euler step tau of the low-order scheme in a cell, tau sum_f 2 |f| W_f = |cell|.
    const auto& o = *ops_;
    return formula("low-order budget", {(*o.meanT)(base), o.volume}, o.C, [](const Values& v) {
        return sm::select(-v[0], number(v, 1e300), v[1] / (4.0 * v[0]));
    });
}

declib::Expr ViscousRegularization::neighbour_min(const declib::Expr& v) const
{
    // The smallest of the values over a cell and its face neighbours. Along every axis: the face means m of v on the
    // cell's interior faces give the neighbours' values 2 m - v. With two faces, S = (m_- + m_+) / 2 and
    // d(m) = +-(m_+ - m_-).
    const auto& o = *ops_;
    declib::Expr out;
    for (std::size_t b = 0; b < o.axis.size(); ++b) {
        const declib::Expr y = vw::multiply(vw::multiply(o.inside, o.axis[b]), (*o.mean)(v));
        const declib::Expr along =
            formula("smallest neighbour", {(*o.meanT)(y), (*o.d)(y), o.share[b], v}, o.C, [](const Values& a) {
                return sm::select(a[2] - 0.75, sm::min(a[3], 2.0 * a[0] - sm::abs(a[1]) - a[3]),
                                  sm::select(a[2] - 0.25, sm::min(a[3], 4.0 * a[0] - a[3]), a[3]));
            });
        out = out ? vw::min(out, along) : along;
    }
    return out;
}

void ViscousRegularization::target_channels(const StateExprs& x, const GradientExprs& dH, const StateExprs& poisson,
                                            const declib::Expr& gr, const declib::Expr& gm, const declib::Expr& gs,
                                            declib::Expr& drho, declib::Expr& dm, declib::Expr& ds) const
{
    // Exact in dS, with every coefficient frozen: the chain rule's cell values, the face mobilities and the flux that
    // the convex limiter adds inside a step.
    const auto& o = *ops_;
    auto& t = *o.target;
    const VariableSet& vars = *vars_;
    const std::size_t m = vars.size(), nn = static_cast<std::size_t>(o.n), k = nn + 2;
    std::vector<declib::Expr> in = x;
    for (std::size_t i = 0; i < m; ++i) in.push_back(or_zero(dH[i], vars.dual_space(vars[i].name)));
    for (std::size_t i = 0; i < m; ++i) in.push_back(or_zero(poisson[i], vars.space(vars[i].name)));
    t.coefficients.emplace_back();
    auto& held = t.coefficients.back();
    for (std::size_t i = 0; i < 3 + 2 * nn; ++i) held.push_back(o.C->zeros());
    for (std::size_t i = 0; i < k * k + (convex_limiter_ ? k : 0); ++i) held.push_back(o.F->zeros());
    std::vector<declib::Form*> out;
    for (auto& f : held) out.push_back(&f);
    const auto c = frozen_nodes(
        "viscous-regularization target", in, out,
        [this, &t, m](const std::vector<const declib::Form*>& v, const std::vector<declib::Form*>& y) {
            for (std::size_t i = 0; i < m; ++i) {
                VecCopy(v[i]->global_vec(), (*t.x)[i].global_vec());
                VecCopy(v[m + i]->global_vec(), (*t.dH)[i].global_vec());
                VecCopy(v[2 * m + i]->global_vec(), (*t.poisson)[i].global_vec());
            }
            prepare_target(*t.x, *t.dH, *t.poisson, y);
        },
        t.epoch);
    Chain chain;
    chain.r = c[0];
    chain.invT = c[1];
    chain.rT = c[2];
    for (std::size_t a = 0; a < nn; ++a) {
        chain.u.push_back(c[3 + a]);
        chain.uT.push_back(c[3 + nn + a]);
    }
    const declib::Expr* L = &c[3 + 2 * nn];
    const auto X = full_forces(chain, gr, gm, gs);
    std::vector<declib::Expr> P(k);
    for (std::size_t i = 0; i < k; ++i) {
        declib::Expr Y;
        for (std::size_t j = 0; j < k; ++j) accumulate(Y, vw::multiply(L[i * k + j], X[j]));
        if (convex_limiter_) accumulate(Y, L[k * k + i]);
        P[i] = (*o.d)(Y);
    }
    from_conservative(chain, P, drho, dm, ds);
}

void ViscousRegularization::prepare_target(const State& x, const Gradient& dH, const State& poisson,
                                           const std::vector<declib::Form*>& out) const
{
    // At factor 1 the flux of the bracket on dS is F_c - F* - W [U], with F_c the mean of the two cells' Euler fluxes,
    // F* the Lie-Poisson bracket's flux and W = c_max max(|u| + c) over the two cells, so that the Poisson and the
    // metric part together are the local Lax-Friedrichs scheme. The factor of a face is c = 1 - theta (1 - c_H), with
    // c_H the ratio of the coefficient block's face viscosity to h W.
    const auto& o = *ops_;
    auto& t = *o.target;
    const Layout at{o.n};
    const std::size_t nn = static_cast<std::size_t>(o.n), k = at.k();
    lp_->conservative_fluxes(x, dH, t.flux);
    if (t.flux[0].space().local_size() != o.F->local_size()) throw Error("viscous-regularization: the flux spaces do not match");
    for (std::size_t i = 0; i < k; ++i) VecCopy(t.flux[i].global_vec(), (*t.star)[i].global_vec());
    // Expanding faces of the Lie-Poisson bracket carry their upwinding in the transport: the target leaves
    // them without dissipation (c_H chi), which only the convex limiter restores.
    if (const auto* chi = lp_->compression_indicator()) VecCopy(chi->global_vec(), (*t.star)[k].global_vec());
    else (*t.star)[k].fill(1);

    const declib::MultiForm& A = t.graphs({&x, &dH, &poisson, t.star.get()}, "guermond-popov fluxes", [&](const auto& v) {
        const Fields q = fields(v[0], v[1]);
        const Viscosity nu = viscosity_expression(q, v[0], v[2]);
        const declib::Expr W = o.face_max(c_max_ * nu.wave_speed);
        const declib::Expr cH = formula("target factor", {W, nu.face, o.mean_width, v[3][k]}, o.F, [](const Values& a) {
            const auto one = number(a, 1), ratio = a[1] / (a[2] * a[0]);
            return a[3] * sm::select(-a[0], one, sm::min(sm::max(ratio, number(a, 0)), one));
        });
        const declib::Expr base = vw::multiply(vw::multiply(o.weight, o.distance), W);
        Chain chain;
        const auto cell = cell_values(q, chain);
        std::vector<declib::Expr> in = full_inputs(q, chain, cell);
        const auto central = central_fluxes(q.u, q.th[0], q.th[5], q.th[4]);
        for (std::size_t i = 0; i < k; ++i) in.push_back(vw::multiply(o.inside, central[i] - v[3][i]));
        in.push_back(base);
        const auto face = value_nodes("guermond-popov face mobility", in, o.F, k * k + k, TargetFaceKernel{o.n});
        std::vector<declib::Expr> y{nu.nu, nu.factor ? nu.factor : declib::Expr::constant(vw::constant(o.F, 1), "1"),
                                    q.r, chain.invT, chain.rT, q.th[0], q.th[5], q.th[3]};
        y.insert(y.end(), chain.u.begin(), chain.u.end());
        y.insert(y.end(), chain.uT.begin(), chain.uT.end());
        y.push_back(cH);
        y.push_back(base);
        y.insert(y.end(), face.begin() + static_cast<std::ptrdiff_t>(k * k), face.end());
        y.insert(y.end(), face.begin(), face.begin() + static_cast<std::ptrdiff_t>(k * k));
        return y;
    });
    VecCopy(A[Layout::nu].global_vec(), o.nu->global_vec());
    VecCopy(A[Layout::factor].global_vec(), o.factor->global_vec());

    low_order_violations_ = 0;
    t.theta->fill(1);
    t.correction->fill(0);
    declib::Form c = A[at.cH()].copy();
    if (t.sweep >= 0) {
        // Inside a step the bracket keeps the target's factor c_H; the limiter's part is the flux of Target::correction.
        step_limit(x, dH, poisson, A);
        VecCopy(t.start->factor[0].global_vec(), c.global_vec());
    } else if (convex_limiter_) {
        convex_limit(x, poisson, A);
        VecPointwiseMult(c.global_vec(), c.global_vec(), t.theta->global_vec()); // 1 - theta (1 - c_H)
        c.axpy(-1, *t.theta);
        VecShift(c.global_vec(), 1);
    } // Without the limiter theta = 1: c = c_H.
    mean_theta_ = interior_mean(*t.theta);
    min_theta_ = smallest(*t.theta);

    std::size_t j = 0;
    for (const std::size_t i : {std::size_t(Layout::r), std::size_t(Layout::invT), std::size_t(Layout::rT)})
        VecCopy(A[i].global_vec(), out[j++]->global_vec());
    for (std::size_t a = 0; a < nn; ++a) VecCopy(A[at.u(a)].global_vec(), out[j++]->global_vec());
    for (std::size_t a = 0; a < nn; ++a) VecCopy(A[at.uT(a)].global_vec(), out[j++]->global_vec());
    for (std::size_t e = 0; e < k * k; ++e) VecPointwiseMult(out[j++]->global_vec(), A[at.L(e)].global_vec(), c.global_vec());
    if (convex_limiter_)
        for (std::size_t i = 0; i < k; ++i) VecCopy((*t.correction)[i].global_vec(), out[j++]->global_vec());
}

void ViscousRegularization::convex_limit(const State& x, const State& poisson, const declib::MultiForm& A) const
{
    // The limited tendency of a cell is R = R_L - sum_f inc_f theta_f a_f, with R_L the tendency at factor 1
    // (Poisson part included), a_f = (1 - c_H) Y1_f the part of the face flux the high-order target removes and
    // inc_f = +-1 the incidence of the cell with the face. With tau the largest forward-Euler step of the
    // low-order scheme in the cell, tau sum_f 2 |f| W_f = |cell|, the update x + tau R is the mean over the
    // cell's 2 n faces of x_L - 2 n tau inc_f theta_f a_f, x_L = x + tau R_L. theta_f is the largest value in
    // [0, 1] for which every such term, for both cells of the face, keeps the two linear constraints
    // rho >= 0 and s - sigma_min rho >= 0 (sigma_min the smallest specific entropy of the cell and its face
    // neighbours). The entropy increment of a flux a is (a_E - r a_rho - u . a_m) / T with the cell's r, u, T.
    // For any step dt <= tau, x + dt R is a convex combination of x and x + tau R, so the factor needs no dt.
    // The entropy constraint is given a slack of 1e-13 of the heat capacity, so that round-off does not limit
    // faces between cells of equal specific entropy.
    const auto& o = *ops_;
    auto& t = *o.target;
    const Layout at{o.n};
    const std::size_t nn = static_cast<std::size_t>(o.n), k = at.k();
    const declib::MultiForm& R = t.graphs({&x, &poisson, &A}, "convex limiter", [&](const auto& v) {
        const auto& a = v[2];
        const declib::Expr rho = on_cells(v[0][irho_]), s = on_cells(v[0][is_]);
        const declib::Expr &r = a[Layout::r], &invT = a[Layout::invT];
        const declib::Expr tau = formula("forward-Euler budget", {(*o.meanT)(a[at.base()]), o.volume}, o.C, [](const Values& b) {
            return sm::select(-b[0], number(b, 0), b[1] / (4.0 * b[0]));
        });
        // The state x_L and its distance from the entropy constraint.
        const declib::Expr pr = (*o.d)(a[at.Y(0)]);
        declib::Expr pe = (*o.d)(a[at.Y(k - 1)]) - vw::multiply(r, pr);
        for (std::size_t b = 0; b < nn; ++b) pe = pe - vw::multiply(a[at.u(b)], (*o.d)(a[at.Y(1 + b)]));
        const declib::Expr r1 = rho + vw::multiply(tau, on_cells(v[1][irho_]) + pr);
        const declib::Expr s1 = s + vw::multiply(tau, on_cells(v[1][is_]) + vw::multiply(pe, invT));
        const declib::Expr smin = neighbour_min(vw::divide(s, rho));
        // Round-off of s - sigma_min rho is measured against the heat capacity, an entropy density that does
        // not vanish where s does.
        const declib::Expr tol = 1e-13 * vw::multiply(a[Layout::C], o.volume);
        const declib::Expr bad = formula("low-order violations", {r1, s1, smin, tol}, o.C, [](const Values& b) {
            const auto bound = b[2] * b[0];
            const auto q = b[1] - bound + 1e-12 * (sm::abs(b[1]) + sm::abs(bound)) + 10.0 * b[3];
            return sm::select(-b[0], number(b, 1), sm::select(q, number(b, 0), number(b, 1)));
        });
        const declib::Expr q1 = vw::max(s1 - vw::multiply(smin, r1), 0.0) + tol;
        // The values of the two cells of every face: mean + 1/2 jump (incidence +1) and mean - 1/2 jump (-1).
        std::vector<declib::Expr> in{a[at.cH()]};
        for (std::size_t i = 0; i < k; ++i) in.push_back(a[at.Y(i)]);
        std::vector<declib::Expr> cells{tau, r1, q1, smin, r, invT};
        for (std::size_t b = 0; b < nn; ++b) cells.push_back(a[at.u(b)]);
        for (const auto& c : cells) {
            in.push_back((*o.mean)(c));
            in.push_back(o.inner_jump(c));
        }
        const declib::Expr theta = formula("convex limiter", in, o.F, [nn, k](const Values& b) {
            const auto zero = number(b, 0), one = number(b, 1);
            Values y;
            for (std::size_t i = 0; i < k; ++i) y.push_back((1.0 - b[0]) * b[1 + i]);
            auto limit = one;
            for (const Real sign : {1.0, -1.0}) {
                const auto cell = [&](std::size_t c) { return b[1 + k + 2 * c] + (0.5 * sign) * b[2 + k + 2 * c]; };
                const auto r1 = cell(1), smin = cell(3), step = (sign * 2.0 * static_cast<Real>(nn)) * cell(0);
                auto e = y[k - 1] - cell(4) * y[0];
                for (std::size_t c = 0; c < nn; ++c) e -= cell(6 + c) * y[1 + c];
                // The decrease of rho and of s - sigma_min rho by the flux y, and what they may lose.
                const auto lose = [&](const declib::StencilValue& drop, const declib::StencilValue& room) {
                    return sm::select(-drop, one, sm::max(zero, room) / drop);
                };
                limit = sm::min(limit, lose(step * y[0], r1 - 1e-12 * sm::abs(r1)));
                limit = sm::min(limit, lose(step * (e * cell(5) - smin * y[0]), cell(2)));
            }
            return sm::min(sm::max(limit, zero), one);
        });
        return std::vector<declib::Expr>{inside_or_one(o.inside, theta), bad};
    });
    VecCopy(R[0].global_vec(), t.theta->global_vec());
    low_order_violations_ = sum(R[1]);
}

bool ViscousRegularization::step_sweep(int sweep, Real dt) const
{
    if (!gp_target_) return false;
    auto& t = *ops_->target;
    t.sweep = sweep;
    t.dt = dt;
    t.epoch->next();
    return true;
}

bool ViscousRegularization::step_admissible(const State& x) const
{
    if (!gp_target_ || !convex_limiter_) return true;
    const auto& t = *ops_->target;
    if (t.sweep < 0 || !t.started) return true;
    // The state only has to be one the sweep can be evaluated at, so the entropy bound is relaxed by the
    // entropy of a factor 2 in temperature at the heat capacity of the start of the step: a cell on the
    // bound moves across it by the size of the iteration's residual.
    const declib::MultiForm& bad = t.graphs({&x, &t.start->bounds}, "admissible state", [&](const auto& v) {
        return std::vector<declib::Expr>{
            formula("admissible state", {on_cells(v[0][irho_]), on_cells(v[0][is_]), v[1][0], v[1][1]}, ops_->C, [](const Values& a) {
                const auto one = number(a, 1);
                return sm::select(-a[0], one, sm::select(a[1] - (a[2] - a[3]) * a[0], number(a, 0), one));
            })};
    });
    return sum(bad[0]) == 0;
}

void ViscousRegularization::step_limit(const State& x, const Gradient& dH, const State& poisson, const declib::MultiForm& A) const
{
    // One sweep of an iteration for the step x0 -> x0 + dt R. In the components U = (rho, m, E) of a cell (E the
    // pairing of the tendency with the frozen gradient) the sweep's update is
    //   U = U0 + dt (rem + d(-F* + c_H Y1)),   rem = Poisson rate + d(F*),
    // with F* the Lie-Poisson bracket's fluxes and rem what the bracket has outside them (open boundaries, the
    // momentum defect of the frozen gradient). The low-order update is the forward-Euler step of the factor-1
    // scheme at x0, U_L = U0 + dt (rem0 + d(flux0)), flux0 = -F*_0 + Y1_0, plus dt (rem - rem0). The face flux
    // becomes flux0 + theta A, A = (-F* + c_H Y1) - flux0, with theta the largest value in [0, 1] for which
    // U_L + 2 n dt inc theta A keeps rho > 0 and s >= sigma_min rho in both cells of the face: the update is
    // the mean of these states over the cell's faces (StepLimiterKernel).
    // c_H and sigma_min are those of x0, and from the fourth sweep on theta does not increase, so that the
    // iteration settles.
    const auto& o = *ops_;
    auto& t = *o.target;
    auto& start = *t.start;
    const Layout at{o.n};
    const std::size_t nn = static_cast<std::size_t>(o.n), k = at.k();

    // rem: the Poisson tendency (with the open-boundary term) as rates of (rho, m, E), plus d(F*).
    VecCopy(poisson.global_vec(), t.scratch->global_vec());
    lp_->open_boundary(x, dH, *t.scratch);
    const declib::MultiForm& rem = t.graphs({t.scratch.get(), &A, t.star.get()}, "rest of the Poisson tendency", [&](const auto& v) {
        const auto& a = v[1];
        const declib::Expr drho = on_cells(v[0][irho_]);
        const declib::Expr m = (*declib::layout_identity(v[0][im_].space(), o.M))(v[0][im_]);
        std::vector<declib::Expr> y{drho};
        declib::Expr e = vw::multiply(a[Layout::r], drho) + vw::divide(on_cells(v[0][is_]), a[Layout::invT]);
        for (std::size_t b = 0; b < nn; ++b) {
            y.push_back((*o.pick[b])(m));
            e = e + vw::multiply(a[at.u(b)], y.back());
        }
        y.push_back(e);
        for (std::size_t i = 0; i < k; ++i) y[i] = y[i] + (*o.d)(v[2][i]);
        return y;
    });

    if (t.sweep == 0) {
        const declib::MultiForm& S = t.graphs({&x, &A, t.star.get(), &rem}, "start of a step", [&](const auto& v) {
            const auto& a = v[1];
            std::vector<declib::Expr> flux, y;
            for (std::size_t i = 0; i < k; ++i) flux.push_back(vw::multiply(o.inside, a[at.Y(i)] - v[2][i]));
            y = flux;
            for (std::size_t i = 0; i < k; ++i) y.push_back(v[3][i] + (*o.d)(flux[i]));
            const declib::Expr rho = on_cells(v[0][irho_]);
            const declib::Expr m = (*declib::layout_identity(v[0][im_].space(), o.M))(v[0][im_]);
            y.push_back(rho);
            for (std::size_t b = 0; b < nn; ++b) y.push_back((*o.pick[b])(m));
            y.push_back(vw::multiply(a[Layout::E], o.volume));
            y.push_back(neighbour_min(vw::divide(on_cells(v[0][is_]), rho)));
            y.push_back(std::log(2.0) * vw::divide(a[Layout::C], a[Layout::rho]));
            y.push_back(low_order_budget(a[at.base()]));
            return y;
        });
        for (std::size_t i = 0; i < k; ++i) {
            VecCopy(S[i].global_vec(), start.flux[i].global_vec());
            VecCopy(S[k + i].global_vec(), start.low[i].global_vec());
            VecCopy(S[2 * k + i].global_vec(), start.U[i].global_vec());
        }
        VecCopy(rem.global_vec(), start.rem.global_vec());
        VecCopy(S[3 * k].global_vec(), start.bounds[0].global_vec());
        VecCopy(S[3 * k + 1].global_vec(), start.bounds[1].global_vec());
        start.bounds[2].fill(t.dt);
        VecCopy(A[at.cH()].global_vec(), start.factor[0].global_vec());
        start.factor[1].fill(1);
        t.started = true;
        substeps_ = 1;
        if (low_order_substeps_ > 1) subcycle_low_order(x, smallest(S[3 * k + 2]));
    }
    if (!t.started) throw Error("viscous-regularization: a sweep of a step was announced without its first sweep");
    if (!convex_limiter_) return;

    const declib::MultiForm& R = t.graphs(
        {&A, t.star.get(), &rem, &start.U, &start.low, &start.rem, &start.flux, &start.factor, &start.bounds}, "sweep of a step",
        [&](const auto& v) {
            const declib::Expr &cH = v[7][0], &smin = v[8][0], &dt = v[8][2];
            const EntropyBound bound{fluid_, o.n};
            // The antidiffusive flux and the low-order state of the sweep.
            std::vector<declib::Expr> flux, low;
            for (std::size_t i = 0; i < k; ++i) {
                flux.push_back(vw::multiply(o.inside, vw::multiply(cH, v[0][at.Y(i)]) - v[1][i]) - v[6][i]);
                low.push_back(v[3][i] + vw::multiply(dt, v[4][i] + v[2][i] - v[5][i]));
            }
            std::vector<declib::Expr> in = low;
            in.insert(in.end(), {o.volume, smin});
            const declib::Expr ok = value_nodes("entropy bound", in, o.C, 1, BoundKernel{bound})[0];
            // Along every axis a cell has a face with incidence +1 and one with -1 (one of them at a wall): their
            // fluxes are S + D / 2 and S - D / 2 from the mean S and the difference D = d(y) of the face values.
            declib::Expr theta;
            for (std::size_t b = 0; b < nn; ++b) {
                std::vector<declib::Expr> cell = low, y;
                for (const auto& f : flux) y.push_back(vw::multiply(o.axis[b], f));
                for (const auto& f : y) cell.push_back((*o.meanT)(f));
                for (const auto& f : y) cell.push_back((*o.d)(f));
                cell.insert(cell.end(), {o.volume, smin, dt, ok, o.share[b], o.balance[b]});
                const auto factor = value_nodes("step limiter", cell, o.C, 2, StepLimiterKernel{bound});
                // theta of a face: the smaller of the values of its two cells (the jump is the value at incidence +1
                // minus the one at -1).
                const declib::Expr low_side = (*o.mean)(factor[0]) + 0.5 * o.inner_jump(factor[0]);
                const declib::Expr high_side = (*o.mean)(factor[1]) - 0.5 * o.inner_jump(factor[1]);
                accumulate(theta, vw::multiply(o.axis[b], vw::min(vw::max(vw::min(low_side, high_side), 0.0), 1.0)));
            }
            std::vector<declib::Expr> out{inside_or_one(o.inside, theta), vw::plus(-1.0 * ok, 1)};
            out.insert(out.end(), flux.begin(), flux.end());
            return out;
        });
    VecCopy(R[0].global_vec(), t.theta->global_vec());
    low_order_violations_ = sum(R[1]);
    if (t.sweep >= 3) VecPointwiseMin(t.theta->global_vec(), t.theta->global_vec(), start.factor[1].global_vec());
    VecCopy(t.theta->global_vec(), start.factor[1].global_vec());
    declib::Form removed = t.theta->copy(); // -(1 - theta)
    VecShift(removed.global_vec(), -1);
    for (std::size_t i = 0; i < k; ++i)
        VecPointwiseMult((*t.correction)[i].global_vec(), R[2 + i].global_vec(), removed.global_vec());
}

void ViscousRegularization::subcycle_low_order(const State& x, Real budget) const
{
    // The low-order update of a step longer than the local Lax-Friedrichs scheme allows: forward-Euler substeps
    // U^{j+1} = U^j + d_j (rem0 + d(flux(U^j))) with flux = -(F_c + |f| W [U]) on the faces inside the domain, F_c
    // the mean of the two cells' Euler fluxes and W = c_max max(|u| + c), each within the budget
    // d_j sum_f 2 |f| W_f <= |cell| of its own state. The time average of the fluxes replaces the flux of the
    // start state, so that the update stays one flux-form step; every substep keeps rho > 0 and the smallest
    // specific entropy of a cell and its face neighbours, so the bound of the whole update is the smallest
    // specific entropy within as many neighbours as there were substeps.
    const auto& o = *ops_;
    auto& t = *o.target;
    auto& start = *t.start;
    const std::size_t nn = static_cast<std::size_t>(o.n), k = nn + 2;
    const Real slack = 1 + 1e-12;
    Real tau = budget;
    if (!(t.dt > slack * tau)) return;

    declib::MultiForm U = start.U.copy(), average = start.flux.copy(), s = forms(o.C, 1);
    average.fill(0);
    VecCopy(x[is_].global_vec(), s[0].global_vec());
    // The state before the last substep, to take it again with half its length if it leaves the states of the
    // equation of state (max(|u| + c) is not a bound of the wave speeds of every Riemann problem).
    declib::MultiForm U_before = U.copy(), average_before = average.copy();
    Real left = t.dt, left_before = left, safety = 1;
    int count = 0, last_m = 0;
    const declib::MultiForm* flux = nullptr;
    for (;;) {
        // The entropy of the substep's state; the first substep starts from the state of the step, with the same flux
        // formula as the later ones.
        Real bad = 0;
        if (count > 0) {
            const declib::MultiForm& e = t.graphs({&U, &s}, "entropy of a substep", [&](const auto& v) {
                std::vector<declib::Expr> in = v[0];
                in.insert(in.end(), {o.volume, v[1][0]});
                return value_nodes("entropy of a state", in, o.C, 2, EntropyOfStateKernel{fluid_, o.n});
            });
            VecCopy(e[0].global_vec(), s[0].global_vec());
            bad = sum(e[1]);
        }
        if (bad > 0) {
            // The last substep left the states of the equation of state: take it again with half its length. If
            // that is not possible the update stays the single step of the start state, whose cells outside
            // the bounds the limiter counts.
            safety *= 0.5;
            if (safety < 1.0 / 64 || low_order_substeps_ - (count - 1) <= last_m) return;
            VecCopy(U_before.global_vec(), U.global_vec());
            VecCopy(average_before.global_vec(), average.global_vec());
            left = left_before;
            --count;
        } else {
            // The local Lax-Friedrichs flux, its divergence and the budget of the state.
            flux = &t.graphs({&U, &s}, "fluxes of a substep", [&](const auto& v) {
                const VariableSet& vars = *vars_;
                StateExprs state;
                for (std::size_t i = 0; i < vars.size(); ++i) state.push_back(zero_expr(vars.space(vars[i].name)));
                const auto as = [&](std::size_t i, const declib::Expr& e) {
                    const auto& V = vars.space(vars[i].name);
                    state[i] = e.space() == V ? e : (*declib::layout_identity(e.space(), V))(e);
                };
                declib::Expr m, w;
                for (std::size_t b = 0; b < nn; ++b) {
                    accumulate(m, (*o.put[b])(v[0][1 + b]));
                    accumulate(w, (*o.put[b])(vw::divide(v[0][1 + b], v[0][0])));
                }
                as(irho_, v[0][0]);
                as(is_, v[1][0]);
                as(im_, m);
                const declib::Expr uM = vw::multiply(w, o.sign_m);
                const auto th = fluid_->thermodynamics_nodes(state, point_jacobians_);
                std::vector<declib::Expr> u;
                for (const auto& p : o.pick) u.push_back((*p)(uM));
                const declib::Expr speed = point_nodes("viscous-regularization wave speed", {uM, th[2], th[1]},
                                                       PointLayout{{o.n, 1, 1}, {o.C}, {1}, point_jacobians_},
                                                       detail::WaveSpeedKernel{o.n, "viscous-regularization"})[0];
                const declib::Expr base = vw::multiply(vw::multiply(o.weight, o.distance), o.face_max(c_max_ * speed));
                const auto central = central_fluxes(u, th[0], th[5], th[4]);
                std::vector<declib::Expr> density{th[0]}, y;
                for (const auto& c : u) density.push_back(vw::multiply(th[0], c));
                density.push_back(th[5]);
                for (std::size_t i = 0; i < k; ++i)
                    y.push_back(-1.0 * (vw::multiply(o.inside, central[i]) + vw::multiply(base, (*o.jump)(density[i]))));
                for (std::size_t i = 0; i < k; ++i) y.push_back((*o.d)(y[i]));
                y.push_back(low_order_budget(base));
                return y;
            });
            tau = smallest((*flux)[2 * k]);
        }

        // As many equal substeps as the rest of the step needs with the present budget, up to the limit.
        const Real need = std::ceil(left / (slack * safety * tau));
        const int m = static_cast<int>(std::min<Real>(std::max<Real>(need, 1), low_order_substeps_ - count));
        const Real dj = left / m;
        VecCopy(U.global_vec(), U_before.global_vec());
        VecCopy(average.global_vec(), average_before.global_vec());
        left_before = left;
        last_m = m;
        U.axpy(dj, start.rem);
        for (std::size_t i = 0; i < k; ++i) {
            U[i].axpy(dj, (*flux)[k + i]);
            average[i].axpy(dj, (*flux)[i]);
        }
        left -= dj;
        ++count;
        if (m == 1) break;
    }
    VecCopy(average.global_vec(), start.flux.global_vec());
    start.flux.scale(1 / t.dt);
    declib::Form change = o.C->zeros();
    for (std::size_t i = 0; i < k; ++i) {
        o.d->apply(start.flux[i], change);
        VecCopy(start.rem[i].global_vec(), start.low[i].global_vec());
        start.low[i].axpy(1, change);
    }
    for (int j = 1; j < count; ++j) {
        const declib::MultiForm& m = t.graphs({&start.bounds}, "smallest neighbour", [&](const auto& v) {
            return std::vector<declib::Expr>{neighbour_min(v[0][0])};
        });
        VecCopy(m[0].global_vec(), start.bounds[0].global_vec());
    }
    substeps_ = count;
}

} // namespace gemina
