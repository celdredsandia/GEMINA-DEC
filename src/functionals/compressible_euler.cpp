#include "gemina/functionals/compressible_euler.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/form_values.hpp"

namespace gemina {

CompressibleEulerHamiltonian::CompressibleEulerHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "gamma", "gas_constant", "eos"});
    eos_ = EquationOfState::of_hamiltonian(block);
    // In scaled variables the energy per mass is over the square of the velocity scale: the equation of state holds
    // the Euler number in its constants, and whatever reads p, T, mu or c from it sees those of the scaled energy.
    if (ctx_->scales())
        eos_ = eos_->scaled({.density = ctx_->size(Unit::value("rho")),
                             .energy = ctx_->size(Unit::velocity() * Unit::velocity()),
                             .entropy = ctx_->size(Unit::value("s") / Unit::value("rho"))});
}

std::vector<StateVariable> CompressibleEulerHamiltonian::variables() const
{
    const declib::FormType density{ctx_->dim(), declib::Orientation::Twisted, declib::Bundle::scalar()};
    return {{"rho", density, Role::Active, "B_rho", ""}, {"s", density, Role::Active, "T", "1"}};
}

void CompressibleEulerHamiltonian::bind(const VariableSet& vars)
{
    const int n = ctx_->dim();
    im_ = vars.index("m");
    irho_ = vars.index("rho");
    is_ = vars.index("s");
    if (vars.space("m")->local_size() != vars.space("rho")->local_size() * static_cast<std::size_t>(n))
        throw ConfigError(path_, "m and rho do not share their cells (use mesh.grid_mapping: twisted-on-primal)");
    if (ctx_->cell_volumes().space().local_size() != vars.space("rho")->local_size())
        throw ConfigError(path_, "rho is not a density on the primal cells");
    spaces_.clear();
    for (std::size_t i = 0; i < vars.size(); ++i) spaces_.push_back(vars.space(vars[i].name));
    // The graph's coefficients in the layout of rho, and the per-cell maps between m and rho.
    inv_vol_rho_ = std::make_unique<declib::Form>(vars.space("rho")->zeros());
    VecCopy(ctx_->cell_volumes().global_vec(), inv_vol_rho_->global_vec());
    VecReciprocal(inv_vol_rho_->global_vec());
    const std::vector<Scalar> unit(static_cast<std::size_t>(n), 1);
    fiber_sum_ = declib::fiber_map(vars.space("m"), vars.space("rho"), unit);
    fiber_copy_ = declib::fiber_map(vars.space("rho"), vars.space("m"), unit);
    component_.clear();
    for (int a = 0; a < n; ++a) {
        std::vector<Scalar> e(static_cast<std::size_t>(n), 0);
        e[static_cast<std::size_t>(a)] = 1;
        component_.push_back(declib::fiber_map(vars.space("m"), vars.space("rho"), e));
    }
}

std::optional<declib::ScalarExpr> CompressibleEulerHamiltonian::expression(const StateExprs& x) const
{
    namespace vw = declib::valuewise;
    const declib::Expr e = specific_energy(x);
    if (!e) return std::nullopt;
    const declib::Expr kinetic = (*fiber_sum_)(vw::divide(vw::multiply(x.at(im_), x.at(im_)), (*fiber_copy_)(x.at(irho_))));
    return 0.5 * declib::sum_of(kinetic) + declib::sum_of(vw::multiply(x.at(irho_), e));
}

Real CompressibleEulerHamiltonian::entropy_density(Real rho, Real p, std::string* bad) const
{
    Real eta;
    if (!eos_->entropy(rho, p, eta)) {
        const std::string msg = "the " + eos_->type() + " equation of state has no state with rho = " +
                                std::to_string(rho * ctx_->size(Unit::value("rho"))) + " and p = " +
                                std::to_string(p * ctx_->size(Unit::value("p")));
        if (!bad) throw ConfigError("initial-conditions", msg);
        if (bad->empty()) *bad = msg;
        return std::numeric_limits<Real>::quiet_NaN();
    }
    return rho * eta;
}

Real CompressibleEulerHamiltonian::max_wavespeed(const State& x) const
{
    return stats_(x, "max wave speed", [this](const StateExprs& v) {
        namespace vw = declib::valuewise;
        const declib::Expr u = vw::divide(v.at(im_), (*fiber_copy_)(v.at(irho_)));
        return declib::max_of((*fiber_sum_)(vw::abs(u)) + sound_speed(v));
    });
}

declib::Expr CompressibleEulerHamiltonian::sound_speed(const StateExprs& x) const
{
    namespace vw = declib::valuewise;
    const declib::Expr c2 = thermodynamics_nodes(x, PointJacobians::OnTheFly).at(2);
    return vw::sqrt(vw::max(c2, 0.0));
}

void CompressibleEulerHamiltonian::statistics(const State& x, StatsRow& row) const
{
    namespace vw = declib::valuewise;
    row.add("kinetic_energy", stats_(x, "kinetic energy", [this](const StateExprs& v) {
        return 0.5 * declib::sum_of((*fiber_sum_)(vw::divide(vw::multiply(v.at(im_), v.at(im_)), (*fiber_copy_)(v.at(irho_)))));
    }), Unit::energy());
    row.add("internal_energy", stats_(x, "internal energy", [this](const StateExprs& v) {
        return declib::sum_of(vw::multiply(v.at(irho_), specific_energy(v)));
    }), Unit::energy());
    row.add("min_rho", stats_(x, "min rho", [this](const StateExprs& v) { return declib::min_of(density(v)); }),
            Unit::value("rho"));
    row.add("min_T", stats_(x, "min T", [this](const StateExprs& v) {
        return declib::min_of(thermodynamics_nodes(v, PointJacobians::OnTheFly).at(1));
    }), Unit::temperature());
    row.add("min_p", stats_(x, "min p", [this](const StateExprs& v) {
        return declib::min_of(thermodynamics_nodes(v, PointJacobians::OnTheFly).at(4));
    }), Unit::value("p"));
    row.add("max_mach", stats_(x, "max mach", [this](const StateExprs& v) {
        const declib::Expr m = vw::sqrt((*fiber_sum_)(vw::multiply(v.at(im_), v.at(im_))));
        return declib::max_of(vw::divide(m, vw::multiply(v.at(irho_), sound_speed(v))));
    }), Unit::one());
    static const char* axes[] = {"momentum_x", "momentum_y", "momentum_z"};
    for (int a = 0; a < ctx_->dim(); ++a)
        row.add(axes[a], stats_(x, axes[a], [this, a](const StateExprs& v) {
            return declib::sum_of((*component_[static_cast<std::size_t>(a)])(v.at(im_)));
        }), Unit::value("m") * Unit::length(ctx_->dim()));
}

bool CompressibleEulerHamiltonian::admissible(const State& x) const
{
    // Positive densities, and finite entries (a NaN or infinity makes the sums non-finite).
    const Real min_rho = stats_(x, "admissible: min rho", [this](const StateExprs& v) { return declib::min_of(v.at(irho_)); });
    const Real sum = stats_(x, "admissible: sum", [this](const StateExprs& v) {
        namespace vw = declib::valuewise;
        return declib::sum_of(vw::abs(v.at(irho_))) + declib::sum_of(vw::abs(v.at(is_))) +
               declib::sum_of(vw::abs(v.at(im_)));
    });
    return min_rho > 0 && std::isfinite(sum);
}

declib::Expr CompressibleEulerHamiltonian::density(const StateExprs& x) const
{
    return declib::valuewise::multiply(x.at(irho_), inverse_volume());
}

declib::Expr CompressibleEulerHamiltonian::inverse_volume() const
{
    return declib::Expr::constant(inv_vol_rho_->copy(), "1/|c|");
}

declib::Expr CompressibleEulerHamiltonian::specific_energy(const StateExprs& x) const
{
    return eos_->specific_energy(density(x), declib::valuewise::divide(x.at(is_), x.at(irho_)));
}

Real CompressibleEulerHamiltonian::internal_energy(Real rho, Real s) const
{
    Scalar e, T, p;
    eos_->evaluate(rho, s / rho, e, T, p);
    return rho * PetscRealPart(e);
}

bool CompressibleEulerHamiltonian::solve_entropy(Real rho, Real target, Real fallback, Real& eta, Real& Tnew) const
{
    // e(rho, eta) = target for eta. With e = e_0(rho) + c_v T and T proportional to exp(eta / c_v) the step
    // d = c_v ln((target - e_0) / (e - e_0)) is exact; for a variable c_v it is Newton's method in
    // ln(e - e_0) with e_0 estimated as e - c_v T.
    if (!std::isfinite(eta)) eta = fallback;
    Scalar es, Ts, ps;
    Tnew = 0;
    for (int it = 0; it < 60; ++it) {
        eos_->evaluate(rho, eta, es, Ts, ps);
        Real c2, cv, pT;
        eos_->response(rho, eta, c2, cv, pT);
        const Real e = PetscRealPart(es), T = PetscRealPart(Ts);
        if (!(std::isfinite(e) && T > 0 && cv > 0)) {
            if (it > 0 || eta == fallback) return false;
            eta = fallback; // the first guess is outside the equation of state: start from the fallback
            continue;
        }
        // q = (target - e_0) / (e - e_0), formed with e_0 = e - c_v T so that an iterate far too hot (the entropy
        // the lagged gradient predicts for a strongly heated cell) still gives a positive ratio.
        const Real q = (target - (e - cv * T)) / (cv * T);
        // q <= 0: no state of this model has so little energy; halve the thermal energy and try again.
        const Real d = cv * (q > 0 ? std::log(q) : -std::log(2.0));
        eta += d;
        Tnew = T * (q > 0 ? q : 0.5);
        if (q > 0 && std::abs(d) <= 8 * std::numeric_limits<Real>::epsilon() * (cv + std::abs(eta))) return true;
    }
    return false;
}

Real CompressibleEulerHamiltonian::entropy_at_energy(Real rho, Real U, Real s_guess) const
{
    if (!(rho > 0)) return std::numeric_limits<Real>::quiet_NaN();
    Real eta = s_guess / rho, T = 0;
    // Without a usable guess: the entropy of the state with this density and unit pressure, if there is one.
    Real fallback = eta;
    if (!std::isfinite(fallback) && !eos_->entropy(rho, 1.0, fallback)) return std::numeric_limits<Real>::quiet_NaN();
    if (!solve_entropy(rho, U / rho, fallback, eta, T)) return std::numeric_limits<Real>::quiet_NaN();
    return rho * eta;
}

void CompressibleEulerHamiltonian::state_weights(const State& x, State& w) const
{
    const int n = ctx_->dim();
    const auto& y = forms_({&x}, "state weights", [this, n](const std::vector<StateExprs>& v) {
        // (rho, s, 1 / |c|, m) of a cell to the weights of (rho, s, m).
        auto weights = [eos = eos_.get(), n](const Real* in, Real* out) {
            for (int k = 0; k < 2 + n; ++k) out[k] = 1;
            const Real r = in[0];
            const Real* m = in + 3;
            if (!(r > 0)) return;
            Scalar es, Ts, ps;
            eos->evaluate(r * in[2], in[1] / r, es, Ts, ps);
            const Real U = r * PetscRealPart(es), T = PetscRealPart(Ts);
            Real k = 0;
            for (int a = 0; a < n; ++a) k += m[a] * m[a];
            const Real qm2 = 2 * r * std::abs(U) + k; // = 2 rho E
            if (!(qm2 > 0) || !(T > 0) || !std::isfinite(U)) return;
            out[0] = 1 / (r * r);
            out[1] = (T / U) * (T / U);
            for (int a = 0; a < n; ++a) out[2 + a] = 1 / qm2;
        };
        const auto &rho = v[0].at(irho_), &s = v[0].at(is_), &m = v[0].at(im_);
        return point_nodes("state weights", {rho, s, inverse_volume(), m},
                           PointLayout{{1, 1, 1, n}, {rho.space(), s.space(), m.space()}, {1, 1, n}},
                           std::make_shared<const ValueKernelOf<decltype(weights)>>(std::move(weights)));
    });
    w.fill(1);
    VecCopy(y[0].global_vec(), w[irho_].global_vec());
    VecCopy(y[1].global_vec(), w[is_].global_vec());
    VecCopy(y[2].global_vec(), w[im_].global_vec());
}

Real CompressibleEulerHamiltonian::restore_local_energy(const State& x0, const Gradient& g, State& x) const
{
    const int n = ctx_->dim();
    const auto& y = forms_({&x0, &g, &x}, "energy balance of a cell", [this, n](const std::vector<StateExprs>& v) {
        // One cell: 1 / |c|, (rho, s, m) before, the gradient (g_rho, g_s, g_m) in cell values, (rho, s, m)
        // after; to the entropy after and the square of its scale.
        auto balance = [this, n](const Real* in, Real* out) {
            const Real w = in[0];
            const Real *a = in + 1, *h = a + 2 + n, *b = h + 2 + n;
            const Real ra = a[0], rb = b[0], sa = a[1], sb = b[1];
            const Real density_size = ctx_->size(Unit::value("rho"));
            if (!(rb > 0)) throw Error("nonpositive density " + std::to_string(rb * w * density_size));
            // The cell's energy before, and the energy the tendency x - x0 paired with g gives it.
            Scalar es, Ts, ps;
            eos_->evaluate(ra * w, sa / ra, es, Ts, ps);
            Real ka = 0, kb = 0, work = h[0] * (rb - ra) + h[1] * (sb - sa);
            for (int k = 0; k < n; ++k) {
                const Real ma = a[2 + k], mb = b[2 + k];
                ka += ma * ma;
                kb += mb * mb;
                work += h[2 + k] * (mb - ma);
            }
            const Real E0 = 0.5 * ka / ra + ra * PetscRealPart(es);
            const Real target = (E0 + work - 0.5 * kb / rb) / rb;
            Real eta = sb / rb, Tnew = 0;
            if (!solve_entropy(rb * w, target, sa / ra, eta, Tnew))
                throw Error("no state with density " + std::to_string(rb * w * density_size) +
                            " and specific internal energy " +
                            std::to_string(target * ctx_->size(Unit::velocity() * Unit::velocity())));
            out[0] = rb * eta;
            // The internal energy is a difference of the cell's energy and its kinetic energy: an error of these
            // terms, as an entropy, is divided by the temperature.
            const Real scale = (std::abs(E0) + std::abs(work) + 0.5 * kb / rb) / Tnew;
            out[1] = scale * scale;
        };
        const StateExprs gc = cell_gradient(v[1]);
        const auto &r0 = v[0].at(irho_), &r1 = v[2].at(irho_);
        return point_nodes("compressible-euler: energy balance of a cell",
                           {inverse_volume(), r0, v[0].at(is_), v[0].at(im_), gc[0], gc[1], gc[2], r1, v[2].at(is_),
                            v[2].at(im_)},
                           PointLayout{{1, 1, 1, n, 1, 1, n, 1, 1, n}, {v[0].at(is_).space(), r0.space()}, {1, 1}},
                           std::make_shared<const ValueKernelOf<decltype(balance)>>(std::move(balance)));
    });
    VecCopy(y[0].global_vec(), x[is_].global_vec());
    Scalar sum = 0;
    VecSum(y[1].global_vec(), &sum);
    return std::sqrt(PetscRealPart(sum));
}

StateExprs CompressibleEulerHamiltonian::cell_gradient(const GradientExprs& g) const
{
    namespace vw = declib::valuewise;
    auto values = [&](std::size_t i, const declib::SpacePtr& V) {
        declib::Form sign = V->zeros();
        Vec s = declib::TopologicalPairing::signs(*V);
        VecCopy(s, sign.global_vec());
        VecDestroy(&s);
        const declib::Expr e = g.at(i).space() == V ? g.at(i) : (*declib::layout_identity(g.at(i).space(), V))(g.at(i));
        return vw::multiply(e, declib::Expr::constant(std::move(sign), "pairing signs"));
    };
    return {values(irho_, spaces_.at(irho_)), values(is_, spaces_.at(is_)), values(im_, spaces_.at(im_))};
}

void CompressibleEulerHamiltonian::thermodynamics(const State& x, CellThermodynamics& out) const
{
    const auto& y = forms_({&x}, "cell thermodynamics", [this](const std::vector<StateExprs>& v) {
        return thermodynamics_nodes(v[0], PointJacobians::OnTheFly);
    });
    std::size_t k = 0;
    for (auto* v : {&out.density, &out.temperature, &out.sound_speed2, &out.heat_capacity, &out.pressure, &out.energy,
                    &out.pressure_temperature})
        *v = local_values(y[k++]);
}

namespace {

/// The kernel of CompressibleEulerHamiltonian::thermodynamics_nodes() in any number type, on (rho, s, m) of one
/// cell (integrals over the cell, m with n components) and the inverse of the cell's volume.
struct CellThermodynamicsKernel {
    const EquationOfState* eos;
    int n;

    template <class S>
    void operator()(const S* in, S* out) const
    {
        const S &r = in[0], &w = in[2];
        const S* m = in + 3;
        const S rh = r * w, eta = in[1] / r;
        EosPointValues<S> v;
        if (!eos->point_values(rh, eta, v)) throw Error("compressible-euler: no point values of the equation of state");
        S m2 = 0;
        for (int a = 0; a < n; ++a) m2 += m[a] * m[a];
        out[0] = rh;
        out[1] = v.T;
        out[2] = v.c2;
        out[3] = rh * v.cv;
        out[4] = v.p;
        out[5] = 0.5 * m2 / r * w + rh * v.e;
        out[6] = v.pT;
    }
};

} // namespace

std::vector<declib::Expr> CompressibleEulerHamiltonian::thermodynamics_nodes(const std::vector<declib::Expr>& x,
                                                                             PointJacobians mode) const
{
    if (!eos_->has_point_values()) return {};
    const int n = ctx_->dim();
    const declib::SpacePtr V = x.at(irho_).space();
    return point_nodes("cell thermodynamics", {x.at(irho_), x.at(is_), inverse_volume(), x.at(im_)},
                       PointLayout{{1, 1, 1, n}, std::vector<declib::SpacePtr>(7, V), std::vector<int>(7, 1), mode},
                       CellThermodynamicsKernel{eos_.get(), n});
}

bool CompressibleEulerHamiltonian::intensive_state(Real mu, Real T, Real& rho, Real& s, Real& p, Real* p_thermal) const
{
    Real eta;
    if (!eos_->intensive_state(mu, T, rho, eta)) return false;
    s = rho * eta;
    Real gamma, R;
    if (eos_->ideal_gas(gamma, R)) {
        p = rho * R * T;
    } else {
        Scalar es, Ts, ps;
        eos_->evaluate(rho, eta, es, Ts, ps);
        p = PetscRealPart(ps);
    }
    if (p_thermal) *p_thermal = p - eos_->cold_pressure(rho);
    return std::isfinite(p);
}

bool CompressibleEulerHamiltonian::intensive_derivatives(Real rho, Real T, IntensiveDerivatives& d) const
{
    // rho(mu, T) solves F_rho(rho, T) = mu and s = -F_T(rho(mu, T), T): differentiate both twice.
    HelmholtzDerivatives h;
    if (!eos_->helmholtz(rho, T, h) || !(h.rr > 0)) return false;
    const Real rm = 1 / h.rr, rt = -h.rT / h.rr;
    d.rho_mu = rm;
    d.rho_T = rt;
    d.s_mu = -h.rT * rm;
    d.s_T = -h.rT * rt - h.TT;
    d.rho_mumu = -h.rrr * rm * rm / h.rr;
    d.rho_muT = -(h.rrr * rm * rt + h.rrT * rm) / h.rr;
    d.rho_TT = -(h.rrr * rt * rt + 2 * h.rrT * rt + h.rTT) / h.rr;
    d.s_mumu = -(h.rrT * rm * rm + h.rT * d.rho_mumu);
    d.s_muT = -(h.rrT * rm * rt + h.rTT * rm + h.rT * d.rho_muT);
    d.s_TT = -(h.rrT * rt * rt + 2 * h.rTT * rt + h.TTT + h.rT * d.rho_TT);
    return true;
}

bool CompressibleEulerHamiltonian::discretize(std::size_t var, const InitialCondition& ic, Real t,
                                              declib::Form& out) const
{
    if (var != im_ && var != irho_ && var != is_) return false;
    InitialCondition::ScalarFunction rho, p;
    InitialCondition::VectorFunction u;
    const bool have = ic.scalar_at("rho", t, rho) && ic.scalar_at("p", t, p) && ic.vector_field("u", t, u);
    if (!have) {
        if (t > 0) return false;
        throw ConfigError("initial-conditions", "compressible Euler needs the scalars 'rho' and 'p' and the vector field 'u'");
    }
    const int n = ctx_->dim();
    declib::Form g = [&] {
        if (var == irho_)
            return out.space().from_function([&rho](std::span<const Real> x, std::span<Scalar> v) { v[0] = rho(x); });
        if (var == is_) {
            // A state outside the equation of state's domain fails on every rank, not only on those
            // that hold it.
            std::string bad;
            auto f = out.space().from_function(
                [this, &rho, &p, &bad](std::span<const Real> x, std::span<Scalar> v) { v[0] = entropy_density(rho(x), p(x), &bad); });
            int any = bad.empty() ? 0 : 1;
            MPI_Allreduce(MPI_IN_PLACE, &any, 1, MPI_INT, MPI_MAX, ctx_->comm());
            if (any)
                throw ConfigError("initial-conditions", bad.empty() ? "a state outside the domain of the " + eos_->type() +
                                                                          " equation of state (on another rank)"
                                                                    : bad);
            return f;
        }
        return out.space().from_function([&rho, &u, n](std::span<const Real> x, std::span<Scalar> v) {
            u(x, v);
            const Real r = rho(x);
            for (int a = 0; a < n; ++a) v[a] *= r;
        });
    }();
    out.fill(0).axpy(1, g);
    return true;
}

TotalEntropy::TotalEntropy(std::shared_ptr<const DecContext> ctx, const Config& block) : ctx_(std::move(ctx))
{
    block.expect_keys({"type", "variable"});
    name_ = block.get<std::string>("variable", "s");
}

void TotalEntropy::bind(const VariableSet& vars)
{
    index_ = vars.index(name_);
    const auto& t = vars[index_].type;
    if (!(t.degree == ctx_->dim() && t.orientation == declib::Orientation::Twisted &&
          t.bundle.kind() == declib::BundleKind::Scalar))
        throw ConfigError("model.entropy.variable", "'" + name_ + "' is not a twisted scalar density");
}

std::optional<declib::ScalarExpr> TotalEntropy::expression(const StateExprs& x) const
{
    return declib::sum_of(x.at(index_));
}

} // namespace gemina
