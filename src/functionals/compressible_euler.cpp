#include "gemina/functionals/compressible_euler.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("compressible-euler: PETSc error");
}

struct Read {
    Vec v;
    const PetscScalar* a = nullptr;
    explicit Read(Vec vec) : v(vec) { check(VecGetArrayRead(v, &a)); }
    ~Read() { VecRestoreArrayRead(v, &a); }
};

struct Write {
    Vec v;
    PetscScalar* a = nullptr;
    explicit Write(Vec vec) : v(vec) { check(VecGetArray(v, &a)); }
    ~Write() { VecRestoreArray(v, &a); }
};

PetscInt local_size(Vec v)
{
    PetscInt n;
    check(VecGetLocalSize(v, &n));
    return n;
}

} // namespace

CompressibleEulerHamiltonian::CompressibleEulerHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "gamma", "gas_constant", "eos"});
    if (block.has("eos")) {
        if (block.has("gamma") || block.has("gas_constant"))
            throw ConfigError(block.path() + ".eos", "give either 'eos' or the ideal-gas keys 'gamma' and 'gas_constant'");
        eos_ = EquationOfState::create(block.child("eos"));
        return;
    }
    const Real gamma = block.get<Real>("gamma", 1.4);
    if (!(gamma > 1)) throw ConfigError(block.path() + ".gamma", "must be greater than 1");
    const Real R = block.get<Real>("gas_constant", 1.0);
    if (!(R > 0)) throw ConfigError(block.path() + ".gas_constant", "must be positive");
    eos_ = EquationOfState::make_ideal_gas(gamma, R);
}

CompressibleEulerHamiltonian::~CompressibleEulerHamiltonian()
{
    if (sign_m_) VecDestroy(&sign_m_);
    if (sign_rho_) VecDestroy(&sign_rho_);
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
    {
        // 1 / |cell| per local cell: cochains of densities are integrals over the (possibly curved) cells.
        Read v(ctx_->cell_volumes().global_vec());
        const PetscInt cells = local_size(ctx_->cell_volumes().global_vec());
        if (static_cast<std::size_t>(cells) != vars.space("rho")->local_size())
            throw ConfigError(path_, "rho is not a density on the primal cells");
        inv_volume_.resize(static_cast<std::size_t>(cells));
        for (PetscInt c = 0; c < cells; ++c) inv_volume_[static_cast<std::size_t>(c)] = 1 / PetscRealPart(v.a[c]);
    }
    sign_m_ = declib::TopologicalPairing::signs(*vars.space("m"));
    sign_rho_ = declib::TopologicalPairing::signs(*vars.space("rho"));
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
                                std::to_string(rho) + " and p = " + std::to_string(p);
        if (!bad) throw ConfigError("initial-conditions", msg);
        if (bad->empty()) *bad = msg;
        return std::numeric_limits<Real>::quiet_NaN();
    }
    return rho * eta;
}

CompressibleEulerHamiltonian::EosExtrema CompressibleEulerHamiltonian::eos_extrema(const State& x) const
{
    // Per-cell evaluations of the equation of state (virtual, not Kokkos kernels): allowlisted host loop.
    const int n = ctx_->dim();
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec()), s(x[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    Real mn[2] = {std::numeric_limits<Real>::max(), std::numeric_limits<Real>::max()}, mx[2] = {0, 0};
    for (PetscInt c = 0; c < cells; ++c) {
        const Real w = inv_volume_[static_cast<std::size_t>(c)];
        const Real r = PetscRealPart(rho.a[c]), rh = r * w, eta = PetscRealPart(s.a[c]) / r;
        Scalar es, Ts, ps;
        eos_->evaluate(rh, eta, es, Ts, ps);
        Real c2, cv, pT;
        eos_->response(rh, eta, c2, cv, pT);
        Real m2 = 0, u1 = 0;
        for (int a = 0; a < n; ++a) {
            const Real ma = PetscRealPart(m.a[c * n + a]);
            m2 += ma * ma;
            u1 += std::abs(ma / r);
        }
        const Real cs = std::sqrt(std::max<Real>(c2, 0));
        mn[0] = std::min(mn[0], PetscRealPart(Ts));
        mn[1] = std::min(mn[1], PetscRealPart(ps));
        mx[0] = std::max(mx[0], std::sqrt(m2) / r / cs);
        mx[1] = std::max(mx[1], u1 + cs);
    }
    MPI_Allreduce(MPI_IN_PLACE, mn, 2, MPIU_REAL, MPI_MIN, ctx_->comm());
    MPI_Allreduce(MPI_IN_PLACE, mx, 2, MPIU_REAL, MPI_MAX, ctx_->comm());
    return {mn[0], mn[1], mx[0], mx[1]};
}

Real CompressibleEulerHamiltonian::max_wavespeed(const State& x) const { return eos_extrema(x).speed; }

void CompressibleEulerHamiltonian::statistics(const State& x, StatsRow& row) const
{
    namespace vw = declib::valuewise;
    row.add("kinetic_energy", stats_(x, "kinetic energy", [this](const StateExprs& v) {
        return 0.5 * declib::sum_of((*fiber_sum_)(vw::divide(vw::multiply(v.at(im_), v.at(im_)), (*fiber_copy_)(v.at(irho_)))));
    }));
    row.add("internal_energy", stats_(x, "internal energy", [this](const StateExprs& v) {
        return declib::sum_of(vw::multiply(v.at(irho_), specific_energy(v)));
    }));
    row.add("min_rho", stats_(x, "min rho", [this](const StateExprs& v) { return declib::min_of(density(v)); }));
    const EosExtrema e = eos_extrema(x);
    row.add("min_T", e.min_T);
    row.add("min_p", e.min_p);
    row.add("max_mach", e.max_mach);
    static const char* axes[] = {"momentum_x", "momentum_y", "momentum_z"};
    for (int a = 0; a < ctx_->dim(); ++a)
        row.add(axes[a], stats_(x, axes[a], [this, a](const StateExprs& v) {
            return declib::sum_of((*component_[static_cast<std::size_t>(a)])(v.at(im_)));
        }));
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
    return declib::valuewise::multiply(x.at(irho_), declib::Expr::constant(inv_vol_rho_->copy(), "1/|c|"));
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
    w.fill(1);
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec()), s(x[is_].global_vec());
    Write wm(w[im_].global_vec()), wr(w[irho_].global_vec()), ws(w[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    for (PetscInt c = 0; c < cells; ++c) {
        const Real r = PetscRealPart(rho.a[c]);
        if (!(r > 0)) continue;
        Scalar es, Ts, ps;
        eos_->evaluate(r * inv_volume_[static_cast<std::size_t>(c)], s.a[c] / r, es, Ts, ps);
        const Real U = r * PetscRealPart(es), T = PetscRealPart(Ts);
        Real k = 0;
        for (int a = 0; a < n; ++a) k += PetscRealPart(m.a[c * n + a]) * PetscRealPart(m.a[c * n + a]);
        const Real qm2 = 2 * r * std::abs(U) + k; // = 2 rho E
        if (!(qm2 > 0) || !(T > 0) || !std::isfinite(U)) continue;
        wr.a[c] = 1 / (r * r);
        for (int a = 0; a < n; ++a) wm.a[c * n + a] = 1 / qm2;
        ws.a[c] = (T / U) * (T / U);
    }
}

Real CompressibleEulerHamiltonian::restore_local_energy(const State& x0, const Gradient& g, State& x) const
{
    Real scale2 = 0;
    std::string bad;
    const int n = ctx_->dim();
    Read m0(x0[im_].global_vec()), rho0(x0[irho_].global_vec()), s0(x0[is_].global_vec());
    Read gm(g[im_].global_vec()), gr(g[irho_].global_vec()), gs(g[is_].global_vec()), sm(sign_m_), sr(sign_rho_);
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec());
    Write s(x[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    for (PetscInt c = 0; c < cells; ++c) {
        const Real w = inv_volume_[static_cast<std::size_t>(c)];
        const Real ra = PetscRealPart(rho0.a[c]), rb = PetscRealPart(rho.a[c]);
        const Real sa = PetscRealPart(s0.a[c]), sb = PetscRealPart(s.a[c]);
        if (!(rb > 0)) {
            bad = "compressible-euler: nonpositive density " + std::to_string(rb * w) + " in the energy balance";
            break;
        }
        // The cell's energy before, and the energy the tendency x - x0 paired with g gives it.
        Scalar es, Ts, ps;
        eos_->evaluate(ra * w, sa / ra, es, Ts, ps);
        Real ka = 0, kb = 0, work = PetscRealPart(sr.a[c] * gr.a[c]) * (rb - ra) + PetscRealPart(sr.a[c] * gs.a[c]) * (sb - sa);
        for (int a = 0; a < n; ++a) {
            const Real ma = PetscRealPart(m0.a[c * n + a]), mb = PetscRealPart(m.a[c * n + a]);
            ka += ma * ma;
            kb += mb * mb;
            work += PetscRealPart(sm.a[c * n + a] * gm.a[c * n + a]) * (mb - ma);
        }
        const Real E0 = 0.5 * ka / ra + ra * PetscRealPart(es);
        const Real target = (E0 + work - 0.5 * kb / rb) / rb;
        Real eta = sb / rb, Tnew = 0;
        if (!solve_entropy(rb * w, target, sa / ra, eta, Tnew)) {
            bad = "compressible-euler: no state with density " + std::to_string(rb * w) + " and specific internal energy " +
                  std::to_string(target) + " in the energy balance of a cell";
            break;
        }
        s.a[c] = rb * eta;
        // The internal energy is a difference of the cell's energy and its kinetic energy: an error of these
        // terms, as an entropy, is divided by the temperature.
        const Real scale = (std::abs(E0) + std::abs(work) + 0.5 * kb / rb) / Tnew;
        scale2 += scale * scale;
    }
    // A cell without a state fails the step on every rank, not only on the one that holds it.
    Real sums[2] = {scale2, bad.empty() ? 0.0 : 1.0};
    MPI_Allreduce(MPI_IN_PLACE, sums, 2, MPIU_REAL, MPI_SUM, ctx_->comm());
    if (sums[1] > 0) throw Error(bad.empty() ? "compressible-euler: no state in the energy balance of a cell (on another rank)" : bad);
    return std::sqrt(sums[0]);
}

void CompressibleEulerHamiltonian::thermodynamics(const State& x, CellThermodynamics& out) const
{
    const int n = ctx_->dim();
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec()), s(x[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    for (auto* v : {&out.density, &out.temperature, &out.sound_speed2, &out.heat_capacity, &out.pressure, &out.energy,
                    &out.pressure_temperature})
        v->assign(static_cast<std::size_t>(cells), 0);
    for (PetscInt c = 0; c < cells; ++c) {
        const Real w = inv_volume_[static_cast<std::size_t>(c)];
        const Real r = PetscRealPart(rho.a[c]), rh = r * w, eta = PetscRealPart(s.a[c]) / r;
        Scalar es, Ts, ps;
        eos_->evaluate(rh, eta, es, Ts, ps);
        Real c2, cv, pT;
        eos_->response(rh, eta, c2, cv, pT);
        Real m2 = 0;
        for (int a = 0; a < n; ++a) m2 += PetscRealPart(m.a[c * n + a]) * PetscRealPart(m.a[c * n + a]);
        const auto i = static_cast<std::size_t>(c);
        out.density[i] = rh;
        out.temperature[i] = PetscRealPart(Ts);
        out.sound_speed2[i] = c2;
        out.heat_capacity[i] = rh * cv;
        out.pressure[i] = PetscRealPart(ps);
        out.energy[i] = 0.5 * m2 / r * w + rh * PetscRealPart(es);
        out.pressure_temperature[i] = pT;
    }
}

namespace {

/// The kernel of CompressibleEulerHamiltonian::thermodynamics_nodes(): the loop body of thermodynamics()
/// in any number type, on (rho, s, m) of one cell (integrals over the cell, m with n components).
struct CellThermodynamicsKernel {
    const EquationOfState* eos;
    std::shared_ptr<const std::vector<Real>> inv_volume;
    int n;

    template <class S>
    void operator()(PetscInt c, const S* in, S* out) const
    {
        const Real w = (*inv_volume)[static_cast<std::size_t>(c)];
        const S& r = in[0];
        const S rh = r * w, eta = in[1] / r;
        EosPointValues<S> v;
        if (!eos->point_values(rh, eta, v)) throw Error("compressible-euler: no point values of the equation of state");
        S m2 = 0;
        for (int a = 0; a < n; ++a) m2 += in[2 + a] * in[2 + a];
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
    EosPointValues<Real> probe;
    if (!eos_->point_values(1.0, 0.0, probe)) return {};
    const int n = ctx_->dim();
    const declib::SpacePtr V = x.at(irho_).space();
    return point_nodes("cell thermodynamics", {x.at(irho_), x.at(is_), x.at(im_)},
                       PointLayout{{1, 1, n}, std::vector<declib::SpacePtr>(7, V), std::vector<int>(7, 1), mode},
                       CellThermodynamicsKernel{eos_.get(), std::make_shared<const std::vector<Real>>(inv_volume_), n});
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
