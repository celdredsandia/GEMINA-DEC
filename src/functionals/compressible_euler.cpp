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
}

std::optional<declib::ScalarExpr> CompressibleEulerHamiltonian::expression(const StateExprs& x) const
{
    namespace vw = declib::valuewise;
    const declib::Expr& m = x.at(im_);
    const declib::Expr& rho = x.at(irho_);
    const declib::Expr& s = x.at(is_);
    const declib::Expr e = eos_->specific_energy(vw::multiply(rho, declib::Expr::constant(inv_vol_rho_->copy(), "1/|c|")),
                                                 vw::divide(s, rho));
    if (!e) return std::nullopt;
    const declib::Expr kinetic = (*fiber_sum_)(vw::divide(vw::multiply(m, m), (*fiber_copy_)(rho)));
    return 0.5 * declib::sum_of(kinetic) + declib::sum_of(vw::multiply(rho, e));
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

CompressibleEulerHamiltonian::Parts CompressibleEulerHamiltonian::parts(const State& x) const
{
    const int n = ctx_->dim();
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec()), s(x[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    Parts p;
    Real loc[5] = {0, 0, 0, 0, 0};
    Real mn_rho = std::numeric_limits<Real>::max(), mn_T = mn_rho, mn_p = mn_rho, mach = 0, speed = 0;
    for (PetscInt c = 0; c < cells; ++c) {
        const Real w = inv_volume_[static_cast<std::size_t>(c)];
        const Real r = PetscRealPart(rho.a[c]), rh = r * w, eta = PetscRealPart(s.a[c]) / r;
        Scalar es, Ts, ps;
        eos_->evaluate(rh, eta, es, Ts, ps);
        Real c2, cv, pT;
        eos_->response(rh, eta, c2, cv, pT);
        const Real T = PetscRealPart(Ts), pr = PetscRealPart(ps);
        Real m2 = 0, u1 = 0;
        for (int a = 0; a < n; ++a) {
            const Real ma = PetscRealPart(m.a[c * n + a]);
            m2 += ma * ma;
            u1 += std::abs(ma / r);
            loc[2 + a] += ma;
        }
        loc[0] += 0.5 * m2 / r;
        loc[1] += r * PetscRealPart(es);
        const Real cs = std::sqrt(std::max<Real>(c2, 0));
        mn_rho = std::min(mn_rho, rh);
        mn_T = std::min(mn_T, T);
        mn_p = std::min(mn_p, pr);
        mach = std::max(mach, std::sqrt(m2) / r / cs);
        speed = std::max(speed, u1 + cs);
    }
    Real glob[5];
    MPI_Allreduce(loc, glob, 5, MPIU_REAL, MPI_SUM, ctx_->comm());
    MPI_Allreduce(&mn_rho, &p.min_rho, 1, MPIU_REAL, MPI_MIN, ctx_->comm());
    MPI_Allreduce(&mn_T, &p.min_T, 1, MPIU_REAL, MPI_MIN, ctx_->comm());
    MPI_Allreduce(&mn_p, &p.min_p, 1, MPIU_REAL, MPI_MIN, ctx_->comm());
    MPI_Allreduce(&mach, &p.max_mach, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
    MPI_Allreduce(&speed, &p.speed, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
    p.kinetic = glob[0];
    p.internal = glob[1];
    for (int a = 0; a < n; ++a) p.momentum[a] = glob[2 + a];
    return p;
}

Real CompressibleEulerHamiltonian::value(const State& x) const
{
    const Parts p = parts(x);
    return p.kinetic + p.internal;
}

void CompressibleEulerHamiltonian::gradient(const State& x, Gradient& g) const
{
    const int n = ctx_->dim();
    g.fill(0);
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec()), s(x[is_].global_vec()), sm(sign_m_), sr(sign_rho_);
    Write gu(g[im_].global_vec()), gr(g[irho_].global_vec()), gs(g[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    for (PetscInt c = 0; c < cells; ++c) {
        const Real w = inv_volume_[static_cast<std::size_t>(c)];
        const PetscScalar r = rho.a[c], rh = r * w, eta = s.a[c] / r;
        PetscScalar e, T, pr;
        eos_->evaluate(rh, eta, e, T, pr);
        PetscScalar u2 = 0;
        for (int a = 0; a < n; ++a) {
            const PetscScalar u = m.a[c * n + a] / r;
            gu.a[c * n + a] = sm.a[c * n + a] * u;
            u2 += u * u;
        }
        gr.a[c] = sr.a[c] * (-0.5 * u2 + eos_->chemical_potential(rh, eta, e, T, pr));
        gs.a[c] = sr.a[c] * T;
    }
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

bool CompressibleEulerHamiltonian::admissible(const State& x) const
{
    const int n = ctx_->dim();
    int bad = 0;
    {
        Read m(x[im_].global_vec()), rho(x[irho_].global_vec()), s(x[is_].global_vec());
        const PetscInt cells = local_size(x[irho_].global_vec());
        for (PetscInt c = 0; c < cells && !bad; ++c) {
            const Real r = PetscRealPart(rho.a[c]);
            bool ok = r > 0 && std::isfinite(r) && std::isfinite(PetscRealPart(s.a[c]));
            for (int a = 0; a < n; ++a) ok = ok && std::isfinite(PetscRealPart(m.a[c * n + a]));
            if (!ok) bad = 1;
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, ctx_->comm());
    return bad == 0;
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

Real CompressibleEulerHamiltonian::max_wavespeed(const State& x) const { return parts(x).speed; }

void CompressibleEulerHamiltonian::statistics(const State& x, StatsRow& row) const
{
    const Parts p = parts(x);
    row.add("kinetic_energy", p.kinetic);
    row.add("internal_energy", p.internal);
    row.add("min_rho", p.min_rho);
    row.add("min_T", p.min_T);
    row.add("min_p", p.min_p);
    row.add("max_mach", p.max_mach);
    static const char* axes[] = {"momentum_x", "momentum_y", "momentum_z"};
    for (int a = 0; a < ctx_->dim(); ++a) row.add(axes[a], p.momentum[a]);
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

TotalEntropy::~TotalEntropy()
{
    if (sign_) VecDestroy(&sign_);
}

void TotalEntropy::bind(const VariableSet& vars)
{
    index_ = vars.index(name_);
    const auto& t = vars[index_].type;
    if (!(t.degree == ctx_->dim() && t.orientation == declib::Orientation::Twisted &&
          t.bundle.kind() == declib::BundleKind::Scalar))
        throw ConfigError("model.entropy.variable", "'" + name_ + "' is not a twisted scalar density");
    sign_ = declib::TopologicalPairing::signs(*vars.space(name_));
}

Real TotalEntropy::value(const State& x) const
{
    PetscScalar s;
    VecSum(x[index_].global_vec(), &s);
    return PetscRealPart(s);
}

std::optional<declib::ScalarExpr> TotalEntropy::expression(const StateExprs& x) const
{
    return declib::sum_of(x.at(index_));
}

void TotalEntropy::gradient(const State&, Gradient& g) const
{
    g.fill(0);
    VecCopy(sign_, g[index_].global_vec());
}

} // namespace gemina
