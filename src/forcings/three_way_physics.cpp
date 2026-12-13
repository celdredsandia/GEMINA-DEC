#include "gemina/forcings/three_way_physics.hpp"

#include <algorithm>
#include <cmath>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/functionals/shallow_water.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("three-way-physics: PETSc error");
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

} // namespace

ThreeWayPhysics::ThreeWayPhysics(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "tau", "gamma_r", "qprecip", "L", "g", "q0", "H0", "initial_relative_humidity"});
    if (!block.has("tau")) throw ConfigError(path_ + ".tau", "missing (the relaxation time; DIMSWE uses the time step)");
    auto positive = [&block](const char* key, Real fallback) {
        const Real v = block.get<Real>(key, fallback);
        if (!(v > 0)) throw ConfigError(block.path() + "." + key, "must be positive");
        return v;
    };
    tau_ = positive("tau", 1);
    gamma_r_ = positive("gamma_r", gamma_r_);
    qprecip_ = positive("qprecip", qprecip_);
    L_ = positive("L", L_);
    g_ = positive("g", g_);
    q0_ = positive("q0", q0_);
    H0_ = positive("H0", H0_);
    if (block.has("initial_relative_humidity")) {
        initial_rh_ = block.get<Real>("initial_relative_humidity", 1.0);
        if (!(initial_rh_ >= 0)) throw ConfigError(path_ + ".initial_relative_humidity", "must be 0 or more");
    }
}

void ThreeWayPhysics::adjust_initial_state(State& x) const
{
    if (initial_rh_ < 0) return;
    PetscInt cells;
    check(VecGetLocalSize(x[ih_].global_vec(), &cells));
    Read h(x[ih_].global_vec()), S(x[iS_].global_vec()), b(H_->topography().global_vec()),
        w(H_->inverse_volumes().global_vec());
    Write Qv(x[iv_].global_vec());
    for (PetscInt c = 0; c < cells; ++c) {
        const Real H = PetscRealPart(h.a[c]);
        const Real depth = H * PetscRealPart(w.a[c]), s = PetscRealPart(S.a[c]) / H;
        const Real qsat = q0_ * H0_ / (depth + PetscRealPart(b.a[c])) * std::exp(20.0 * (1.0 - s / g_));
        Qv.a[c] = initial_rh_ * H * qsat;
    }
}

void ThreeWayPhysics::bind(const VariableSet& vars, const Hamiltonian& H)
{
    H_ = dynamic_cast<const ThermalShallowWaterHamiltonian*>(&H);
    if (!H_) throw ConfigError(path_, "three-way-physics needs the moist-thermal-shallow-water Hamiltonian");
    ih_ = vars.index("h");
    iS_ = vars.index("S");
    iv_ = vars.index("Qv");
    ic_ = vars.index("Qc");
    ir_ = vars.index("Qr");
}

void ThreeWayPhysics::apply(Real, const State& x, State& xdot) const
{
    PetscInt cells;
    check(VecGetLocalSize(x[ih_].global_vec(), &cells));
    Read h(x[ih_].global_vec()), S(x[iS_].global_vec()), Qv(x[iv_].global_vec()), Qc(x[ic_].global_vec()),
        b(H_->topography().global_vec()), w(H_->inverse_volumes().global_vec());
    Write dS(xdot[iS_].global_vec()), dv(xdot[iv_].global_vec()), dc(xdot[ic_].global_vec()), dr(xdot[ir_].global_vec());
    const Real beta2 = g_ * L_;
    for (PetscInt c = 0; c < cells; ++c) {
        const Real H = PetscRealPart(h.a[c]);
        const Real depth = H * PetscRealPart(w.a[c]);
        const Real s = PetscRealPart(S.a[c]) / H, qv = PetscRealPart(Qv.a[c]) / H, qc = PetscRealPart(Qc.a[c]) / H;
        const Real qsat = q0_ * H0_ / (depth + PetscRealPart(b.a[c])) * std::exp(20.0 * (1.0 - s / g_));
        const Real gamma_v = 1.0 / (1.0 + qsat * 20.0 * beta2 / g_);
        const Real Dqv = std::max<Real>(0, gamma_v * (qv - qsat) / tau_);
        const Real Dqc = std::min<Real>(qc / tau_, std::max<Real>(0, gamma_v * (qsat - qv) / tau_));
        Real Dqr = std::max<Real>(0, gamma_r_ * (qc - qprecip_) / tau_);
        Dqr = std::min<Real>(Dqr, std::max<Real>(0, qc / tau_ - Dqc));
        const Real Sv = Dqc - Dqv, Sr = Dqr, Sc = Dqv - Dqc - Dqr;
        dv.a[c] += H * Sv;
        dr.a[c] += H * Sr;
        dc.a[c] += H * Sc;
        dS.a[c] += H * beta2 * Sv;
    }
}

std::vector<declib::Expr> ThreeWayPhysics::expression(const StateExprs& x, const GradientExprs& dH) const
{
    (void)dH;
    namespace vw = declib::valuewise;
    const auto hspace = x.at(ih_).space();
    // 1/|cell| and the topography in the layout of h.
    declib::Form w = hspace->zeros(), b = hspace->zeros();
    check(VecCopy(H_->inverse_volumes().global_vec(), w.global_vec()));
    check(VecCopy(H_->topography().global_vec(), b.global_vec()));
    const declib::Expr& H = x.at(ih_);
    const declib::Expr depth = vw::multiply(H, declib::Expr::constant(std::move(w), "1/|c|"));
    const declib::Expr s = vw::divide(x.at(iS_), H), qv = vw::divide(x.at(iv_), H), qc = vw::divide(x.at(ic_), H);
    const Real beta2 = g_ * L_;
    // q_sat = q0 H0 / (depth + b) exp(20 (1 - s / g)), with the operations of apply() in its order, so that a
    // state saturated by adjust_initial_state() has no tendency here either.
    declib::Form g = hspace->zeros();
    g.fill(g_);
    const declib::Expr s_over_g = vw::divide(s, declib::Expr::constant(std::move(g), "g"));
    const declib::Expr qsat = vw::multiply(vw::divide(q0_ * H0_, depth + declib::Expr::constant(std::move(b), "b")),
                                           vw::exp(20.0 * vw::plus(-s_over_g, 1.0)));
    const declib::Expr gamma_v = vw::divide(1.0, vw::plus(qsat * (20.0 * beta2 / g_), 1.0));
    const declib::Expr Dqv = vw::max(vw::multiply(gamma_v, qv - qsat) / tau_, 0.0);
    const declib::Expr Dqc = vw::min(qc / tau_, vw::max(vw::multiply(gamma_v, qsat - qv) / tau_, 0.0));
    const declib::Expr Dqr = vw::min(vw::max(vw::plus(qc, -qprecip_) * (gamma_r_ / tau_), 0.0),
                                     vw::max(qc / tau_ - Dqc, 0.0));
    const declib::Expr Sv = Dqc - Dqv;
    std::vector<declib::Expr> out(x.size());
    out[iv_] = vw::multiply(H, Sv);
    out[ir_] = vw::multiply(H, Dqr);
    out[ic_] = vw::multiply(H, Dqv - Dqc - Dqr);
    out[iS_] = vw::multiply(H, Sv) * beta2;
    return out;
}

void ThreeWayPhysics::statistics(Real, const State& x, StatsRow& row) const
{
    PetscScalar sv, sc, sr;
    check(VecSum(x[iv_].global_vec(), &sv));
    check(VecSum(x[ic_].global_vec(), &sc));
    check(VecSum(x[ir_].global_vec(), &sr));
    row.add("total_water", PetscRealPart(sv + sc + sr));
    PetscScalar sS;
    check(VecSum(x[iS_].global_vec(), &sS));
    row.add("equivalent_buoyancy", PetscRealPart(sS) - g_ * L_ * PetscRealPart(sv));
    row.add("total_cloud", PetscRealPart(sc));
    row.add("total_rain", PetscRealPart(sr));
}

} // namespace gemina
