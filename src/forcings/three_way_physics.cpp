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
