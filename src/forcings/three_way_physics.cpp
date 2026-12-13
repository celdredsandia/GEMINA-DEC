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

declib::Expr ThreeWayPhysics::saturation(const declib::Expr& h, const declib::Expr& S) const
{
    namespace vw = declib::valuewise;
    const auto hspace = h.space();
    // 1/|cell| and the topography in the layout of h.
    declib::Form w = hspace->zeros(), b = hspace->zeros(), g = hspace->zeros();
    check(VecCopy(H_->inverse_volumes().global_vec(), w.global_vec()));
    check(VecCopy(H_->topography().global_vec(), b.global_vec()));
    g.fill(g_);
    const declib::Expr depth = vw::multiply(h, declib::Expr::constant(std::move(w), "1/|c|"));
    const declib::Expr s_over_g = vw::divide(vw::divide(S, h), declib::Expr::constant(std::move(g), "g"));
    // q_sat = q0 H0 / (depth + b) exp(20 (1 - s / g)).
    return vw::multiply(vw::divide(q0_ * H0_, depth + declib::Expr::constant(std::move(b), "b")),
                        vw::exp(20.0 * vw::plus(-s_over_g, 1.0)));
}

std::vector<declib::Expr> ThreeWayPhysics::expression(const StateExprs& x, const GradientExprs& dH) const
{
    (void)dH;
    namespace vw = declib::valuewise;
    const declib::Expr& H = x.at(ih_);
    const declib::Expr qv = vw::divide(x.at(iv_), H), qc = vw::divide(x.at(ic_), H);
    const Real beta2 = g_ * L_;
    // The same q_sat node as adjust_initial_state(), so that a state it saturates has no tendency here.
    const declib::Expr qsat = saturation(H, x.at(iS_));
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

void ThreeWayPhysics::adjust_initial_state(State& x) const
{
    if (initial_rh_ < 0) return;
    // Qv = r h q_sat(h, S), a graph of h and S.
    const declib::Expr h = declib::Expr::argument(x[ih_].space_ptr(), "h");
    const declib::Expr S = declib::Expr::argument(x[iS_].space_ptr(), "S");
    const auto G = declib::ComposedOperator::create(
        {declib::valuewise::multiply(h, saturation(h, S)) * initial_rh_}, {h, S}, "initial vapour");
    G->apply(std::vector<const declib::Form*>{&x[ih_], &x[iS_]}, std::vector<declib::Form*>{&x[iv_]});
}

void ThreeWayPhysics::statistics(Real, const State& x, StatsRow& row) const
{
    auto total = [this, &x](const char* key, std::size_t i) {
        return stats_(x, key, [i](const StateExprs& v) { return declib::sum_of(v.at(i)); });
    };
    const Real sv = total("total vapour", iv_), sc = total("total cloud", ic_), sr = total("total rain", ir_);
    row.add("total_water", sv + sc + sr);
    row.add("equivalent_buoyancy", total("total S", iS_) - g_ * L_ * sv);
    row.add("total_cloud", sc);
    row.add("total_rain", sr);
}

} // namespace gemina
