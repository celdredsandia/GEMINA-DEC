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

void TotalEntropy::gradient(const State&, Gradient& g) const
{
    g.fill(0);
    VecCopy(sign_, g[index_].global_vec());
}

} // namespace gemina
