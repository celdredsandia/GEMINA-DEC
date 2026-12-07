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

/// Face operators for the neighbour minimum of a cell field: the jumps d^T, the incidence d, the
/// face means (centered interior product with X = 1), the interior faces and the faces of each axis.
struct CompressibleEulerHamiltonian::Neighbours {
    declib::SpacePtr C, F;
    declib::OpPtr d, avg;
    std::unique_ptr<declib::Form> ones, mask; // ones: the X = 1 that avg holds by reference
    std::vector<std::unique_ptr<declib::Form>> axis;
    std::vector<Real> weight; // per axis: the weight of an interior face in avg^T
};

CompressibleEulerHamiltonian::CompressibleEulerHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "gamma", "gas_constant"});
    gamma_ = block.get<Real>("gamma", 1.4);
    if (!(gamma_ > 1)) throw ConfigError(block.path() + ".gamma", "must be greater than 1");
    R_ = block.get<Real>("gas_constant", 1.0);
    if (!(R_ > 0)) throw ConfigError(block.path() + ".gas_constant", "must be positive");
    cv_ = R_ / (gamma_ - 1);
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
    volume_ = 1;
    for (int a = 0; a < n; ++a) volume_ *= ctx_->spacing(a);
    sign_m_ = declib::TopologicalPairing::signs(*vars.space("m"));
    sign_rho_ = declib::TopologicalPairing::signs(*vars.space("rho"));

    nb_ = std::make_unique<Neighbours>();
    auto& o = *nb_;
    o.C = vars.space("rho");
    try {
        auto ip = declib::InteriorProduct::create(vars.dual_space("m"), o.C, declib::ExtrusionScheme::centered());
        o.F = ip->range();
        o.d = declib::ExteriorDerivative::create(o.F);
        o.ones = std::make_unique<declib::Form>(vars.dual_space("m")->zeros());
        o.ones->fill(1);
        o.avg = ip->fix_left(*o.ones);
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
    o.mask = std::make_unique<declib::Form>(o.F->zeros());
    o.mask->fill(1);
    const auto regions = ctx_->boundary_regions();
    if (!regions.empty()) {
        declib::Form ones = o.F->zeros();
        ones.fill(1);
        declib::boundary_projection(o.F, regions)->apply(ones, *o.mask);
    }
    const PetscInt faces = local_size(o.mask->global_vec());
    for (int b = 0; b < n; ++b) {
        auto e = o.F->from_function(
            [b](std::span<const Real>, std::span<Scalar> v) {
                for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b) ? 1 : 0;
            },
            declib::FieldKind::NMinusOneForm);
        o.axis.push_back(std::make_unique<declib::Form>(o.F->zeros()));
        {
            Read er(e.global_vec()), m(o.mask->global_vec());
            Write ax(o.axis.back()->global_vec());
            for (PetscInt f = 0; f < faces; ++f)
                ax.a[f] = (std::abs(PetscRealPart(er.a[f])) > 0 ? 1.0 : 0.0) * PetscRealPart(m.a[f]);
        }
        // avg^T of the interior faces of axis b: twice the face weight in a cell with two interior faces.
        declib::Form c = o.C->zeros();
        o.avg->apply_transpose(*o.axis.back(), c);
        Real wmax = 0;
        {
            Read ca(c.global_vec());
            for (PetscInt i = 0; i < local_size(c.global_vec()); ++i) wmax = std::max(wmax, std::abs(PetscRealPart(ca.a[i])));
        }
        MPI_Allreduce(MPI_IN_PLACE, &wmax, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
        // On a periodic axis every cell has two interior faces; on a bounded one the interior cells do.
        o.weight.push_back(wmax / 2);
    }
}

void CompressibleEulerHamiltonian::to_energy(State& x) const
{
    const int n = ctx_->dim();
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec());
    Write s(x[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    const Real w = 1 / volume_;
    for (PetscInt c = 0; c < cells; ++c) {
        const Real r = PetscRealPart(rho.a[c]), rh = r * w;
        const Real pr = std::pow(rh, gamma_) * std::exp(PetscRealPart(s.a[c]) / (r * cv_));
        Real m2 = 0;
        for (int a = 0; a < n; ++a) m2 += PetscRealPart(m.a[c * n + a]) * PetscRealPart(m.a[c * n + a]);
        s.a[c] = 0.5 * m2 / r + volume_ * pr / (gamma_ - 1);
    }
}

void CompressibleEulerHamiltonian::energy_rate(const State& x, State& k) const
{
    const int n = ctx_->dim();
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec()), s(x[is_].global_vec()), km(k[im_].global_vec()),
        kr(k[irho_].global_vec());
    Write ks(k[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    const Real w = 1 / volume_, cp = gamma_ * cv_;
    for (PetscInt c = 0; c < cells; ++c) {
        const Real r = PetscRealPart(rho.a[c]), rh = r * w, eta = PetscRealPart(s.a[c]) / r;
        const Real T = std::pow(rh, gamma_) * std::exp(eta / cv_) / (rh * R_);
        Real u2 = 0, um = 0;
        for (int a = 0; a < n; ++a) {
            const Real u = PetscRealPart(m.a[c * n + a]) / r;
            u2 += u * u;
            um += u * PetscRealPart(km.a[c * n + a]);
        }
        const Real B = -0.5 * u2 + (cp - eta) * T;
        ks.a[c] = B * PetscRealPart(kr.a[c]) + um + T * PetscRealPart(ks.a[c]);
    }
}

std::pair<std::size_t, Real> CompressibleEulerHamiltonian::from_energy(State& x, const std::vector<Real>* sigma_min) const
{
    const int n = ctx_->dim();
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec());
    Write s(x[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    const Real w = 1 / volume_;
    std::size_t floored = 0;
    Real added = 0;
    for (PetscInt c = 0; c < cells; ++c) {
        const Real r = PetscRealPart(rho.a[c]), rh = r * w, E = PetscRealPart(s.a[c]);
        if (!(r > 0)) throw Error("compressible-euler: nonpositive density " + std::to_string(rh) + " in energy coordinates");
        Real m2 = 0;
        for (int a = 0; a < n; ++a) m2 += PetscRealPart(m.a[c * n + a]) * PetscRealPart(m.a[c * n + a]);
        const Real internal = (E - 0.5 * m2 / r) * w; // U per unit volume
        const bool positive = internal > 0;
        const Real sE = positive ? r * cv_ * std::log((gamma_ - 1) * internal / std::pow(rh, gamma_))
                                 : -std::numeric_limits<Real>::infinity();
        if (!sigma_min) {
            if (!positive)
                throw Error("compressible-euler: nonpositive internal energy " + std::to_string(internal) +
                            " in energy coordinates (an entropy floor keeps it positive)");
            s.a[c] = sE;
            continue;
        }
        const Real floor = (*sigma_min)[static_cast<std::size_t>(c)] * r;
        if (sE >= floor) {
            s.a[c] = sE;
            continue;
        }
        s.a[c] = floor;
        ++floored;
        const Real U = volume_ * std::pow(rh, gamma_) * std::exp(floor / (r * cv_)) / (gamma_ - 1);
        added += U - (E - 0.5 * m2 / r);
    }
    return {floored, added};
}

void CompressibleEulerHamiltonian::specific_entropy_bound(const State& x, bool local, std::vector<Real>& sigma_min) const
{
    Read rho(x[irho_].global_vec()), s(x[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    sigma_min.resize(static_cast<std::size_t>(cells));
    for (PetscInt c = 0; c < cells; ++c) sigma_min[c] = PetscRealPart(s.a[c]) / PetscRealPart(rho.a[c]);
    if (!local) {
        Real mn = std::numeric_limits<Real>::max();
        for (const Real v : sigma_min) mn = std::min(mn, v);
        MPI_Allreduce(MPI_IN_PLACE, &mn, 1, MPIU_REAL, MPI_MIN, ctx_->comm());
        std::fill(sigma_min.begin(), sigma_min.end(), mn);
        return;
    }
    // Along each axis b the neighbours a = sigma_{c+1}, b = sigma_{c-1} give
    // min(a, b) = (a + b) / 2 - |a - b| / 2, with (a + b) / 2 = sigma_c - (d P_b d^T sigma)_c / 2 and
    // |a - b| = |avg^T(P_b d^T sigma)_c| / w_b, where P_b keeps the interior faces of axis b (a missing
    // neighbour at a boundary counts as the cell itself) and w_b is the weight of a face in avg^T.
    const auto& o = *nb_;
    declib::Form sig = o.C->zeros(), J = o.F->zeros(), Jb = o.F->zeros(), lap = o.C->zeros(), cen = o.C->zeros();
    {
        Write a(sig.global_vec());
        for (PetscInt c = 0; c < cells; ++c) a.a[c] = sigma_min[c];
    }
    o.d->apply_transpose(sig, J);
    for (std::size_t b = 0; b < o.axis.size(); ++b) {
        VecPointwiseMult(Jb.global_vec(), J.global_vec(), o.axis[b]->global_vec());
        o.d->apply(Jb, lap);
        o.avg->apply_transpose(Jb, cen);
        Read l(lap.global_vec()), ce(cen.global_vec()), sg(sig.global_vec());
        for (PetscInt c = 0; c < cells; ++c) {
            const Real mid = PetscRealPart(sg.a[c]) - 0.5 * PetscRealPart(l.a[c]);
            const Real half = 0.5 * std::abs(PetscRealPart(ce.a[c])) / o.weight[b];
            sigma_min[c] = std::min(sigma_min[c], mid - half);
        }
    }
}

Real CompressibleEulerHamiltonian::entropy_density(Real rho, Real p) const
{
    return rho * cv_ * std::log(p / std::pow(rho, gamma_));
}

CompressibleEulerHamiltonian::Parts CompressibleEulerHamiltonian::parts(const State& x) const
{
    const int n = ctx_->dim();
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec()), s(x[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    Parts p;
    Real loc[5] = {0, 0, 0, 0, 0};
    Real mn_rho = std::numeric_limits<Real>::max(), mn_T = mn_rho, mach = 0, speed = 0;
    const Real w = 1 / volume_;
    for (PetscInt c = 0; c < cells; ++c) {
        const Real r = PetscRealPart(rho.a[c]), rh = r * w, sh = PetscRealPart(s.a[c]) * w;
        const Real pr = std::pow(rh, gamma_) * std::exp(sh / (rh * cv_));
        Real m2 = 0, u1 = 0;
        for (int a = 0; a < n; ++a) {
            const Real ma = PetscRealPart(m.a[c * n + a]);
            m2 += ma * ma;
            u1 += std::abs(ma / r);
            loc[2 + a] += ma;
        }
        loc[0] += 0.5 * m2 / r;
        loc[1] += volume_ * pr / (gamma_ - 1);
        const Real T = pr / (rh * R_), cs = std::sqrt(gamma_ * pr / rh);
        mn_rho = std::min(mn_rho, rh);
        mn_T = std::min(mn_T, T);
        mach = std::max(mach, std::sqrt(m2) / r / cs);
        speed = std::max(speed, u1 + cs);
    }
    Real glob[5];
    MPI_Allreduce(loc, glob, 5, MPIU_REAL, MPI_SUM, ctx_->comm());
    MPI_Allreduce(&mn_rho, &p.min_rho, 1, MPIU_REAL, MPI_MIN, ctx_->comm());
    MPI_Allreduce(&mn_T, &p.min_T, 1, MPIU_REAL, MPI_MIN, ctx_->comm());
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
    const Real w = 1 / volume_, cp = gamma_ * cv_;
    for (PetscInt c = 0; c < cells; ++c) {
        const PetscScalar r = rho.a[c], rh = r * w, eta = s.a[c] / r;
        const PetscScalar pr = std::pow(rh, gamma_) * std::exp(eta / cv_);
        const PetscScalar T = pr / (rh * R_);
        PetscScalar u2 = 0;
        for (int a = 0; a < n; ++a) {
            const PetscScalar u = m.a[c * n + a] / r;
            gu.a[c * n + a] = sm.a[c * n + a] * u;
            u2 += u * u;
        }
        gr.a[c] = sr.a[c] * (-0.5 * u2 + (cp - eta) * T);
        gs.a[c] = sr.a[c] * T;
    }
}

void CompressibleEulerHamiltonian::thermodynamics(const State& x, CellThermodynamics& out) const
{
    const int n = ctx_->dim();
    Read m(x[im_].global_vec()), rho(x[irho_].global_vec()), s(x[is_].global_vec());
    const PetscInt cells = local_size(x[irho_].global_vec());
    for (auto* v : {&out.density, &out.temperature, &out.sound_speed2, &out.heat_capacity, &out.pressure, &out.energy})
        v->assign(static_cast<std::size_t>(cells), 0);
    const Real w = 1 / volume_;
    for (PetscInt c = 0; c < cells; ++c) {
        const Real r = PetscRealPart(rho.a[c]), rh = r * w, eta = PetscRealPart(s.a[c]) / r;
        const Real pr = std::pow(rh, gamma_) * std::exp(eta / cv_);
        Real m2 = 0;
        for (int a = 0; a < n; ++a) m2 += PetscRealPart(m.a[c * n + a]) * PetscRealPart(m.a[c * n + a]);
        const auto i = static_cast<std::size_t>(c);
        out.density[i] = rh;
        out.temperature[i] = pr / (rh * R_);
        out.sound_speed2[i] = gamma_ * pr / rh;
        out.heat_capacity[i] = rh * cv_;
        out.pressure[i] = pr;
        out.energy[i] = 0.5 * m2 / r * w + pr / (gamma_ - 1);
    }
}

Real CompressibleEulerHamiltonian::max_wavespeed(const State& x) const { return parts(x).speed; }

void CompressibleEulerHamiltonian::statistics(const State& x, StatsRow& row) const
{
    const Parts p = parts(x);
    row.add("kinetic_energy", p.kinetic);
    row.add("internal_energy", p.internal);
    row.add("min_rho", p.min_rho);
    row.add("min_T", p.min_T);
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
        if (var == is_)
            return out.space().from_function(
                [this, &rho, &p](std::span<const Real> x, std::span<Scalar> v) { v[0] = entropy_density(rho(x), p(x)); });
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
