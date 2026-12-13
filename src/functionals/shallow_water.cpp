#include "gemina/functionals/shallow_water.hpp"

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
    if (ierr) throw Error("thermal-shallow-water: PETSc error");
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

ThermalShallowWaterHamiltonian::ThermalShallowWaterHamiltonian(std::shared_ptr<const DecContext> ctx,
                                                               const Config& block, bool moist)
    : ctx_(std::move(ctx)), path_(block.path()), moist_(moist)
{
    block.expect_keys({"type", "topography"});
    if (ctx_->dim() > 2)
        throw ConfigError(block.path(), "shallow water needs dim 1 or 2, the mesh has dim " + std::to_string(ctx_->dim()));
    topography_ = block.child_or_empty("topography");
    if (!topography_.is_null() && topography_.is_map()) (void)make_scalar_field(topography_, *ctx_); // validate now
    else if (!topography_.is_null()) (void)topography_.as<Real>();
}

ThermalShallowWaterHamiltonian::~ThermalShallowWaterHamiltonian()
{
    if (sign_m_) VecDestroy(&sign_m_);
    if (sign_h_) VecDestroy(&sign_h_);
}

std::vector<StateVariable> ThermalShallowWaterHamiltonian::variables() const
{
    const int n = ctx_->dim();
    const declib::FormType density{n, declib::Orientation::Twisted, declib::Bundle::scalar()};
    std::vector<StateVariable> v;
    v.push_back({"h", density, Role::Active, "B_h", ""});
    v.push_back({"S", density, Role::Active, "B_S", ""});
    if (moist_)
        for (const char* q : {"Qv", "Qc", "Qr"}) v.push_back({q, density, Role::Inactive, "", ""});
    return v;
}

void ThermalShallowWaterHamiltonian::bind(const VariableSet& vars)
{
    const int n = ctx_->dim();
    im_ = vars.index("m");
    ih_ = vars.index("h");
    iS_ = vars.index("S");
    names_.clear();
    for (std::size_t i = 0; i < vars.size(); ++i) names_.push_back(vars[i].name);
    const auto hspace = vars.space("h");
    if (!(vars[iS_].type == vars[ih_].type))
        throw ConfigError(path_, "h and S must be forms of the same type");
    if (vars.space("m")->local_size() != hspace->local_size() * static_cast<std::size_t>(n))
        throw ConfigError(path_, "m and h do not share their cells (use mesh.grid_mapping: twisted-on-primal)");
    const auto centers = hspace->dual_space();

    // 1/|cell|: the Hodge star of the n-form whose cell integrals are 1.
    declib::Form ones = hspace->zeros();
    ones.fill(1);
    inv_vol_ = std::make_unique<declib::Form>(centers->zeros());
    declib::HodgeStar::create(hspace)->apply(ones, *inv_vol_);

    if (topography_.is_null()) {
        b_ = std::make_unique<declib::Form>(centers->zeros());
    } else if (topography_.is_map()) {
        auto prof = make_scalar_field(topography_, *ctx_);
        const ScalarField* p = prof.get();
        b_ = std::make_unique<declib::Form>(
            centers->from_function([p](std::span<const Real> x, std::span<Scalar> v) { v[0] = (*p)(x); }));
    } else {
        b_ = std::make_unique<declib::Form>(centers->zeros());
        b_->fill(topography_.as<Real>());
    }
    // The graph's coefficients in the layout of h, and the per-cell maps between m and h.
    half_inv_vol_h_ = std::make_unique<declib::Form>(hspace->zeros());
    check(VecAXPY(half_inv_vol_h_->global_vec(), 0.5, inv_vol_->global_vec()));
    b_h_ = std::make_unique<declib::Form>(hspace->zeros());
    check(VecCopy(b_->global_vec(), b_h_->global_vec()));
    const std::vector<Scalar> unit(static_cast<std::size_t>(n), 1);
    fiber_sum_ = declib::fiber_map(vars.space("m"), hspace, unit);
    fiber_copy_ = declib::fiber_map(hspace, vars.space("m"), unit);
    sign_m_ = declib::TopologicalPairing::signs(*vars.space("m"));
    sign_h_ = declib::TopologicalPairing::signs(*hspace);
}

ThermalShallowWaterHamiltonian::Parts ThermalShallowWaterHamiltonian::parts(const State& x) const
{
    const int n = ctx_->dim();
    Read m(x[im_].global_vec()), h(x[ih_].global_vec()), S(x[iS_].global_vec()), b(b_->global_vec()),
        iv(inv_vol_->global_vec());
    const PetscInt cells = local_size(x[ih_].global_vec());
    Parts p;
    Real loc[2] = {0, 0};
    Real mn = std::numeric_limits<Real>::max(), mx = std::numeric_limits<Real>::lowest(), speed = 0;
    for (PetscInt c = 0; c < cells; ++c) {
        const Real H = PetscRealPart(h.a[c]), Sc = PetscRealPart(S.a[c]), w = PetscRealPart(iv.a[c]);
        Real m2 = 0, u1 = 0;
        for (int a = 0; a < n; ++a) {
            const Real ma = PetscRealPart(m.a[c * n + a]);
            m2 += ma * ma;
            u1 += std::abs(ma / H);
        }
        loc[0] += 0.5 * m2 / H;
        loc[1] += 0.5 * H * Sc * w + Sc * PetscRealPart(b.a[c]);
        mn = std::min(mn, H * w);
        mx = std::max(mx, H * w);
        speed = std::max(speed, u1 + std::sqrt(std::max<Real>(0, Sc * w)));
    }
    Real glob[2];
    MPI_Allreduce(loc, glob, 2, MPIU_REAL, MPI_SUM, ctx_->comm());
    MPI_Allreduce(&mn, &p.min_h, 1, MPIU_REAL, MPI_MIN, ctx_->comm());
    MPI_Allreduce(&mx, &p.max_h, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
    MPI_Allreduce(&speed, &p.speed, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
    p.kinetic = glob[0];
    p.potential = glob[1];
    return p;
}

std::optional<declib::ScalarExpr> ThermalShallowWaterHamiltonian::expression(const StateExprs& x) const
{
    namespace vw = declib::valuewise;
    const declib::Expr& m = x.at(im_);
    const declib::Expr& h = x.at(ih_);
    const declib::Expr& S = x.at(iS_);
    // Kinetic: 1/2 sum_c sum_a m_ca^2 / h_c. Potential: sum_c S_c (h_c / (2|c|) + b_c).
    const declib::Expr kinetic = (*fiber_sum_)(vw::divide(vw::multiply(m, m), (*fiber_copy_)(h)));
    const declib::Expr potential =
        vw::multiply(S, vw::multiply(h, declib::Expr::constant(half_inv_vol_h_->copy(), "1/(2|c|)")) +
                            declib::Expr::constant(b_h_->copy(), "b"));
    return 0.5 * declib::sum_of(kinetic) + declib::sum_of(potential);
}

Real ThermalShallowWaterHamiltonian::value(const State& x) const
{
    const Parts p = parts(x);
    return p.kinetic + p.potential;
}

void ThermalShallowWaterHamiltonian::gradient(const State& x, Gradient& g) const
{
    const int n = ctx_->dim();
    g.fill(0);
    Read m(x[im_].global_vec()), h(x[ih_].global_vec()), S(x[iS_].global_vec()), b(b_->global_vec()),
        iv(inv_vol_->global_vec()), sm(sign_m_), sh(sign_h_);
    Write gu(g[im_].global_vec()), gh(g[ih_].global_vec()), gS(g[iS_].global_vec());
    const PetscInt cells = local_size(x[ih_].global_vec());
    for (PetscInt c = 0; c < cells; ++c) {
        const PetscScalar H = h.a[c], w = iv.a[c];
        PetscScalar u2 = 0;
        for (int a = 0; a < n; ++a) {
            const PetscScalar u = m.a[c * n + a] / H;
            gu.a[c * n + a] = sm.a[c * n + a] * u;
            u2 += u * u;
        }
        gh.a[c] = sh.a[c] * (-0.5 * u2 + 0.5 * S.a[c] * w);
        gS.a[c] = sh.a[c] * (0.5 * H * w + b.a[c]);
    }
}

Real ThermalShallowWaterHamiltonian::max_wavespeed(const State& x) const { return parts(x).speed; }

void ThermalShallowWaterHamiltonian::statistics(const State& x, StatsRow& row) const
{
    const Parts p = parts(x);
    row.add("kinetic_energy", p.kinetic);
    row.add("potential_energy", p.potential);
    row.add("min_h", p.min_h);
    row.add("max_h", p.max_h);
}

bool ThermalShallowWaterHamiltonian::discretize(std::size_t var, const InitialCondition& ic, Real t,
                                                declib::Form& out) const
{
    if (t > 0 && !ic.has_exact_solution()) return false;
    if (var != im_) {
        // Scalars (h, S, the water densities, tracers): cell integrals of the density, at t > 0 from the
        // initial condition's exact solution.
        InitialCondition::ScalarFunction f;
        if (var >= names_.size() || !ic.scalar_at(names_[var], t, f)) return false;
        struct Field final : ScalarField {
            const InitialCondition::ScalarFunction* f;
            Real operator()(std::span<const Real> x) const override { return (*f)(x); }
        } field;
        field.f = &f;
        discretize_scalar(field, out, "initial-conditions");
        return true;
    }
    const ScalarField* h = ic.scalar("h");
    InitialCondition::VectorFunction u;
    if (!h || !ic.vector_field("u", t, u)) {
        if (t > 0) return false;
        throw ConfigError("initial-conditions", "shallow water needs the scalar 'h' and the vector field 'u'");
    }
    const int n = ctx_->dim();
    declib::Form g = out.space().from_function([h, &u, n](std::span<const Real> x, std::span<Scalar> v) {
        u(x, v);
        const Real hx = (*h)(x);
        for (int a = 0; a < n; ++a) v[a] *= hx;
    });
    out.fill(0).axpy(1, g);
    return true;
}

} // namespace gemina
