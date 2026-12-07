#include "gemina/brackets/graph_viscosity.hpp"

#include <algorithm>
#include <cmath>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("graph-viscosity: PETSc error");
}

struct Read {
    Vec v;
    const PetscScalar* a = nullptr;
    explicit Read(Vec vec) : v(vec) { check(VecGetArrayRead(v, &a)); }
    explicit Read(const declib::Form& f) : Read(f.global_vec()) {}
    ~Read() { VecRestoreArrayRead(v, &a); }
};

struct Write {
    Vec v;
    PetscScalar* a = nullptr;
    explicit Write(Vec vec) : v(vec) { check(VecGetArray(v, &a)); }
    explicit Write(declib::Form& f) : Write(f.global_vec()) {}
    ~Write() { VecRestoreArray(v, &a); }
};

PetscInt local_size(const declib::Form& f)
{
    PetscInt n;
    check(VecGetLocalSize(f.global_vec(), &n));
    return n;
}

} // namespace

struct GraphViscosity::Ops {
    int n = 1;
    int nc = 3; // components of U: rho, m (n), E
    Real h = 1, volume = 1;
    PetscInt cells = 0, faces = 0;
    declib::SpacePtr C, F;
    declib::OpPtr d, avg;
    std::unique_ptr<declib::Form> ones, avg_den, mask, wface;
    Vec sign_m = nullptr, sign_rho = nullptr;
    // Frozen by prepare(): cell values of u, B_rho, T, lambda; per face and component the jump [U];
    // per face the weight W_f / (-[v] . [U]) (zero where the jump vanishes).
    std::vector<Real> u, B, T, lam;
    std::vector<Real> dU, scale;
    std::unique_ptr<declib::Form> c1, f1;

    ~Ops()
    {
        if (sign_m) VecDestroy(&sign_m);
        if (sign_rho) VecDestroy(&sign_rho);
    }

    /// Jumps d^T q of the cell values @p value into the face vector @p out.
    template <class Fn>
    void jumps(Fn value, std::vector<Real>& out) const
    {
        {
            Write a(*c1);
            for (PetscInt c = 0; c < cells; ++c) a.a[c] = value(c);
        }
        d->apply_transpose(*c1, *f1);
        Read j(*f1);
        out.resize(static_cast<std::size_t>(faces));
        for (PetscInt f = 0; f < faces; ++f) out[f] = PetscRealPart(j.a[f]);
    }
    /// The larger of the two cell values on every face, from the face mean and mean square.
    template <class Fn>
    void face_max(Fn value, std::vector<Real>& out) const
    {
        auto mean = [&](auto v, std::vector<Real>& o) {
            {
                Write a(*c1);
                for (PetscInt c = 0; c < cells; ++c) a.a[c] = volume * v(c);
            }
            avg->apply(*c1, *f1);
            VecPointwiseDivide(f1->global_vec(), f1->global_vec(), avg_den->global_vec());
            Read r(*f1);
            o.resize(static_cast<std::size_t>(faces));
            for (PetscInt f = 0; f < faces; ++f) o[f] = PetscRealPart(r.a[f]);
        };
        std::vector<Real> m1, m2;
        mean(value, m1);
        mean([&](PetscInt c) { const Real x = value(c); return x * x; }, m2);
        out.resize(static_cast<std::size_t>(faces));
        for (PetscInt f = 0; f < faces; ++f) out[f] = m1[f] + std::sqrt(std::max<Real>(0, m2[f] - m1[f] * m1[f]));
    }
};

GraphViscosity::GraphViscosity(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "c_max"});
    c_max_ = block.get<Real>("c_max", 0.5);
    if (!(c_max_ >= 0)) throw ConfigError(block.path() + ".c_max", "must be nonnegative");
}

GraphViscosity::~GraphViscosity() = default;

void GraphViscosity::bind(const VariableSet& vars, const Hamiltonian& H)
{
    fluid_ = dynamic_cast<const FluidHamiltonian*>(&H);
    if (!fluid_) throw ConfigError(path_, "needs a fluid Hamiltonian with a mass and an entropy density (compressible-euler)");
    if (!vars.contains("m")) throw ConfigError(path_, "needs the momentum m of the lie-poisson bracket");
    const int n = ctx_->dim();
    im_ = vars.index("m");
    irho_ = vars.index(fluid_->mass_variable());
    is_ = vars.index(fluid_->entropy_variable());
    ops_ = std::make_unique<Ops>();
    auto& o = *ops_;
    o.n = n;
    o.nc = n + 2;
    o.C = vars.space(fluid_->mass_variable());
    if (vars.space("m")->local_size() != o.C->local_size() * static_cast<std::size_t>(n))
        throw ConfigError(path_, "m and the densities do not share their cells (use twisted-on-primal)");
    for (int a = 0; a < n; ++a) o.volume *= ctx_->spacing(a);
    o.h = ctx_->min_spacing();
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
    o.cells = static_cast<PetscInt>(o.C->local_size());
    {
        declib::Form vol = o.C->zeros();
        vol.fill(o.volume);
        o.avg_den = std::make_unique<declib::Form>(o.F->zeros());
        o.avg->apply(vol, *o.avg_den);
    }
    o.faces = local_size(*o.avg_den);
    o.mask = std::make_unique<declib::Form>(o.F->zeros());
    o.mask->fill(1);
    const auto regions = ctx_->boundary_regions();
    if (!regions.empty()) {
        declib::Form ones = o.F->zeros();
        ones.fill(1);
        declib::boundary_projection(o.F, regions)->apply(ones, *o.mask);
    }
    o.wface = std::make_unique<declib::Form>(o.F->zeros());
    for (int b = 0; b < n; ++b) {
        auto e = o.F->from_function(
            [b](std::span<const Real>, std::span<Scalar> v) {
                for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b) ? 1 : 0;
            },
            declib::FieldKind::NMinusOneForm);
        Read er(e);
        Write w(*o.wface);
        for (PetscInt f = 0; f < o.faces; ++f) w.a[f] += std::abs(PetscRealPart(er.a[f])) / ctx_->spacing(b);
    }
    o.sign_m = declib::TopologicalPairing::signs(*vars.space("m"));
    o.sign_rho = declib::TopologicalPairing::signs(*o.C);
    o.c1 = std::make_unique<declib::Form>(o.C->zeros());
    o.f1 = std::make_unique<declib::Form>(o.F->zeros());
}

void GraphViscosity::prepare(const State& x, const Gradient& dH, const State&) const
{
    auto& o = *ops_;
    const int n = o.n, nc = o.nc;
    const PetscInt N = o.cells;
    CellThermodynamics th;
    fluid_->thermodynamics(x, th);
    o.u.assign(static_cast<std::size_t>(N * n), 0);
    o.B.assign(static_cast<std::size_t>(N), 0);
    o.T.assign(static_cast<std::size_t>(N), 0);
    o.lam.assign(static_cast<std::size_t>(N), 0);
    std::vector<Real> mom(static_cast<std::size_t>(N * n));
    {
        Read gm(dH[im_]), gr(dH[irho_]), gs(dH[is_]), sm(o.sign_m), sr(o.sign_rho), xm(x[im_]);
        for (PetscInt c = 0; c < N; ++c) {
            Real u2 = 0;
            for (int a = 0; a < n; ++a) {
                const Real ua = PetscRealPart(sm.a[c * n + a] * gm.a[c * n + a]);
                o.u[c * n + a] = ua;
                u2 += ua * ua;
                mom[c * n + a] = PetscRealPart(xm.a[c * n + a]) / o.volume;
            }
            o.T[c] = PetscRealPart(sr.a[c] * gs.a[c]);
            if (!(o.T[c] > 0)) throw Error("graph-viscosity: nonpositive temperature " + std::to_string(o.T[c]));
            o.B[c] = PetscRealPart(sr.a[c] * gr.a[c]);
            o.lam[c] = std::sqrt(u2) + std::sqrt(std::max<Real>(0, th.sound_speed2[c]));
        }
    }
    // Jumps of U and of the entropy variables v = (-B, -u, 1) / T.
    o.dU.assign(static_cast<std::size_t>(o.faces * nc), 0);
    std::vector<Real> j, dv_dot(static_cast<std::size_t>(o.faces), 0), dv_abs(static_cast<std::size_t>(o.faces), 0);
    auto add = [&](int k, auto Uval, auto vval) {
        o.jumps(Uval, j);
        for (PetscInt f = 0; f < o.faces; ++f) o.dU[f * nc + k] = j[f];
        std::vector<Real> jv;
        o.jumps(vval, jv);
        for (PetscInt f = 0; f < o.faces; ++f) {
            dv_dot[f] += jv[f] * j[f];
            dv_abs[f] += std::abs(jv[f] * j[f]);
        }
    };
    add(0, [&](PetscInt c) { return th.density[c]; }, [&](PetscInt c) { return -o.B[c] / o.T[c]; });
    for (int a = 0; a < n; ++a)
        add(1 + a, [&](PetscInt c) { return mom[c * n + a]; }, [&](PetscInt c) { return -o.u[c * n + a] / o.T[c]; });
    add(nc - 1, [&](PetscInt c) { return th.energy[c]; }, [&](PetscInt c) { return 1 / o.T[c]; });
    std::vector<Real> lamf;
    o.face_max([&](PetscInt c) { return o.lam[c]; }, lamf);
    o.scale.assign(static_cast<std::size_t>(o.faces), 0);
    max_nu_ = 0;
    {
        Read m(*o.mask), w(*o.wface);
        for (PetscInt f = 0; f < o.faces; ++f) {
            const Real nu = c_max_ * o.h * lamf[f];
            if (PetscRealPart(m.a[f]) != 0) max_nu_ = std::max(max_nu_, nu);
            const Real W = PetscRealPart(m.a[f] * w.a[f]) * nu;
            // -[v] . [U] > 0 by concavity. Where it is lost to cancellation (jumps at round-off, so that
            // apply() could not reproduce it from its own w(G)) the face carries no flux.
            const Real q = -dv_dot[f];
            if (W > 0 && q > 1e-8 * dv_abs[f] && q > 1e-200) o.scale[f] = W / q;
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, &max_nu_, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
}

void GraphViscosity::apply(const State&, const Gradient&, const Gradient& G, State& xdot) const
{
    auto& o = *ops_;
    const int n = o.n, nc = o.nc;
    const PetscInt N = o.cells;
    std::vector<Real> gr(static_cast<std::size_t>(N)), gs(static_cast<std::size_t>(N)), gm(static_cast<std::size_t>(N * n));
    {
        Read a(G[irho_]), b(G[is_]), c(G[im_]), sm(o.sign_m), sr(o.sign_rho);
        for (PetscInt i = 0; i < N; ++i) {
            gr[i] = PetscRealPart(sr.a[i] * a.a[i]);
            gs[i] = PetscRealPart(sr.a[i] * b.a[i]);
        }
        for (PetscInt i = 0; i < N * n; ++i) gm[i] = PetscRealPart(sm.a[i] * c.a[i]);
    }
    // [w(G)] . [U] per face, with w(a) = (a_rho - B a_s / T, a_m - u a_s / T, a_s / T).
    std::vector<Real> proj(static_cast<std::size_t>(o.faces), 0), j;
    auto dot = [&](int k, auto wval) {
        o.jumps(wval, j);
        for (PetscInt f = 0; f < o.faces; ++f) proj[f] += j[f] * o.dU[f * nc + k];
    };
    dot(0, [&](PetscInt c) { return gr[c] - o.B[c] * gs[c] / o.T[c]; });
    for (int a = 0; a < n; ++a) dot(1 + a, [&](PetscInt c) { return gm[c * n + a] - o.u[c * n + a] * gs[c] / o.T[c]; });
    dot(nc - 1, [&](PetscInt c) { return gs[c] / o.T[c]; });
    // Y_f = L_f [w(G)]_f = scale_f [U]_f ([U]_f . [w(G)]_f); the tendency of U is d Y.
    std::vector<std::vector<Real>> R(static_cast<std::size_t>(nc), std::vector<Real>(static_cast<std::size_t>(N)));
    for (int k = 0; k < nc; ++k) {
        {
            Write y(*o.f1);
            for (PetscInt f = 0; f < o.faces; ++f) y.a[f] = (o.scale[f] * proj[f]) * o.dU[f * nc + k];
        }
        o.d->apply(*o.f1, *o.c1);
        Read z(*o.c1);
        for (PetscInt c = 0; c < N; ++c) R[k][c] = PetscRealPart(z.a[c]);
    }
    Write xr(xdot[irho_]), xs(xdot[is_]), xm(xdot[im_]);
    for (PetscInt c = 0; c < N; ++c) {
        Real um = 0;
        for (int a = 0; a < n; ++a) {
            xm.a[c * n + a] += R[1 + a][c];
            um += o.u[c * n + a] * R[1 + a][c];
        }
        xr.a[c] += R[0][c];
        xs.a[c] += (R[nc - 1][c] - um - o.B[c] * R[0][c]) / o.T[c];
    }
}

void GraphViscosity::statistics(const State&, StatsRow& row) const { row.add("max_viscosity", max_nu_); }

} // namespace gemina
