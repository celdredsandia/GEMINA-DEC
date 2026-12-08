#include "gemina/brackets/entropy_dissipation.hpp"

#include <algorithm>
#include <cmath>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/models/prescribed_advection.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("entropy-dissipation: PETSc error");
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

struct EntropyDissipation::Ops {
    int n = 1, K = 3; // K = n + 2 conservative components
    Real volume = 1, eps = 1e-6;
    bool weno = true;
    PetscInt cells = 0, faces = 0;
    declib::SpacePtr C, U, F;
    declib::OpPtr d, avg; // F -> C; C -> F (|f| x face mean)
    std::unique_ptr<declib::Form> ones_u, vol, area, mask;
    std::vector<std::unique_ptr<declib::Form>> axis; // 1 on the faces normal to axis b
    std::unique_ptr<declib::Form> c1, c2, f1, f2, f3, f4;
    Vec sign_c = nullptr, sign_m = nullptr;
    // Frozen by prepare().
    std::vector<Real> B, T, u;              // per cell
    std::vector<Real> W;                    // per face, K x K
    std::vector<std::vector<Real>> al, be;  // per component, per face: w0 + w0', w0' - w0

    ~Ops()
    {
        if (sign_c) VecDestroy(&sign_c);
        if (sign_m) VecDestroy(&sign_m);
    }

    /// Face means of the point values in the cell form @p cell.
    void mean(const declib::Form& cell, declib::Form& face) const
    {
        c2->fill(0).axpy(volume, cell);
        avg->apply(*c2, face);
        VecPointwiseDivide(face.global_vec(), face.global_vec(), area->global_vec());
    }
    /// The transpose of mean().
    void mean_transpose(const declib::Form& face, declib::Form& cell) const
    {
        VecPointwiseDivide(f4->global_vec(), face.global_vec(), area->global_vec());
        avg->apply_transpose(*f4, cell);
        cell.scale(volume);
    }
    void load(const std::vector<Real>& q, declib::Form& cell) const
    {
        Write c(cell);
        for (PetscInt i = 0; i < cells; ++i) c.a[i] = q[static_cast<std::size_t>(i)];
    }
    /// Jumps of the cell values @p q on the interior faces.
    void jumps(const std::vector<Real>& q, declib::Form& J) const
    {
        load(q, *c1);
        d->apply_transpose(*c1, J);
        VecPointwiseMult(J.global_vec(), J.global_vec(), mask->global_vec());
    }
    /// On the faces normal to axis @p b, j_- + j_+ (@p P) and +-(j_+ - j_-) (@p Q), the jumps on the
    /// neighbouring faces along b, from the jumps @p J: with S = mean^T(J_b), P = 4 mean(S) - 2 J_b
    /// and Q = 2 [S].
    void neighbours(int b, const declib::Form& J, declib::Form& P, declib::Form& Q) const
    {
        VecPointwiseMult(f3->global_vec(), J.global_vec(), axis[b]->global_vec());
        mean_transpose(*f3, *c1);
        mean(*c1, P);
        VecScale(P.global_vec(), 4);
        VecAXPY(P.global_vec(), -2, f3->global_vec());
        d->apply_transpose(*c1, Q);
        VecScale(Q.global_vec(), 2);
        VecPointwiseMult(P.global_vec(), P.global_vec(), axis[b]->global_vec());
        VecPointwiseMult(Q.global_vec(), Q.global_vec(), axis[b]->global_vec());
    }
    /// The reconstructed jumps of component @p k of the cell values @p q: the plain jumps, or WENO3's
    /// q_R - q_L = sum_b [al (J_b - mean mean^T J_b) - be / 2 [mean^T J_b]] on the faces normal to b.
    void jump(std::size_t k, const std::vector<Real>& q, std::vector<Real>& out) const
    {
        declib::Form J = F->zeros();
        jumps(q, J);
        out.assign(static_cast<std::size_t>(faces), 0);
        if (!weno) {
            Read a(J);
            for (PetscInt f = 0; f < faces; ++f) out[static_cast<std::size_t>(f)] = PetscRealPart(a.a[f]);
            return;
        }
        declib::Form MM = F->zeros(), DM = F->zeros();
        for (int b = 0; b < n; ++b) {
            VecPointwiseMult(f3->global_vec(), J.global_vec(), axis[b]->global_vec());
            mean_transpose(*f3, *c1);
            mean(*c1, MM);
            d->apply_transpose(*c1, DM);
            Read jb(*f3), mm(MM), dm(DM), ax(*axis[b]);
            for (PetscInt f = 0; f < faces; ++f) {
                if (PetscRealPart(ax.a[f]) == 0) continue;
                const auto i = static_cast<std::size_t>(f);
                out[i] += al[k][i] * PetscRealPart(jb.a[f] - mm.a[f]) - 0.5 * be[k][i] * PetscRealPart(dm.a[f]);
            }
        }
        Read m(*mask);
        for (PetscInt f = 0; f < faces; ++f) out[static_cast<std::size_t>(f)] *= PetscRealPart(m.a[f]);
    }
    /// The transpose of jump().
    void jump_transpose(std::size_t k, const std::vector<Real>& y, std::vector<Real>& out) const
    {
        declib::Form G = F->zeros();
        if (!weno) {
            Write g(G);
            for (PetscInt f = 0; f < faces; ++f) g.a[f] = y[static_cast<std::size_t>(f)];
        } else {
            declib::Form Ya = F->zeros(), Yb = F->zeros(), T1 = F->zeros();
            for (int b = 0; b < n; ++b) {
                {
                    Write ya(Ya), yb(Yb);
                    Read ax(*axis[b]), m(*mask);
                    for (PetscInt f = 0; f < faces; ++f) {
                        const auto i = static_cast<std::size_t>(f);
                        const Real w = PetscRealPart(ax.a[f] * m.a[f]) * y[i];
                        ya.a[f] = al[k][i] * w;
                        yb.a[f] = -0.5 * be[k][i] * w;
                    }
                }
                // (al J_b - al mean mean^T J_b - be/2 d^T mean^T J_b)^T: J_b-part of al y - mean mean^T(al y) - mean d(be/2 y).
                mean_transpose(Ya, *c1);
                mean(*c1, T1);
                d->apply(Yb, *c1);
                mean(*c1, *f3);
                Read ya(Ya), t1(T1), t2(*f3), ax(*axis[b]);
                Write g(G);
                for (PetscInt f = 0; f < faces; ++f) g.a[f] += ax.a[f] * (ya.a[f] - t1.a[f] + t2.a[f]);
            }
        }
        VecPointwiseMult(G.global_vec(), G.global_vec(), mask->global_vec());
        d->apply(G, *c1);
        Read a(*c1);
        out.resize(static_cast<std::size_t>(cells));
        for (PetscInt i = 0; i < cells; ++i) out[static_cast<std::size_t>(i)] = PetscRealPart(a.a[i]);
    }
    /// Face means and half the absolute jump of cell values.
    void mean_and_spread(const std::vector<Real>& q, std::vector<Real>& m, std::vector<Real>* spread) const
    {
        load(q, *c1);
        mean(*c1, *f1);
        {
            Read a(*f1);
            m.resize(static_cast<std::size_t>(faces));
            for (PetscInt f = 0; f < faces; ++f) m[static_cast<std::size_t>(f)] = PetscRealPart(a.a[f]);
        }
        if (!spread) return;
        d->apply_transpose(*c1, *f1);
        Read a(*f1);
        spread->resize(static_cast<std::size_t>(faces));
        for (PetscInt f = 0; f < faces; ++f) (*spread)[static_cast<std::size_t>(f)] = 0.5 * std::abs(PetscRealPart(a.a[f]));
    }
};

EntropyDissipation::EntropyDissipation(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "reconstruction", "coefficient", "weno_epsilon"});
    const auto rec = block.get<std::string>("reconstruction", "weno3");
    if (rec == "weno3") weno_ = true;
    else if (rec == "jump") weno_ = false;
    else throw ConfigError(block.child("reconstruction").path(), "must be jump or weno3");
    coefficient_ = block.get<Real>("coefficient", 1.0);
    if (!(coefficient_ >= 0)) throw ConfigError(block.path() + ".coefficient", "must be nonnegative");
    eps_ = block.get<Real>("weno_epsilon", 1e-6);
    if (!(eps_ > 0)) throw ConfigError(block.path() + ".weno_epsilon", "must be positive");
}

EntropyDissipation::~EntropyDissipation() = default;

void EntropyDissipation::bind(const VariableSet& vars, const Hamiltonian& H)
{
    fluid_ = dynamic_cast<const FluidHamiltonian*>(&H);
    if (!fluid_) throw ConfigError(path_, "needs a fluid Hamiltonian with a mass and an entropy density (compressible-euler)");
    Real gamma, R;
    ideal_ = fluid_->ideal_gas(gamma, R);
    if (!vars.contains("m")) throw ConfigError(path_, "needs the momentum m of the lie-poisson bracket");
    im_ = vars.index("m");
    irho_ = vars.index(fluid_->mass_variable());
    is_ = vars.index(fluid_->entropy_variable());
    ops_ = std::make_unique<Ops>();
    auto& o = *ops_;
    o.n = ctx_->dim();
    o.K = o.n + 2;
    o.weno = weno_;
    o.eps = eps_;
    o.C = vars.space(fluid_->mass_variable());
    o.U = vars.dual_space("m");
    if (vars.space("m")->local_size() != o.C->local_size() * static_cast<std::size_t>(o.n))
        throw ConfigError(path_, "m and the densities do not share their cells (use twisted-on-primal)");
    o.volume = 1;
    for (int a = 0; a < o.n; ++a) o.volume *= ctx_->spacing(a);
    try {
        const auto cen = declib::InteriorProduct::create(o.U, o.C, declib::ExtrusionScheme::centered());
        o.F = cen->range();
        o.d = declib::ExteriorDerivative::create(o.F);
        o.ones_u = std::make_unique<declib::Form>(o.U->zeros()); // fix_left() holds it by reference
        o.ones_u->fill(1);
        o.avg = cen->fix_left(*o.ones_u);
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
    o.cells = static_cast<PetscInt>(o.C->local_size());
    o.vol = std::make_unique<declib::Form>(o.C->zeros());
    o.vol->fill(o.volume);
    o.area = std::make_unique<declib::Form>(o.F->zeros());
    o.avg->apply(*o.vol, *o.area);
    o.faces = local_size(*o.area);
    o.mask = std::make_unique<declib::Form>(o.F->zeros());
    o.mask->fill(1);
    const auto regions = ctx_->boundary_regions();
    if (!regions.empty()) {
        declib::Form ones = o.F->zeros();
        ones.fill(1);
        declib::boundary_projection(o.F, regions)->apply(ones, *o.mask);
    }
    for (int b = 0; b < o.n; ++b) {
        auto e = o.F->from_function(
            [b](std::span<const Real>, std::span<Scalar> v) {
                for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b) ? 1 : 0;
            },
            declib::FieldKind::NMinusOneForm);
        o.axis.push_back(std::make_unique<declib::Form>(o.F->zeros()));
        Read er(e);
        Write ax(*o.axis.back());
        for (PetscInt f = 0; f < o.faces; ++f) ax.a[f] = std::abs(PetscRealPart(er.a[f])) > 0 ? 1 : 0;
    }
    for (auto* f : {&o.f1, &o.f2, &o.f3, &o.f4}) *f = std::make_unique<declib::Form>(o.F->zeros());
    for (auto* f : {&o.c1, &o.c2}) *f = std::make_unique<declib::Form>(o.C->zeros());
    o.sign_c = declib::TopologicalPairing::signs(*o.C);
    o.sign_m = declib::TopologicalPairing::signs(*vars.space("m"));
}

void EntropyDissipation::prepare(const State& x, const Gradient& dH, const State&) const
{
    auto& o = *ops_;
    const int n = o.n, K = o.K;
    const PetscInt N = o.cells;
    CellThermodynamics th;
    fluid_->thermodynamics(x, th);
    o.B.assign(static_cast<std::size_t>(N), 0);
    o.T.assign(static_cast<std::size_t>(N), 0);
    o.u.assign(static_cast<std::size_t>(N * n), 0);
    {
        Read gm(dH[im_]), gr(dH[irho_]), gs(dH[is_]), sm(o.sign_m), sc(o.sign_c);
        for (PetscInt c = 0; c < N; ++c) {
            o.B[c] = PetscRealPart(sc.a[c] * gr.a[c]);
            o.T[c] = PetscRealPart(sc.a[c] * gs.a[c]);
            if (!(o.T[c] > 0)) throw Error("entropy-dissipation: nonpositive temperature " + std::to_string(o.T[c]));
            for (int a = 0; a < n; ++a) o.u[c * n + a] = PetscRealPart(sm.a[c * n + a] * gm.a[c * n + a]);
        }
    }
    // WENO3 weights of each component of the entropy variables v = (-B / T, -u / T, 1 / T): on a face
    // with jump j and neighbouring jumps j_-, j_+ along its axis, w0 = a0 / (a0 + a1) with
    // a0 = (1/3) / (eps + j_-^2)^2, a1 = (2/3) / (eps + j^2)^2 (the left state), and w0' the same with j_+.
    if (o.weno) {
        o.al.assign(static_cast<std::size_t>(K), std::vector<Real>(static_cast<std::size_t>(o.faces), 0));
        o.be = o.al;
        declib::Form J = o.F->zeros(), P = o.F->zeros(), Q = o.F->zeros();
        std::vector<Real> v(static_cast<std::size_t>(N));
        for (int k = 0; k < K; ++k) {
            Real vmax = 0;
            for (PetscInt c = 0; c < N; ++c) {
                v[c] = k == 0 ? -o.B[c] / o.T[c] : k == K - 1 ? 1 / o.T[c] : -o.u[c * n + k - 1] / o.T[c];
                vmax = std::max(vmax, std::abs(v[c]));
            }
            MPI_Allreduce(MPI_IN_PLACE, &vmax, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
            const Real eps = o.eps * (vmax > 0 ? vmax * vmax : 1);
            o.jumps(v, J);
            for (int b = 0; b < n; ++b) {
                o.neighbours(b, J, P, Q);
                Read jj(J), pp(P), qq(Q), ax(*o.axis[b]);
                for (PetscInt f = 0; f < o.faces; ++f) {
                    if (PetscRealPart(ax.a[f]) == 0) continue;
                    const Real j = PetscRealPart(jj.a[f]), jm = 0.5 * PetscRealPart(pp.a[f] - qq.a[f]),
                               jp = 0.5 * PetscRealPart(pp.a[f] + qq.a[f]);
                    auto w0 = [&](Real jn) {
                        const Real a0 = (1.0 / 3) / ((eps + jn * jn) * (eps + jn * jn));
                        const Real a1 = (2.0 / 3) / ((eps + j * j) * (eps + j * j));
                        return a0 / (a0 + a1);
                    };
                    const Real wm = w0(jm), wp = w0(jp);
                    o.al[k][f] = wm + wp;
                    o.be[k][f] = wp - wm;
                }
            }
        }
    }
    // Weights: c / 2 |f| lambda dU/dv at the mean state.
    std::vector<Real> lam(N), gam(N), Rg(N), rho(N), p(N);
    std::vector<std::vector<Real>> uk(n, std::vector<Real>(N));
    for (PetscInt c = 0; c < N; ++c) {
        Real u2 = 0;
        for (int a = 0; a < n; ++a) {
            uk[a][c] = o.u[c * n + a];
            u2 += uk[a][c] * uk[a][c];
        }
        lam[c] = std::sqrt(u2) + std::sqrt(std::max<Real>(0, th.sound_speed2[c]));
        rho[c] = th.density[c];
        p[c] = th.pressure[c];
        gam[c] = th.sound_speed2[c] * th.density[c] / th.pressure[c];
        Rg[c] = th.pressure[c] / (th.density[c] * th.temperature[c]);
    }
    std::vector<Real> mlam, slam, mr, mp, mg, mR;
    std::vector<std::vector<Real>> mu(n);
    o.mean_and_spread(lam, mlam, &slam);
    for (int a = 0; a < n; ++a) o.mean_and_spread(uk[a], mu[a], nullptr);
    o.W.assign(static_cast<std::size_t>(o.faces) * K * K, 0);
    if (!ideal_) {
        // General equation of state: dU/dv = M(u) A0 M(u)^T at the face, with A0 the inverse entropy
        // Hessian at rest (the (rho, E) block from the pressure p(g, T), as in viscous-regularization,
        // and rho T on the momenta) and M the Galilean boost of (rho, m, E) by the mean velocity.
        std::vector<Real> k0(N), k1(N), k2(N), rT(N);
        for (PetscInt c = 0; c < N; ++c) {
            Real q = 0;
            for (int a = 0; a < n; ++a) q += uk[a][c] * uk[a][c];
            const Real r = th.density[c], T = o.T[c], C = th.heat_capacity[c], pT = th.pressure_temperature[c];
            const Real rhoe = th.energy[c] - 0.5 * r * q, g = o.B[c] + 0.5 * q, sig = (th.pressure[c] + rhoe - r * g) / T;
            const Real prho = th.sound_speed2[c] - T * pT * pT / (r * C);
            if (!(prho > 0 && C > 0)) throw Error("entropy-dissipation: the entropy is not strictly concave here");
            const Real Pgg = r / prho, PgT = (sig - pT) / prho, PTT = C / T + (sig - pT) * (sig - pT) / (r * prho);
            k0[c] = T * Pgg;
            k1[c] = T * (g * Pgg + T * PgT);
            k2[c] = g * T * (g * Pgg + T * PgT) + T * T * (g * PgT + T * PTT);
            rT[c] = r * T;
        }
        std::vector<Real> m0, m1, m2, mrT;
        o.mean_and_spread(k0, m0, nullptr);
        o.mean_and_spread(k1, m1, nullptr);
        o.mean_and_spread(k2, m2, nullptr);
        o.mean_and_spread(rT, mrT, nullptr);
        Read ar(*o.area), mk(*o.mask);
        std::vector<Real> A0(static_cast<std::size_t>(K * K)), Mb(static_cast<std::size_t>(K * K)), tmp(static_cast<std::size_t>(K * K));
        for (PetscInt f = 0; f < o.faces; ++f) {
            if (PetscRealPart(mk.a[f]) == 0) continue;
            std::fill(A0.begin(), A0.end(), 0);
            std::fill(Mb.begin(), Mb.end(), 0);
            A0[0] = m0[f];
            A0[K - 1] = A0[(K - 1) * K] = m1[f];
            A0[(K - 1) * K + K - 1] = m2[f];
            Real u2 = 0;
            for (int a = 0; a < n; ++a) {
                A0[(1 + a) * K + 1 + a] = mrT[f];
                u2 += mu[a][f] * mu[a][f];
            }
            for (int i = 0; i < K; ++i) Mb[i * K + i] = 1;
            for (int a = 0; a < n; ++a) {
                Mb[(1 + a) * K] = mu[a][f];
                Mb[(K - 1) * K + 1 + a] = mu[a][f];
            }
            Mb[(K - 1) * K] = 0.5 * u2;
            const Real scale = 0.5 * coefficient_ * std::abs(PetscRealPart(ar.a[f])) * (mlam[f] + slam[f]);
            Real* w = &o.W[static_cast<std::size_t>(f) * K * K];
            for (int i = 0; i < K; ++i)
                for (int j = 0; j < K; ++j) {
                    Real v = 0;
                    for (int k = 0; k < K; ++k) v += Mb[i * K + k] * A0[k * K + j];
                    tmp[i * K + j] = v;
                }
            for (int i = 0; i < K; ++i)
                for (int j = 0; j < K; ++j) {
                    Real v = 0;
                    for (int k = 0; k < K; ++k) v += tmp[i * K + k] * Mb[j * K + k];
                    w[i * K + j] = scale * v;
                }
        }
        return;
    }
    o.mean_and_spread(rho, mr, nullptr);
    o.mean_and_spread(p, mp, nullptr);
    o.mean_and_spread(gam, mg, nullptr);
    o.mean_and_spread(Rg, mR, nullptr);
    Read ar(*o.area), mk(*o.mask);
    for (PetscInt f = 0; f < o.faces; ++f) {
        if (PetscRealPart(mk.a[f]) == 0) continue;
        const Real r = mr[f], pr = mp[f], g = mg[f];
        Real u2 = 0;
        for (int a = 0; a < n; ++a) u2 += mu[a][f] * mu[a][f];
        const Real E = pr / (g - 1) + 0.5 * r * u2, Hs = (E + pr) / r, c2 = g * pr / r;
        const Real scale = 0.5 * coefficient_ * std::abs(PetscRealPart(ar.a[f])) * (mlam[f] + slam[f]) / mR[f];
        Real* w = &o.W[static_cast<std::size_t>(f) * K * K];
        auto at = [&](int i, int j) -> Real& { return w[i * K + j]; };
        at(0, 0) = r;
        at(0, K - 1) = E;
        for (int a = 0; a < n; ++a) {
            at(0, 1 + a) = r * mu[a][f];
            at(1 + a, K - 1) = r * Hs * mu[a][f];
            for (int b = 0; b < n; ++b) at(1 + a, 1 + b) = r * mu[a][f] * mu[b][f] + (a == b ? pr : 0);
        }
        at(K - 1, K - 1) = r * Hs * Hs - c2 * pr / (g - 1);
        for (int i = 0; i < K; ++i)
            for (int j = 0; j < K; ++j) {
                if (j < i) at(i, j) = at(j, i);
            }
        for (int i = 0; i < K * K; ++i) w[i] *= scale;
    }
}

void EntropyDissipation::apply(const State&, const Gradient&, const Gradient& G, State& xdot) const
{
    auto& o = *ops_;
    const int n = o.n, K = o.K;
    const PetscInt N = o.cells;
    // The gradient in the conservative variables, per component.
    std::vector<std::vector<Real>> A(K, std::vector<Real>(N));
    {
        Read gr(G[irho_]), gs(G[is_]), gm(G[im_]), sc(o.sign_c), sm(o.sign_m);
        for (PetscInt c = 0; c < N; ++c) {
            const Real ar = PetscRealPart(sc.a[c] * gr.a[c]), as = PetscRealPart(sc.a[c] * gs.a[c]);
            A[0][c] = ar - as * o.B[c] / o.T[c];
            A[K - 1][c] = as / o.T[c];
            for (int a = 0; a < n; ++a)
                A[1 + a][c] = PetscRealPart(sm.a[c * n + a] * gm.a[c * n + a]) - as * o.u[c * n + a] / o.T[c];
        }
    }
    std::vector<std::vector<Real>> Phi(K), Y(K, std::vector<Real>(o.faces, 0)), Ud(K);
    for (int k = 0; k < K; ++k) o.jump(static_cast<std::size_t>(k), A[k], Phi[k]);
    for (PetscInt f = 0; f < o.faces; ++f) {
        const Real* w = &o.W[static_cast<std::size_t>(f) * K * K];
        for (int i = 0; i < K; ++i) {
            Real y = 0;
            for (int j = 0; j < K; ++j) y += w[i * K + j] * Phi[j][f];
            Y[i][f] = y;
        }
    }
    for (int k = 0; k < K; ++k) o.jump_transpose(static_cast<std::size_t>(k), Y[k], Ud[k]);
    // Back to (rho, m, s): ds = (dE - u . dm - B drho) / T.
    Write xr(xdot[irho_]), xs(xdot[is_]), xm(xdot[im_]);
    for (PetscInt c = 0; c < N; ++c) {
        Real ds = Ud[K - 1][c] - o.B[c] * Ud[0][c];
        xr.a[c] += Ud[0][c];
        for (int a = 0; a < n; ++a) {
            xm.a[c * n + a] += Ud[1 + a][c];
            ds -= o.u[c * n + a] * Ud[1 + a][c];
        }
        xs.a[c] += ds / o.T[c];
    }
}

} // namespace gemina
