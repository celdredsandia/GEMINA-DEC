#include "gemina/brackets/viscous_regularization.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <functional>
#include <limits>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/brackets/lie_poisson.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/face_mean.hpp"
#include "gemina/system/functional.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/point_nodes.hpp"

namespace gemina {

namespace {

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("viscous-regularization: PETSc error");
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

Real positive_or_zero(const Config& block, const std::string& key, Real fallback)
{
    const Real v = block.get<Real>(key, fallback);
    if (!(v >= 0)) throw ConfigError(block.path() + "." + key, "must be nonnegative");
    return v;
}

/// The secant (BFGS) update of the symmetric positive definite k x k matrix @p L (row major, in
/// place) such that L z = d, kept symmetric positive definite because z . d > 0; L is left
/// unchanged where z . d is too small to resolve.
template <class S>
void secant_update(int k, S* L, const S* z, const S* d)
{
    S zd = 0, zz = 0, dd = 0;
    for (int i = 0; i < k; ++i) {
        zd += z[i] * d[i];
        zz += z[i] * z[i];
        dd += d[i] * d[i];
    }
    if (!(value(zd) > 1e-12 * std::sqrt(value(zz) * value(dd))) || value(zd) <= 0) return;
    std::vector<S> Lz(static_cast<std::size_t>(k), S(0));
    S zLz = 0;
    for (int i = 0; i < k; ++i) {
        for (int j = 0; j < k; ++j) Lz[i] += L[i * k + j] * z[j];
        zLz += z[i] * Lz[i];
    }
    if (!(value(zLz) > 0)) return;
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) L[i * k + j] += d[i] * d[j] / zd - Lz[i] * Lz[j] / zLz;
}

void secant_update(int k, std::vector<Real>& L, const Real* z, const Real* d) { secant_update<Real>(k, L.data(), z, d); }

/// Solves A X = B in place for k x k A and k x m B (row major), Gaussian elimination with
/// partial pivoting (on the values, so that every number type takes the same pivots). @throws Error if
/// A is singular.
template <class S>
void solve_dense(int k, int m, std::vector<S> A, std::vector<S>& B)
{
    using std::abs;
    for (int c = 0; c < k; ++c) {
        int p = c;
        for (int i = c + 1; i < k; ++i)
            if (abs(value(A[i * k + c])) > abs(value(A[p * k + c]))) p = i;
        if (value(A[p * k + c]) == 0) throw Error("viscous-regularization: singular entropy Hessian");
        if (p != c) {
            for (int j = 0; j < k; ++j) std::swap(A[c * k + j], A[p * k + j]);
            for (int j = 0; j < m; ++j) std::swap(B[c * m + j], B[p * m + j]);
        }
        for (int i = 0; i < k; ++i) {
            if (i == c) continue;
            const S f = A[i * k + c] / A[c * k + c];
            for (int j = c; j < k; ++j) A[i * k + j] -= f * A[c * k + j];
            for (int j = 0; j < m; ++j) B[i * m + j] -= f * B[c * m + j];
        }
    }
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < m; ++j) B[i * m + j] = B[i * m + j] / A[i * k + i];
}

/// The cell's inverse entropy Hessian K^-1 = -dU/dv of the conservative variables U = (rho, m, E) (k = n + 2,
/// row major, symmetrized), from the internal-energy one (D11, D12, D22) by a Galilean boost with the
/// velocity u, |u|^2 / 2 = h2 and 1 / T = y2.
template <class S>
void conservative_mobility(int n, const S& rho, const S& y2, const S& h2, const S* u, const S* D, S* K)
{
    const int k = n + 2;
    const auto kk = static_cast<std::size_t>(k * k);
    const S &D11 = D[0], &D12 = D[1], &D22 = D[2];
    std::vector<S> Rm(kk, S(0)), Q(kk, S(0)), Qi(kk, S(0));
    // Columns: (a_1, a_2) = d(-g/T, 1/T), then du. Rows of R: rho, m, E; of Q: v_rho, v_m, v_E.
    Rm[0] = -D11;
    Rm[1] = -D12;
    Rm[(k - 1) * k + 0] = -D12 - h2 * D11;
    Rm[(k - 1) * k + 1] = -D22 - h2 * D12;
    Q[0] = 1;
    Q[1] = h2;
    Q[(k - 1) * k + 1] = 1;
    for (int i = 0; i < n; ++i) {
        const S& ui = u[i];
        Rm[(1 + i) * k + 0] = -ui * D11;
        Rm[(1 + i) * k + 1] = -ui * D12;
        Rm[(1 + i) * k + 2 + i] = rho;
        Rm[(k - 1) * k + 2 + i] = rho * ui;
        Q[2 + i] = y2 * ui;
        Q[(1 + i) * k + 1] = -ui;
        Q[(1 + i) * k + 2 + i] = -y2;
    }
    for (int i = 0; i < k; ++i) Qi[i * k + i] = 1;
    solve_dense(k, k, Q, Qi);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) {
            S v = 0;
            for (int l = 0; l < k; ++l) v -= Rm[i * k + l] * Qi[l * k + j];
            K[i * k + j] = v;
        }
    for (int i = 0; i < k; ++i)
        for (int j = i + 1; j < k; ++j) K[i * k + j] = K[j * k + i] = 0.5 * (K[i * k + j] + K[j * k + i]);
}

} // namespace

struct ViscousRegularization::Ops {
    int n = 1;
    bool mapped = false;
    std::vector<Real> volume, h;       // per cell: |cell| and the smallest width
    std::vector<Real> hf, volf;        // per face: the means of h and |cell| over its two cells
    PetscInt cells = 0, faces = 0;
    declib::SpacePtr C, M, F;          // densities, momentum gradients (vector 0-forms), fluxes
    declib::OpPtr d;                   // F -> C
    declib::OpPtr avg;                 // C -> F: i_X with X = 1 (centered): |f| x the face mean of the density
    std::shared_ptr<const declib::InteriorProduct> ip; // centered interior product (energy flux)
    std::shared_ptr<const declib::VelocityGradient> grad;
    std::unique_ptr<declib::Form> ones_x, avg_den, mask, wface;
    // target: guermond-popov.
    declib::OpPtr G;                   // M -> F: w -> |f| (centered normal face velocity of w)
    std::unique_ptr<declib::Form> vol; // the cell volume as a density (held by G)
    std::vector<declib::Form> fstar;   // the Lie-Poisson bracket's fluxes of (rho, m, E)
    std::vector<std::vector<Real>> dF; // per component, per face: central flux - Lie-Poisson flux
    std::vector<std::vector<Real>> Y1; // per component, per face: the flux of the bracket on dS at factor 1
    std::vector<Real> base0;           // per face: |f| W_f on the faces inside the domain
    std::vector<Real> cH;              // per face: the factor of the high-order target
    std::vector<Real> theta;           // per face: the convex limiter's theta
    std::vector<std::unique_ptr<declib::Form>> axis; // 1 on the faces normal to axis b, 0 elsewhere
    Vec sign_m = nullptr, sign_rho = nullptr;

    // The convex limiter inside a time step (step_sweep()). Components are (rho, m_1..m_n, E): cell integrals
    // per cell, fluxes per face (the cell tendency of a flux y is d(y)).
    struct Step {
        int sweep = -1;                        // < 0: no step
        Real dt = 0;
        std::vector<std::vector<Real>> U0;     // per component, per cell: the state at the start of the step
        std::vector<std::vector<Real>> low;    // per component, per cell: the low-order rate at the start state
        std::vector<std::vector<Real>> rem0;   // per component, per cell: Poisson rate + d(F*) at the start state
        std::vector<std::vector<Real>> flux0;  // per component, per face: the low-order flux -F* + Y1 at the start state
        std::vector<std::vector<Real>> corr;   // per component, per face: the flux the limiter adds in this sweep
        std::vector<Real> cH, smin, cap;       // per face: frozen target factor; per cell: entropy bound; per face: last theta
        std::vector<Real> slack;               // per cell: ln(2) c_v, the specific entropy of a factor 2 in temperature
        bool limited = false;                  // corr is set for the current sweep
        std::unique_ptr<State> scratch;        // Poisson tendency with the open-boundary term
        std::unique_ptr<State> sub;            // the state of a substep of the low-order update
    } step;

    // Frozen by prepare().
    std::vector<Real> u, T;            // per cell (u: n per cell)
    std::vector<Real> lam, divu, curl2; // per cell: |u| + c, div u, |curl u|^2
    std::unique_ptr<declib::Form> fac; // limiter factor of the face viscosity
    std::vector<Real> ftmp;            // per face scratch
    std::unique_ptr<declib::Form> Tface, Tgeo, Went, gsu; // faces (Tface: mean T, Tgeo: geometric mean, Went: heat), cells x n^2

    // Face geometry: the axis b normal to every face (-1 if none), the sign of its orientation
    // against +e_b, and its spacing h_b.
    std::vector<int> faxis;
    std::vector<Real> forient, fh;
    // Mapped grids: per face the unit normal nrm and the unit vector tc from the cell behind to the cell
    // ahead along +xi_b (n per face), fh the distance between their centroids.
    std::vector<Real> nrm, tc;
    std::unique_ptr<FaceMean> fm;
    // form: abd (frozen by prepare()).
    std::vector<Real> r;               // per cell: dH/drho
    std::vector<Real> Kt;              // per face: |mean u|^2 - mean(|u|^2) / 2
    std::vector<Real> Lth;             // per face: the 2 x 2 mass/internal-energy mobility x |f| / h eps (row major)
    std::vector<Real> Lfull;           // per face: the (n + 2)^2 mobility x |f| / h eps (stress: full)
    std::vector<Real> Wst;             // per face: |cell| factor eps mean(rho) mean(T) (stress: symmetric)
    std::vector<std::vector<Real>> psiu; // per component k, per face: sym(G(u))_kb
    std::vector<std::vector<Real>> ub;   // per component a, per face: mean(u_a)
    std::vector<Real> Tf;              // per face: mean(T)

    // Scratch.
    std::unique_ptr<declib::Form> c1, c2, f1, f2, gm, gm2, t1;
    // expression(): the frozen face viscosity of each graph (one form per graph, so that two graphs at two
    // points do not share it) and the state, gradient and Poisson part its frozen node copies its inputs to.
    std::deque<std::unique_ptr<declib::Form>> graph_nuf;
    std::unique_ptr<State> gx, gp;
    std::unique_ptr<Gradient> gh;

    ~Ops()
    {
        if (sign_m) VecDestroy(&sign_m);
        if (sign_rho) VecDestroy(&sign_rho);
    }

    /// Face means of the cell values @p cell (point values) into @p face.
    void mean(const declib::Form& cell, declib::Form& face) const { fm->mean(cell, face); }
    /// Face means of the cell values value(c).
    template <class Fn>
    void face_mean_of(Fn value, declib::Form& out) const
    {
        {
            Write a(*c2);
            for (PetscInt c = 0; c < cells; ++c) a.a[c] = value(c);
        }
        declib::Form tmp = c2->copy();
        mean(tmp, out);
    }
    /// The larger of the two cell values value(c) on every face: mean + sqrt(mean(v^2) - mean(v)^2).
    template <class Fn>
    void face_max_of(Fn value, declib::Form& out) const
    {
        face_mean_of(value, out);
        declib::Form sq = F->zeros();
        face_mean_of([&](PetscInt c) { const Real v = value(c); return v * v; }, sq);
        Write o(out);
        Read q(sq);
        for (PetscInt f = 0; f < faces; ++f) {
            const Real m1 = PetscRealPart(o.a[f]);
            o.a[f] = m1 + std::sqrt(std::max<Real>(0, PetscRealPart(q.a[f]) - m1 * m1));
        }
    }
    /// The transpose of mean().
    void mean_transpose(const declib::Form& face, declib::Form& cell) const { fm->mean_transpose(face, cell); }

    // Vector versions (point values per owned cell or face).
    /// Jumps [v] of the cell values @p v (stride @p stride, component @p k) on every face.
    std::vector<Real> jump(const std::vector<Real>& v, int stride = 1, int k = 0) const
    {
        {
            Write a(*c1);
            for (PetscInt c = 0; c < cells; ++c) a.a[c] = v[static_cast<std::size_t>(c * stride + k)];
        }
        d->apply_transpose(*c1, *f1);
        return values(*f1);
    }
    /// Face means of the cell values @p v (stride @p stride, component @p k).
    std::vector<Real> fmean(const std::vector<Real>& v, int stride = 1, int k = 0) const
    {
        declib::Form out = F->zeros();
        face_mean_of([&](PetscInt c) { return v[static_cast<std::size_t>(c * stride + k)]; }, out);
        return values(out);
    }
    /// Adds d(y) (the transpose of jump()) to out[c * stride + k].
    void add_div(const std::vector<Real>& y, std::vector<Real>& out, int stride = 1, int k = 0) const
    {
        {
            Write a(*f1);
            for (PetscInt f = 0; f < faces; ++f) a.a[f] = y[static_cast<std::size_t>(f)];
        }
        d->apply(*f1, *c1);
        Read z(*c1);
        for (PetscInt c = 0; c < cells; ++c) out[static_cast<std::size_t>(c * stride + k)] += PetscRealPart(z.a[c]);
    }
    /// Adds the transpose of fmean() applied to @p y to out[c * stride + k].
    void add_mean_transpose(const std::vector<Real>& y, std::vector<Real>& out, int stride = 1, int k = 0) const
    {
        declib::Form yf = F->zeros(), z = C->zeros();
        {
            Write a(yf);
            for (PetscInt f = 0; f < faces; ++f) a.a[f] = y[static_cast<std::size_t>(f)];
        }
        mean_transpose(yf, z);
        Read zr(z);
        for (PetscInt c = 0; c < cells; ++c) out[static_cast<std::size_t>(c * stride + k)] += PetscRealPart(zr.a[c]);
    }
    static std::vector<Real> values(const declib::Form& f)
    {
        Read a(f);
        std::vector<Real> out(static_cast<std::size_t>(local_size(f)));
        for (std::size_t i = 0; i < out.size(); ++i) out[i] = PetscRealPart(a.a[i]);
        return out;
    }

    /// The mass/internal-energy forces of form: abd, X_rho = [phi_rho] + mean(u) . [phi_m] + K [phi_E]
    /// and X_E = [phi_E], for the physical gradient values (gr, gm, gs).
    void thermo_forces(const std::vector<Real>& gr, const std::vector<Real>& gm, const std::vector<Real>& gs,
                       std::vector<Real>& X1, std::vector<Real>& X2) const
    {
        std::vector<Real> phi(static_cast<std::size_t>(cells));
        for (PetscInt c = 0; c < cells; ++c) phi[c] = gs[c] / T[c];
        X2 = jump(phi);
        for (PetscInt c = 0; c < cells; ++c) phi[c] = gr[c] - r[c] * gs[c] / T[c];
        X1 = jump(phi);
        for (PetscInt f = 0; f < faces; ++f) X1[f] += Kt[f] * X2[f];
        for (int a = 0; a < n; ++a) {
            for (PetscInt c = 0; c < cells; ++c) phi[c] = gm[c * n + a] - u[c * n + a] * gs[c] / T[c];
            const auto j = jump(phi);
            for (PetscInt f = 0; f < faces; ++f) X1[f] += ub[a][f] * j[f];
        }
    }

    /// The sign that turns orient [w] / h into the outward derivative d_b w on a face normal to b.
    static constexpr Real kNormalSign = -1;

    /// The b-th row of the symmetric face gradient of the cell vector field @p w (n per cell) on
    /// every face normal to b: psi_k = (d_b w_k + d_k w_b) / 2 for k != b, psi_b = d_b w_b, with the
    /// normal derivatives d_b from the compact jump and the tangential d_k w_b from the face mean
    /// of the cell-centered VelocityGradient.
    std::vector<std::vector<Real>> face_sym_gradient(const std::vector<Real>& w) const
    {
        if (mapped) return face_sym_gradient_mapped(w);
        std::vector<std::vector<Real>> psi(static_cast<std::size_t>(n));
        for (int k = 0; k < n; ++k) {
            psi[k] = jump(w, n, k);
            for (PetscInt f = 0; f < faces; ++f) psi[k][f] *= kNormalSign * forient[f] / fh[f];
        }
        if (n == 1) return psi;
        {
            Write g(*gm2);
            for (PetscInt i = 0; i < cells * n; ++i) g.a[i] = w[static_cast<std::size_t>(i)];
        }
        grad->apply(*gm2, *t1);
        const std::vector<Real> G = values(*t1); // d_j w_a at a * n + j
        for (int a = 0; a < n; ++a)
            for (int k = 0; k < n; ++k) {
                if (k == a) continue;
                const auto tm = fmean(G, n * n, a * n + k); // d_k w_a
                for (PetscInt f = 0; f < faces; ++f)
                    if (faxis[f] == a) psi[k][f] = 0.5 * (psi[k][f] + tm[f]);
            }
        return psi;
    }
    /// Adds the transpose of face_sym_gradient() applied to @p y (n face vectors) to @p out.
    void add_face_sym_gradient_transpose(const std::vector<std::vector<Real>>& y, std::vector<Real>& out) const
    {
        if (mapped) return add_face_sym_gradient_transpose_mapped(y, out);
        std::vector<Real> yk(static_cast<std::size_t>(faces));
        for (int k = 0; k < n; ++k) {
            for (PetscInt f = 0; f < faces; ++f) {
                const Real half = (n > 1 && faxis[f] != k) ? 0.5 : 1.0;
                yk[f] = half * y[k][f] * kNormalSign * forient[f] / fh[f];
            }
            add_div(yk, out, n, k);
        }
        if (n == 1) return;
        std::vector<Real> T(static_cast<std::size_t>(cells * n * n), 0);
        for (int a = 0; a < n; ++a)
            for (int k = 0; k < n; ++k) {
                if (k == a) continue;
                for (PetscInt f = 0; f < faces; ++f) yk[f] = faxis[f] == a ? 0.5 * y[k][f] : 0;
                add_mean_transpose(yk, T, n * n, a * n + k);
            }
        {
            Write t(*t1);
            for (std::size_t i = 0; i < T.size(); ++i) t.a[i] = T[i];
        }
        grad->apply_transpose(*t1, *gm2);
        Read g(*gm2);
        for (PetscInt i = 0; i < cells * n; ++i) out[static_cast<std::size_t>(i)] += PetscRealPart(g.a[i]);
    }

    /// Mapped grids: the face gradient G_f = Gbar + (D - Gbar t) t^T, with Gbar the face mean of the
    /// cell-centered VelocityGradient, t the unit vector between the two centroids and D the compact
    /// difference of w along it, and psi = sym(G_f) n with n the unit face normal. On a rectilinear
    /// face (t = n = e_b) this is the row b of face_sym_gradient(): psi =
    /// (Gbar n + Gbar^T n + (t.n) D + t (n.D) - (t.n) Gbar t - t (n^T Gbar t)) / 2.
    std::vector<std::vector<Real>> face_sym_gradient_mapped(const std::vector<Real>& w) const
    {
        const auto F = static_cast<std::size_t>(faces);
        std::vector<std::vector<Real>> D(static_cast<std::size_t>(n)), psi(static_cast<std::size_t>(n), std::vector<Real>(F, 0));
        for (int k = 0; k < n; ++k) {
            D[k] = jump(w, n, k);
            for (std::size_t f = 0; f < F; ++f) D[k][f] *= kNormalSign * forient[f] / fh[f];
        }
        {
            Write g(*gm2);
            for (PetscInt i = 0; i < cells * n; ++i) g.a[i] = w[static_cast<std::size_t>(i)];
        }
        grad->apply(*gm2, *t1);
        const std::vector<Real> Gc = values(*t1); // d_j w_a at a * n + j
        std::vector<std::vector<Real>> Gb(static_cast<std::size_t>(n * n));
        for (int e = 0; e < n * n; ++e) Gb[e] = fmean(Gc, n * n, e);
        for (std::size_t f = 0; f < F; ++f) {
            const Real* nv = &nrm[f * n];
            const Real* tv = &tc[f * n];
            Real tn = 0, nD = 0, nGt = 0, Gt[3] = {0, 0, 0}, Gn[3] = {0, 0, 0}, GTn[3] = {0, 0, 0};
            for (int a = 0; a < n; ++a) {
                tn += tv[a] * nv[a];
                nD += nv[a] * D[a][f];
                for (int j = 0; j < n; ++j) {
                    const Real g = Gb[a * n + j][f];
                    Gt[a] += g * tv[j];
                    Gn[a] += g * nv[j];
                    GTn[j] += g * nv[a];
                }
            }
            for (int a = 0; a < n; ++a) nGt += nv[a] * Gt[a];
            for (int k = 0; k < n; ++k)
                psi[k][f] = 0.5 * (Gn[k] + GTn[k] + tn * D[k][f] + tv[k] * nD - tn * Gt[k] - tv[k] * nGt);
        }
        return psi;
    }
    /// The transpose of face_sym_gradient_mapped() applied to @p y, added to @p out.
    void add_face_sym_gradient_transpose_mapped(const std::vector<std::vector<Real>>& y, std::vector<Real>& out) const
    {
        const auto F = static_cast<std::size_t>(faces);
        std::vector<std::vector<Real>> yD(static_cast<std::size_t>(n), std::vector<Real>(F, 0));
        std::vector<std::vector<Real>> yG(static_cast<std::size_t>(n * n), std::vector<Real>(F, 0));
        for (std::size_t f = 0; f < F; ++f) {
            const Real* nv = &nrm[f * n];
            const Real* tv = &tc[f * n];
            Real tn = 0, ty = 0, ny = 0;
            for (int a = 0; a < n; ++a) {
                tn += tv[a] * nv[a];
                ty += tv[a] * y[a][f];
                ny += nv[a] * y[a][f];
            }
            for (int a = 0; a < n; ++a) {
                // d psi / d D_a: ((t.n) y_a + n_a (t.y)) / 2, then D_a = kNormalSign forient [w_a] / fh.
                yD[a][f] = 0.5 * (tn * y[a][f] + nv[a] * ty) * kNormalSign * forient[f] / fh[f];
                for (int j = 0; j < n; ++j)
                    yG[a * n + j][f] = 0.5 * (y[a][f] * nv[j] + nv[a] * y[j][f] - tn * y[a][f] * tv[j] - ty * nv[a] * tv[j]);
            }
        }
        for (int a = 0; a < n; ++a) add_div(yD[a], out, n, a);
        std::vector<Real> T(static_cast<std::size_t>(cells * n * n), 0);
        for (int e = 0; e < n * n; ++e) add_mean_transpose(yG[e], T, n * n, e);
        {
            Write t(*t1);
            for (std::size_t i = 0; i < T.size(); ++i) t.a[i] = T[i];
        }
        grad->apply_transpose(*t1, *gm2);
        Read g(*gm2);
        for (PetscInt i = 0; i < cells * n; ++i) out[static_cast<std::size_t>(i)] += PetscRealPart(g.a[i]);
    }
};

ViscousRegularization::ViscousRegularization(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "coefficient", "stress", "stress_factor", "heat_flux", "target", "convex_limiter",
                       "low_order_substeps", "point_jacobians"});
    point_jacobians_ = point_jacobians_of(block);
    const Config c = block.child_or_empty("coefficient");
    if (!c.is_null())
        c.expect_keys({"type", "c_max", "c_E", "residual", "value", "face", "limiter", "limiter_variable", "switch_scale",
                       "compression_threshold"});
    const auto type = c.get<std::string>("type", "wavespeed");
    if (type == "wavespeed") coefficient_ = Coefficient::Wavespeed;
    else if (type == "entropy-viscosity") coefficient_ = Coefficient::EntropyViscosity;
    else if (type == "constant") coefficient_ = Coefficient::Constant;
    else
        throw ConfigError(c.child("type").path(), "unknown coefficient '" + type +
                                                      "' (known: wavespeed, entropy-viscosity, constant)");
    if (coefficient_ == Coefficient::Constant) {
        if (!c.has("value")) throw ConfigError(c.path(), "the constant coefficient needs 'value'");
        value_ = positive_or_zero(c, "value", 0.0);
    } else {
        c_max_ = positive_or_zero(c, "c_max", 0.5);
    }
    if (coefficient_ == Coefficient::EntropyViscosity) {
        c_E_ = positive_or_zero(c, "c_E", 8.0);
        // One residual, or a list whose largest normalized residual sets nu.
        std::vector<std::pair<std::string, std::string>> names; // (name, key path)
        if (c.has("residual") && c.child("residual").is_sequence()) {
            const Config list = c.child("residual");
            if (list.size() == 0) throw ConfigError(list.path(), "needs at least one residual");
            for (std::size_t i = 0; i < list.size(); ++i) names.emplace_back(list.at(i).as<std::string>(), list.at(i).path());
        } else {
            names.emplace_back(c.get<std::string>("residual", "energy"), c.path() + ".residual");
        }
        for (const auto& [residual, where] : names) {
            if (residual == "energy") residuals_.push_back(Residual::Energy);
            else if (residual == "specific-entropy") residuals_.push_back(Residual::SpecificEntropy);
            else if (residual == "entropy-function") residuals_.push_back(Residual::EntropyFunction);
            else
                throw ConfigError(where, "unknown residual '" + residual +
                                             "' (known: energy, specific-entropy, entropy-function)");
        }
    }
    const auto stress = block.get<std::string>("stress", "symmetric");
    if (stress == "symmetric") stress_ = Stress::Symmetric;
    else if (stress == "full") stress_ = Stress::Full;
    else throw ConfigError(block.child("stress").path(), "unknown stress '" + stress + "' (known: symmetric, full)");
    if (block.has("stress_factor")) {
        if (stress_ == Stress::Full)
            throw ConfigError(block.child("stress_factor").path(), "stress: full is the full-gradient stress eps rho grad u");
        stress_factor_ = positive_or_zero(block, "stress_factor", 1.0);
    }
    const Config h = block.child_or_empty("heat_flux");
    if (!h.is_null()) {
        h.expect_keys({"type", "coefficient", "prandtl", "value"});
        const auto type = h.get<std::string>("type", "none");
        if (type == "none") heat_ = Heat::None;
        else if (type == "scaled") heat_ = Heat::Scaled;
        else if (type == "prandtl") heat_ = Heat::Prandtl;
        else if (type == "constant") heat_ = Heat::Constant;
        else
            throw ConfigError(h.child("type").path(),
                              "unknown heat flux '" + type + "' (known: none, scaled, prandtl, constant)");
        heat_coefficient_ = positive_or_zero(h, "coefficient", 1.0);
        prandtl_ = h.get<Real>("prandtl", 0.72);
        if (!(prandtl_ > 0 && prandtl_ <= 1))
            throw ConfigError(h.path() + ".prandtl", "must be in (0, 1] (kappa = eps rho c_p (1 - Pr) / Pr)");
        if (heat_ == Heat::Constant) {
            if (!h.has("value")) throw ConfigError(h.path(), "the constant heat flux needs 'value'");
            heat_value_ = positive_or_zero(h, "value", 0.0);
        }
    }
    const auto face = c.get<std::string>("face", "mean");
    if (face == "mean") face_max_ = false;
    else if (face == "max") face_max_ = true;
    else throw ConfigError(c.child("face").path(), "unknown face value '" + face + "' (known: mean, max)");
    const auto limiter = c.get<std::string>("limiter", "none");
    if (limiter == "none") limiter_ = Limiter::None;
    else if (limiter == "minbee") limiter_ = Limiter::Minbee;
    else if (limiter == "van-leer") limiter_ = Limiter::VanLeer;
    else if (limiter == "van-albada") limiter_ = Limiter::VanAlbada;
    else if (limiter == "jameson") limiter_ = Limiter::Jameson;
    else if (limiter == "compression") limiter_ = Limiter::Compression;
    else if (limiter == "second-difference") limiter_ = Limiter::SecondDifference;
    else
        throw ConfigError(c.child("limiter").path(),
                          "unknown limiter '" + limiter +
                              "' (known: none, minbee, van-leer, van-albada, jameson, compression, second-difference)");
    if (limiter_ == Limiter::Jameson) switch_scale_ = positive_or_zero(c, "switch_scale", 4.0);
    if (limiter_ == Limiter::Compression) compression_threshold_ = positive_or_zero(c, "compression_threshold", 0.01);
    if (limiter_ == Limiter::SecondDifference && c.has("limiter_variable"))
        throw ConfigError(c.child("limiter_variable").path(),
                          "second-difference reads the density, the pressure and the Mach numbers u_k / c");
    const auto target = block.get<std::string>("target", "diffusion");
    if (target == "guermond-popov") gp_target_ = true;
    else if (target != "diffusion")
        throw ConfigError(block.child("target").path(), "unknown target '" + target + "' (known: diffusion, guermond-popov)");
    convex_limiter_ = block.get<bool>("convex_limiter", false);
    if (convex_limiter_ && !gp_target_)
        throw ConfigError(block.child("convex_limiter").path(), "the convex limiter needs target: guermond-popov");
    low_order_substeps_ = block.get<int>("low_order_substeps", 1);
    if (low_order_substeps_ < 1)
        throw ConfigError(block.child("low_order_substeps").path(), "must be at least 1");
    if (low_order_substeps_ > 1 && !convex_limiter_)
        throw ConfigError(block.child("low_order_substeps").path(), "substeps of the low-order update need convex_limiter: true");
    if (gp_target_) {
        const std::string where = block.child("target").path();
        if (stress_ != Stress::Full) throw ConfigError(where, "guermond-popov needs stress: full");
        if (heat_ != Heat::None) throw ConfigError(where, "guermond-popov has no extra heat flux");
        if (coefficient_ == Coefficient::Constant)
            throw ConfigError(where, "guermond-popov needs a wave-speed viscosity (coefficient type wavespeed or "
                                     "entropy-viscosity)");
        if (c.has("face") && !face_max_)
            throw ConfigError(c.child("face").path(), "guermond-popov uses the larger wave speed of the two cells (face: max)");
        face_max_ = true;
    }
    if (limiter_ != Limiter::None && limiter_ != Limiter::Compression && limiter_ != Limiter::SecondDifference) {
        const bool jameson = limiter_ == Limiter::Jameson;
        const auto variable = c.get<std::string>("limiter_variable", jameson ? "pressure" : "energy");
        if (variable == "energy") indicator_ = Indicator::Energy;
        else if (variable == "density") indicator_ = Indicator::Density;
        else if (variable == "pressure") indicator_ = Indicator::Pressure;
        else
            throw ConfigError(c.child("limiter_variable").path(),
                              "unknown limiter variable '" + variable + "' (known: energy, density, pressure)");
    }
}

ViscousRegularization::~ViscousRegularization() = default;

void ViscousRegularization::bind(const VariableSet& vars, const Hamiltonian& H)
{
    fluid_ = dynamic_cast<const FluidHamiltonian*>(&H);
    if (!fluid_) throw ConfigError(path_, "needs a fluid Hamiltonian with a mass and an entropy density (compressible-euler)");
    vars_ = &vars;
    if (!vars.contains("m")) throw ConfigError(path_, "needs the momentum m of the lie-poisson bracket");
    const int n = ctx_->dim();
    im_ = vars.index("m");
    irho_ = vars.index(fluid_->mass_variable());
    is_ = vars.index(fluid_->entropy_variable());
    ops_ = std::make_unique<Ops>();
    auto& o = *ops_;
    o.n = n;
    o.C = vars.space(fluid_->mass_variable());
    o.M = vars.dual_space("m");
    if (vars.space("m")->local_size() != o.C->local_size() * static_cast<std::size_t>(n))
        throw ConfigError(path_, "m and the densities do not share their cells (use twisted-on-primal)");
    o.mapped = ctx_->mapped();
    try {
        o.ip = declib::InteriorProduct::create(o.M, o.C, declib::ExtrusionScheme::centered());
        o.F = o.ip->range();
        o.d = declib::ExteriorDerivative::create(o.F);
        o.ones_x = std::make_unique<declib::Form>(o.M->zeros());
        o.ones_x->fill(1);
        o.avg = o.ip->fix_left(*o.ones_x);
        o.grad = declib::VelocityGradient::create(o.M, o.C);
        if (gp_target_) {
            o.vol = std::make_unique<declib::Form>(o.C->zeros());
            o.vol->fill(0).axpy(1, ctx_->cell_volumes());
            o.G = o.ip->fix_right(*o.vol);
        }
        o.fm = std::make_unique<FaceMean>(*ctx_, o.M, o.C, o.ip->range(), declib::ExtrusionScheme::centered());
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
    o.cells = static_cast<PetscInt>(o.C->local_size());
    {
        Read v(ctx_->cell_volumes());
        o.volume.assign(static_cast<std::size_t>(o.cells), 0);
        for (PetscInt c = 0; c < o.cells; ++c) o.volume[c] = PetscRealPart(v.a[c]);
    }
    o.h = ctx_->cell_widths();
    if (o.h.size() != static_cast<std::size_t>(o.cells)) throw Error("viscous-regularization: cell widths do not match the cells");
    {
        declib::Form vol = o.C->zeros();
        vol.fill(0).axpy(1, ctx_->cell_volumes());
        o.avg_den = std::make_unique<declib::Form>(o.F->zeros());
        o.avg->apply(vol, *o.avg_den);
    }
    o.faces = local_size(*o.avg_den);
    o.ftmp.assign(static_cast<std::size_t>(o.faces), 0.0);
    // Faces inside the domain (diffusive fluxes vanish on the boundary).
    o.mask = std::make_unique<declib::Form>(o.F->zeros());
    o.mask->fill(1);
    const auto regions = ctx_->boundary_regions();
    if (!regions.empty()) {
        declib::Form ones = o.F->zeros();
        ones.fill(1);
        declib::boundary_projection(o.F, regions)->apply(ones, *o.mask);
    }
    // |f| / h_f on every face.
    o.faxis.assign(static_cast<std::size_t>(o.faces), -1);
    o.forient.assign(static_cast<std::size_t>(o.faces), 0);
    o.fh.assign(static_cast<std::size_t>(o.faces), 1);
    o.wface = std::make_unique<declib::Form>(o.F->zeros());
    for (int b = 0; b < n && !o.mapped; ++b) {
        auto e = o.F->from_function(
            [b](std::span<const Real>, std::span<Scalar> v) {
                for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b) ? 1 : 0;
            },
            declib::FieldKind::NMinusOneForm);
        Read er(e);
        Write w(*o.wface);
        for (PetscInt f = 0; f < o.faces; ++f) {
            const Real e = PetscRealPart(er.a[f]);
            w.a[f] += std::abs(e) / ctx_->spacing(b);
            if (e != 0) {
                o.faxis[f] = b;
                o.forient[f] = e > 0 ? 1 : -1;
                o.fh[f] = ctx_->spacing(b);
            }
        }
        if (limiter_ != Limiter::None || convex_limiter_) {
            o.axis.push_back(std::make_unique<declib::Form>(o.F->zeros()));
            Write ax(*o.axis.back());
            for (PetscInt f = 0; f < o.faces; ++f) ax.a[f] = std::abs(PetscRealPart(er.a[f])) > 0 ? 1 : 0;
        }
    }
    o.sign_m = declib::TopologicalPairing::signs(*vars.space("m"));
    o.sign_rho = declib::TopologicalPairing::signs(*o.C);
    for (auto* f : {&o.Tface, &o.Tgeo, &o.Went, &o.f1, &o.f2}) *f = std::make_unique<declib::Form>(o.F->zeros());
    for (auto* f : {&o.c1, &o.c2}) *f = std::make_unique<declib::Form>(o.C->zeros());
    for (auto* f : {&o.gm, &o.gm2}) *f = std::make_unique<declib::Form>(o.M->zeros());
    o.gsu = std::make_unique<declib::Form>(o.grad->range()->zeros());
    o.t1 = std::make_unique<declib::Form>(o.grad->range()->zeros());
    o.hf = o.fmean(o.h);
    o.volf = o.fmean(o.volume);
    if (o.mapped) bind_mapped_faces();
}

void ViscousRegularization::bind_mapped_faces()
{
    // Mapped grids: the reference axis and orientation of every face from the reference manifold (fluxes
    // of e_b there are nonzero exactly on the faces normal to xi_b), the physical area vector from the
    // fluxes of e_k, and the vector between the centroids of the two cells.
    auto& o = *ops_;
    const int n = o.n;
    const auto F = static_cast<std::size_t>(o.faces);
    const auto Fref = ctx_->reference_manifold().space(o.F->type());
    auto flux_of = [n](int b) {
        return [b, n](std::span<const Real>, std::span<Scalar> v) {
            for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b && b < n) ? 1 : 0;
        };
    };
    std::vector<Real> area(F * static_cast<std::size_t>(n), 0);
    for (int b = 0; b < n; ++b) {
        auto er = Fref->from_function(flux_of(b), declib::FieldKind::NMinusOneForm);
        auto ep = o.F->from_function(flux_of(b), declib::FieldKind::NMinusOneForm);
        Read r(er), p(ep);
        for (std::size_t f = 0; f < F; ++f) {
            const Real e = PetscRealPart(r.a[f]);
            if (e != 0) {
                o.faxis[f] = b;
                o.forient[f] = e > 0 ? 1 : -1;
            }
            area[f * n + b] = PetscRealPart(p.a[f]);
        }
        if (limiter_ != Limiter::None || convex_limiter_) {
            o.axis.push_back(std::make_unique<declib::Form>(o.F->zeros()));
            Write ax(*o.axis.back());
            for (std::size_t f = 0; f < F; ++f) ax.a[f] = std::abs(PetscRealPart(r.a[f])) > 0 ? 1 : 0;
        }
    }
    // The vector from the cell behind to the cell ahead along +xi_b: kNormalSign forient [x] (the jump
    // of the centroids). Periodic perturbed-line axes wrap by their length.
    const auto& xc = ctx_->cell_centroids();
    std::vector<std::vector<Real>> dx(static_cast<std::size_t>(n));
    for (int k = 0; k < n; ++k) dx[k] = o.jump(xc, n, k);
    const bool wrap = ctx_->geometry().type == MeshGeometry::Type::PerturbedLine;
    o.nrm.assign(F * static_cast<std::size_t>(n), 0);
    o.tc.assign(F * static_cast<std::size_t>(n), 0);
    const std::vector<Real> mask = Ops::values(*o.mask);
    Write w(*o.wface);
    for (std::size_t f = 0; f < F; ++f) {
        Real a2 = 0, l2 = 0, d[3] = {0, 0, 0};
        for (int k = 0; k < n; ++k) {
            a2 += area[f * n + k] * area[f * n + k];
            d[k] = Ops::kNormalSign * o.forient[f] * dx[k][f];
            if (wrap && ctx_->periodic()[k]) d[k] -= ctx_->lengths()[k] * std::round(d[k] / ctx_->lengths()[k]);
            l2 += d[k] * d[k];
        }
        const Real A = std::sqrt(a2);
        // On boundary faces the jump is the inside cell alone: no distance, and no flux crosses them.
        const Real ell = mask[f] != 0 && l2 > 0 ? std::sqrt(l2) : o.hf[f];
        o.fh[f] = ell;
        w.a[f] = A / ell;
        for (int k = 0; k < n; ++k) {
            // The area vector carries the face's own orientation: forient turns it to +xi_b.
            o.nrm[f * n + k] = A > 0 ? o.forient[f] * area[f * n + k] / A : 0;
            o.tc[f * n + k] = mask[f] != 0 && l2 > 0 ? d[k] / ell : o.nrm[f * n + k];
        }
    }
}

void ViscousRegularization::bind_poisson(const std::vector<const PoissonBracket*>& brackets)
{
    if (!gp_target_) return;
    for (const auto* b : brackets)
        if (const auto* lp = dynamic_cast<const LiePoissonBracket*>(b)) lp_ = lp;
    if (!lp_ || !lp_->has_conservative_fluxes())
        throw ConfigError(path_ + ".target", "guermond-popov is defined relative to the fluxes of the lie-poisson bracket "
                                             "with face_means: gibbs-duhem (and momentum_advection: adjoint-fiber)");
}

void ViscousRegularization::prepare(const State& x, const Gradient& dH, const State& poisson) const
{
    CellThermodynamics th;
    declib::Form nuf = ops_->F->zeros();
    face_viscosity(x, dH, poisson, th, nuf);
    if (gp_target_) prepare_target(x, dH, poisson, th, nuf);
    else prepare_channels(th, nuf);
}

void ViscousRegularization::face_viscosity(const State& x, const Gradient& dH, const State& poisson,
                                           CellThermodynamics& th, declib::Form& nuf) const
{
    auto& o = *ops_;
    const int n = o.n;
    const PetscInt N = o.cells;
    fluid_->thermodynamics(x, th);
    o.u.assign(static_cast<std::size_t>(N * n), 0);
    o.T.assign(static_cast<std::size_t>(N), 0);
    o.r.assign(static_cast<std::size_t>(N), 0);
    nu_.assign(static_cast<std::size_t>(N), 0);

    // u = dH/dm, T = dH/ds and r = dH/drho from the frozen gradient.
    {
        Read gm(dH[im_]), gr(dH[irho_]), gs(dH[is_]), sm(o.sign_m), sr(o.sign_rho);
        for (PetscInt c = 0; c < N; ++c) {
            for (int a = 0; a < n; ++a) o.u[c * n + a] = PetscRealPart(sm.a[c * n + a] * gm.a[c * n + a]);
            const Real T = PetscRealPart(sr.a[c] * gs.a[c]);
            if (!(T > 0)) throw Error("viscous-regularization: nonpositive temperature " + std::to_string(T));
            o.T[c] = T;
            o.r[c] = PetscRealPart(sr.a[c] * gr.a[c]);
        }
    }
    {
        Write t(*o.c2);
        for (PetscInt c = 0; c < N; ++c) t.a[c] = o.T[c];
    }
    {
        declib::Form Tc = o.c2->copy();
        o.mean(Tc, *o.Tface);
    }
    {
        {
            Write t(*o.c2);
            for (PetscInt c = 0; c < N; ++c) t.a[c] = std::log(o.T[c]);
        }
        declib::Form lc = o.c2->copy();
        o.mean(lc, *o.Tgeo);
        Write t(*o.Tgeo);
        for (PetscInt f = 0; f < o.faces; ++f) t.a[f] = std::exp(PetscRealPart(t.a[f]));
    }
    // grad^s u at the cell centers, and div u and |curl u|^2 for the compression switch.
    {
        Write g(*o.gm);
        for (PetscInt i = 0; i < N * n; ++i) g.a[i] = o.u[i];
    }
    o.grad->apply(*o.gm, *o.gsu);
    o.divu.assign(static_cast<std::size_t>(N), 0);
    o.curl2.assign(static_cast<std::size_t>(N), 0);
    {
        Write g(*o.gsu);
        for (PetscInt c = 0; c < N; ++c)
            for (int a = 0; a < n; ++a) {
                o.divu[c] += PetscRealPart(g.a[c * n * n + a * n + a]);
                for (int b = a + 1; b < n; ++b) {
                    const PetscScalar ab = g.a[c * n * n + a * n + b], ba = g.a[c * n * n + b * n + a];
                    o.curl2[c] += PetscRealPart((ab - ba) * (ab - ba));
                    g.a[c * n * n + a * n + b] = g.a[c * n * n + b * n + a] = 0.5 * (ab + ba);
                }
            }
    }

    // The base viscosity per cell.
    o.lam.assign(static_cast<std::size_t>(N), 0);
    for (PetscInt c = 0; c < N; ++c) {
        Real u2 = 0;
        for (int a = 0; a < n; ++a) u2 += o.u[c * n + a] * o.u[c * n + a];
        o.lam[c] = std::sqrt(u2) + std::sqrt(std::max<Real>(0, th.sound_speed2[c]));
        nu_[c] = coefficient_ == Coefficient::Constant ? value_ : c_max_ * o.h[c] * o.lam[c];
    }
    if (coefficient_ == Coefficient::EntropyViscosity) residual_viscosity(x, poisson, dH, th);
    max_nu_ = 0;
    for (PetscInt c = 0; c < N; ++c) max_nu_ = std::max(max_nu_, nu_[c]);
    MPI_Allreduce(MPI_IN_PLACE, &max_nu_, 1, MPIU_REAL, MPI_MAX, ctx_->comm());

    // The face viscosity eps: the mean of nu over the two cells, or the larger value (Rusanov),
    // scaled by the limiter factor; one value per face shared by every channel.
    if (face_max_) o.face_max_of([&](PetscInt c) { return nu_[c]; }, nuf);
    else o.face_mean_of([&](PetscInt c) { return nu_[c]; }, nuf);
    if (limiter_ != Limiter::None) {
        limit(th);
        VecPointwiseMult(nuf.global_vec(), nuf.global_vec(), o.fac->global_vec());
    }
}

void ViscousRegularization::prepare_target(const State& x, const Gradient& dH, const State& poisson,
                                           const CellThermodynamics& th, const declib::Form& nuf) const
{
    // target: guermond-popov. At factor 1 the flux of the bracket on dS is F_c - F* - W [U], with F_c the mean of
    // the two cells' Euler fluxes, F* the Lie-Poisson bracket's flux and W = c_max max(|u| + c) over the two
    // cells, so that the Poisson and the metric part together are the local Lax-Friedrichs scheme. The factor of
    // a face is c = 1 - theta (1 - c_H), with c_H the ratio of the coefficient block's face viscosity to h W.
    auto& o = *ops_;
    const int n = o.n, k = n + 2;
    const PetscInt N = o.cells;
    const auto F = static_cast<std::size_t>(o.faces);
    declib::Form Wform = o.F->zeros();
    o.face_max_of([&](PetscInt c) { return c_max_ * o.lam[c]; }, Wform);
    const std::vector<Real> W = Ops::values(Wform), nuh = Ops::values(nuf), mask = Ops::values(*o.mask);
    o.cH.assign(F, 1);
    declib::Form nuf0 = o.F->zeros();
    {
        Write w(nuf0);
        for (std::size_t f = 0; f < F; ++f) {
            w.a[f] = o.fh[f] * W[f]; // wface nuf0 = |f| W
            if (W[f] > 0) o.cH[f] = std::clamp<Real>(nuh[f] / (o.hf[f] * W[f]), 0, 1);
        }
    }
    // The central fluxes G(q u) of the cell densities q = rho, m_a, E + p, and the pressure flux mean(p) |f| nu_a.
    lp_->conservative_fluxes(x, dH, o.fstar);
    if (local_size(o.fstar[0]) != o.faces) throw Error("viscous-regularization: the flux spaces do not match");
    // Expanding faces of the Lie-Poisson bracket carry their upwinding in the transport: the target leaves
    // them without dissipation (c_H chi), which only the convex limiter restores.
    if (const auto* chi = lp_->compression_indicator())
        for (std::size_t f = 0; f < F; ++f) o.cH[f] *= (*chi)[f];
    o.dF.assign(static_cast<std::size_t>(k), std::vector<Real>(F, 0));
    Read sm(o.sign_m);
    auto central = [&](auto q, int pressure_axis, std::vector<Real>& out) {
        {
            Write g(*o.gm2);
            for (PetscInt c = 0; c < N; ++c)
                for (int a = 0; a < n; ++a)
                    g.a[c * n + a] = sm.a[c * n + a] * (q(c) * o.u[c * n + a] + (a == pressure_axis ? th.pressure[c] : 0));
        }
        o.G->apply(*o.gm2, *o.f1);
        out = Ops::values(*o.f1);
    };
    central([&](PetscInt c) { return th.density[c]; }, -1, o.dF[0]);
    for (int a = 0; a < n; ++a) central([&](PetscInt c) { return th.density[c] * o.u[c * n + a]; }, a, o.dF[1 + a]);
    central([&](PetscInt c) { return th.energy[c] + th.pressure[c]; }, -1, o.dF[k - 1]);
    for (int i = 0; i < k; ++i) {
        Read fs(o.fstar[static_cast<std::size_t>(i)]);
        for (std::size_t f = 0; f < F; ++f) o.dF[i][f] = mask[f] * (o.dF[i][f] - PetscRealPart(fs.a[f]));
    }
    prepare_channels(th, nuf0);

    o.theta.assign(F, 1);
    low_order_violations_ = 0;
    const bool in_step = o.step.sweep >= 0;
    if (in_step) step_limit(x, dH, poisson, th);
    else if (convex_limiter_) convex_limit(x, poisson, th);
    const auto kk = static_cast<std::size_t>(k * k);
    Real loc[2] = {0, 0}, tmin = 1;
    for (std::size_t f = 0; f < F; ++f) {
        // Inside a step the bracket keeps the target's factor c_H; the limiter's part is the flux Step::corr.
        const Real c = in_step ? o.cH[f] : 1 - o.theta[f] * (1 - o.cH[f]);
        for (std::size_t e = 0; e < kk; ++e) o.Lfull[kk * f + e] *= c;
        if (mask[f] != 0) {
            loc[0] += o.theta[f];
            loc[1] += 1;
            tmin = std::min(tmin, o.theta[f]);
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, loc, 2, MPIU_REAL, MPI_SUM, ctx_->comm());
    MPI_Allreduce(MPI_IN_PLACE, &tmin, 1, MPIU_REAL, MPI_MIN, ctx_->comm());
    MPI_Allreduce(MPI_IN_PLACE, &low_order_violations_, 1, MPIU_REAL, MPI_SUM, ctx_->comm());
    mean_theta_ = loc[1] > 0 ? loc[0] / loc[1] : 1;
    min_theta_ = tmin;
}

std::vector<Real> ViscousRegularization::min_specific_entropy(const State& x) const
{
    const PetscInt N = ops_->cells;
    Read xr(x[irho_]), xs(x[is_]);
    std::vector<Real> sig(static_cast<std::size_t>(N));
    for (PetscInt c = 0; c < N; ++c) sig[c] = PetscRealPart(xs.a[c]) / PetscRealPart(xr.a[c]);
    return neighbour_min(sig);
}

std::vector<Real> ViscousRegularization::neighbour_min(const std::vector<Real>& sig) const
{
    auto& o = *ops_;
    const PetscInt N = o.cells;
    const auto F = static_cast<std::size_t>(o.faces);
    const auto nc = static_cast<std::size_t>(N);
    const std::vector<Real> mask = Ops::values(*o.mask);
    std::vector<Real> smin = sig;
    // Along every axis: the face means m of sigma on the cell's interior faces give the neighbours'
    // values 2 m - sigma. With two faces, S = (m_- + m_+) / 2 and d(m) = +-(m_+ - m_-).
    const auto sm = o.fmean(sig);
    std::vector<Real> y(F), w(F);
    for (const auto& axis : o.axis) {
        const auto ax = Ops::values(*axis);
        for (std::size_t f = 0; f < F; ++f) {
            w[f] = mask[f] * ax[f];
            y[f] = w[f] * sm[f];
        }
        std::vector<Real> S(nc, 0), cnt(nc, 0), dd(nc, 0);
        o.add_mean_transpose(y, S);
        o.add_mean_transpose(w, cnt);
        o.add_div(y, dd);
        for (PetscInt c = 0; c < N; ++c) {
            Real m;
            if (cnt[c] > 0.75) m = S[c] - 0.5 * std::abs(dd[c]);
            else if (cnt[c] > 0.25) m = 2 * S[c];
            else continue;
            smin[c] = std::min(smin[c], 2 * m - sig[c]);
        }
    }
    return smin;
}

void ViscousRegularization::subcycle_low_order(const State& x) const
{
    // The low-order update of a step longer than the local Lax-Friedrichs scheme allows: forward-Euler substeps
    // U^{j+1} = U^j + d_j (rem0 + d(flux(U^j))) with flux = -(F_c + |f| W [U]) on the faces inside the domain, F_c
    // the mean of the two cells' Euler fluxes and W = c_max max(|u| + c), each within the budget
    // d_j sum_f 2 |f| W_f <= |cell| of its own state. The time average of the fluxes replaces the flux of the
    // start state, so that the update stays one flux-form step; every substep keeps rho > 0 and the smallest
    // specific entropy of a cell and its face neighbours, so the bound of the whole update is the smallest
    // specific entropy within as many neighbours as there were substeps.
    auto& o = *ops_;
    auto& st = o.step;
    const int n = o.n, k = n + 2;
    const PetscInt N = o.cells;
    const auto F = static_cast<std::size_t>(o.faces);
    const auto nc = static_cast<std::size_t>(N);
    const auto kc = static_cast<std::size_t>(k);
    const std::vector<Real> mask = Ops::values(*o.mask), wface = Ops::values(*o.wface);
    const Real inf = std::numeric_limits<Real>::infinity();
    // The largest step every cell allows with the face coefficients base = |f| W.
    auto budget = [&](const std::vector<Real>& base) {
        std::vector<Real> lamsum(nc, 0);
        o.add_mean_transpose(base, lamsum); // sum_f |f| W_f / 2
        Real tau = inf;
        for (PetscInt c = 0; c < N; ++c)
            if (lamsum[c] > 0) tau = std::min(tau, o.volume[c] / (4 * lamsum[c]));
        MPI_Allreduce(MPI_IN_PLACE, &tau, 1, MPIU_REAL, MPI_MIN, ctx_->comm());
        return tau;
    };
    Real tau = budget(o.base0);
    const Real slack = 1 + 1e-12;
    if (!(st.dt > slack * tau)) return;

    if (!st.sub) st.sub = std::make_unique<State>(x.space_ptr()->zeros());
    std::vector<std::vector<Real>> U = st.U0, flux(kc, std::vector<Real>(F, 0)), avg(kc, std::vector<Real>(F, 0));
    std::vector<Real> sg(nc), div(nc), base(F), u(nc * static_cast<std::size_t>(n)), lam(nc), q(nc);
    {
        Read xs(x[is_]);
        for (PetscInt c = 0; c < N; ++c) sg[c] = PetscRealPart(xs.a[c]);
    }
    const std::vector<Real> s0 = sg;
    CellThermodynamics th;
    Real left = st.dt, safety = 1;
    int count = 0, last_m = 0;
    // The state before the last substep, to take it again with half its length if it leaves the states of the
    // equation of state (max(|u| + c) is not a bound of the wave speeds of every Riemann problem).
    std::vector<std::vector<Real>> Uprev, avgprev;
    Real leftprev = left;
    for (;;) {
        // The state of the substep in (rho, m, s), its wave speeds and its local Lax-Friedrichs flux. The first
        // substep starts from the state of the step, with the same flux formula as the later ones.
        Real bad = 0;
        {
            Write wr((*st.sub)[irho_]), wm((*st.sub)[im_]), ws((*st.sub)[is_]);
            for (PetscInt c = 0; c < N; ++c) {
                const Real rho = U[0][c], w = 1 / o.volume[c];
                Real m2 = 0;
                for (int a = 0; a < n; ++a) m2 += U[1 + a][c] * U[1 + a][c];
                Real s = count == 0 ? s0[c] : std::numeric_limits<Real>::quiet_NaN();
                if (count > 0 && rho > 0)
                    s = fluid_->entropy_at_energy(rho * w, (U[k - 1][c] - 0.5 * m2 / rho) * w, sg[c] * w) * o.volume[c];
                if (!std::isfinite(s)) {
                    bad += 1;
                    continue;
                }
                sg[c] = s;
                wr.a[c] = rho;
                ws.a[c] = s;
                for (int a = 0; a < n; ++a) wm.a[c * n + a] = U[1 + a][c];
            }
        }
        MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPIU_REAL, MPI_SUM, ctx_->comm());
        if (bad > 0) {
            // The last substep left the states of the equation of state: take it again with half its length. If
            // that is not possible the update stays the single step of the start state, whose cells outside
            // the bounds the limiter counts.
            safety *= 0.5;
            if (count == 0 || safety < 1.0 / 64 || low_order_substeps_ - (count - 1) <= last_m) {
                return;
            }
            U = Uprev;
            avg = avgprev;
            left = leftprev;
            --count;
        } else {
            fluid_->thermodynamics(*st.sub, th);
            {
                Read sm(o.sign_m);
                for (PetscInt c = 0; c < N; ++c) {
                    Real u2 = 0;
                    for (int a = 0; a < n; ++a) {
                        u[c * n + a] = PetscRealPart(sm.a[c * n + a]) * U[1 + a][c] / U[0][c];
                        u2 += u[c * n + a] * u[c * n + a];
                    }
                    lam[c] = std::sqrt(u2) + std::sqrt(std::max<Real>(0, th.sound_speed2[c]));
                }
                declib::Form Wform = o.F->zeros();
                o.face_max_of([&](PetscInt c) { return c_max_ * lam[c]; }, Wform);
                const std::vector<Real> W = Ops::values(Wform);
                for (std::size_t f = 0; f < F; ++f) base[f] = mask[f] * wface[f] * o.fh[f] * W[f];
                auto central = [&](auto dens, int pressure_axis, std::vector<Real>& out) {
                    {
                        Write g(*o.gm2);
                        for (PetscInt c = 0; c < N; ++c)
                            for (int a = 0; a < n; ++a)
                                g.a[c * n + a] = sm.a[c * n + a] * (dens(c) * u[c * n + a] + (a == pressure_axis ? th.pressure[c] : 0));
                    }
                    o.G->apply(*o.gm2, *o.f1);
                    out = Ops::values(*o.f1);
                };
                auto set = [&](int i, const std::vector<Real>& jump) {
                    for (std::size_t f = 0; f < F; ++f) flux[i][f] = -(mask[f] * flux[i][f] + base[f] * jump[f]);
                };
                central([&](PetscInt c) { return th.density[c]; }, -1, flux[0]);
                set(0, o.jump(th.density));
                for (int a = 0; a < n; ++a) {
                    central([&](PetscInt c) { return th.density[c] * u[c * n + a]; }, a, flux[1 + a]);
                    for (PetscInt c = 0; c < N; ++c) q[c] = th.density[c] * u[c * n + a];
                    set(1 + a, o.jump(q));
                }
                central([&](PetscInt c) { return th.energy[c] + th.pressure[c]; }, -1, flux[k - 1]);
                set(k - 1, o.jump(th.energy));
            }
            tau = budget(base);
        }

        // As many equal substeps as the rest of the step needs with the present budget, up to the limit.
        const Real need = std::ceil(left / (slack * safety * tau));
        const int m = static_cast<int>(std::min<Real>(std::max<Real>(need, 1), low_order_substeps_ - count));
        const Real dj = left / m;
        Uprev = U;
        avgprev = avg;
        leftprev = left;
        last_m = m;
        for (int i = 0; i < k; ++i) {
            std::fill(div.begin(), div.end(), 0);
            o.add_div(flux[i], div);
            for (PetscInt c = 0; c < N; ++c) U[i][c] += dj * (st.rem0[i][c] + div[c]);
            for (std::size_t f = 0; f < F; ++f) avg[i][f] += dj * flux[i][f];
        }
        left -= dj;
        ++count;
        if (m == 1) break;
    }
    for (int i = 0; i < k; ++i) {
        for (std::size_t f = 0; f < F; ++f) st.flux0[i][f] = avg[i][f] / st.dt;
        st.low[i] = st.rem0[i];
        o.add_div(st.flux0[i], st.low[i]);
    }
    for (int j = 1; j < count; ++j) st.smin = neighbour_min(st.smin);
    substeps_ = count;
}

bool ViscousRegularization::step_sweep(int sweep, Real dt) const
{
    if (!gp_target_) return false;
    auto& st = ops_->step;
    st.sweep = sweep;
    st.dt = dt;
    st.limited = false;
    return true;
}

bool ViscousRegularization::step_admissible(const State& x) const
{
    const auto& st = ops_->step;
    const PetscInt N = ops_->cells;
    if (st.sweep < 0 || !convex_limiter_ || st.smin.size() != static_cast<std::size_t>(N)) return true;
    // The state only has to be one the sweep can be evaluated at, so the entropy bound is relaxed by the
    // entropy of a factor 2 in temperature at the heat capacity of the start of the step: a cell on the
    // bound moves across it by the size of the iteration's residual.
    int bad = 0;
    {
        Read xr(x[irho_]), xs(x[is_]);
        for (PetscInt c = 0; c < N && !bad; ++c) {
            const Real rho = PetscRealPart(xr.a[c]), s = PetscRealPart(xs.a[c]);
            if (!(rho > 0) || !(s >= (st.smin[c] - st.slack[c]) * rho)) bad = 1;
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_MAX, ctx_->comm());
    return bad == 0;
}

void ViscousRegularization::step_limit(const State& x, const Gradient& dH, const State& poisson,
                                       const CellThermodynamics& th) const
{
    // One sweep of an iteration for the step x0 -> x0 + dt R. In the components U = (rho, m, E) of a cell (E the
    // pairing of the tendency with the frozen gradient) the sweep's update is
    //   U = U0 + dt (rem + d(-F* + c_H Y1)),   rem = Poisson rate + d(F*),
    // with F* the Lie-Poisson bracket's fluxes and rem what the bracket has outside them (open boundaries, the
    // momentum defect of the frozen gradient). The low-order update is the forward-Euler step of the factor-1
    // scheme at x0, U_L = U0 + dt (rem0 + d(flux0)), flux0 = -F*_0 + Y1_0, plus dt (rem - rem0). The face flux
    // becomes flux0 + theta A, A = (-F* + c_H Y1) - flux0, with theta the largest value in [0, 1] for which
    // U_L + 2 n dt inc theta A keeps rho > 0 and s >= sigma_min rho in both cells of the face: the update is
    // the mean of these states over the cell's faces. The entropy bound is E - |m|^2 / (2 rho) >=
    // U(rho, sigma_min rho), a concave condition found by bisection with values of the internal energy only.
    // c_H and sigma_min are those of x0, and from the fourth sweep on theta does not increase, so that the
    // iteration settles.
    auto& o = *ops_;
    auto& st = o.step;
    const int n = o.n, k = n + 2;
    const PetscInt N = o.cells;
    const auto F = static_cast<std::size_t>(o.faces);
    const auto nc = static_cast<std::size_t>(N);
    const auto kc = static_cast<std::size_t>(k);
    const std::vector<Real> mask = Ops::values(*o.mask);

    // rem: the Poisson tendency (with the open-boundary term) as rates of (rho, m, E), plus d(F*).
    if (!st.scratch) st.scratch = std::make_unique<State>(poisson.space_ptr()->zeros());
    VecCopy(poisson.global_vec(), st.scratch->global_vec());
    lp_->open_boundary(x, dH, *st.scratch);
    std::vector<std::vector<Real>> rem(kc, std::vector<Real>(nc, 0)), fs(kc);
    {
        Read jr((*st.scratch)[irho_]), js((*st.scratch)[is_]), jm((*st.scratch)[im_]);
        for (PetscInt c = 0; c < N; ++c) {
            const Real dr = PetscRealPart(jr.a[c]);
            Real e = o.r[c] * dr + o.T[c] * PetscRealPart(js.a[c]);
            for (int a = 0; a < n; ++a) {
                const Real dm = PetscRealPart(jm.a[c * n + a]);
                rem[1 + a][c] = dm;
                e += o.u[c * n + a] * dm;
            }
            rem[0][c] = dr;
            rem[k - 1][c] = e;
        }
    }
    for (int i = 0; i < k; ++i) {
        fs[i] = Ops::values(o.fstar[static_cast<std::size_t>(i)]);
        o.add_div(fs[i], rem[i]);
    }

    if (st.sweep == 0) {
        st.cH = o.cH;
        st.rem0 = rem;
        st.flux0.assign(kc, std::vector<Real>(F, 0));
        st.low = rem;
        for (int i = 0; i < k; ++i) {
            for (std::size_t f = 0; f < F; ++f) st.flux0[i][f] = mask[f] * (o.Y1[i][f] - fs[i][f]);
            o.add_div(st.flux0[i], st.low[i]);
        }
        st.U0.assign(kc, std::vector<Real>(nc, 0));
        {
            Read xr(x[irho_]), xm(x[im_]);
            for (PetscInt c = 0; c < N; ++c) {
                st.U0[0][c] = PetscRealPart(xr.a[c]);
                for (int a = 0; a < n; ++a) st.U0[1 + a][c] = PetscRealPart(xm.a[c * n + a]);
                st.U0[k - 1][c] = th.energy[c] * o.volume[c];
            }
        }
        st.smin = min_specific_entropy(x);
        st.slack.resize(nc);
        for (PetscInt c = 0; c < N; ++c) st.slack[c] = std::log(2.0) * th.heat_capacity[c] / th.density[c];
        st.cap.assign(F, 1);
        substeps_ = 1;
        if (low_order_substeps_ > 1) subcycle_low_order(x);
    }
    if (st.cH.size() != F || st.U0.size() != kc)
        throw Error("viscous-regularization: a sweep of a step was announced without its first sweep");
    o.cH = st.cH;

    // The antidiffusive flux and the low-order state of the sweep.
    std::vector<std::vector<Real>> A(kc, std::vector<Real>(F, 0)), UL(kc, std::vector<Real>(nc, 0));
    for (int i = 0; i < k; ++i) {
        for (std::size_t f = 0; f < F; ++f) A[i][f] = mask[f] * (o.cH[f] * o.Y1[i][f] - fs[i][f]) - st.flux0[i][f];
        for (PetscInt c = 0; c < N; ++c) UL[i][c] = st.U0[i][c] + st.dt * (st.low[i][c] + rem[i][c] - st.rem0[i][c]);
    }
    st.corr.assign(kc, std::vector<Real>(F, 0));
    st.limited = false;
    if (!convex_limiter_) return;

    // psi >= 0 is the entropy bound of cell c at the cell integrals (rho, m, E) = U.
    const Real eps = std::numeric_limits<Real>::epsilon();
    std::vector<Real> U(kc);
    auto psi = [&](PetscInt c, const std::vector<Real>& v) {
        Real m2 = 0;
        for (int a = 0; a < n; ++a) m2 += v[1 + a] * v[1 + a];
        const Real ke = 0.5 * m2 / v[0], ei = v[k - 1] - ke, w = 1 / o.volume[c];
        const Real bound = o.volume[c] * fluid_->internal_energy(v[0] * w, st.smin[c] * v[0] * w);
        return ei - bound + 1e-13 * std::abs(ei) + 8 * eps * (std::abs(v[k - 1]) + ke);
    };
    std::vector<char> ok(nc, 1);
    for (PetscInt c = 0; c < N; ++c) {
        for (int i = 0; i < k; ++i) U[i] = UL[i][c];
        if (!(U[0] > 0) || !(psi(c, U) >= 0)) {
            ok[c] = 0;
            low_order_violations_ += 1;
        }
    }
    // The largest factor for the flux a (incidence sg) seen from cell c.
    const Real share = 2.0 * n;
    std::vector<Real> a(kc), P(kc);
    auto limit_side = [&](PetscInt c, Real sg) -> Real {
        bool any = false;
        for (int i = 0; i < k; ++i) {
            P[i] = share * st.dt * sg * a[i];
            any = any || P[i] != 0;
        }
        if (!any) return 1;
        if (!ok[c]) return 0;
        Real t = 1;
        const Real rl = UL[0][c];
        if (P[0] < 0) t = std::min(t, (rl - 1e-12 * std::abs(rl)) / (-P[0]));
        t = std::clamp<Real>(t, 0, 1);
        auto good = [&](Real tt) {
            for (int i = 0; i < k; ++i) U[i] = UL[i][c] + tt * P[i];
            return U[0] > 0 && psi(c, U) >= 0;
        };
        if (good(t)) return t;
        Real lo = 0, hi = t;
        for (int it = 0; it < 40; ++it) {
            const Real mid = 0.5 * (lo + hi);
            (good(mid) ? lo : hi) = mid;
        }
        return lo;
    };
    // Along every axis a cell has a face with incidence +1 and one with -1 (one of them at a wall): their fluxes
    // are S + D / 2 and S - D / 2 from the mean S and the difference D = d(y) of the face values.
    std::vector<Real> w(F), y(F);
    for (const auto& axis : o.axis) {
        const auto ax = Ops::values(*axis);
        for (std::size_t f = 0; f < F; ++f) w[f] = mask[f] * ax[f];
        std::vector<Real> cnt(nc, 0), dw(nc, 0);
        o.add_mean_transpose(w, cnt);
        o.add_div(w, dw);
        std::vector<std::vector<Real>> S(kc, std::vector<Real>(nc, 0)), D(kc, std::vector<Real>(nc, 0));
        for (int i = 0; i < k; ++i) {
            for (std::size_t f = 0; f < F; ++f) y[f] = w[f] * A[i][f];
            o.add_mean_transpose(y, S[i]);
            o.add_div(y, D[i]);
        }
        std::vector<Real> tp(nc, 1), tm(nc, 1);
        for (PetscInt c = 0; c < N; ++c) {
            if (cnt[c] > 0.75) {
                for (int i = 0; i < k; ++i) a[i] = S[i][c] + 0.5 * D[i][c];
                tp[c] = limit_side(c, 1);
                for (int i = 0; i < k; ++i) a[i] = S[i][c] - 0.5 * D[i][c];
                tm[c] = limit_side(c, -1);
            } else if (cnt[c] > 0.25) {
                for (int i = 0; i < k; ++i) a[i] = 2 * S[i][c];
                if (dw[c] > 0) tp[c] = limit_side(c, 1);
                else tm[c] = limit_side(c, -1);
            }
        }
        // theta of a face: the smaller of the values of its two cells (jump = value at incidence +1 minus -1).
        const auto mp = o.fmean(tp), jp = o.jump(tp), mm = o.fmean(tm), jm = o.jump(tm);
        for (std::size_t f = 0; f < F; ++f)
            if (w[f] != 0) o.theta[f] = std::clamp<Real>(std::min(mp[f] + 0.5 * jp[f], mm[f] - 0.5 * jm[f]), 0, 1);
    }
    for (std::size_t f = 0; f < F; ++f) {
        if (st.sweep >= 3) o.theta[f] = std::min(o.theta[f], st.cap[f]);
        st.cap[f] = o.theta[f];
        for (int i = 0; i < k; ++i) st.corr[i][f] = -(1 - o.theta[f]) * A[i][f];
    }
    st.limited = true;
}

void ViscousRegularization::convex_limit(const State& x, const State& poisson, const CellThermodynamics& th) const
{
    // The limited tendency of a cell is R = R_L - sum_f inc_f theta_f a_f, with R_L the tendency at factor 1
    // (Poisson part included), a_f = (1 - c_H) Y1_f the part of the face flux the high-order target removes and
    // inc_f = +-1 the incidence of the cell with the face. With tau the largest forward-Euler step of the
    // low-order scheme in the cell, tau sum_f 2 |f| W_f = |cell|, the update x + tau R is the mean over the
    // cell's 2 n faces of x_L - 2 n tau inc_f theta_f a_f, x_L = x + tau R_L. theta_f is the largest value in
    // [0, 1] for which every such term, for both cells of the face, keeps the two linear constraints
    // rho >= 0 and s - sigma_min rho >= 0 (sigma_min the smallest specific entropy of the cell and its face
    // neighbours). The entropy increment of a flux a is (a_E - r a_rho - u . a_m) / T with the cell's r, u, T.
    // For any step dt <= tau, x + dt R is a convex combination of x and x + tau R, so the factor needs no dt.
    // The entropy constraint is given a slack of 1e-13 of the heat capacity, so that round-off does not limit
    // faces between cells of equal specific entropy.
    auto& o = *ops_;
    const int n = o.n, k = n + 2;
    const PetscInt N = o.cells;
    const auto F = static_cast<std::size_t>(o.faces);
    const auto nc = static_cast<std::size_t>(N);
    const std::vector<Real> mask = Ops::values(*o.mask);
    std::vector<Real> pr(nc, 0), pm(nc * static_cast<std::size_t>(n), 0), pe(nc, 0), lamsum(nc, 0);
    o.add_div(o.Y1[0], pr);
    for (int a = 0; a < n; ++a) o.add_div(o.Y1[1 + a], pm, n, a);
    o.add_div(o.Y1[k - 1], pe);
    o.add_mean_transpose(o.base0, lamsum); // sum_f |f| W_f / 2

    Read xr(x[irho_]), xs(x[is_]), jr(poisson[irho_]), js(poisson[is_]);
    std::vector<Real> tau(nc), rL(nc), qL(nc);
    const std::vector<Real> smin = min_specific_entropy(x);
    for (PetscInt c = 0; c < N; ++c) {
        tau[c] = lamsum[c] > 0 ? o.volume[c] / (4 * lamsum[c]) : 0;
        Real up = 0;
        for (int a = 0; a < n; ++a) up += o.u[c * n + a] * pm[c * n + a];
        const Real ds = (pe[c] - o.r[c] * pr[c] - up) / o.T[c];
        const Real r1 = PetscRealPart(xr.a[c]) + tau[c] * (PetscRealPart(jr.a[c]) + pr[c]);
        const Real s1 = PetscRealPart(xs.a[c]) + tau[c] * (PetscRealPart(js.a[c]) + ds);
        rL[c] = r1;
        qL[c] = s1 - smin[c] * r1;
        // Round-off of s - sigma_min rho is measured against the heat capacity, an entropy density that does
        // not vanish where s does.
        const Real tol = 1e-13 * th.heat_capacity[c] * o.volume[c];
        if (!(r1 > 0) || qL[c] < -1e-12 * (std::abs(s1) + std::abs(smin[c] * r1)) - 10 * tol) low_order_violations_ += 1;
        qL[c] = std::max<Real>(0, qL[c]) + tol;
    }
    // Cell values on the two sides of every face: mean + 1/2 jump (incidence +1) and mean - 1/2 jump (-1).
    struct Sides {
        std::vector<Real> mean, jump;
        Real at(std::size_t f, Real sg) const { return mean[f] + 0.5 * sg * jump[f]; }
    };
    auto sides = [&](const std::vector<Real>& v, int stride = 1, int comp = 0) {
        return Sides{o.fmean(v, stride, comp), o.jump(v, stride, comp)};
    };
    const Sides tS = sides(tau), rS = sides(rL), qS = sides(qL), mS = sides(smin), gS = sides(o.r), TS = sides(o.T);
    std::vector<Sides> uS;
    for (int a = 0; a < n; ++a) uS.push_back(sides(o.u, n, a));
    const Real share = 2.0 * n;
    std::vector<Real> a(static_cast<std::size_t>(k));
    for (std::size_t f = 0; f < F; ++f) {
        if (mask[f] == 0) continue;
        for (int i = 0; i < k; ++i) a[i] = (1 - o.cH[f]) * o.Y1[i][f];
        Real lim = 1;
        for (const Real sg : {1.0, -1.0}) {
            Real ua = 0;
            for (int b = 0; b < n; ++b) ua += uS[b].at(f, sg) * a[1 + b];
            const Real step = share * tS.at(f, sg);
            const Real drho = -sg * step * a[0];
            const Real dq = -sg * step * ((a[k - 1] - gS.at(f, sg) * a[0] - ua) / TS.at(f, sg) - mS.at(f, sg) * a[0]);
            const Real rl = rS.at(f, sg);
            if (drho < 0) lim = std::min(lim, std::max<Real>(0, rl - 1e-12 * std::abs(rl)) / (-drho));
            if (dq < 0) lim = std::min(lim, std::max<Real>(0, qS.at(f, sg)) / (-dq));
        }
        o.theta[f] = std::clamp<Real>(lim, 0, 1);
    }
}

void ViscousRegularization::apply(const State&, const Gradient&, const Gradient& G, State& xdot) const
{
    auto& o = *ops_;
    const int n = o.n;
    const PetscInt N = o.cells;
    // Physical gradient values.
    std::vector<Real> gr(static_cast<std::size_t>(N)), gs(static_cast<std::size_t>(N)), gm(static_cast<std::size_t>(N * n));
    {
        Read a(G[irho_]), b(G[is_]), c(G[im_]), sm(o.sign_m), sr(o.sign_rho);
        for (PetscInt i = 0; i < N; ++i) {
            gr[i] = PetscRealPart(sr.a[i] * a.a[i]);
            gs[i] = PetscRealPart(sr.a[i] * b.a[i]);
        }
        for (PetscInt i = 0; i < N * n; ++i) gm[i] = PetscRealPart(sm.a[i] * c.a[i]);
    }
    std::vector<Real> drho(static_cast<std::size_t>(N), 0), ds(static_cast<std::size_t>(N), 0),
        dm(static_cast<std::size_t>(N * n), 0);
    apply_channels(gr, gm, gs, drho, dm, ds);
    if (heat_ != Heat::None) apply_heat(gs, ds);
    if (o.step.sweep >= 0 && o.step.limited) {
        // The limiter's flux of (rho, m, E) inside a step; its entropy rate is (a_E - r a_rho - u . a_m) / T.
        const int k = n + 2;
        const auto& K = o.step.corr;
        std::vector<Real> pr(static_cast<std::size_t>(N), 0), pe(pr), pm(static_cast<std::size_t>(N * n), 0);
        o.add_div(K[0], pr);
        for (int a = 0; a < n; ++a) o.add_div(K[1 + a], pm, n, a);
        o.add_div(K[k - 1], pe);
        for (PetscInt c = 0; c < N; ++c) {
            Real up = 0;
            for (int a = 0; a < n; ++a) {
                up += o.u[c * n + a] * pm[c * n + a];
                dm[c * n + a] += pm[c * n + a];
            }
            drho[c] += pr[c];
            ds[c] += (pe[c] - o.r[c] * pr[c] - up) / o.T[c];
        }
    }

    Write xr(xdot[irho_]), xs(xdot[is_]), xm(xdot[im_]);
    for (PetscInt c = 0; c < N; ++c) {
        xr.a[c] += drho[c];
        xs.a[c] += ds[c];
    }
    for (PetscInt i = 0; i < N * n; ++i) xm.a[i] += dm[i];
}

void ViscousRegularization::prepare_channels(const CellThermodynamics& th, const declib::Form& nuf_form) const
{
    auto& o = *ops_;
    const int n = o.n;
    const PetscInt N = o.cells;
    const auto F = static_cast<std::size_t>(o.faces);
    const std::vector<Real> nuf = Ops::values(nuf_form), mask = Ops::values(*o.mask), wface = Ops::values(*o.wface);
    std::vector<Real> base(F);
    for (std::size_t f = 0; f < F; ++f) base[f] = mask[f] * wface[f] * nuf[f];
    o.Tf = Ops::values(*o.Tface);

    // Cell values: |u|^2, the internal energy density rho e, and the inverse entropy Hessian
    // K^-1 = -d(rho, rho e)/d(-g/T, 1/T) of the internal-energy variables, from the pressure
    // p(g, T) (dp = rho dg + s dT) and its Hessian P: P_gg = rho / p_rho, P_gT = (s - p_T) / p_rho,
    // P_TT = C / T + (s - p_T)^2 / (rho p_rho), with p_rho = (dp/drho)_T = c^2 - T p_T^2 / (rho C)
    // and p_T = (dp/dT)_rho.
    std::vector<Real> u2(N), rhoe(N), Kw(static_cast<std::size_t>(3 * N));
    for (PetscInt c = 0; c < N; ++c) {
        Real q = 0;
        for (int a = 0; a < n; ++a) q += o.u[c * n + a] * o.u[c * n + a];
        u2[c] = q;
        const Real rho = th.density[c], T = o.T[c], C = th.heat_capacity[c], pT = th.pressure_temperature[c];
        rhoe[c] = th.energy[c] - 0.5 * rho * q;
        const Real g = o.r[c] + 0.5 * q, sig = (th.pressure[c] + rhoe[c] - rho * g) / T;
        // p_rho is a property of the state: with the state's own temperature it is positive for any frozen
        // gradient, and the Hessian P stays positive definite for any g and T > 0.
        const Real prho = th.sound_speed2[c] - th.temperature[c] * pT * pT / (rho * C);
        if (!(prho > 0 && C > 0)) throw Error("viscous-regularization: the entropy is not strictly concave here");
        const Real Pgg = rho / prho, PgT = (sig - pT) / prho, PTT = C / T + (sig - pT) * (sig - pT) / (rho * prho);
        Kw[3 * c] = T * Pgg;
        Kw[3 * c + 1] = T * (g * Pgg + T * PgT);
        Kw[3 * c + 2] = g * T * (g * Pgg + T * PgT) + T * T * (g * PgT + T * PTT);
    }

    // Face means of the velocity, for the momentum and kinetic energy carried by the mass flux.
    o.ub.assign(static_cast<std::size_t>(n), {});
    for (int a = 0; a < n; ++a) o.ub[a] = o.fmean(o.u, n, a);
    {
        const auto m2 = o.fmean(u2);
        o.Kt.assign(F, 0);
        for (std::size_t f = 0; f < F; ++f) {
            Real q = 0;
            for (int a = 0; a < n; ++a) q += o.ub[a][f] * o.ub[a][f];
            o.Kt[f] = q - 0.5 * m2[f];
        }
    }

    if (stress_ == Stress::Symmetric) {
        // Mass and internal energy: L z = d with z = -(X_rho, X_E)(dS) = ([g/T], -[1/T]) and
        // d = ([rho], [rho e]).
        std::vector<Real> zero(static_cast<std::size_t>(N * n), 0), one(N, 1), zr(N, 0);
        std::vector<Real> X1, X2;
        o.thermo_forces(zr, zero, one, X1, X2);
        const auto jr = o.jump(th.density), je = o.jump(rhoe);
        std::vector<std::vector<Real>> L0(3);
        for (int i = 0; i < 3; ++i) L0[i] = o.fmean(Kw, 3, i);
        o.Lth.assign(4 * F, 0);
        std::vector<Real> L(4);
        for (std::size_t f = 0; f < F; ++f) {
            L = {L0[0][f], L0[1][f], L0[1][f], L0[2][f]};
            const Real z[2] = {-X1[f], -X2[f]}, d[2] = {jr[f], je[f]};
            secant_update(2, L, z, d);
            for (int i = 0; i < 4; ++i) o.Lth[4 * f + i] = base[f] * L[i];
        }
        // Stress: weight |cell| factor eps mean(rho) mean(T), and the frozen face gradient of u.
        const auto rhof = o.fmean(th.density);
        o.Wst.assign(F, 0);
        for (std::size_t f = 0; f < F; ++f)
            o.Wst[f] = mask[f] * o.volf[f] * stress_factor_ * nuf[f] * rhof[f] * o.Tf[f];
        o.psiu = o.face_sym_gradient(o.u);
    } else {
        // The Abgrall-Busto-Dumbser bracket: L z = d on the conservative variables (rho, m, E), z the jump of
        // the entropy variables -(-r/T, -u/T, 1/T), d = ([rho], [m], [E]). The cell K^-1 = -dU/dv
        // follows from the internal-energy K^-1 by a Galilean boost.
        const int k = n + 2;
        const auto kk = static_cast<std::size_t>(k * k);
        std::vector<Real> KU(static_cast<std::size_t>(N) * kk);
        for (PetscInt c = 0; c < N; ++c)
            conservative_mobility<Real>(n, th.density[c], 1 / o.T[c], 0.5 * u2[c], &o.u[static_cast<std::size_t>(c * n)],
                                        &Kw[static_cast<std::size_t>(3 * c)], &KU[static_cast<std::size_t>(c) * kk]);
        std::vector<std::vector<Real>> L0(kk);
        for (int i = 0; i < k; ++i)
            for (int j = i; j < k; ++j) {
                L0[i * k + j] = o.fmean(KU, k * k, i * k + j);
                if (j != i) L0[j * k + i] = L0[i * k + j];
            }
        // Entropy variables and conservative variables per cell, then their jumps.
        std::vector<std::vector<Real>> zj(k), dj(k);
        {
            std::vector<Real> v(N), w(N);
            for (PetscInt c = 0; c < N; ++c) {
                v[c] = o.r[c] / o.T[c];
                w[c] = th.density[c];
            }
            zj[0] = o.jump(v);
            dj[0] = o.jump(w);
            for (int a = 0; a < n; ++a) {
                for (PetscInt c = 0; c < N; ++c) {
                    v[c] = o.u[c * n + a] / o.T[c];
                    w[c] = th.density[c] * o.u[c * n + a];
                }
                zj[1 + a] = o.jump(v);
                dj[1 + a] = o.jump(w);
            }
            for (PetscInt c = 0; c < N; ++c) {
                v[c] = -1 / o.T[c];
                w[c] = th.energy[c];
            }
            zj[k - 1] = o.jump(v);
            dj[k - 1] = o.jump(w);
        }
        o.Lfull.assign(kk * F, 0);
        if (gp_target_) {
            o.Y1.assign(static_cast<std::size_t>(k), std::vector<Real>(F, 0));
            o.base0 = base;
        }
        std::vector<Real> L(kk), z(k), d(k);
        for (std::size_t f = 0; f < F; ++f) {
            for (std::size_t e = 0; e < kk; ++e) L[e] = L0[e][f];
            for (int i = 0; i < k; ++i) {
                z[i] = zj[i][f];
                d[i] = dj[i][f];
            }
            // target: guermond-popov adds the flux difference F_c - F* to the diffusive flux base [U]. The
            // secant mobility reproduces the sum where it produces entropy (z . d > 0) and is the mean
            // mobility L0 elsewhere.
            if (gp_target_ && base[f] > 0)
                for (int i = 0; i < k; ++i) d[i] += o.dF[i][f] / base[f];
            secant_update(k, L, z.data(), d.data());
            for (std::size_t e = 0; e < kk; ++e) o.Lfull[kk * f + e] = base[f] * L[e];
            if (gp_target_)
                for (int i = 0; i < k; ++i) {
                    Real v = 0;
                    for (int j = 0; j < k; ++j) v += L[i * k + j] * z[j];
                    o.Y1[i][f] = -base[f] * v;
                }
        }
    }

    // Svärd's heat flux div(kappa grad T): weight |f| / h kappa.
    if (heat_ != Heat::None) {
        std::vector<Real> kap(F, heat_value_);
        if (heat_ == Heat::Scaled) {
            const auto Cf = o.fmean(th.heat_capacity);
            for (std::size_t f = 0; f < F; ++f) kap[f] = heat_coefficient_ * nuf[f] * Cf[f];
        } else if (heat_ == Heat::Prandtl) {
            // rho c_p = C + T p_T^2 / (rho p_rho).
            std::vector<Real> cp(N);
            for (PetscInt c = 0; c < N; ++c) {
                const Real rho = th.density[c], T = o.T[c], C = th.heat_capacity[c], pT = th.pressure_temperature[c];
                const Real prho = th.sound_speed2[c] - th.temperature[c] * pT * pT / (rho * C);
                cp[c] = C + T * pT * pT / (rho * prho);
            }
            const auto cpf = o.fmean(cp);
            for (std::size_t f = 0; f < F; ++f) kap[f] = nuf[f] * cpf[f] * (1 - prandtl_) / prandtl_;
        }
        Write we(*o.Went);
        for (std::size_t f = 0; f < F; ++f) we.a[f] = mask[f] * wface[f] * kap[f];
    }
}

void ViscousRegularization::apply_channels(const std::vector<Real>& gr, const std::vector<Real>& gm, const std::vector<Real>& gs,
                                      std::vector<Real>& drho, std::vector<Real>& dm, std::vector<Real>& ds) const
{
    auto& o = *ops_;
    const int n = o.n;
    const PetscInt N = o.cells;
    const auto F = static_cast<std::size_t>(o.faces);
    // The conservative-variable gradient phi = (a_rho - r a_s/T, a_m - u a_s/T, a_s/T) per cell, and
    // the adjoints (pr, pm, pe) of its channels, mapped back to (a_rho, a_m, a_s) at the end.
    std::vector<Real> pr(N, 0), pm(static_cast<std::size_t>(N * n), 0), pe(N, 0);
    if (stress_ == Stress::Symmetric) {
        std::vector<Real> X1, X2;
        o.thermo_forces(gr, gm, gs, X1, X2);
        std::vector<Real> Y1(F), Y2(F), y(F);
        for (std::size_t f = 0; f < F; ++f) {
            const Real* L = &o.Lth[4 * f];
            Y1[f] = L[0] * X1[f] + L[1] * X2[f];
            Y2[f] = L[2] * X1[f] + L[3] * X2[f];
        }
        o.add_div(Y1, pr);
        for (int a = 0; a < n; ++a) {
            for (std::size_t f = 0; f < F; ++f) y[f] = o.ub[a][f] * Y1[f];
            o.add_div(y, pm, n, a);
        }
        for (std::size_t f = 0; f < F; ++f) y[f] = o.Kt[f] * Y1[f] + Y2[f];
        o.add_div(y, pe);

        // Stress: Psi_k = sym(G(a_m))_kb - mean(a_s) / mean(T) sym(G(u))_kb.
        if (stress_factor_ > 0) {
            const auto theta = o.fmean(gs);
            auto psi = o.face_sym_gradient(gm);
            std::vector<Real> work(F, 0);
            for (int k = 0; k < n; ++k)
                for (std::size_t f = 0; f < F; ++f) {
                    psi[k][f] = o.Wst[f] * (psi[k][f] - theta[f] / o.Tf[f] * o.psiu[k][f]);
                    work[f] -= psi[k][f] * o.psiu[k][f] / o.Tf[f];
                }
            o.add_face_sym_gradient_transpose(psi, dm);
            o.add_mean_transpose(work, ds);
        }
    } else {
        const int k = n + 2;
        const auto kk = static_cast<std::size_t>(k * k);
        std::vector<Real> phi(N);
        std::vector<std::vector<Real>> X(k), Y(k, std::vector<Real>(F, 0));
        for (PetscInt c = 0; c < N; ++c) phi[c] = gr[c] - o.r[c] * gs[c] / o.T[c];
        X[0] = o.jump(phi);
        for (int a = 0; a < n; ++a) {
            for (PetscInt c = 0; c < N; ++c) phi[c] = gm[c * n + a] - o.u[c * n + a] * gs[c] / o.T[c];
            X[1 + a] = o.jump(phi);
        }
        for (PetscInt c = 0; c < N; ++c) phi[c] = gs[c] / o.T[c];
        X[k - 1] = o.jump(phi);
        for (std::size_t f = 0; f < F; ++f) {
            const Real* L = &o.Lfull[kk * f];
            for (int i = 0; i < k; ++i)
                for (int j = 0; j < k; ++j) Y[i][f] += L[i * k + j] * X[j][f];
        }
        o.add_div(Y[0], pr);
        for (int a = 0; a < n; ++a) o.add_div(Y[1 + a], pm, n, a);
        o.add_div(Y[k - 1], pe);
    }
    for (PetscInt c = 0; c < N; ++c) {
        drho[c] += pr[c];
        Real up = 0;
        for (int a = 0; a < n; ++a) {
            dm[c * n + a] += pm[c * n + a];
            up += o.u[c * n + a] * pm[c * n + a];
        }
        ds[c] += (pe[c] - o.r[c] * pr[c] - up) / o.T[c];
    }
}

void ViscousRegularization::apply_heat(const std::vector<Real>& gs, std::vector<Real>& ds) const
{
    // Phi = Tg [a_s / T] with weights Went; Tg^2 [1/T] = -[T] across a face.
    auto& o = *ops_;
    const PetscInt N = o.cells;
    {
        Write psi(*o.c1);
        for (PetscInt c = 0; c < N; ++c) psi.a[c] = gs[c] / o.T[c];
    }
    o.d->apply_transpose(*o.c1, *o.f1);
    {
        Write y(*o.f1);
        Read t(*o.Tgeo), w(*o.Went);
        for (PetscInt f = 0; f < o.faces; ++f) y.a[f] = t.a[f] * w.a[f] * t.a[f] * y.a[f];
    }
    o.d->apply(*o.f1, *o.c1);
    Read z(*o.c1);
    for (PetscInt c = 0; c < N; ++c) ds[c] += PetscRealPart(z.a[c]) / o.T[c];
}

void ViscousRegularization::residual_viscosity(const State& x, const State& poisson, const Gradient& dH,
                                               const CellThermodynamics& th) const
{
    // nu = min(c_max h lambda, c_E h^2 R / n): R a residual per unit volume that vanishes, up to
    // truncation error, where the flow is smooth, and n = max |q - mean q| of the quantity q whose
    // residual it is. Time derivatives come from the Poisson part of the tendency, fluxes from the
    // centered interior product.
    auto& o = *ops_;
    const int n = o.n;
    const PetscInt N = o.cells;
    // c1 = div_h(value u) |cell|.
    auto flux_divergence = [&](auto value) {
        {
            Write a(*o.c2);
            for (PetscInt c = 0; c < N; ++c) a.a[c] = value(c) * o.volume[c];
        }
        o.ip->apply(*o.gm, *o.c2, *o.f1);
        VecPointwiseMult(o.f1->global_vec(), o.f1->global_vec(), o.mask->global_vec());
        o.d->apply(*o.f1, *o.c1);
        Read d(*o.c1);
        std::vector<Real> out(static_cast<std::size_t>(N));
        for (PetscInt c = 0; c < N; ++c) out[c] = PetscRealPart(d.a[c]);
        return out;
    };
    Read xr(x[irho_]), xs(x[is_]), pr(poisson[irho_]), ps(poisson[is_]);
    std::vector<Real> sigma(static_cast<std::size_t>(N));
    for (PetscInt c = 0; c < N; ++c) sigma[c] = PetscRealPart(xs.a[c]) / PetscRealPart(xr.a[c]);
    // The residual R / n of one quantity, per cell.
    auto normalized = [&](Residual residual) {
        std::vector<Real> R(static_cast<std::size_t>(N)), q(static_cast<std::size_t>(N));
        if (residual == Residual::Energy) {
            // Total energy: dE/dt + div((E + p) u).
            const auto div = flux_divergence([&](PetscInt c) { return th.energy[c] + th.pressure[c]; });
            Read pm(poisson[im_]), gr(dH[irho_]), sr(o.sign_rho);
            for (PetscInt c = 0; c < N; ++c) {
                Real dE = PetscRealPart(sr.a[c] * gr.a[c] * pr.a[c]) + o.T[c] * PetscRealPart(ps.a[c]);
                for (int a = 0; a < n; ++a) dE += o.u[c * n + a] * PetscRealPart(pm.a[c * n + a]);
                R[c] = std::abs(dE + div[c]) / o.volume[c];
                q[c] = th.energy[c];
            }
        } else if (residual == Residual::SpecificEntropy) {
            // Specific entropy sigma = s / rho: d sigma/dt + u . grad sigma, with
            // u . grad sigma = div(sigma u) - sigma div u.
            const auto dsu = flux_divergence([&](PetscInt c) { return sigma[c]; });
            const auto du = flux_divergence([](PetscInt) { return 1.0; });
            for (PetscInt c = 0; c < N; ++c) {
                const Real r = PetscRealPart(xr.a[c]);
                const Real dsig = (PetscRealPart(ps.a[c]) - sigma[c] * PetscRealPart(pr.a[c])) / r;
                R[c] = std::abs(dsig + (dsu[c] - sigma[c] * du[c]) / o.volume[c]);
                q[c] = sigma[c];
            }
        } else {
            // eta = rho (sigma - sigma_0)^2, sigma_0 the mean specific entropy: d eta/dt + div(eta u).
            Real loc[2] = {0, 0};
            for (PetscInt c = 0; c < N; ++c) {
                loc[0] += PetscRealPart(xs.a[c]);
                loc[1] += PetscRealPart(xr.a[c]);
            }
            MPI_Allreduce(MPI_IN_PLACE, loc, 2, MPIU_REAL, MPI_SUM, ctx_->comm());
            const Real s0 = loc[0] / loc[1];
            for (PetscInt c = 0; c < N; ++c) q[c] = th.density[c] * (sigma[c] - s0) * (sigma[c] - s0);
            const auto div = flux_divergence([&](PetscInt c) { return q[c]; });
            for (PetscInt c = 0; c < N; ++c) {
                const Real deta = 2 * (sigma[c] - s0) * PetscRealPart(ps.a[c]) +
                                  (s0 * s0 - sigma[c] * sigma[c]) * PetscRealPart(pr.a[c]);
                R[c] = std::abs(deta + div[c]) / o.volume[c];
            }
        }
        Real loc = 0;
        for (PetscInt c = 0; c < N; ++c) loc += q[c];
        PetscInt total = 0;
        MPI_Allreduce(&N, &total, 1, MPIU_INT, MPI_SUM, ctx_->comm());
        MPI_Allreduce(MPI_IN_PLACE, &loc, 1, MPIU_REAL, MPI_SUM, ctx_->comm());
        const Real mean = loc / static_cast<Real>(total);
        Real dev = 0;
        for (PetscInt c = 0; c < N; ++c) dev = std::max(dev, std::abs(q[c] - mean));
        MPI_Allreduce(MPI_IN_PLACE, &dev, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
        const Real scale = dev > 0 ? dev : 1;
        for (PetscInt c = 0; c < N; ++c) R[c] /= scale;
        return R;
    };
    std::vector<Real> R(static_cast<std::size_t>(N), 0);
    for (const Residual r : residuals_) {
        const auto Rk = normalized(r);
        for (PetscInt c = 0; c < N; ++c) R[c] = std::max(R[c], Rk[c]);
    }
    for (PetscInt c = 0; c < N; ++c) nu_[c] = std::min(nu_[c], c_E_ * o.h[c] * o.h[c] * R[c]);
}

void ViscousRegularization::limit(const CellThermodynamics& th) const
{
    // Factors in [0, 1] per face and channel that scale the face viscosity.
    //
    // Ratio limiters (minbee, van Leer, van Albada): on a face e normal to axis b with jump j of the
    // indicator q, and j_-, j_+ the jumps on the faces before and after it along b, the factor is
    // 1 - min(L(j_- / j), L(j_+ / j)) with L the limiter clipped to [0, 1]. The neighbouring jumps
    // come from the face means: with S = mean^T(J_b) (the mean of the two jumps of every cell along
    // b), 4 mean(S) - 2 j = j_- + j_+ and 2 [S] = +-(j_+ - j_-). The factor is symmetric in j_-, j_+
    // and unchanged when every jump changes sign, so the face orientations do not matter.
    //
    // Jameson's switch: psi = |q_- - 2 q + q_+| / (q_- + 2 q + q_+) per cell and axis, from the mean
    // of the face means along b (one-sided next to a boundary); the factor on a face is
    // min(1, switch_scale max(psi_1, psi_2)).
    //
    // Compression switch: psi = (div u)^2 / ((div u)^2 + |curl u|^2 + (t lambda / h)^2) where
    // div u < 0 and 0 elsewhere (t = compression_threshold); the factor is max(psi_1, psi_2).
    //
    // Second difference: psi = |j_+ - j_-| / (|j_+| + |j_-|) per cell and axis, with j_-, j_+ the jumps of
    // q on the cell's two faces along the axis (1 with a single interior face); the factor on a face
    // normal to the axis is max(psi_1, psi_2), the largest over the indicators q.
    auto& o = *ops_;
    const PetscInt N = o.cells;
    if (!o.fac) o.fac = std::make_unique<declib::Form>(o.F->zeros());
    o.fac->fill(1);
    if (limiter_ == Limiter::Compression) {
        std::vector<Real> psi(static_cast<std::size_t>(N), 0);
        for (PetscInt c = 0; c < N; ++c) {
            const Real d = o.divu[c], eps = compression_threshold_ * o.lam[c] / o.h[c];
            if (d < 0) psi[c] = d * d / (d * d + o.curl2[c] + eps * eps + 1e-300);
        }
        o.face_max_of([&](PetscInt c) { return psi[c]; }, *o.fac);
    } else if (limiter_ == Limiter::SecondDifference) {
        // Indicators: the density, the pressure and the Mach numbers u_k / c (shifted by 10, so that a
        // fluid at rest has a scale).
        std::vector<std::vector<Real>> qs{th.density, th.pressure};
        for (int a = 0; a < o.n; ++a) {
            std::vector<Real> q(static_cast<std::size_t>(N));
            for (PetscInt c = 0; c < N; ++c)
                q[c] = o.u[c * o.n + a] / std::sqrt(std::max<Real>(1e-300, th.sound_speed2[c])) + 10;
            qs.push_back(std::move(q));
        }
        indicator_factor(qs, *o.fac);
    } else {
        switch (indicator_) {
        case Indicator::Density: indicator_factor({th.density}, *o.fac); break;
        case Indicator::Pressure: indicator_factor({th.pressure}, *o.fac); break;
        default: indicator_factor({th.energy}, *o.fac); break;
        }
    }
    phi_.assign(static_cast<std::size_t>(o.faces), 0);
    Real loc[2] = {0, 0};
    {
        Read m(*o.mask), f0(*o.fac);
        for (PetscInt f = 0; f < o.faces; ++f) {
            phi_[f] = 1 - PetscRealPart(f0.a[f]);
            if (PetscRealPart(m.a[f]) != 0) {
                loc[0] += PetscRealPart(f0.a[f]);
                loc[1] += 1;
            }
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, loc, 2, MPIU_REAL, MPI_SUM, ctx_->comm());
    mean_factor_ = loc[1] > 0 ? loc[0] / loc[1] : 1;
}

void ViscousRegularization::indicator_factor(const std::vector<std::vector<Real>>& qs, declib::Form& out) const
{
    // The largest factor (the most viscosity) over the indicators qs, on every face (1 off the
    // interior faces, where no diffusive flux passes).
    auto& o = *ops_;
    const PetscInt N = o.cells;
    std::vector<Real> best(static_cast<std::size_t>(o.faces), 0);
    declib::Form J = o.F->zeros(), Jb = o.F->zeros(), A = o.F->zeros(), B = o.F->zeros(), m1 = o.F->zeros();
    declib::Form S = o.C->zeros(), cnt = o.C->zeros();
    const auto limiter = [this](Real r) {
        switch (limiter_) {
        case Limiter::VanLeer: return r > 0 ? std::min<Real>(1, 2 * r / (1 + r)) : 0;
        case Limiter::VanAlbada: return std::clamp<Real>((r * r + r) / (r * r + 1), 0, 1);
        default: return std::clamp<Real>(r, 0, 1);
        }
    };
    for (const auto& q : qs) {
        Real qmax = 0;
        for (PetscInt c = 0; c < N; ++c) qmax = std::max(qmax, std::abs(q[c]));
        MPI_Allreduce(MPI_IN_PLACE, &qmax, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
        const Real tiny = 1e-12 * (qmax > 0 ? qmax : 1);
        if (limiter_ == Limiter::SecondDifference) {
            {
                declib::Form qc = o.C->zeros();
                {
                    Write a(qc);
                    for (PetscInt c = 0; c < N; ++c) a.a[c] = q[c];
                }
                o.d->apply_transpose(qc, J);
            }
            VecPointwiseMult(J.global_vec(), J.global_vec(), o.mask->global_vec());
            for (const auto& axis : o.axis) {
                VecPointwiseMult(Jb.global_vec(), J.global_vec(), axis->global_vec());
                o.d->apply(Jb, S); // j_+ - j_- up to a sign
                VecAbs(Jb.global_vec());
                o.mean_transpose(Jb, cnt); // (|j_-| + |j_+|) / 2
                std::vector<Real> psi(static_cast<std::size_t>(N), 0);
                {
                    Read sa(S), ca(cnt);
                    for (PetscInt c = 0; c < N; ++c) {
                        const Real den = 2 * PetscRealPart(ca.a[c]) + 1e-14 * std::abs(q[c]);
                        if (den > 0) psi[c] = std::min<Real>(1, std::abs(PetscRealPart(sa.a[c])) / den);
                    }
                }
                o.face_max_of([&](PetscInt c) { return psi[c]; }, A);
                Read ax(*axis), m(*o.mask), a(A);
                for (PetscInt f = 0; f < o.faces; ++f)
                    if (PetscRealPart(ax.a[f]) != 0 && PetscRealPart(m.a[f]) != 0)
                        best[f] = std::max(best[f], std::clamp<Real>(PetscRealPart(a.a[f]), 0, 1));
            }
            continue;
        }
        if (limiter_ == Limiter::Jameson) {
            o.face_mean_of([&](PetscInt c) { return q[c]; }, m1);
            VecPointwiseMult(m1.global_vec(), m1.global_vec(), o.mask->global_vec());
            for (const auto& axis : o.axis) {
                VecPointwiseMult(Jb.global_vec(), m1.global_vec(), axis->global_vec());
                o.mean_transpose(Jb, S); // sum of the interior face means along b, weighted 1/2
                VecPointwiseMult(Jb.global_vec(), o.mask->global_vec(), axis->global_vec());
                o.mean_transpose(Jb, cnt); // sum of the weights
                std::vector<Real> psi(static_cast<std::size_t>(N), 1);
                {
                    Read sa(S), ca(cnt);
                    for (PetscInt c = 0; c < N; ++c) {
                        const Real w = PetscRealPart(ca.a[c]);
                        if (w <= 0) continue;
                        const Real avg = PetscRealPart(sa.a[c]) / w;
                        psi[c] = std::abs(avg) > tiny ? std::min<Real>(1, std::abs(avg - q[c]) / std::abs(avg)) : 1;
                    }
                }
                o.face_max_of([&](PetscInt c) { return psi[c]; }, A);
                Read ax(*axis), m(*o.mask), a(A);
                for (PetscInt f = 0; f < o.faces; ++f)
                    if (PetscRealPart(ax.a[f]) != 0 && PetscRealPart(m.a[f]) != 0)
                        best[f] = std::max(best[f], std::min<Real>(1, switch_scale_ * PetscRealPart(a.a[f])));
            }
            continue;
        }
        {
            declib::Form qc = o.C->zeros();
            {
                Write a(qc);
                for (PetscInt c = 0; c < N; ++c) a.a[c] = q[c];
            }
            o.d->apply_transpose(qc, J);
        }
        VecPointwiseMult(J.global_vec(), J.global_vec(), o.mask->global_vec());
        for (const auto& axis : o.axis) {
            VecPointwiseMult(Jb.global_vec(), J.global_vec(), axis->global_vec());
            o.mean_transpose(Jb, S);
            o.mean(S, A);
            o.d->apply_transpose(S, B);
            Read ax(*axis), m(*o.mask), j(J), a(A), bb(B);
            for (PetscInt f = 0; f < o.faces; ++f) {
                if (PetscRealPart(ax.a[f]) == 0 || PetscRealPart(m.a[f]) == 0) continue;
                const Real je = PetscRealPart(j.a[f]);
                Real phi = 0;
                if (std::abs(je) > tiny) {
                    const Real sum = 4 * PetscRealPart(a.a[f]) - 2 * je, diff = 2 * PetscRealPart(bb.a[f]);
                    phi = std::min(limiter(0.5 * (sum - diff) / je), limiter(0.5 * (sum + diff) / je));
                }
                best[f] = std::max(best[f], 1 - phi);
            }
        }
    }
    Write w(out);
    Read m(*o.mask);
    for (PetscInt f = 0; f < o.faces; ++f) w.a[f] = PetscRealPart(m.a[f]) != 0 ? best[f] : 1;
}

namespace {

namespace vw = declib::valuewise;

/**
 * The cell values of the channels (the loop of prepare_channels()) from the gradient temperature T, the
 * gradient r = dH/drho, the velocity u (n values) and the seven fields of CellThermodynamics. Outputs: |u|^2,
 * rho e, the three entries of K^-1, 1 / T, r / T, ln T, rho c_p, then u_a / T for every a.
 */
struct ViscousCellKernel {
    int n = 1;

    template <class S>
    void operator()(PetscInt, const S* in, S* out) const
    {
        using std::log;
        using gemina::log;
        const S& T = in[0];
        const S& r = in[1];
        const S* u = in + 2;
        const S* th = in + 2 + n; // density, temperature, c^2, C, p, E, p_T
        if (!(value(T) > 0)) throw Error("viscous-regularization: nonpositive temperature " + std::to_string(value(T)));
        S q = 0;
        for (int a = 0; a < n; ++a) q += u[a] * u[a];
        const S& rho = th[0];
        const S& C = th[3];
        const S& pT = th[6];
        const S rhoe = th[5] - 0.5 * rho * q;
        const S g = r + 0.5 * q, sig = (th[4] + rhoe - rho * g) / T;
        const S prho = th[2] - th[1] * pT * pT / (rho * C);
        if (!(value(prho) > 0 && value(C) > 0)) throw Error("viscous-regularization: the entropy is not strictly concave here");
        const S Pgg = rho / prho, PgT = (sig - pT) / prho, PTT = C / T + (sig - pT) * (sig - pT) / (rho * prho);
        out[0] = q;
        out[1] = rhoe;
        out[2] = T * Pgg;
        out[3] = T * (g * Pgg + T * PgT);
        out[4] = g * T * (g * Pgg + T * PgT) + T * T * (g * PgT + T * PTT);
        out[5] = 1.0 / T;
        out[6] = r / T;
        out[7] = log(T);
        out[8] = C + T * pT * pT / (rho * prho);
        for (int a = 0; a < n; ++a) out[9 + a] = u[a] / T;
    }
};

/// The secant mobility of a face (prepare_channels()): from the means of K^-1 (3), the forces (X_rho, X_E) of
/// the unit entropy gradient, the jumps of rho and rho e, and the face weight; outputs the 4 entries of
/// weight x L.
struct ViscousFaceKernel {
    template <class S>
    void operator()(PetscInt, const S* in, S* out) const
    {
        S L[4] = {in[0], in[1], in[1], in[2]};
        const S z[2] = {-in[3], -in[4]}, d[2] = {in[5], in[6]};
        secant_update(2, L, z, d);
        for (int i = 0; i < 4; ++i) out[i] = in[7] * L[i];
    }
};

/// The cell's conservative-variable mobility (stress: full) from rho, 1 / T, |u|^2, u (n values) and the
/// internal-energy mobility (3): the k (k + 1) / 2 upper-triangle entries of K^-1, k = n + 2, row by row.
struct FullCellKernel {
    int n = 1;

    template <class S>
    void operator()(PetscInt, const S* in, S* out) const
    {
        const int k = n + 2;
        std::vector<S> K(static_cast<std::size_t>(k * k));
        conservative_mobility<S>(n, in[0], in[1], 0.5 * in[2], in + 3, in + 3 + n, K.data());
        int e = 0;
        for (int i = 0; i < k; ++i)
            for (int j = i; j < k; ++j) out[e++] = K[static_cast<std::size_t>(i * k + j)];
    }
};

/// The face's secant mobility (stress: full) from the means of the cells' K^-1 (k (k + 1) / 2), the jumps z of
/// the entropy variables (k), the jumps d of the conservative variables (k) and the face weight: the k^2
/// entries of weight x L.
struct FullFaceKernel {
    int n = 1;

    template <class S>
    void operator()(PetscInt, const S* in, S* out) const
    {
        const int k = n + 2;
        const int t = k * (k + 1) / 2;
        std::vector<S> L(static_cast<std::size_t>(k * k));
        int e = 0;
        for (int i = 0; i < k; ++i)
            for (int j = i; j < k; ++j) {
                L[static_cast<std::size_t>(i * k + j)] = in[e];
                L[static_cast<std::size_t>(j * k + i)] = in[e];
                ++e;
            }
        secant_update(k, L.data(), in + t, in + t + k);
        for (int i = 0; i < k * k; ++i) out[i] = in[t + 2 * k] * L[static_cast<std::size_t>(i)];
    }
};

} // namespace

std::vector<declib::Expr> ViscousRegularization::expression(const StateExprs& x, const GradientExprs& dH,
                                                            const GradientExprs& dS, const StateExprs& poisson) const
{
    if (gp_target_) return {};
    auto& o = *ops_;
    const VariableSet& vars = *vars_;
    const int n = o.n;
    const std::size_t m = vars.size();
    auto or_zero = [](const declib::Expr& e, const declib::SpacePtr& V) {
        return e ? e : declib::Expr::constant(V->zeros(), "zero");
    };
    auto constant = [](const declib::Form& f, const std::string& name) { return declib::Expr::constant(f.copy(), name); };

    // Linear maps: signed physical values, face means and jumps, divergences, components of vectors.
    declib::Form sc = o.C->zeros(), sm = o.M->zeros();
    VecCopy(o.sign_rho, sc.global_vec());
    VecCopy(o.sign_m, sm.global_vec());
    const declib::Expr Sc = constant(sc, "pairing signs"), Sm = constant(sm, "pairing signs of m");
    const auto toC_r = declib::layout_identity(vars.dual_space(vars[irho_].name), o.C);
    const auto toC_s = declib::layout_identity(vars.dual_space(vars[is_].name), o.C);
    auto Gr = [&](const declib::Expr& e) { return vw::multiply((*toC_r)(e), Sc); };
    auto Gs = [&](const declib::Expr& e) { return vw::multiply((*toC_s)(e), Sc); };
    auto Gm = [&](const declib::Expr& e) { return vw::multiply(e, Sm); };
    const auto mean = face_mean_operator(*o.fm, o.C, o.F);
    const auto meanT = declib::transpose(mean);
    const auto jump = declib::transpose(o.d);
    std::vector<declib::OpPtr> pick, put;
    for (int a = 0; a < n; ++a) {
        std::vector<Scalar> e(static_cast<std::size_t>(n), 0);
        e[static_cast<std::size_t>(a)] = 1;
        pick.push_back(declib::fiber_map(o.M, o.C, e));
        put.push_back(declib::fiber_map(o.C, o.M, e));
    }

    // The frozen face viscosity, from (x, dH, poisson).
    std::vector<declib::Expr> in = x;
    for (std::size_t i = 0; i < m; ++i) in.push_back(or_zero(dH[i], vars.dual_space(vars[i].name)));
    for (std::size_t i = 0; i < m; ++i) in.push_back(or_zero(poisson[i], vars.space(vars[i].name)));
    if (!o.gx) {
        o.gx = std::make_unique<State>(vars.make_state());
        o.gp = std::make_unique<State>(vars.make_state());
        o.gh = std::make_unique<Gradient>(vars.make_gradient());
    }
    o.graph_nuf.push_back(std::make_unique<declib::Form>(o.F->zeros()));
    declib::Form* nuf_out = o.graph_nuf.back().get();
    // A constant viscosity without a limiter is a constant of the graph, so the bracket's derivatives are exact.
    const bool constant_nu = coefficient_ == Coefficient::Constant && limiter_ == Limiter::None;
    if (constant_nu) {
        if (face_max_) o.face_max_of([&](PetscInt) { return value_; }, *nuf_out);
        else o.face_mean_of([&](PetscInt) { return value_; }, *nuf_out);
        nu_.assign(static_cast<std::size_t>(o.cells), value_);
        max_nu_ = value_;
    }
    const declib::Expr nuf = constant_nu ? declib::Expr::constant(nuf_out->copy(), "face viscosity") : frozen_nodes(
        "viscous-regularization face viscosity", in, {nuf_out},
        [this, m](const std::vector<const declib::Form*>& v, const std::vector<declib::Form*>& out) {
            auto& o = *ops_;
            for (std::size_t i = 0; i < m; ++i) {
                VecCopy(v[i]->global_vec(), (*o.gx)[i].global_vec());
                VecCopy(v[m + i]->global_vec(), (*o.gh)[i].global_vec());
                VecCopy(v[2 * m + i]->global_vec(), (*o.gp)[i].global_vec());
            }
            CellThermodynamics th;
            face_viscosity(*o.gx, *o.gh, *o.gp, th, *out[0]);
        })[0];

    // Cell values.
    const declib::Expr T = Gs(dH.at(is_)), r = Gr(dH.at(irho_)), uM = Gm(dH.at(im_));
    const auto th = fluid_->thermodynamics_nodes(x, point_jacobians_);
    if (th.size() != 7) return {};
    std::vector<declib::Expr> cin{T, r, uM};
    cin.insert(cin.end(), th.begin(), th.end());
    std::vector<int> cblock(cin.size(), 1);
    cblock[2] = n;
    const auto cell = point_nodes("viscous-regularization cell values", cin,
                                  PointLayout{cblock, std::vector<declib::SpacePtr>(static_cast<std::size_t>(9 + n), o.C),
                                              std::vector<int>(static_cast<std::size_t>(9 + n), 1), point_jacobians_},
                                  ViscousCellKernel{n});
    const declib::Expr &u2 = cell[0], &rhoe = cell[1], &invT = cell[5], &rT = cell[6], &logT = cell[7], &cp = cell[8];
    std::vector<declib::Expr> u, ub, uT;
    for (int a = 0; a < n; ++a) {
        u.push_back((*pick[static_cast<std::size_t>(a)])(uM));
        ub.push_back((*mean)(u.back()));
        uT.push_back(cell[static_cast<std::size_t>(9 + a)]);
    }
    declib::Expr q;
    for (int a = 0; a < n; ++a) {
        const declib::Expr t = vw::multiply(ub[a], ub[a]);
        q = q ? q + t : t;
    }
    const declib::Expr Kt = q - 0.5 * (*mean)(u2);

    declib::Form mw = o.F->zeros();
    VecPointwiseMult(mw.global_vec(), o.mask->global_vec(), o.wface->global_vec());
    const declib::Expr MW = constant(mw, "interior face weights");
    const declib::Expr base = vw::multiply(MW, nuf);
    const declib::Expr gr = Gr(or_zero(dS.at(irho_), vars.dual_space(vars[irho_].name))),
                       gs = Gs(or_zero(dS.at(is_), vars.dual_space(vars[is_].name))),
                       gm = Gm(or_zero(dS.at(im_), vars.dual_space(vars[im_].name)));
    declib::Expr pr, dm, ds;

    if (stress_ == Stress::Full) {
        // The Abgrall-Busto-Dumbser bracket: Y = weight L [phi], L the secant update of the face mean of the
        // cells' K^-1 with z the jumps of the entropy variables (r / T, u / T, -1 / T) and d those of (rho, m, E).
        const int k = n + 2;
        const auto ku = static_cast<std::size_t>(k);
        std::vector<declib::Expr> fin{th[0], invT, u2};
        fin.insert(fin.end(), u.begin(), u.end());
        for (int i = 2; i < 5; ++i) fin.push_back(cell[static_cast<std::size_t>(i)]);
        const auto tri = static_cast<std::size_t>(k * (k + 1) / 2);
        const auto KU = point_nodes("viscous-regularization conservative mobility", fin,
                                    PointLayout{std::vector<int>(fin.size(), 1), std::vector<declib::SpacePtr>(tri, o.C),
                                                std::vector<int>(tri, 1), point_jacobians_},
                                    FullCellKernel{n});
        std::vector<declib::Expr> lin;
        for (const auto& e : KU) lin.push_back((*mean)(e));
        lin.push_back((*jump)(rT));
        for (int a = 0; a < n; ++a) lin.push_back((*jump)(uT[static_cast<std::size_t>(a)]));
        lin.push_back((*jump)(-1.0 * invT));
        lin.push_back((*jump)(th[0]));
        for (int a = 0; a < n; ++a) lin.push_back((*jump)(vw::multiply(th[0], u[static_cast<std::size_t>(a)])));
        lin.push_back((*jump)(th[5]));
        lin.push_back(base);
        const auto Lf = point_nodes("viscous-regularization face mobility", lin,
                                    PointLayout{std::vector<int>(lin.size(), 1), std::vector<declib::SpacePtr>(ku * ku, o.F),
                                                std::vector<int>(ku * ku, 1), point_jacobians_, true},
                                    FullFaceKernel{n});
        std::vector<declib::Expr> X(ku);
        X[0] = (*jump)(gr - vw::multiply(rT, gs));
        for (int a = 0; a < n; ++a)
            X[1 + static_cast<std::size_t>(a)] =
                (*jump)((*pick[static_cast<std::size_t>(a)])(gm) - vw::multiply(uT[static_cast<std::size_t>(a)], gs));
        X[ku - 1] = (*jump)(vw::multiply(gs, invT));
        std::vector<declib::Expr> P(ku);
        for (std::size_t i = 0; i < ku; ++i) {
            declib::Expr Y;
            for (std::size_t j = 0; j < ku; ++j) {
                const declib::Expr t = vw::multiply(Lf[i * ku + j], X[j]);
                Y = Y ? Y + t : t;
            }
            P[i] = (*o.d)(Y);
        }
        pr = P[0];
        declib::Expr up;
        for (int a = 0; a < n; ++a) {
            const declib::Expr& pm = P[1 + static_cast<std::size_t>(a)];
            const declib::Expr pa = (*put[static_cast<std::size_t>(a)])(pm);
            dm = dm ? dm + pa : pa;
            const declib::Expr t = vw::multiply(u[static_cast<std::size_t>(a)], pm);
            up = up ? up + t : t;
        }
        ds = vw::multiply(P[ku - 1] - vw::multiply(r, pr) - up, invT);
    } else {
        // Face mobilities: the secant update with the forces of the unit entropy gradient.
        const declib::Expr Xz2 = (*jump)(invT);
        declib::Expr Xz1 = (*jump)(-1.0 * rT) + vw::multiply(Kt, Xz2);
        for (int a = 0; a < n; ++a) Xz1 = Xz1 + vw::multiply(ub[a], (*jump)(-1.0 * uT[a]));
        const auto Lth = point_nodes("viscous-regularization face mobility",
                                     {(*mean)(cell[2]), (*mean)(cell[3]), (*mean)(cell[4]), Xz1, Xz2,
                                      (*jump)(th[0]), (*jump)(rhoe), base},
                                     PointLayout{std::vector<int>(8, 1), std::vector<declib::SpacePtr>(4, o.F),
                                                 std::vector<int>(4, 1), point_jacobians_, true},
                                     ViscousFaceKernel{});

        // The channels on dS.
        const declib::Expr X2 = (*jump)(vw::multiply(gs, invT));
        declib::Expr X1 = (*jump)(gr - vw::multiply(rT, gs)) + vw::multiply(Kt, X2);
        for (int a = 0; a < n; ++a)
            X1 = X1 + vw::multiply(ub[a], (*jump)((*pick[static_cast<std::size_t>(a)])(gm) - vw::multiply(uT[a], gs)));
        const declib::Expr Y1 = vw::multiply(Lth[0], X1) + vw::multiply(Lth[1], X2);
        const declib::Expr Y2 = vw::multiply(Lth[2], X1) + vw::multiply(Lth[3], X2);
        pr = (*o.d)(Y1);
        declib::Expr up;
        for (int a = 0; a < n; ++a) {
            const declib::Expr pm = (*o.d)(vw::multiply(ub[a], Y1));
            const declib::Expr pa = (*put[static_cast<std::size_t>(a)])(pm);
            dm = dm ? dm + pa : pa;
            const declib::Expr t = vw::multiply(u[a], pm);
            up = up ? up + t : t;
        }
        const declib::Expr pe = (*o.d)(vw::multiply(Kt, Y1) + Y2);
        ds = vw::multiply(pe - vw::multiply(r, pr) - up, invT);

        // Stress: Psi_k = W (sym(G(a_m))_k - mean(a_s) / mean(T) sym(G(u))_k), W = |cell| factor eps mean(rho) mean(T).
        if (stress_factor_ > 0) {
            declib::Form wst = o.F->zeros();
            {
                Write w(wst);
                Read mk(*o.mask);
                for (PetscInt f = 0; f < o.faces; ++f) w.a[f] = PetscRealPart(mk.a[f]) * o.volf[f] * stress_factor_;
            }
            const declib::Expr Tf = (*mean)(T);
            const declib::Expr W = vw::multiply(vw::multiply(vw::multiply(constant(wst, "stress weights"), nuf), (*mean)(th[0])), Tf);
            const declib::Expr ratio = vw::divide((*mean)(gs), Tf);
            // The symmetric face gradient (Ops::face_sym_gradient) as graph nodes: per face, with t the unit vector
            // between the two cell centers and n the unit normal (both e_b on a rectilinear face normal to b),
            // psi = sym(G_f) n, G_f = Gbar + (D - Gbar t) t^T: psi_k = sum_a cD_ka D_a + sum_aj cG_kaj Gbar_aj, with
            // D_a the compact difference of w_a and Gbar the face mean of the cell-centered gradient.
            const auto nn = static_cast<std::size_t>(n);
            const auto Fsz = static_cast<std::size_t>(o.faces);
            std::vector<std::vector<Real>> cD(nn * nn, std::vector<Real>(Fsz, 0)), cG(nn * nn * nn, std::vector<Real>(Fsz, 0));
            declib::Form dscale = o.F->zeros();
            {
                Write w(dscale);
                for (PetscInt f = 0; f < o.faces; ++f) w.a[f] = Ops::kNormalSign * o.forient[f] / o.fh[f];
            }
            for (std::size_t f = 0; f < Fsz; ++f) {
                Real tv[3] = {0, 0, 0}, nv[3] = {0, 0, 0};
                if (o.mapped) {
                    for (std::size_t a = 0; a < nn; ++a) {
                        tv[a] = o.tc[f * nn + a];
                        nv[a] = o.nrm[f * nn + a];
                    }
                } else if (o.faxis[f] >= 0) {
                    tv[o.faxis[f]] = nv[o.faxis[f]] = 1;
                }
                Real tn = 0;
                for (std::size_t a = 0; a < nn; ++a) tn += tv[a] * nv[a];
                for (std::size_t k = 0; k < nn; ++k)
                    for (std::size_t a = 0; a < nn; ++a) {
                        cD[k * nn + a][f] = 0.5 * (tn * (a == k ? 1 : 0) + tv[k] * nv[a]);
                        for (std::size_t j = 0; j < nn; ++j)
                            cG[(k * nn + a) * nn + j][f] = 0.5 * ((a == k ? nv[j] : 0) + (j == k ? nv[a] : 0) -
                                                                  (a == k ? tn * tv[j] : 0) - tv[k] * nv[a] * tv[j]);
                    }
            }
            auto coefficient = [&](const std::vector<Real>& c, const std::string& name) {
                Real big = 0;
                for (const Real v : c) big = std::max(big, std::abs(v));
                MPI_Allreduce(MPI_IN_PLACE, &big, 1, MPIU_REAL, MPI_MAX, ctx_->comm());
                if (big == 0) return declib::Expr{};
                declib::Form f = o.F->zeros();
                Write w(f);
                for (std::size_t i = 0; i < Fsz; ++i) w.a[i] = c[i];
                return declib::Expr::constant(f.copy(), name);
            };
            std::vector<declib::Expr> CD(nn * nn), CG(nn * nn * nn);
            for (std::size_t i = 0; i < CD.size(); ++i) CD[i] = coefficient(cD[i], "face gradient weights");
            if (n > 1)
                for (std::size_t i = 0; i < CG.size(); ++i) CG[i] = coefficient(cG[i], "face gradient weights");
            std::vector<declib::OpPtr> pickG;
            if (n > 1)
                for (std::size_t i = 0; i < nn * nn; ++i) {
                    std::vector<Scalar> e(nn * nn, 0);
                    e[i] = 1;
                    pickG.push_back(declib::fiber_map(o.grad->range(), o.C, e));
                }
            const declib::Expr Dsc = constant(dscale, "normal differences");
            auto sym_gradient = [&](const declib::Expr& w) {
                std::vector<declib::Expr> D(nn), Gb(nn * nn), psi(nn);
                for (std::size_t a = 0; a < nn; ++a) D[a] = vw::multiply(Dsc, (*jump)((*pick[a])(w)));
                const declib::Expr Gw = n > 1 ? (*o.grad)(w) : declib::Expr{};
                auto add = [](declib::Expr& sum, const declib::Expr& t) { sum = sum ? sum + t : t; };
                for (std::size_t k = 0; k < nn; ++k) {
                    for (std::size_t a = 0; a < nn; ++a)
                        if (CD[k * nn + a]) add(psi[k], vw::multiply(CD[k * nn + a], D[a]));
                    for (std::size_t a = 0; a < nn && n > 1; ++a)
                        for (std::size_t j = 0; j < nn; ++j) {
                            const declib::Expr& c = CG[(k * nn + a) * nn + j];
                            if (!c) continue;
                            if (!Gb[a * nn + j]) Gb[a * nn + j] = (*mean)((*pickG[a * nn + j])(Gw));
                            add(psi[k], vw::multiply(c, Gb[a * nn + j]));
                        }
                }
                return psi;
            };
            // Its transpose, applied to n face fields y: sum_ka D_a^T (cD_ka y_k) + sum_kaj Gbar_aj^T (cG_kaj y_k).
            std::vector<declib::OpPtr> putG;
            for (std::size_t i = 0; i < pickG.size(); ++i) {
                std::vector<Scalar> e(nn * nn, 0);
                e[i] = 1;
                putG.push_back(declib::fiber_map(o.C, o.grad->range(), e));
            }
            const auto gradT = n > 1 ? declib::transpose(o.grad) : declib::OpPtr{};
            auto sym_gradient_transpose = [&](const std::vector<declib::Expr>& y) {
                auto add = [](declib::Expr& sum, const declib::Expr& t) { sum = sum ? sum + t : t; };
                declib::Expr out, gsum;
                for (std::size_t a = 0; a < nn; ++a) {
                    declib::Expr fa;
                    for (std::size_t k = 0; k < nn; ++k)
                        if (CD[k * nn + a]) add(fa, vw::multiply(CD[k * nn + a], y[k]));
                    if (fa) add(out, (*put[a])((*o.d)(vw::multiply(Dsc, fa))));
                }
                for (std::size_t a = 0; a < nn && n > 1; ++a)
                    for (std::size_t j = 0; j < nn; ++j) {
                        declib::Expr fa;
                        for (std::size_t k = 0; k < nn; ++k)
                            if (CG[(k * nn + a) * nn + j]) add(fa, vw::multiply(CG[(k * nn + a) * nn + j], y[k]));
                        if (fa) add(gsum, (*putG[a * nn + j])((*meanT)(fa)));
                    }
                if (gsum) add(out, (*gradT)(gsum));
                return out;
            };
            const auto psiu = sym_gradient(uM), psig = sym_gradient(gm);
            std::vector<declib::Expr> psi(nn);
            declib::Expr work;
            for (std::size_t k = 0; k < nn; ++k) {
                psi[k] = vw::multiply(W, psig[k] - vw::multiply(ratio, psiu[k]));
                const declib::Expr t = vw::divide(vw::multiply(psi[k], psiu[k]), Tf);
                work = work ? work - t : -1.0 * t;
            }
            dm = dm + sym_gradient_transpose(psi);
            ds = ds + (*meanT)(work);
        }
    }

    // Heat: Phi = Tg [a_s / T] with the weights mask |f| / h kappa, Tg the geometric face mean of T.
    if (heat_ != Heat::None) {
        declib::Expr kap;
        if (heat_ == Heat::Constant) kap = constant(vw::constant(o.F, heat_value_), "heat coefficient");
        else if (heat_ == Heat::Scaled) kap = heat_coefficient_ * vw::multiply(nuf, (*mean)(th[3]));
        else kap = (1 - prandtl_) / prandtl_ * vw::multiply(nuf, (*mean)(cp));
        const declib::Expr Tg = vw::exp((*mean)(logT));
        const declib::Expr flux = vw::multiply(vw::multiply(vw::multiply(Tg, vw::multiply(MW, kap)), Tg),
                                               (*jump)(vw::multiply(gs, invT)));
        ds = ds + vw::multiply((*o.d)(flux), invT);
    }

    std::vector<declib::Expr> out(m);
    auto into = [&](std::size_t i, const declib::Expr& e) {
        const auto& V = vars.space(vars[i].name);
        out[i] = e.space() == V ? e : (*declib::layout_identity(e.space(), V))(e);
    };
    into(irho_, pr);
    into(is_, ds);
    into(im_, dm);
    return out;
}

void ViscousRegularization::statistics(const State&, StatsRow& row) const
{
    row.add("max_viscosity", max_nu_);
    if (limiter_ != Limiter::None) row.add("mean_limiter_factor", mean_factor_);
    if (convex_limiter_) {
        row.add("mean_limiter_theta", mean_theta_);
        row.add("min_limiter_theta", min_theta_);
        row.add("low_order_violations", low_order_violations_);
        if (low_order_substeps_ > 1) row.add("low_order_substeps", substeps_);
    }
}

} // namespace gemina
