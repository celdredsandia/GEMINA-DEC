#include "gemina/brackets/entropy_dissipation.hpp"

#include <algorithm>
#include <deque>
#include <cmath>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/face_mean.hpp"
#include "gemina/models/prescribed_advection.hpp"
#include "gemina/system/functional.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/point_nodes.hpp"
#include "gibbs_duhem_face.hpp"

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

/// The general equation of state's cell values: the (rho, E) block (k0, k1, k2) of the inverse entropy
/// Hessian at rest and rho T, from the gradient's T and B, the velocity u (n) and the seven fields of
/// CellThermodynamics (density, temperature, c^2, C, p, E, p_T).
template <class S>
void general_cell(int n, const S& T, const S& B, const S* u, const S* th, S* out)
{
    S q = 0;
    for (int a = 0; a < n; ++a) q += u[a] * u[a];
    const S &r = th[0], &C = th[3], &pT = th[6];
    const S rhoe = th[5] - 0.5 * r * q, g = B + 0.5 * q, sig = (th[4] + rhoe - r * g) / T;
    const S prho = th[2] - T * pT * pT / (r * C);
    if (!(value(prho) > 0 && value(C) > 0)) throw Error("entropy-dissipation: the entropy is not strictly concave here");
    const S Pgg = r / prho, PgT = (sig - pT) / prho, PTT = C / T + (sig - pT) * (sig - pT) / (r * prho);
    out[0] = T * Pgg;
    out[1] = T * (g * Pgg + T * PgT);
    out[2] = g * T * (g * Pgg + T * PgT) + T * T * (g * PgT + T * PTT);
    out[3] = r * T;
}

/// The general equation of state's face weight scale M(u) A0 M(u)^T (K x K, K = n + 2) from the face
/// means m0, m1, m2, mrT of general_cell() and of the velocity (mu, n values).
template <class S>
void general_face(int n, const S* m, const S* mu, const S& scale, S* w)
{
    const int K = n + 2;
    const auto KK = static_cast<std::size_t>(K * K);
    std::vector<S> A0(KK, S(0)), Mb(KK, S(0)), tmp(KK, S(0));
    A0[0] = m[0];
    A0[K - 1] = A0[(K - 1) * K] = m[1];
    A0[(K - 1) * K + K - 1] = m[2];
    S u2 = 0;
    for (int a = 0; a < n; ++a) {
        A0[(1 + a) * K + 1 + a] = m[3];
        u2 += mu[a] * mu[a];
    }
    for (int i = 0; i < K; ++i) Mb[i * K + i] = 1;
    for (int a = 0; a < n; ++a) {
        Mb[(1 + a) * K] = mu[a];
        Mb[(K - 1) * K + 1 + a] = mu[a];
    }
    Mb[(K - 1) * K] = 0.5 * u2;
    for (int i = 0; i < K; ++i)
        for (int j = 0; j < K; ++j) {
            S v = 0;
            for (int k = 0; k < K; ++k) v += Mb[i * K + k] * A0[k * K + j];
            tmp[i * K + j] = v;
        }
    for (int i = 0; i < K; ++i)
        for (int j = 0; j < K; ++j) {
            S v = 0;
            for (int k = 0; k < K; ++k) v += tmp[i * K + k] * Mb[j * K + k];
            w[i * K + j] = scale * v;
        }
}

/// Barth's dU/dv of an ideal gas (K x K) with density r, pressure pr, ratio of specific heats g and
/// velocity u, times @p scale.
template <class S>
void ideal_weight(int n, const S& r, const S& pr, const S& g, const S* u, const S& scale, S* w)
{
    const int K = n + 2;
    S u2 = 0;
    for (int a = 0; a < n; ++a) u2 += u[a] * u[a];
    const S E = pr / (g - 1) + 0.5 * r * u2, Hs = (E + pr) / r, c2 = g * pr / r;
    auto at = [&](int i, int j) -> S& { return w[i * K + j]; };
    at(0, 0) = r;
    at(0, K - 1) = E;
    for (int a = 0; a < n; ++a) {
        at(0, 1 + a) = r * u[a];
        at(1 + a, K - 1) = r * Hs * u[a];
        for (int b = 0; b < n; ++b) at(1 + a, 1 + b) = r * u[a] * u[b] + (a == b ? pr : S(0));
    }
    at(K - 1, K - 1) = r * Hs * Hs - c2 * pr / (g - 1);
    for (int i = 0; i < K; ++i)
        for (int j = 0; j < i; ++j) at(i, j) = at(j, i);
    for (int i = 0; i < K * K; ++i) w[i] *= scale;
}

/// The ideal gas's dU/dv averaged over the straight path between the entropy variables of a face's two
/// cells (mean vm and jump vj, K values each; three-point Gauss-Legendre), times scale / R.
template <class S>
void path_weight(int n, const FluidHamiltonian& fluid, Real gamma, Real Rgas, const S* vm, const S* vj, const S& scale,
                 S* w)
{
    const int K = n + 2;
    const Real xi[3] = {-std::sqrt(0.6), 0, std::sqrt(0.6)}, wq[3] = {5.0 / 18, 8.0 / 18, 5.0 / 18};
    std::vector<S> Wq(static_cast<std::size_t>(K * K), S(0));
    for (int i = 0; i < K * K; ++i) w[i] = 0;
    for (int g = 0; g < 3; ++g) {
        S v[5] = {S(0), S(0), S(0), S(0), S(0)};
        for (int k = 0; k < K; ++k) v[k] = vm[k] + 0.5 * xi[g] * vj[k];
        const S T = 1 / v[K - 1];
        S u[3] = {S(0), S(0), S(0)}, u2 = 0;
        for (int a = 0; a < n; ++a) {
            u[a] = -v[1 + a] * T;
            u2 += u[a] * u[a];
        }
        if (!(value(T) > 0))
            throw Error("entropy-dissipation: no state on the path between two cells (T = " + std::to_string(value(T)) + ")");
        detail::IntensivePoint<S> P;
        try {
            P = detail::intensive_point(fluid, -v[0] * T + 0.5 * u2, T, 0);
        } catch (const Error&) {
            throw Error("entropy-dissipation: no state on the path between two cells (T = " + std::to_string(value(T)) + ")");
        }
        const S &r = P.r, &pr = P.p;
        const S E = pr / (gamma - 1) + 0.5 * r * u2, Hs = (E + pr) / r, c2 = gamma * pr / r;
        auto at = [&](int i, int j) -> S& { return Wq[i * K + j]; };
        at(0, 0) = r;
        at(0, K - 1) = E;
        for (int a = 0; a < n; ++a) {
            at(0, 1 + a) = r * u[a];
            at(1 + a, K - 1) = r * Hs * u[a];
            for (int b = 0; b < n; ++b) at(1 + a, 1 + b) = r * u[a] * u[b] + (a == b ? pr : S(0));
        }
        at(K - 1, K - 1) = r * Hs * Hs - c2 * pr / (gamma - 1);
        for (int i = 0; i < K; ++i)
            for (int j = 0; j < i; ++j) at(i, j) = at(j, i);
        for (int i = 0; i < K * K; ++i) w[i] += wq[g] * Wq[i];
    }
    const S sc = scale / Rgas;
    for (int i = 0; i < K * K; ++i) w[i] *= sc;
}

struct EntropyDissipation::Ops {
    int n = 1, K = 3; // K = n + 2 conservative components
    Real eps = 1e-6;
    bool weno = true;
    PetscInt cells = 0, faces = 0;
    declib::SpacePtr C, U, F;
    declib::OpPtr d, avg; // F -> C; C -> F (|f| x face mean)
    std::unique_ptr<declib::Form> ones_u, vol, area, mask; // area: |f| on every face
    // Slip walls: orient = d^T 1 (the incidence of a boundary face with its cell), the wall faces,
    // their unit normals (n per face) and areas, and the frozen weights c |f| lambda rho T.
    std::unique_ptr<declib::Form> orient;
    std::vector<PetscInt> wall;
    std::vector<Real> wall_n, wall_area, wall_w;
    /// Values on the wall faces of the cells behind them.
    std::vector<Real> at_walls(const std::vector<Real>& q, int stride = 1, int k = 0) const
    {
        {
            Write c(*c1);
            for (PetscInt i = 0; i < cells; ++i) c.a[i] = q[static_cast<std::size_t>(i * stride + k)];
        }
        d->apply_transpose(*c1, *f1);
        Read a(*f1), o(*orient);
        std::vector<Real> out(wall.size());
        for (std::size_t w = 0; w < wall.size(); ++w) out[w] = PetscRealPart(a.a[wall[w]] * o.a[wall[w]]);
        return out;
    }
    std::unique_ptr<FaceMean> fm;
    std::vector<std::unique_ptr<declib::Form>> axis; // 1 on the faces normal to axis b
    std::unique_ptr<declib::Form> c1, c2, f1, f2, f3, f4;
    Vec sign_c = nullptr, sign_m = nullptr;
    // Frozen by prepare().
    std::vector<Real> B, T, u;              // per cell
    std::vector<Real> W;                    // per face, K x K
    std::vector<std::vector<Real>> al, be;  // per component, per face: w0 + w0', w0' - w0
    std::vector<Real> scale;                // per face: c / 2 |f| (mean lambda + |[lambda]| / 2), 0 off the interior
    // The graph's frozen coefficients: outputs and the copies of their inputs.
    std::deque<std::unique_ptr<declib::Form>> graph_out;
    std::unique_ptr<State> gx;
    std::unique_ptr<Gradient> gh;

    ~Ops()
    {
        if (sign_c) VecDestroy(&sign_c);
        if (sign_m) VecDestroy(&sign_m);
    }

    /// Face means of the point values in the cell form @p cell.
    void mean(const declib::Form& cell, declib::Form& face) const { fm->mean(cell, face); }
    /// The transpose of mean().
    void mean_transpose(const declib::Form& face, declib::Form& cell) const { fm->mean_transpose(face, cell); }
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
    block.expect_keys({"type", "reconstruction", "coefficient", "weno_epsilon", "linearization", "point_jacobians"});
    point_jacobians_ = point_jacobians_of(block);
    const auto rec = block.get<std::string>("reconstruction", "weno3");
    if (rec == "weno3") weno_ = true;
    else if (rec == "jump") weno_ = false;
    else throw ConfigError(block.child("reconstruction").path(), "must be jump or weno3");
    coefficient_ = block.get<Real>("coefficient", 1.0);
    if (!(coefficient_ >= 0)) throw ConfigError(block.path() + ".coefficient", "must be nonnegative");
    const auto lin = block.get<std::string>("linearization", "mean");
    if (lin == "path") path_mean_ = true;
    else if (lin != "mean") throw ConfigError(block.child("linearization").path(), "must be mean or path");
    eps_ = block.get<Real>("weno_epsilon", 1e-6);
    if (!(eps_ > 0)) throw ConfigError(block.path() + ".weno_epsilon", "must be positive");
}

EntropyDissipation::~EntropyDissipation() = default;

void EntropyDissipation::bind(const VariableSet& vars, const Hamiltonian& H)
{
    vars_ = &vars;
    fluid_ = dynamic_cast<const FluidHamiltonian*>(&H);
    if (!fluid_) throw ConfigError(path_, "needs a fluid Hamiltonian with a mass and an entropy density (compressible-euler)");
    Real gamma, R;
    ideal_ = fluid_->ideal_gas(gamma, R);
    if (path_mean_ && !(ideal_ && fluid_->has_intensive_state()))
        throw ConfigError(path_ + ".linearization", "path needs an ideal gas (compressible-euler with gamma)");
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
    o.vol->fill(0).axpy(1, ctx_->cell_volumes());
    o.area = std::make_unique<declib::Form>(o.F->zeros());
    try {
        o.fm = std::make_unique<FaceMean>(*ctx_, o.U, o.C, o.F, declib::ExtrusionScheme::centered());
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
    if (!ctx_->mapped()) {
        o.avg->apply(*o.vol, *o.area);
    } else {
        // |f| = |sum_k (flux of e_k) e_k| (the area of a plane face; the chord of a curved one).
        std::vector<declib::Form> flux;
        for (int b = 0; b < o.n; ++b)
            flux.push_back(o.F->from_function(
                [b](std::span<const Real>, std::span<Scalar> v) {
                    for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b) ? 1 : 0;
                },
                declib::FieldKind::NMinusOneForm));
        const PetscInt nf = local_size(*o.area);
        Write ar(*o.area);
        for (int b = 0; b < o.n; ++b) {
            Read fb(flux[static_cast<std::size_t>(b)]);
            for (PetscInt f = 0; f < nf; ++f) ar.a[f] += fb.a[f] * fb.a[f];
        }
        for (PetscInt f = 0; f < nf; ++f) ar.a[f] = std::sqrt(PetscRealPart(ar.a[f]));
    }
    o.faces = local_size(*o.area);
    o.mask = std::make_unique<declib::Form>(o.F->zeros());
    o.mask->fill(1);
    const auto regions = ctx_->boundary_regions();
    if (!regions.empty()) {
        declib::Form ones = o.F->zeros();
        ones.fill(1);
        declib::boundary_projection(o.F, regions)->apply(ones, *o.mask);
    }
    // Faces normal to reference axis b: the reference flux of e_b (the same layout as o.F).
    const auto Fref = ctx_->reference_manifold().space(o.F->type());
    for (int b = 0; b < o.n; ++b) {
        auto e = Fref->from_function(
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
    // Slip walls: the dissipation against the mirror state (see the class description).
    const auto walls = ctx_->regions(BoundaryType::SlipWall);
    if (!walls.empty()) {
        declib::Form ones = o.C->zeros();
        ones.fill(1);
        o.orient = std::make_unique<declib::Form>(o.F->zeros());
        o.d->apply_transpose(ones, *o.orient);
        declib::Form onesf = o.F->zeros(), inner = o.F->zeros();
        onesf.fill(1);
        declib::boundary_projection(o.F, walls)->apply(onesf, inner);
        std::vector<declib::Form> flux;
        for (int b = 0; b < o.n; ++b)
            flux.push_back(o.F->from_function(
                [b](std::span<const Real>, std::span<Scalar> v) {
                    for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b) ? 1 : 0;
                },
                declib::FieldKind::NMinusOneForm));
        Read in(inner), orr(*o.orient);
        std::deque<Read> fl;
        for (auto& f : flux) fl.emplace_back(f);
        for (PetscInt f = 0; f < o.faces; ++f) {
            if (PetscRealPart(in.a[f]) != 0 || PetscRealPart(orr.a[f]) == 0) continue; // not on a wall
            Real a2 = 0;
            for (int b = 0; b < o.n; ++b) a2 += PetscRealPart(fl[b].a[f]) * PetscRealPart(fl[b].a[f]);
            if (a2 == 0) continue;
            const Real A = std::sqrt(a2);
            o.wall.push_back(f);
            o.wall_area.push_back(A);
            for (int b = 0; b < o.n; ++b) o.wall_n.push_back(PetscRealPart(fl[b].a[f]) / A);
        }
    }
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
    // Slip walls: c |f| lambda rho T of the cell behind the face.
    if (o.orient) { // on every rank: the face operators are collective, a rank may hold no wall face
        std::vector<Real> lamc(N), rhoT(N);
        for (PetscInt c = 0; c < N; ++c) {
            Real u2 = 0;
            for (int a = 0; a < n; ++a) u2 += o.u[c * n + a] * o.u[c * n + a];
            lamc[c] = std::sqrt(u2) + std::sqrt(std::max<Real>(0, th.sound_speed2[c]));
            rhoT[c] = th.density[c] * o.T[c];
        }
        const auto lw = o.at_walls(lamc), rw = o.at_walls(rhoT);
        o.wall_w.resize(o.wall.size());
        for (std::size_t w = 0; w < o.wall.size(); ++w) o.wall_w[w] = coefficient_ * o.wall_area[w] * lw[w] * rw[w];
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
    o.scale.assign(static_cast<std::size_t>(o.faces), 0);
    {
        Read ar(*o.area), mk(*o.mask);
        for (PetscInt f = 0; f < o.faces; ++f)
            if (PetscRealPart(mk.a[f]) != 0)
                o.scale[f] = 0.5 * coefficient_ * std::abs(PetscRealPart(ar.a[f])) * (mlam[f] + slam[f]);
    }
    if (!ideal_) {
        // General equation of state: dU/dv = M(u) A0 M(u)^T at the face, with A0 the inverse entropy
        // Hessian at rest (the (rho, E) block from the pressure p(g, T), as in viscous-regularization,
        // and rho T on the momenta) and M the Galilean boost of (rho, m, E) by the mean velocity.
        std::vector<Real> k0(N), k1(N), k2(N), rT(N);
        {
            std::vector<Real> uc(static_cast<std::size_t>(n));
            for (PetscInt c = 0; c < N; ++c) {
                for (int a = 0; a < n; ++a) uc[a] = uk[a][c];
                const Real thc[7] = {th.density[c],  th.temperature[c], th.sound_speed2[c],       th.heat_capacity[c],
                                     th.pressure[c], th.energy[c],      th.pressure_temperature[c]};
                Real out[4];
                general_cell<Real>(n, o.T[c], o.B[c], uc.data(), thc, out);
                k0[c] = out[0];
                k1[c] = out[1];
                k2[c] = out[2];
                rT[c] = out[3];
            }
        }
        std::vector<Real> m0, m1, m2, mrT;
        o.mean_and_spread(k0, m0, nullptr);
        o.mean_and_spread(k1, m1, nullptr);
        o.mean_and_spread(k2, m2, nullptr);
        o.mean_and_spread(rT, mrT, nullptr);
        std::vector<Real> uf(static_cast<std::size_t>(n));
        for (PetscInt f = 0; f < o.faces; ++f) {
            if (o.scale[f] == 0) continue;
            const Real m[4] = {m0[f], m1[f], m2[f], mrT[f]};
            for (int a = 0; a < n; ++a) uf[a] = mu[a][f];
            general_face<Real>(n, m, uf.data(), o.scale[f], &o.W[static_cast<std::size_t>(f) * K * K]);
        }
        return;
    }
    if (path_mean_) {
        // dU/dv averaged over the straight path in v between the two cells: v(xi) = mean + xi [v] / 2.
        Real gamma = 0, Rgas = 0;
        fluid_->ideal_gas(gamma, Rgas);
        std::vector<std::vector<Real>> vm(K), vj(K);
        std::vector<Real> q(static_cast<std::size_t>(N));
        declib::Form J = o.F->zeros();
        for (int k = 0; k < K; ++k) {
            for (PetscInt c = 0; c < N; ++c)
                q[c] = k == 0 ? -o.B[c] / o.T[c] : k == K - 1 ? 1 / o.T[c] : -o.u[c * n + k - 1] / o.T[c];
            o.mean_and_spread(q, vm[k], nullptr);
            o.jumps(q, J);
            Read jj(J);
            vj[k].assign(static_cast<std::size_t>(o.faces), 0);
            for (PetscInt f = 0; f < o.faces; ++f) vj[k][f] = PetscRealPart(jj.a[f]);
        }
        std::vector<Real> a(static_cast<std::size_t>(K)), j(static_cast<std::size_t>(K));
        for (PetscInt f = 0; f < o.faces; ++f) {
            if (o.scale[f] == 0) continue;
            for (int k = 0; k < K; ++k) {
                a[k] = vm[k][f];
                j[k] = vj[k][f];
            }
            path_weight<Real>(n, *fluid_, gamma, Rgas, a.data(), j.data(), o.scale[f], &o.W[static_cast<std::size_t>(f) * K * K]);
        }
        return;
    }
    o.mean_and_spread(rho, mr, nullptr);
    o.mean_and_spread(p, mp, nullptr);
    o.mean_and_spread(gam, mg, nullptr);
    o.mean_and_spread(Rg, mR, nullptr);
    std::vector<Real> uf(static_cast<std::size_t>(n));
    for (PetscInt f = 0; f < o.faces; ++f) {
        if (o.scale[f] == 0) continue;
        for (int a = 0; a < n; ++a) uf[a] = mu[a][f];
        ideal_weight<Real>(n, mr[f], mp[f], mg[f], uf.data(), o.scale[f] / mR[f], &o.W[static_cast<std::size_t>(f) * K * K]);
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
    if (o.orient) { // on every rank: the face operators are collective, a rank may hold no wall face
        // Against the mirror state: [A] = 2 (A_m . n) n on the momentum and W [A] = c / 2 |f| lambda rho T [A].
        std::vector<std::vector<Real>> Aw(static_cast<std::size_t>(n));
        for (int a = 0; a < n; ++a) Aw[a] = o.at_walls(A[1 + a]);
        std::vector<std::vector<Real>> y(static_cast<std::size_t>(n), std::vector<Real>(o.wall.size()));
        for (std::size_t w = 0; w < o.wall.size(); ++w) {
            Real J = 0;
            for (int a = 0; a < n; ++a) J += Aw[a][w] * o.wall_n[w * n + a];
            for (int a = 0; a < n; ++a) y[a][w] = o.wall_w[w] * J * o.wall_n[w * n + a];
        }
        for (int a = 0; a < n; ++a) {
            {
                Write f(*o.f1);
                Read orr(*o.orient);
                for (PetscInt i = 0; i < o.faces; ++i) f.a[i] = 0;
                for (std::size_t w = 0; w < o.wall.size(); ++w) f.a[o.wall[w]] = orr.a[o.wall[w]] * y[a][w];
            }
            o.d->apply(*o.f1, *o.c1);
            Read c(*o.c1);
            for (PetscInt i = 0; i < N; ++i) Ud[1 + a][i] += PetscRealPart(c.a[i]);
        }
    }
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

namespace {

namespace vw = declib::valuewise;

/// The entropy variables v = (-B / T, -u / T, 1 / T) of a cell from B, T and u (n values).
struct EntropyVariablesKernel {
    int n = 1;

    template <class S>
    void operator()(PetscInt, const S* in, S* out) const
    {
        const S &B = in[0], &T = in[1];
        out[0] = -B / T;
        for (int a = 0; a < n; ++a) out[1 + a] = -in[2 + a] / T;
        out[n + 1] = 1 / T;
    }
};

/// general_cell() as a point kernel: inputs T, B, u (n), the seven thermodynamic fields; outputs k0, k1, k2, rho T.
struct GeneralCellKernel {
    int n = 1;

    template <class S>
    void operator()(PetscInt, const S* in, S* out) const
    {
        general_cell<S>(n, in[0], in[1], in + 2, in + 2 + n, out);
    }
};

/// The face weights W (K x K) from the face means and the frozen scale (last input, 0 off the interior faces).
struct FaceWeightKernel {
    enum class Kind { Ideal, General, Path } kind = Kind::Ideal;
    int n = 1;
    const FluidHamiltonian* fluid = nullptr;
    Real gamma = 0, R = 0;

    template <class S>
    void operator()(PetscInt, const S* in, S* out) const
    {
        const int K = n + 2;
        if (kind == Kind::Ideal) {
            // mr, mp, mg, mR, mu (n), scale.
            const S& scale = in[4 + n];
            if (value(scale) == 0) {
                for (int i = 0; i < K * K; ++i) out[i] = 0;
                return;
            }
            ideal_weight<S>(n, in[0], in[1], in[2], in + 4, scale / in[3], out);
        } else if (kind == Kind::General) {
            // m0, m1, m2, mrT, mu (n), scale.
            const S& scale = in[4 + n];
            if (value(scale) == 0) {
                for (int i = 0; i < K * K; ++i) out[i] = 0;
                return;
            }
            general_face<S>(n, in, in + 4, scale, out);
        } else {
            // vm (K), vj (K), scale.
            const S& scale = in[2 * K];
            if (value(scale) == 0) {
                for (int i = 0; i < K * K; ++i) out[i] = 0;
                return;
            }
            path_weight<S>(n, *fluid, gamma, R, in, in + K, scale, out);
        }
    }
};

} // namespace

std::vector<declib::Expr> EntropyDissipation::expression(const StateExprs& x, const GradientExprs& dH,
                                                         const GradientExprs& dS, const StateExprs&) const
{
    auto& o = *ops_;
    const VariableSet& vars = *vars_;
    const int n = o.n, K = o.K;
    const auto nn = static_cast<std::size_t>(n), Ku = static_cast<std::size_t>(K);
    const std::size_t m = vars.size();
    auto or_zero = [](const declib::Expr& e, const declib::SpacePtr& V) {
        return e ? e : declib::Expr::constant(V->zeros(), "zero");
    };
    auto constant = [](const declib::Form& f, const std::string& name) { return declib::Expr::constant(f.copy(), name); };
    auto add = [](declib::Expr& sum, const declib::Expr& t) { sum = sum ? sum + t : t; };

    // Linear maps: signed physical values, face means and jumps, components of vectors.
    declib::Form sc = o.C->zeros(), sm = o.U->zeros();
    VecCopy(o.sign_c, sc.global_vec());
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
    for (std::size_t a = 0; a < nn; ++a) {
        std::vector<Scalar> e(nn, 0);
        e[a] = 1;
        pick.push_back(declib::fiber_map(o.U, o.C, e));
        put.push_back(declib::fiber_map(o.C, o.U, e));
    }
    const declib::Expr MK = constant(*o.mask, "interior faces");

    // The frozen coefficients, from (x, dH): the scale, the WENO3 weights of every component, the wall weights.
    std::vector<declib::Expr> in = x;
    for (std::size_t i = 0; i < m; ++i) in.push_back(or_zero(dH[i], vars.dual_space(vars[i].name)));
    if (!o.gx) {
        o.gx = std::make_unique<State>(vars.make_state());
        o.gh = std::make_unique<Gradient>(vars.make_gradient());
    }
    std::vector<declib::Form*> outs;
    const std::size_t nout = 1 + (o.weno ? 2 * Ku : 0) + (o.orient ? 1 : 0);
    for (std::size_t i = 0; i < nout; ++i) {
        o.graph_out.push_back(std::make_unique<declib::Form>(o.F->zeros()));
        outs.push_back(o.graph_out.back().get());
    }
    const auto fr = frozen_nodes(
        "entropy-dissipation coefficients", in, outs,
        [this, m](const std::vector<const declib::Form*>& v, const std::vector<declib::Form*>& out) {
            auto& o = *ops_;
            for (std::size_t i = 0; i < m; ++i) {
                VecCopy(v[i]->global_vec(), (*o.gx)[i].global_vec());
                VecCopy(v[m + i]->global_vec(), (*o.gh)[i].global_vec());
            }
            prepare(*o.gx, *o.gh, *o.gx);
            auto write = [&](declib::Form& f, const std::vector<Real>& q) {
                Write w(f);
                for (PetscInt i = 0; i < o.faces; ++i) w.a[i] = q[static_cast<std::size_t>(i)];
            };
            std::size_t j = 0;
            write(*out[j++], o.scale);
            if (o.weno) {
                for (int k = 0; k < o.K; ++k) write(*out[j++], o.al[k]);
                for (int k = 0; k < o.K; ++k) write(*out[j++], o.be[k]);
            }
            if (o.orient) {
                Write w(*out[j]);
                for (PetscInt i = 0; i < o.faces; ++i) w.a[i] = 0;
                for (std::size_t k = 0; k < o.wall.size(); ++k) w.a[o.wall[k]] = o.wall_w[k];
            }
        });
    const declib::Expr& scale = fr[0];
    std::vector<declib::Expr> AL, BE;
    if (o.weno)
        for (std::size_t k = 0; k < Ku; ++k) {
            AL.push_back(fr[1 + k]);
            BE.push_back(fr[1 + Ku + k]);
        }

    // Cell values of the frozen gradient and the state.
    const declib::Expr B = Gr(dH.at(irho_)), T = Gs(dH.at(is_)), uM = Gm(dH.at(im_));
    std::vector<declib::Expr> u, mu;
    for (std::size_t a = 0; a < nn; ++a) {
        u.push_back((*pick[a])(uM));
        mu.push_back((*mean)(u.back()));
    }
    const auto th = fluid_->thermodynamics_nodes(x, point_jacobians_);
    if (th.size() != 7) return {};

    // The face weights W = scale dU/dv (K x K).
    std::vector<declib::Expr> win;
    FaceWeightKernel wk;
    wk.n = n;
    wk.fluid = fluid_;
    if (!ideal_) {
        wk.kind = FaceWeightKernel::Kind::General;
        std::vector<declib::Expr> cin{T, B, uM};
        cin.insert(cin.end(), th.begin(), th.end());
        std::vector<int> cblock(cin.size(), 1);
        cblock[2] = n;
        const auto cell = point_nodes("entropy-dissipation cell values", cin,
                                      PointLayout{cblock, std::vector<declib::SpacePtr>(4, o.C), std::vector<int>(4, 1),
                                                  point_jacobians_},
                                      GeneralCellKernel{n});
        for (const auto& c : cell) win.push_back((*mean)(c));
        win.insert(win.end(), mu.begin(), mu.end());
    } else if (path_mean_) {
        wk.kind = FaceWeightKernel::Kind::Path;
        fluid_->ideal_gas(wk.gamma, wk.R);
        const auto v = point_nodes("entropy-dissipation entropy variables", {B, T, uM},
                                   PointLayout{{1, 1, n}, std::vector<declib::SpacePtr>(Ku, o.C), std::vector<int>(Ku, 1),
                                               point_jacobians_},
                                   EntropyVariablesKernel{n});
        for (const auto& e : v) win.push_back((*mean)(e));
        for (const auto& e : v) win.push_back(vw::multiply(MK, (*jump)(e)));
    } else {
        const declib::Expr gam = vw::divide(vw::multiply(th[2], th[0]), th[4]);
        const declib::Expr Rg = vw::divide(th[4], vw::multiply(th[0], th[1]));
        win = {(*mean)(th[0]), (*mean)(th[4]), (*mean)(gam), (*mean)(Rg)};
        win.insert(win.end(), mu.begin(), mu.end());
    }
    win.push_back(scale);
    const auto W = point_nodes("entropy-dissipation face weights", win,
                               PointLayout{std::vector<int>(win.size(), 1), std::vector<declib::SpacePtr>(Ku * Ku, o.F),
                                           std::vector<int>(Ku * Ku, 1), point_jacobians_},
                               wk);

    // The gradient in the conservative variables: A = (a_rho - a_s B / T, a_m - a_s u / T, a_s / T).
    const declib::Expr gr = Gr(or_zero(dS.at(irho_), vars.dual_space(vars[irho_].name))),
                       gs = Gs(or_zero(dS.at(is_), vars.dual_space(vars[is_].name))),
                       gm = Gm(or_zero(dS.at(im_), vars.dual_space(vars[im_].name)));
    std::vector<declib::Expr> A(Ku);
    A[0] = gr - vw::divide(vw::multiply(gs, B), T);
    for (std::size_t a = 0; a < nn; ++a) A[1 + a] = (*pick[a])(gm) - vw::divide(vw::multiply(gs, u[a]), T);
    A[Ku - 1] = vw::divide(gs, T);

    // The reconstructed jumps (Ops::jump()) and their transposes (Ops::jump_transpose()).
    std::vector<declib::Expr> AX, AXMK;
    for (std::size_t b = 0; b < nn; ++b) {
        AX.push_back(constant(*o.axis[b], "faces normal to an axis"));
        declib::Form am = o.F->zeros();
        VecPointwiseMult(am.global_vec(), o.axis[b]->global_vec(), o.mask->global_vec());
        AXMK.push_back(constant(am, "interior faces normal to an axis"));
    }
    auto recon = [&](std::size_t k, const declib::Expr& a) {
        const declib::Expr J = vw::multiply(MK, (*jump)(a));
        if (!o.weno) return J;
        declib::Expr out;
        for (std::size_t b = 0; b < nn; ++b) {
            const declib::Expr Jb = vw::multiply(AX[b], J);
            const declib::Expr S = (*meanT)(Jb);
            add(out, vw::multiply(AX[b], vw::multiply(AL[k], Jb - (*mean)(S)) - 0.5 * vw::multiply(BE[k], (*jump)(S))));
        }
        return vw::multiply(MK, out);
    };
    auto recon_transpose = [&](std::size_t k, const declib::Expr& y) {
        if (!o.weno) return (*o.d)(vw::multiply(MK, y));
        declib::Expr G;
        for (std::size_t b = 0; b < nn; ++b) {
            const declib::Expr w = vw::multiply(AXMK[b], y);
            const declib::Expr Ya = vw::multiply(AL[k], w), Yb = -0.5 * vw::multiply(BE[k], w);
            add(G, vw::multiply(AX[b], Ya - (*mean)((*meanT)(Ya)) + (*mean)((*o.d)(Yb))));
        }
        return (*o.d)(vw::multiply(MK, G));
    };
    std::vector<declib::Expr> Phi(Ku), Ud(Ku);
    for (std::size_t k = 0; k < Ku; ++k) Phi[k] = recon(k, A[k]);
    for (std::size_t i = 0; i < Ku; ++i) {
        declib::Expr Y;
        for (std::size_t j = 0; j < Ku; ++j) add(Y, vw::multiply(W[i * Ku + j], Phi[j]));
        Ud[i] = recon_transpose(i, Y);
    }

    // Slip walls: y = w (A_m . n) n against the mirror state.
    if (o.orient) {
        const declib::Expr OR = constant(*o.orient, "face orientations");
        const declib::Expr& WW = fr.back();
        std::vector<declib::Expr> NW;
        for (std::size_t a = 0; a < nn; ++a) {
            declib::Form f = o.F->zeros();
            {
                Write w(f);
                for (std::size_t k = 0; k < o.wall.size(); ++k) w.a[o.wall[k]] = o.wall_n[k * nn + a];
            }
            NW.push_back(constant(f, "wall normals"));
        }
        declib::Expr Jw;
        for (std::size_t a = 0; a < nn; ++a) add(Jw, vw::multiply(vw::multiply(OR, (*jump)(A[1 + a])), NW[a]));
        for (std::size_t a = 0; a < nn; ++a)
            Ud[1 + a] = Ud[1 + a] + (*o.d)(vw::multiply(OR, vw::multiply(vw::multiply(WW, Jw), NW[a])));
    }

    // Back to (rho, m, s): ds = (dE - u . dm - B drho) / T.
    declib::Expr dm, num = Ud[Ku - 1] - vw::multiply(B, Ud[0]);
    for (std::size_t a = 0; a < nn; ++a) {
        add(dm, (*put[a])(Ud[1 + a]));
        num = num - vw::multiply(u[a], Ud[1 + a]);
    }
    const declib::Expr ds = vw::divide(num, T);
    std::vector<declib::Expr> out(m);
    auto into = [&](std::size_t i, const declib::Expr& e) {
        const auto& V = vars.space(vars[i].name);
        out[i] = e.space() == V ? e : (*declib::layout_identity(e.space(), V))(e);
    };
    into(irho_, Ud[0]);
    into(is_, ds);
    into(im_, dm);
    return out;
}

} // namespace gemina
