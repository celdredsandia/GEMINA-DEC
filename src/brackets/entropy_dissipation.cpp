#include "gemina/brackets/entropy_dissipation.hpp"

#include <cmath>
#include <functional>
#include <span>
#include <utility>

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

namespace vw = declib::valuewise;

namespace {

using Forms = std::vector<const declib::Form*>;

/// @p f of the forms @p x, evaluated once (geometry, when the bracket is bound).
declib::Form evaluated(const Forms& x, const std::function<declib::Expr(const std::vector<declib::Expr>&)>& f)
{
    std::vector<declib::Expr> leaves;
    for (const auto* v : x) leaves.push_back(declib::Expr::argument(v->space_ptr()));
    const declib::Expr e = f(leaves);
    declib::Form y = e.space()->zeros();
    declib::ComposedOperator::create(std::vector<declib::Expr>{e}, leaves, "entropy-dissipation geometry",
                                     declib::ComposedOptions{declib::Evaluation::PerNode})
        ->apply(x, {&y});
    return y;
}

/// 1 where the values of @p x are not zero, 0 elsewhere.
declib::Expr nonzero(const declib::Expr& x) { return vw::plus(-1.0 * vw::step(-1.0 * vw::abs(x)), 1); }

/// The fluxes of the unit vectors e_b through the faces of @p F, for every axis b.
std::vector<declib::Form> unit_fluxes(const declib::FormSpace& F, int n)
{
    std::vector<declib::Form> flux;
    for (int b = 0; b < n; ++b)
        flux.push_back(F.from_function(
            [b](std::span<const Real>, std::span<Scalar> v) {
                for (std::size_t k = 0; k < v.size(); ++k) v[k] = (static_cast<int>(k) == b) ? 1 : 0;
            },
            declib::FieldKind::NMinusOneForm));
    return flux;
}

/// The sum of the squares of the forms @p f.
declib::Form sum_of_squares(const std::vector<declib::Form>& f)
{
    Forms x;
    for (const auto& v : f) x.push_back(&v);
    return evaluated(x, [](const std::vector<declib::Expr>& v) {
        declib::Expr s = vw::multiply(v[0], v[0]);
        for (std::size_t k = 1; k < v.size(); ++k) s = s + vw::multiply(v[k], v[k]);
        return s;
    });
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
    declib::SpacePtr C, U, F;
    declib::OpPtr d; // F -> C
    std::unique_ptr<FaceMean> fm;
    std::unique_ptr<declib::Form> area, mask;        // |f|; 1 on the interior faces
    std::vector<std::unique_ptr<declib::Form>> axis; // 1 on the faces normal to axis b
    std::unique_ptr<declib::Form> sign_c, sign_m;    // the signs of the topological pairing
    // Slip walls (null without): d^T 1 (the incidence of a boundary face with its cell), the areas of the wall
    // faces and their unit normals (component a on every face), zero on the other faces.
    std::unique_ptr<declib::Form> orient, wall_area;
    std::vector<std::unique_ptr<declib::Form>> wall_normal;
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
    o.C = vars.space(fluid_->mass_variable());
    o.U = vars.dual_space("m");
    if (vars.space("m")->local_size() != o.C->local_size() * static_cast<std::size_t>(o.n))
        throw ConfigError(path_, "m and the densities do not share their cells (use twisted-on-primal)");
    try {
        const auto cen = declib::InteriorProduct::create(o.U, o.C, declib::ExtrusionScheme::centered());
        o.F = cen->range();
        o.d = declib::ExteriorDerivative::create(o.F);
        o.fm = std::make_unique<FaceMean>(*ctx_, o.U, o.C, o.F, declib::ExtrusionScheme::centered());
        if (!ctx_->mapped()) {
            declib::Form ones = o.U->zeros(), vol = o.C->zeros();
            ones.fill(1);
            vol.axpy(1, ctx_->cell_volumes());
            declib::Form flux = o.F->zeros(); // +-|f|, by the orientation of the face
            cen->fix_left(ones)->apply(vol, flux);
            o.area = std::make_unique<declib::Form>(evaluated({&flux}, [](const auto& v) { return vw::abs(v[0]); }));
        }
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
    auto keep = [](declib::Form f) { return std::make_unique<declib::Form>(std::move(f)); };
    // On a mapped grid |f| = |sum_k (flux of e_k) e_k| (the area of a plane face; the chord of a curved one).
    if (!o.area) {
        const declib::Form a2 = sum_of_squares(unit_fluxes(*o.F, o.n));
        o.area = keep(evaluated({&a2}, [](const auto& v) { return vw::sqrt(v[0]); }));
    }
    o.mask = std::make_unique<declib::Form>(o.F->zeros());
    o.mask->fill(1);
    const auto regions = ctx_->boundary_regions();
    if (!regions.empty()) {
        declib::Form ones = o.F->zeros();
        ones.fill(1);
        declib::boundary_projection(o.F, regions)->apply(ones, *o.mask);
    }
    // Faces normal to reference axis b: the reference flux of e_b (the same layout as o.F).
    for (const auto& e : unit_fluxes(*ctx_->reference_manifold().space(o.F->type()), o.n)) {
        declib::Form f = o.F->zeros();
        VecCopy(e.global_vec(), f.global_vec());
        o.axis.push_back(keep(evaluated({&f}, [](const auto& v) { return nonzero(v[0]); })));
    }
    o.sign_c = keep(o.C->zeros());
    o.sign_m = keep(o.U->zeros());
    for (const auto& [V, to] : {std::pair{o.C, o.sign_c.get()}, std::pair{vars.space("m"), o.sign_m.get()}}) {
        Vec s = declib::TopologicalPairing::signs(*V);
        VecCopy(s, to->global_vec());
        VecDestroy(&s);
    }
    // Slip walls: the dissipation against the mirror state (see the class description).
    const auto walls = ctx_->regions(BoundaryType::SlipWall);
    if (!walls.empty()) {
        declib::Form ones = o.C->zeros();
        ones.fill(1);
        o.orient = keep(o.F->zeros());
        o.d->apply_transpose(ones, *o.orient);
        declib::Form onesf = o.F->zeros(), inner = o.F->zeros();
        onesf.fill(1);
        declib::boundary_projection(o.F, walls)->apply(onesf, inner);
        // The wall faces: those that the projection clears, next to a cell, with an area.
        const auto flux = unit_fluxes(*o.F, o.n);
        const declib::Form a2 = sum_of_squares(flux);
        const declib::Form wall = evaluated({&inner, o.orient.get(), &a2}, [](const auto& v) {
            return vw::multiply(vw::plus(-1.0 * nonzero(v[0]), 1), vw::multiply(nonzero(v[1]), nonzero(v[2])));
        });
        o.wall_area = keep(evaluated({&wall, &a2}, [](const auto& v) { return vw::multiply(v[0], vw::sqrt(v[1])); }));
        for (const auto& f : flux)
            o.wall_normal.push_back(keep(evaluated({&wall, &a2, &f}, [](const auto& v) {
                // (Divided by 1 on the faces off the walls.)
                return vw::divide(vw::multiply(v[0], v[2]), vw::plus(vw::multiply(v[0], vw::plus(vw::sqrt(v[1]), -1)), 1));
            })));
    }
}

namespace {

/// The wave speed |u| + c of a cell from u (n values) and c^2; throws where the temperature (the last input) is not
/// positive.
struct WaveSpeedKernel {
    int n = 1;

    template <class S>
    void operator()(const S* in, S* out) const
    {
        using std::sqrt;
        const Real T = value(in[n + 1]);
        if (!(T > 0)) throw Error("entropy-dissipation: nonpositive temperature " + std::to_string(T));
        S u2 = 0;
        for (int a = 0; a < n; ++a) u2 += in[a] * in[a];
        out[0] = sqrt(u2) + (value(in[n]) > 0 ? sqrt(in[n]) : S(0));
    }
};

/// general_cell() as a point kernel: inputs T, B, u (n), the seven thermodynamic fields; outputs k0, k1, k2, rho T.
struct GeneralCellKernel {
    int n = 1;

    template <class S>
    void operator()(const S* in, S* out) const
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
    void operator()(const S* in, S* out) const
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
    const declib::Expr Sc = constant(*o.sign_c, "pairing signs"), Sm = constant(*o.sign_m, "pairing signs of m");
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

    // Cell values of the frozen gradient and the state.
    const declib::Expr B = Gr(dH.at(irho_)), T = Gs(dH.at(is_)), uM = Gm(dH.at(im_));
    std::vector<declib::Expr> u, mu;
    for (std::size_t a = 0; a < nn; ++a) {
        u.push_back((*pick[a])(uM));
        mu.push_back((*mean)(u.back()));
    }
    const auto th = fluid_->thermodynamics_nodes(x, point_jacobians_);
    if (th.size() != 7) throw Error("entropy-dissipation: the energy gives no thermodynamics as graph nodes");
    // The entropy variables v = (-B / T, -u / T, 1 / T).
    std::vector<declib::Expr> v(Ku);
    v[0] = -1.0 * vw::divide(B, T);
    for (std::size_t a = 0; a < nn; ++a) v[1 + a] = -1.0 * vw::divide(u[a], T);
    v[Ku - 1] = vw::divide(1, T);
    std::vector<declib::Expr> AX;
    for (std::size_t b = 0; b < nn; ++b) AX.push_back(constant(*o.axis[b], "faces normal to an axis"));

    // The coefficients that approximate Jacobians hold fixed.
    std::vector<declib::Expr> coefficients;
    // The scale c / 2 |f| (mean of lambda + |[lambda]| / 2) of every interior face, lambda = |u| + c the wave speed.
    const declib::Expr lambda = point_nodes("entropy-dissipation wave speed", {uM, th[2], T},
                                            PointLayout{{n, 1, 1}, {o.C}, {1}, point_jacobians_}, WaveSpeedKernel{n})[0];
    coefficients.push_back(
        (0.5 * coefficient_) *
        vw::multiply(vw::multiply(MK, constant(*o.area, "face areas")), (*mean)(lambda) + 0.5 * vw::abs((*jump)(lambda))));
    // WENO3: on a face with jump j of v_k and neighbouring jumps j_-, j_+ along its axis, w0 = a0 / (a0 + a1)
    // with a0 = (1/3) / (eps + j_-^2)^2, a1 = (2/3) / (eps + j^2)^2 (the left state), and w0' the same with j_+;
    // eps is relative to the largest v_k^2. Here with the jumps divided by sqrt(eps). The coefficients are
    // w0 + w0' and w0' - w0, for every k.
    if (weno_) {
        std::vector<declib::Expr> sums, differences;
        for (std::size_t k = 0; k < Ku; ++k) {
            const declib::ScalarExpr vmax = declib::max_of(vw::abs(v[k]));
            // (Any eps does where v_k vanishes.)
            const declib::ScalarExpr s = declib::scalar::pow(eps_ * declib::scalar::max(vmax * vmax, 1e-100), -0.5);
            const declib::Expr J = s * vw::multiply(MK, (*jump)(v[k]));
            declib::Expr al, be;
            for (std::size_t b = 0; b < nn; ++b) {
                // With S = mean^T(J_b): j_- + j_+ = 4 mean(S) - 2 J_b and +-(j_+ - j_-) = 2 [S].
                const declib::Expr Jb = vw::multiply(AX[b], J), S = (*meanT)(Jb);
                const declib::Expr half = 2.0 * (*mean)(S) - Jb, diff = (*jump)(S);
                auto square = [](const declib::Expr& e) { return vw::multiply(e, e); };
                const declib::Expr a = square(vw::plus(square(Jb), 1));
                auto w0 = [&](const declib::Expr& jn) {
                    return vw::divide(a, a + 2.0 * square(vw::plus(square(jn), 1)));
                };
                const declib::Expr wm = w0(half - diff), wp = w0(half + diff);
                add(al, vw::multiply(AX[b], wm + wp));
                add(be, vw::multiply(AX[b], wp - wm));
            }
            sums.push_back(al);
            differences.push_back(be);
        }
        coefficients.insert(coefficients.end(), sums.begin(), sums.end());
        coefficients.insert(coefficients.end(), differences.begin(), differences.end());
    }
    // Slip walls: c |f| lambda rho T of the cell behind the face.
    declib::Expr OR;
    if (o.orient) {
        OR = constant(*o.orient, "face orientations");
        auto behind = [&](const declib::Expr& q) { return vw::multiply(OR, (*jump)(q)); };
        coefficients.push_back(coefficient_ * vw::multiply(constant(*o.wall_area, "wall areas"),
                                                           vw::multiply(behind(lambda), behind(vw::multiply(th[0], T)))));
    }
    const auto fr = frozen_values("entropy-dissipation coefficients", coefficients);
    const declib::Expr& scale = fr[0];
    std::vector<declib::Expr> AL, BE;
    if (weno_)
        for (std::size_t k = 0; k < Ku; ++k) {
            AL.push_back(fr[1 + k]);
            BE.push_back(fr[1 + Ku + k]);
        }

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

    // The reconstructed jumps: the plain jumps J = [q] of the interior faces, or WENO3's
    // q_R - q_L = sum_b [al (J_b - mean mean^T J_b) - be / 2 [mean^T J_b]] on the faces normal to b; and their
    // transposes.
    std::vector<declib::Expr> AXMK;
    for (std::size_t b = 0; b < nn; ++b) {
        declib::Form am = o.F->zeros();
        VecPointwiseMult(am.global_vec(), o.axis[b]->global_vec(), o.mask->global_vec());
        AXMK.push_back(constant(am, "interior faces normal to an axis"));
    }
    auto recon = [&](std::size_t k, const declib::Expr& a) {
        const declib::Expr J = vw::multiply(MK, (*jump)(a));
        if (!weno_) return J;
        declib::Expr out;
        for (std::size_t b = 0; b < nn; ++b) {
            const declib::Expr Jb = vw::multiply(AX[b], J);
            const declib::Expr S = (*meanT)(Jb);
            add(out, vw::multiply(AX[b], vw::multiply(AL[k], Jb - (*mean)(S)) - 0.5 * vw::multiply(BE[k], (*jump)(S))));
        }
        return vw::multiply(MK, out);
    };
    auto recon_transpose = [&](std::size_t k, const declib::Expr& y) {
        if (!weno_) return (*o.d)(vw::multiply(MK, y));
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
        const declib::Expr& WW = fr.back();
        std::vector<declib::Expr> NW;
        for (std::size_t a = 0; a < nn; ++a) NW.push_back(constant(*o.wall_normal[a], "wall normals"));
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
