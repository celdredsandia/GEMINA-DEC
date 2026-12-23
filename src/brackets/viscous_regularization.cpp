#include "viscous_regularization_impl.hpp"

#include <algorithm>
#include <functional>
#include <utility>

#include <petscvec.h>

#include "bracket_geometry.hpp"
#include "gemina/brackets/lie_poisson.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

namespace vw = declib::valuewise;
namespace sm = declib::stencil_math;

using detail::accumulate;
using Values = std::vector<declib::StencilValue>;

namespace {

Real positive_or_zero(const Config& block, const std::string& key, Real fallback)
{
    const Real v = block.get<Real>(key, fallback);
    if (!(v >= 0)) throw ConfigError(block.path() + "." + key, "must be nonnegative");
    return v;
}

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

/// The compact distance, normal, center-to-center direction and |f| over that distance of a mapped face, from its
/// physical area vector (n), the jumps of the cells' centroids (n), its reference orientation, 1 inside the domain,
/// and the mean width of its cells. Outputs: the distance, |f| / distance, the normal (n), the direction (n).
struct MappedFaceKernel {
    int n = 1;
    std::vector<Real> period; // per axis: the length a coordinate wraps by, 0 without

    void operator()(const Real* in, Real* out) const
    {
        const Real orientation = in[2 * n], width = in[2 * n + 2];
        const bool inside = in[2 * n + 1] != 0;
        Real a2 = 0, l2 = 0, d[3] = {0, 0, 0};
        for (int k = 0; k < n; ++k) {
            a2 += in[k] * in[k];
            d[k] = -orientation * in[n + k]; // from the cell behind to the cell ahead along +xi_b
            const Real L = period[static_cast<std::size_t>(k)];
            if (L > 0) d[k] -= L * std::round(d[k] / L);
            l2 += d[k] * d[k];
        }
        // On boundary faces the jump is the inside cell alone: no distance, and no flux crosses them.
        const Real A = std::sqrt(a2), ell = inside && l2 > 0 ? std::sqrt(l2) : width;
        out[0] = ell;
        out[1] = A / ell;
        for (int k = 0; k < n; ++k) {
            out[2 + k] = A > 0 ? orientation * in[k] / A : 0;
            out[2 + n + k] = inside && l2 > 0 ? d[k] / ell : out[2 + k];
        }
    }
};

/// The weights of the symmetric face gradient (Ops::sym_gradient()) from the unit normal nv (n) and the unit vector
/// tv (n) between the two cell centers: cD (n^2) and cG (n^3).
struct FaceGradientKernel {
    int n = 1;

    void operator()(const Real* in, Real* out) const
    {
        const Real *nv = in, *tv = in + n;
        Real *cD = out, *cG = out + n * n;
        Real tn = 0;
        for (int a = 0; a < n; ++a) tn += tv[a] * nv[a];
        for (int k = 0; k < n; ++k)
            for (int a = 0; a < n; ++a) {
                cD[k * n + a] = 0.5 * (tn * (a == k ? 1 : 0) + tv[k] * nv[a]);
                for (int j = 0; j < n; ++j)
                    cG[(k * n + a) * n + j] = 0.5 * ((a == k ? nv[j] : 0) + (j == k ? nv[a] : 0) -
                                                     (a == k ? tn * tv[j] : 0) - tv[k] * nv[a] * tv[j]);
            }
    }
};

declib::StencilValue number(const Values& v, Real c) { return v[0].stencil()->constant(c); }

/// A node per output of a kernel without derivatives: scalar inputs and @p outputs forms of @p V.
template <class K>
std::vector<declib::Expr> value_nodes(const std::string& name, const std::vector<declib::Expr>& in, const declib::SpacePtr& V,
                                      std::size_t outputs, K k)
{
    return point_nodes(name, in,
                       PointLayout{std::vector<int>(in.size(), 1), std::vector<declib::SpacePtr>(outputs, V),
                                   std::vector<int>(outputs, 1)},
                       std::make_shared<const ValueKernelOf<K>>(std::move(k)));
}

/**
 * The cell values of the channels from the gradient temperature T, the
 * gradient r = dH/drho, the velocity u (n values) and the seven fields of CellThermodynamics. Outputs: |u|^2,
 * rho e, the three entries of K^-1, 1 / T, r / T, ln T, rho c_p, then u_a / T for every a.
 */
struct ViscousCellKernel {
    int n = 1;

    template <class S>
    void operator()(const S* in, S* out) const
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

/// The secant mobility of a face: from the means of K^-1 (3), the forces (X_rho, X_E) of
/// the unit entropy gradient, the jumps of rho and rho e, and the face weight; outputs the 4 entries of
/// weight x L.
struct ViscousFaceKernel {
    template <class S>
    void operator()(const S* in, S* out) const
    {
        S L[4] = {in[0], in[1], in[1], in[2]};
        const S z[2] = {-in[3], -in[4]}, d[2] = {in[5], in[6]};
        detail::secant_update(2, L, z, d);
        for (int i = 0; i < 4; ++i) out[i] = in[7] * L[i];
    }
};

/// The cell's conservative-variable mobility (stress: full) from rho, 1 / T, |u|^2, u (n values) and the
/// internal-energy mobility (3): the k (k + 1) / 2 upper-triangle entries of K^-1, k = n + 2, row by row.
struct FullCellKernel {
    int n = 1;

    template <class S>
    void operator()(const S* in, S* out) const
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
    void operator()(const S* in, S* out) const
    {
        const int k = n + 2;
        const int t = k * (k + 1) / 2;
        std::vector<S> L(static_cast<std::size_t>(k * k));
        detail::from_triangle(k, in, L.data());
        detail::secant_update(k, L.data(), in + t, in + t + k);
        for (int i = 0; i < k * k; ++i) out[i] = in[t + 2 * k] * L[static_cast<std::size_t>(i)];
    }
};

} // namespace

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

declib::Expr ViscousRegularization::Ops::inner_jump(const declib::Expr& v) const { return vw::multiply(inside, (*jump)(v)); }

declib::Expr ViscousRegularization::Ops::face_max(const declib::Expr& v) const
{
    return (*mean)(v) + 0.5 * vw::abs(inner_jump(v));
}

std::vector<declib::Expr> ViscousRegularization::Ops::sym_gradient(const declib::Expr& w) const
{
    // With t the unit vector between the two cell centers and n the unit normal (both e_b on a rectilinear face
    // normal to b), psi = sym(G_f) n, G_f = Gbar + (D - Gbar t) t^T: psi_k = sum_a wd_ka D_a + sum_aj wg_kaj Gbar_aj,
    // with D_a the compact difference of w_a and Gbar the face mean of the cell-centered gradient.
    const auto nn = static_cast<std::size_t>(n);
    std::vector<declib::Expr> D(nn), Gb(nn * nn), psi(nn);
    for (std::size_t a = 0; a < nn; ++a) D[a] = vw::multiply(difference, (*jump)((*pick[a])(w)));
    const declib::Expr Gw = n > 1 ? (*grad)(w) : declib::Expr{};
    for (std::size_t k = 0; k < nn; ++k) {
        for (std::size_t a = 0; a < nn; ++a)
            if (wd[k * nn + a]) accumulate(psi[k], vw::multiply(wd[k * nn + a], D[a]));
        for (std::size_t a = 0; a < nn && n > 1; ++a)
            for (std::size_t j = 0; j < nn; ++j) {
                const declib::Expr& c = wg[(k * nn + a) * nn + j];
                if (!c) continue;
                if (!Gb[a * nn + j]) Gb[a * nn + j] = (*mean)((*pick_grad[a * nn + j])(Gw));
                accumulate(psi[k], vw::multiply(c, Gb[a * nn + j]));
            }
    }
    return psi;
}

declib::Expr ViscousRegularization::Ops::sym_gradient_transpose(const std::vector<declib::Expr>& y) const
{
    const auto nn = static_cast<std::size_t>(n);
    declib::Expr out, gsum;
    for (std::size_t a = 0; a < nn; ++a) {
        declib::Expr fa;
        for (std::size_t k = 0; k < nn; ++k)
            if (wd[k * nn + a]) accumulate(fa, vw::multiply(wd[k * nn + a], y[k]));
        if (fa) accumulate(out, (*put[a])((*d)(vw::multiply(difference, fa))));
    }
    for (std::size_t a = 0; a < nn && n > 1; ++a)
        for (std::size_t j = 0; j < nn; ++j) {
            declib::Expr fa;
            for (std::size_t k = 0; k < nn; ++k)
                if (wg[(k * nn + a) * nn + j]) accumulate(fa, vw::multiply(wg[(k * nn + a) * nn + j], y[k]));
            if (fa) accumulate(gsum, (*put_grad[a * nn + j])((*meanT)(fa)));
        }
    if (gsum) accumulate(out, (*declib::transpose(grad))(gsum));
    return out;
}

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
    declib::Form volume = o.C->zeros(), width = o.C->zeros();
    volume.axpy(1, ctx_->cell_volumes());
    width.axpy(1, ctx_->cell_widths());
    try {
        o.ip = declib::InteriorProduct::create(o.M, o.C, declib::ExtrusionScheme::centered());
        o.F = o.ip->range();
        o.d = declib::ExteriorDerivative::create(o.F);
        o.grad = declib::VelocityGradient::create(o.M, o.C);
        if (gp_target_) {
            o.vol = std::make_unique<declib::Form>(volume.copy());
            o.G = o.ip->fix_right(*o.vol);
        }
        o.fm = std::make_unique<FaceMean>(*ctx_, o.M, o.C, o.F, declib::ExtrusionScheme::centered());
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
    o.jump = declib::transpose(o.d);
    o.mean = face_mean_operator(*o.fm, o.C, o.F);
    o.meanT = declib::transpose(o.mean);
    const auto unit = [](std::size_t size, std::size_t i) {
        std::vector<Scalar> e(size, 0);
        e[i] = 1;
        return e;
    };
    const auto nn = static_cast<std::size_t>(n);
    for (std::size_t a = 0; a < nn; ++a) {
        o.pick.push_back(declib::fiber_map(o.M, o.C, unit(nn, a)));
        o.put.push_back(declib::fiber_map(o.C, o.M, unit(nn, a)));
    }
    for (std::size_t i = 0; i < nn * nn; ++i) {
        o.pick_grad.push_back(declib::fiber_map(o.grad->range(), o.C, unit(nn * nn, i)));
        o.put_grad.push_back(declib::fiber_map(o.C, o.grad->range(), unit(nn * nn, i)));
    }
    const auto constant = [](declib::Form f, const char* name) { return declib::Expr::constant(std::move(f), name); };
    declib::Form sign = o.C->zeros(), sign_m = o.M->zeros();
    for (const auto& [V, to] : {std::pair{o.C, &sign}, std::pair{vars.space("m"), &sign_m}}) {
        Vec s = declib::TopologicalPairing::signs(*V);
        VecCopy(s, to->global_vec());
        VecDestroy(&s);
    }
    o.sign = constant(std::move(sign), "pairing signs");
    o.sign_m = constant(std::move(sign_m), "pairing signs of m");

    // Faces inside the domain.
    o.mask = std::make_unique<declib::Form>(vw::constant(o.F, 1));
    const auto regions = ctx_->boundary_regions();
    if (!regions.empty()) declib::boundary_projection(o.F, regions)->apply(vw::constant(o.F, 1), *o.mask);
    // The axis and orientation of every face against +e_b, from the fluxes of e_b on the reference grid (nonzero
    // exactly on the faces normal to xi_b), and its distance, |f| / distance, normal and direction.
    std::vector<declib::Form> reference;
    for (const auto& e : detail::unit_fluxes(*ctx_->reference_manifold().space(o.F->type()), n)) {
        reference.push_back(o.F->zeros());
        VecCopy(e.global_vec(), reference.back().global_vec());
    }
    const std::vector<declib::Form> physical = detail::unit_fluxes(*o.F, n);
    std::vector<const declib::Form*> in{&volume, &width, o.mask.get()};
    for (const std::vector<declib::Form>* list : {&std::as_const(reference), &std::as_const(physical)})
        for (const auto& f : *list) in.push_back(&f);
    for (const auto& f : ctx_->cell_centroids()) in.push_back(&f);
    auto geometry = detail::evaluated(in, [&](const std::vector<declib::Expr>& x) {
        const declib::Expr &V = x[0], &h = x[1], &inside = x[2];
        const declib::Expr *ref = &x[3], *area = ref + n, *center = area + n;
        std::vector<declib::Expr> axis, normal, direction;
        declib::Expr flux, distance, weight;
        const declib::Expr mean_width = (*o.mean)(h);
        for (int b = 0; b < n; ++b) {
            axis.push_back(detail::nonzero(ref[b]));
            accumulate(flux, ref[b]);
        }
        const declib::Expr orientation = vw::sign(flux);
        if (!o.mapped) {
            for (int b = 0; b < n; ++b) {
                accumulate(distance, ctx_->spacing(b) * axis[static_cast<std::size_t>(b)]);
                accumulate(weight, 1 / ctx_->spacing(b) * vw::abs(ref[b]));
            }
            normal = direction = axis;
        } else {
            // Periodic perturbed-line axes wrap by their length.
            const bool wrap = ctx_->geometry().type == MeshGeometry::Type::PerturbedLine;
            MappedFaceKernel kernel{n, std::vector<Real>(nn, 0)};
            std::vector<declib::Expr> fin(area, area + n);
            for (int k = 0; k < n; ++k) {
                const auto a = static_cast<std::size_t>(k);
                fin.push_back((*o.jump)(declib::layout_identity(center[k].space(), o.C)->operator()(center[k])));
                if (wrap && ctx_->periodic()[a]) kernel.period[a] = ctx_->lengths()[a];
            }
            fin.insert(fin.end(), {orientation, inside, mean_width});
            const auto f = value_nodes("mapped faces", fin, o.F, 2 + 2 * nn, kernel);
            distance = f[0];
            weight = f[1];
            normal.assign(f.begin() + 2, f.begin() + 2 + n);
            direction.assign(f.begin() + 2 + n, f.end());
        }
        std::vector<declib::Expr> out{mean_width, (*o.mean)(V), distance, vw::multiply(inside, weight),
                                      -1.0 * vw::divide(orientation, distance)};
        out.insert(out.end(), axis.begin(), axis.end());
        for (const auto& a : axis) out.push_back((*o.meanT)(vw::multiply(a, inside)));
        for (const auto& a : axis) out.push_back((*o.d)(vw::multiply(a, inside)));
        std::vector<declib::Expr> gin = normal;
        gin.insert(gin.end(), direction.begin(), direction.end());
        const auto w = value_nodes("face gradient weights", gin, o.F, nn * nn + nn * nn * nn, FaceGradientKernel{n});
        out.insert(out.end(), w.begin(), w.end());
        return out;
    });
    o.volume = constant(std::move(volume), "cell volumes");
    o.width = constant(std::move(width), "cell widths");
    o.inside = constant(o.mask->copy(), "interior faces");
    std::size_t at = 0;
    const auto next = [&](const char* name) { return constant(std::move(geometry[at++]), name); };
    o.mean_width = next("mean cell widths");
    o.mean_volume = next("mean cell volumes");
    o.distance = next("distances of the cell centers");
    o.weight = next("interior face weights");
    o.difference = next("normal differences");
    for (int b = 0; b < n; ++b) o.axis.push_back(next("faces normal to an axis"));
    for (int b = 0; b < n; ++b) o.share.push_back(next("half the interior faces along an axis"));
    for (int b = 0; b < n; ++b) o.balance.push_back(next("incidences of the interior faces along an axis"));
    const auto unless_zero = [&](const char* name) {
        const bool zero = geometry[at].norm2() == 0;
        ++at;
        return zero ? declib::Expr{} : constant(std::move(geometry[at - 1]), name);
    };
    for (std::size_t i = 0; i < nn * nn; ++i) o.wd.push_back(unless_zero("face gradient weights"));
    for (std::size_t i = 0; i < nn * nn * nn; ++i) o.wg.push_back(unless_zero("face gradient weights"));

    o.nu = std::make_unique<declib::Form>(o.C->zeros());
    o.factor = std::make_unique<declib::Form>(vw::constant(o.F, 1));
    if (gp_target_) bind_target();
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

const declib::Form& ViscousRegularization::viscosity() const noexcept { return *ops_->nu; }
const declib::Form& ViscousRegularization::limiter_factor() const noexcept { return *ops_->factor; }

ViscousRegularization::Fields ViscousRegularization::fields(const StateExprs& x, const GradientExprs& dH) const
{
    const auto& o = *ops_;
    Fields q;
    q.T = vw::multiply(on_cells(dH.at(is_)), o.sign);
    q.r = vw::multiply(on_cells(dH.at(irho_)), o.sign);
    q.uM = vw::multiply(dH.at(im_), o.sign_m);
    for (const auto& p : o.pick) q.u.push_back((*p)(q.uM));
    q.th = fluid_->thermodynamics_nodes(x, point_jacobians_);
    if (q.th.size() != 7) throw Error("viscous-regularization: the energy gives no thermodynamics as graph nodes");
    return q;
}

declib::Expr ViscousRegularization::on_cells(const declib::Expr& e) const
{
    const auto& C = ops_->C;
    return e.space() == C ? e : (*declib::layout_identity(e.space(), C))(e);
}

ViscousRegularization::Viscosity ViscousRegularization::viscosity_expression(const Fields& q, const StateExprs& x,
                                                                             const StateExprs& poisson) const
{
    const auto& o = *ops_;
    Viscosity v;
    v.wave_speed = point_nodes("viscous-regularization wave speed", {q.uM, q.th[2], q.T},
                               PointLayout{{o.n, 1, 1}, {o.C}, {1}, point_jacobians_},
                               detail::WaveSpeedKernel{o.n, "viscous-regularization"})[0];
    v.nu = coefficient_ == Coefficient::Constant ? declib::Expr::constant(vw::constant(o.C, value_), "viscosity")
                                                 : c_max_ * vw::multiply(o.width, v.wave_speed);
    if (coefficient_ == Coefficient::EntropyViscosity)
        v.nu = vw::min(v.nu, c_E_ * vw::multiply(vw::multiply(o.width, o.width), residual(q, x, poisson)));
    // The mean of nu over the two cells of a face, or the larger value (Rusanov), scaled by the limiter factor; one
    // value per face shared by every channel.
    v.face = face_max_ ? o.face_max(v.nu) : (*o.mean)(v.nu);
    if (limiter_ != Limiter::None) {
        v.factor = limiter_factor(q, v.wave_speed);
        v.face = vw::multiply(v.face, v.factor);
    }
    return v;
}

declib::Expr ViscousRegularization::residual(const Fields& q, const StateExprs& x, const StateExprs& poisson) const
{
    // R / n: R a residual per unit volume that vanishes, up to truncation error, where the flow is smooth, and
    // n = max |q - mean q| of the quantity q whose residual it is; the largest over the residuals of the
    // configuration. Time derivatives come from the Poisson part of the tendency, fluxes from the centered interior
    // product.
    const auto& o = *ops_;
    const declib::Expr rho = on_cells(x.at(irho_)), s = on_cells(x.at(is_));
    const declib::Expr rho_t = on_cells(or_zero(poisson.at(irho_), vars_->space((*vars_)[irho_].name))),
                       s_t = on_cells(or_zero(poisson.at(is_), vars_->space((*vars_)[is_].name)));
    // div_h(value u) |cell|.
    const auto divergence = [&](const declib::Expr& value) {
        return (*o.d)(vw::multiply(o.inside, (*o.ip)(q.uM, vw::multiply(value, o.volume))));
    };
    const declib::Expr sigma = vw::divide(s, rho);
    PetscInt cells = 0;
    VecGetSize(o.nu->global_vec(), &cells);
    declib::Expr largest;
    for (const Residual kind : residuals_) {
        declib::Expr R, quantity;
        if (kind == Residual::Energy) {
            // Total energy: dE/dt + div((E + p) u).
            quantity = q.th[5];
            declib::Expr E_t = vw::multiply(q.r, rho_t) + vw::multiply(q.T, s_t);
            const declib::Expr m_t = or_zero(poisson.at(im_), vars_->space("m"));
            const declib::Expr mM = (*declib::layout_identity(m_t.space(), o.M))(m_t);
            for (std::size_t a = 0; a < q.u.size(); ++a) E_t = E_t + vw::multiply(q.u[a], (*o.pick[a])(mM));
            R = vw::divide(vw::abs(E_t + divergence(q.th[5] + q.th[4])), o.volume);
        } else if (kind == Residual::SpecificEntropy) {
            // Specific entropy sigma = s / rho: d sigma/dt + u . grad sigma, with u . grad sigma = div(sigma u) -
            // sigma div u.
            quantity = sigma;
            const declib::Expr one = declib::Expr::constant(vw::constant(o.C, 1), "1");
            R = vw::abs(vw::divide(s_t - vw::multiply(sigma, rho_t), rho) +
                        vw::divide(divergence(sigma) - vw::multiply(sigma, divergence(one)), o.volume));
        } else {
            // eta = rho (sigma - sigma_0)^2, sigma_0 the mean specific entropy: d eta/dt + div(eta u).
            const declib::ScalarExpr s0 = declib::sum_of(s) / declib::sum_of(rho);
            const declib::Expr one = declib::Expr::constant(vw::constant(o.C, 1), "1");
            const declib::Expr ds = sigma - s0 * one;
            quantity = vw::multiply(q.th[0], vw::multiply(ds, ds));
            const declib::Expr eta_t = 2.0 * vw::multiply(ds, s_t) + vw::multiply((s0 * s0) * one - vw::multiply(sigma, sigma), rho_t);
            R = vw::divide(vw::abs(eta_t + divergence(quantity)), o.volume);
        }
        const declib::ScalarExpr mean = declib::sum_of(quantity) / static_cast<Real>(cells);
        const declib::Expr one = declib::Expr::constant(vw::constant(o.C, 1), "1");
        const declib::ScalarExpr deviation = declib::max_of(vw::abs(quantity - mean * one));
        // (Divided by 1 where the quantity is uniform.)
        R = (1.0 / declib::scalar::max(deviation, 1.0 - 1e300 * deviation)) * R;
        largest = largest ? vw::max(largest, R) : R;
    }
    return largest;
}

declib::Expr ViscousRegularization::limiter_factor(const Fields& q, const declib::Expr& wave_speed) const
{
    // Factors in [0, 1] per face that scale the face viscosity (the largest over the indicators q; 1 off the
    // interior faces, where no diffusive flux passes).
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
    const auto& o = *ops_;
    const auto nn = static_cast<std::size_t>(o.n);
    if (limiter_ == Limiter::Compression) {
        const declib::Expr G = (*o.grad)(q.uM);
        std::vector<declib::Expr> g;
        for (const auto& p : o.pick_grad) g.push_back((*p)(G));
        g.push_back(compression_threshold_ * vw::divide(wave_speed, o.width));
        return o.face_max(detail::formula("compression switch", g, o.C, [nn](const Values& v) {
            auto div = v[0], den = v[nn * nn] * v[nn * nn] + 1e-300;
            for (std::size_t a = 1; a < nn; ++a) div += v[a * nn + a];
            for (std::size_t a = 0; a < nn; ++a)
                for (std::size_t b = a + 1; b < nn; ++b) {
                    const auto c = v[a * nn + b] - v[b * nn + a];
                    den += c * c;
                }
            return sm::select(div, number(v, 0), div * div / (div * div + den));
        }));
    }
    std::vector<declib::Expr> indicators;
    if (limiter_ == Limiter::SecondDifference) {
        // The density, the pressure and the Mach numbers u_k / c (shifted by 10, so that a fluid at rest has a scale).
        indicators = {q.th[0], q.th[4]};
        const declib::Expr c = vw::sqrt(vw::max(q.th[2], 1e-300));
        for (const auto& u : q.u) indicators.push_back(vw::plus(vw::divide(u, c), 10));
    } else {
        indicators = {indicator_ == Indicator::Density ? q.th[0] : indicator_ == Indicator::Pressure ? q.th[4] : q.th[5]};
    }
    declib::Expr best;
    for (const auto& indicator : indicators) {
        // Relative to 1e-12 of the largest value, below which a jump or a mean counts as zero.
        const declib::Expr v = limiter_ == Limiter::SecondDifference
                                   ? indicator
                                   : (1e12 / declib::scalar::max(declib::max_of(vw::abs(indicator)), 1e-200)) * indicator;
        const declib::Expr J = limiter_ == Limiter::Jameson ? vw::multiply(o.inside, (*o.mean)(v)) : o.inner_jump(v);
        declib::Expr factor;
        for (std::size_t b = 0; b < nn; ++b) {
            const declib::Expr Jb = vw::multiply(o.axis[b], J);
            declib::Expr along;
            if (limiter_ == Limiter::SecondDifference) {
                along = vw::min(o.face_max(detail::formula("second difference", {(*o.d)(Jb), (*o.meanT)(vw::abs(Jb)), v}, o.C,
                                                           [](const Values& a) {
                                                               const auto den = 2.0 * a[1] + 1e-14 * sm::abs(a[2]);
                                                               return sm::select(-den, number(a, 0), sm::min(sm::abs(a[0]) / den, number(a, 1)));
                                                           })),
                                1);
            } else if (limiter_ == Limiter::Jameson) {
                along = vw::min(switch_scale_ * o.face_max(detail::formula(
                                                    "Jameson's switch", {(*o.meanT)(Jb), o.share[b], v}, o.C,
                                                    [](const Values& a) {
                                                        // The mean of the face means along the axis, against the value.
                                                        const auto one = number(a, 1);
                                                        const auto m = sm::select(-a[1], number(a, 0), a[0] / a[1]);
                                                        return sm::select(1.0 - sm::abs(m), one, sm::min(sm::abs(m - a[2]) / sm::abs(m), one));
                                                    })),
                                1);
            } else {
                const declib::Expr S = (*o.meanT)(Jb);
                const auto limiter = [kind = limiter_](const declib::StencilValue& r) {
                    const auto zero = r.stencil()->constant(0), one = r.stencil()->constant(1);
                    if (kind == Limiter::VanLeer) return sm::select(-r, zero, sm::min(2.0 * r / (1.0 + r), one));
                    if (kind == Limiter::VanAlbada) return sm::min(sm::max((r * r + r) / (r * r + 1.0), zero), one);
                    return sm::min(sm::max(r, zero), one);
                };
                along = detail::formula("ratio limiter", {Jb, (*o.mean)(S), (*o.jump)(S)}, o.F, [limiter](const Values& a) {
                    const auto &j = a[0], half = 2.0 * a[1] - j;
                    const auto one = number(a, 1);
                    return sm::select(1.0 - sm::abs(j), one,
                                      1.0 - sm::min(limiter((half - a[2]) / j), limiter((half + a[2]) / j)));
                });
            }
            accumulate(factor, vw::multiply(o.axis[b], along));
        }
        best = best ? vw::max(best, factor) : factor;
    }
    return vw::plus(vw::multiply(o.inside, vw::plus(best, -1)), 1);
}

std::vector<declib::Expr> ViscousRegularization::cell_values(const Fields& q, Chain& chain) const
{
    const auto& o = *ops_;
    const auto nn = static_cast<std::size_t>(o.n);
    std::vector<declib::Expr> in{q.T, q.r, q.uM};
    in.insert(in.end(), q.th.begin(), q.th.end());
    std::vector<int> block(in.size(), 1);
    block[2] = o.n;
    auto cell = point_nodes("viscous-regularization cell values", in,
                            PointLayout{block, std::vector<declib::SpacePtr>(9 + nn, o.C), std::vector<int>(9 + nn, 1),
                                        point_jacobians_},
                            ViscousCellKernel{o.n});
    chain.r = q.r;
    chain.u = q.u;
    chain.invT = cell[5];
    chain.rT = cell[6];
    chain.uT.assign(cell.begin() + 9, cell.end());
    return cell;
}

std::vector<declib::Expr> ViscousRegularization::full_inputs(const Fields& q, const Chain& chain,
                                                             const std::vector<declib::Expr>& cell) const
{
    const auto& o = *ops_;
    const int k = o.n + 2;
    std::vector<declib::Expr> in{q.th[0], chain.invT, cell[0]};
    in.insert(in.end(), q.u.begin(), q.u.end());
    in.insert(in.end(), cell.begin() + 2, cell.begin() + 5);
    const auto tri = static_cast<std::size_t>(k * (k + 1) / 2);
    const auto K = point_nodes("viscous-regularization conservative mobility", in,
                               PointLayout{std::vector<int>(in.size(), 1), std::vector<declib::SpacePtr>(tri, o.C),
                                           std::vector<int>(tri, 1), point_jacobians_},
                               FullCellKernel{o.n});
    std::vector<declib::Expr> out;
    for (const auto& e : K) out.push_back((*o.mean)(e));
    out.push_back((*o.jump)(chain.rT));
    for (const auto& e : chain.uT) out.push_back((*o.jump)(e));
    out.push_back((*o.jump)(-1.0 * chain.invT));
    out.push_back((*o.jump)(q.th[0]));
    for (const auto& u : q.u) out.push_back((*o.jump)(vw::multiply(q.th[0], u)));
    out.push_back((*o.jump)(q.th[5]));
    return out;
}

std::vector<declib::Expr> ViscousRegularization::full_forces(const Chain& chain, const declib::Expr& gr, const declib::Expr& gm,
                                                             const declib::Expr& gs) const
{
    const auto& o = *ops_;
    std::vector<declib::Expr> X{(*o.jump)(gr - vw::multiply(chain.rT, gs))};
    for (std::size_t a = 0; a < chain.uT.size(); ++a)
        X.push_back((*o.jump)((*o.pick[a])(gm) - vw::multiply(chain.uT[a], gs)));
    X.push_back((*o.jump)(vw::multiply(gs, chain.invT)));
    return X;
}

void ViscousRegularization::from_conservative(const Chain& chain, const std::vector<declib::Expr>& P, declib::Expr& drho,
                                              declib::Expr& dm, declib::Expr& ds) const
{
    const auto& o = *ops_;
    drho = P[0];
    ds = P.back() - vw::multiply(chain.r, drho);
    for (std::size_t a = 0; a < chain.u.size(); ++a) {
        accumulate(dm, (*o.put[a])(P[1 + a]));
        ds = ds - vw::multiply(chain.u[a], P[1 + a]);
    }
    ds = vw::multiply(ds, chain.invT);
}

std::vector<declib::Expr> ViscousRegularization::expression(const StateExprs& x, const GradientExprs& dH,
                                                            const GradientExprs& dS, const StateExprs& poisson) const
{
    const auto& o = *ops_;
    const VariableSet& vars = *vars_;
    const auto gradient = [&](std::size_t i) { return or_zero(dS.at(i), vars.dual_space(vars[i].name)); };
    const declib::Expr gr = vw::multiply(on_cells(gradient(irho_)), o.sign), gs = vw::multiply(on_cells(gradient(is_)), o.sign),
                       gm = vw::multiply(gradient(im_), o.sign_m);
    declib::Expr drho, dm, ds;
    if (gp_target_) {
        target_channels(x, dH, poisson, gr, gm, gs, drho, dm, ds);
    } else {
        const Fields q = fields(x, dH);
        diffusion_channels(q, face_viscosity(q, x, poisson), gr, gm, gs, drho, dm, ds);
    }
    std::vector<declib::Expr> out(vars.size());
    const auto into = [&](std::size_t i, const declib::Expr& e) {
        const auto& V = vars.space(vars[i].name);
        out[i] = e.space() == V ? e : (*declib::layout_identity(e.space(), V))(e);
    };
    into(irho_, drho);
    into(is_, ds);
    into(im_, dm);
    return out;
}

declib::Expr ViscousRegularization::face_viscosity(const Fields& q, const StateExprs& x, const StateExprs& poisson) const
{
    const auto& o = *ops_;
    const Viscosity v = viscosity_expression(q, x, poisson);
    if (coefficient_ == Coefficient::Constant && limiter_ == Limiter::None) {
        // A constant of the graph, so the bracket's derivatives are exact.
        o.nu->fill(value_);
        return declib::Expr::constant(detail::evaluated_form({o.nu.get()}, [&](const auto& nu) {
            return face_max_ ? o.face_max(nu[0]) : (*o.mean)(nu[0]);
        }), "face viscosity");
    }
    std::vector<declib::Expr> values{v.face, v.nu};
    if (v.factor) values.push_back(v.factor);
    return frozen_values("viscous-regularization face viscosity", values, [&o](const std::vector<const declib::Form*>& in) {
        VecCopy(in[1]->global_vec(), o.nu->global_vec());
        if (in.size() > 2) VecCopy(in[2]->global_vec(), o.factor->global_vec());
    })[0];
}

void ViscousRegularization::diffusion_channels(const Fields& q, const declib::Expr& nuf, const declib::Expr& gr,
                                               const declib::Expr& gm, const declib::Expr& gs, declib::Expr& drho,
                                               declib::Expr& dm, declib::Expr& ds) const
{
    const auto& o = *ops_;
    const auto nn = static_cast<std::size_t>(o.n);
    Chain chain;
    const auto cell = cell_values(q, chain);
    const declib::Expr base = vw::multiply(o.weight, nuf);
    if (stress_ == Stress::Full) {
        // The Abgrall-Busto-Dumbser bracket: Y = weight L [phi], L the secant update of the face mean of the
        // cells' K^-1 with z the jumps of the entropy variables (r / T, u / T, -1 / T) and d those of (rho, m, E).
        const std::size_t k = nn + 2;
        std::vector<declib::Expr> in = full_inputs(q, chain, cell);
        in.push_back(base);
        const auto L = point_nodes("viscous-regularization face mobility", in,
                                   PointLayout{std::vector<int>(in.size(), 1), std::vector<declib::SpacePtr>(k * k, o.F),
                                               std::vector<int>(k * k, 1), point_jacobians_, true},
                                   FullFaceKernel{o.n});
        const auto X = full_forces(chain, gr, gm, gs);
        std::vector<declib::Expr> P(k);
        for (std::size_t i = 0; i < k; ++i) {
            declib::Expr Y;
            for (std::size_t j = 0; j < k; ++j) accumulate(Y, vw::multiply(L[i * k + j], X[j]));
            P[i] = (*o.d)(Y);
        }
        from_conservative(chain, P, drho, dm, ds);
    } else {
        // The mass/internal-energy forces of a gradient: X_rho = [phi_rho] + mean(u) . [phi_m] + K [phi_E] and
        // X_E = [phi_E], with K = |mean u|^2 - mean(|u|^2) / 2.
        std::vector<declib::Expr> ub;
        declib::Expr q2;
        for (const auto& u : q.u) {
            ub.push_back((*o.mean)(u));
            accumulate(q2, vw::multiply(ub.back(), ub.back()));
        }
        const declib::Expr Kt = q2 - 0.5 * (*o.mean)(cell[0]);
        // Face mobilities: the secant update with the forces of the unit entropy gradient.
        const declib::Expr Xz2 = (*o.jump)(chain.invT);
        declib::Expr Xz1 = (*o.jump)(-1.0 * chain.rT) + vw::multiply(Kt, Xz2);
        for (std::size_t a = 0; a < nn; ++a) Xz1 = Xz1 + vw::multiply(ub[a], (*o.jump)(-1.0 * chain.uT[a]));
        const auto L = point_nodes("viscous-regularization face mobility",
                                   {(*o.mean)(cell[2]), (*o.mean)(cell[3]), (*o.mean)(cell[4]), Xz1, Xz2,
                                    (*o.jump)(q.th[0]), (*o.jump)(cell[1]), base},
                                   PointLayout{std::vector<int>(8, 1), std::vector<declib::SpacePtr>(4, o.F),
                                               std::vector<int>(4, 1), point_jacobians_, true},
                                   ViscousFaceKernel{});
        const declib::Expr X2 = (*o.jump)(vw::multiply(gs, chain.invT));
        declib::Expr X1 = (*o.jump)(gr - vw::multiply(chain.rT, gs)) + vw::multiply(Kt, X2);
        for (std::size_t a = 0; a < nn; ++a)
            X1 = X1 + vw::multiply(ub[a], (*o.jump)((*o.pick[a])(gm) - vw::multiply(chain.uT[a], gs)));
        const declib::Expr Y1 = vw::multiply(L[0], X1) + vw::multiply(L[1], X2);
        const declib::Expr Y2 = vw::multiply(L[2], X1) + vw::multiply(L[3], X2);
        std::vector<declib::Expr> P{(*o.d)(Y1)};
        for (const auto& u : ub) P.push_back((*o.d)(vw::multiply(u, Y1)));
        P.push_back((*o.d)(vw::multiply(Kt, Y1) + Y2));
        from_conservative(chain, P, drho, dm, ds);

        // Stress: Psi_k = W (sym(G(a_m))_k - mean(a_s) / mean(T) sym(G(u))_k), W = |cell| factor eps mean(rho) mean(T).
        if (stress_factor_ > 0) {
            const declib::Expr Tf = (*o.mean)(q.T);
            const declib::Expr W = vw::multiply(vw::multiply(stress_factor_ * vw::multiply(vw::multiply(o.inside, o.mean_volume), nuf),
                                                             (*o.mean)(q.th[0])),
                                                Tf);
            const declib::Expr ratio = vw::divide((*o.mean)(gs), Tf);
            const auto psiu = o.sym_gradient(q.uM), psig = o.sym_gradient(gm);
            std::vector<declib::Expr> psi(nn);
            declib::Expr work;
            for (std::size_t k = 0; k < nn; ++k) {
                psi[k] = vw::multiply(W, psig[k] - vw::multiply(ratio, psiu[k]));
                accumulate(work, -1.0 * vw::divide(vw::multiply(psi[k], psiu[k]), Tf));
            }
            dm = dm + o.sym_gradient_transpose(psi);
            ds = ds + (*o.meanT)(work);
        }
    }

    // Svard's heat flux div(kappa grad T): Phi = Tg [a_s / T] with the weights |f| / h kappa, Tg the geometric face
    // mean of T (Tg^2 [1 / T] = -[T] across a face).
    if (heat_ != Heat::None) {
        declib::Expr kappa;
        if (heat_ == Heat::Constant) kappa = declib::Expr::constant(vw::constant(o.F, heat_value_), "heat coefficient");
        else if (heat_ == Heat::Scaled) kappa = heat_coefficient_ * vw::multiply(nuf, (*o.mean)(q.th[3]));
        else kappa = (1 - prandtl_) / prandtl_ * vw::multiply(nuf, (*o.mean)(cell[8]));
        const declib::Expr Tg = vw::exp((*o.mean)(cell[7]));
        const declib::Expr flux = vw::multiply(vw::multiply(vw::multiply(Tg, vw::multiply(o.weight, kappa)), Tg),
                                               (*o.jump)(vw::multiply(gs, chain.invT)));
        ds = ds + vw::multiply((*o.d)(flux), chain.invT);
    }
}

void ViscousRegularization::statistics(const State&, StatsRow& row) const
{
    const auto& o = *ops_;
    PetscReal largest = 0;
    VecMax(o.nu->global_vec(), nullptr, &largest);
    row.add("max_viscosity", largest);
    if (limiter_ != Limiter::None) row.add("mean_limiter_factor", interior_mean(*o.factor));
    if (convex_limiter_) {
        row.add("mean_limiter_theta", mean_theta_);
        row.add("min_limiter_theta", min_theta_);
        row.add("low_order_violations", low_order_violations_);
        if (low_order_substeps_ > 1) row.add("low_order_substeps", substeps_);
    }
}

Real ViscousRegularization::interior_mean(const declib::Form& face) const
{
    const declib::Form& mask = *ops_->mask;
    PetscScalar sum = 0, count = 0;
    VecDot(face.global_vec(), mask.global_vec(), &sum);
    VecSum(mask.global_vec(), &count);
    return PetscRealPart(count) > 0 ? PetscRealPart(sum / count) : 1;
}

} // namespace gemina
