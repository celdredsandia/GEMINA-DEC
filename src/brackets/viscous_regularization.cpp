#include "gemina/brackets/viscous_regularization.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/functional.hpp"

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

} // namespace

struct ViscousRegularization::Ops {
    int n = 1;
    Real volume = 1, h = 1;
    PetscInt cells = 0, faces = 0;
    declib::SpacePtr C, M, F;          // densities, momentum gradients (vector 0-forms), fluxes
    declib::OpPtr d;                   // F -> C
    declib::OpPtr avg;                 // C -> F: i_X with X = 1 (centered): |f| x the face mean of the density
    std::shared_ptr<const declib::InteriorProduct> ip; // centered interior product (energy flux)
    std::shared_ptr<const declib::VelocityGradient> grad;
    std::unique_ptr<declib::Form> ones_x, avg_den, mask, wface;
    std::vector<std::unique_ptr<declib::Form>> axis; // 1 on the faces normal to axis b, 0 elsewhere
    Vec sign_m = nullptr, sign_rho = nullptr;

    // Frozen by prepare().
    std::vector<Real> u, T, k, Lmom;   // per cell (u: n per cell)
    std::vector<Real> lam, divu, curl2; // per cell: |u| + c, div u, |curl u|^2
    std::unique_ptr<declib::Form> fac[3]; // limiter factors of the mass, momentum and entropy channels (faces)
    std::vector<Real> ftmp;            // per face scratch
    std::unique_ptr<declib::Form> dmu, Tface, Tgeo, Wmass, Went, Wmom, gsu; // faces (Tface: mean T, Tgeo: geometric mean), cells x n^2
    std::vector<std::unique_ptr<declib::Form>> ubar; // face means of u_a

    // Scratch.
    std::unique_ptr<declib::Form> c1, c2, f1, f2, gm, gm2, t1;

    ~Ops()
    {
        if (sign_m) VecDestroy(&sign_m);
        if (sign_rho) VecDestroy(&sign_rho);
    }

    /// Face means of the cell values @p cell (point values) into @p face.
    void mean(const declib::Form& cell, declib::Form& face) const
    {
        c2->fill(0).axpy(volume, cell);
        avg->apply(*c2, face);
        VecPointwiseDivide(face.global_vec(), face.global_vec(), avg_den->global_vec());
    }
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
    void mean_transpose(const declib::Form& face, declib::Form& cell) const
    {
        VecPointwiseDivide(f2->global_vec(), face.global_vec(), avg_den->global_vec());
        avg->apply_transpose(*f2, cell);
        cell.scale(volume);
    }
};

ViscousRegularization::ViscousRegularization(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "coefficient", "mass", "momentum", "entropy", "stress"});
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
    const auto stress = block.get<std::string>("stress", "velocity-jump");
    if (stress == "velocity-jump") stress_ = Stress::VelocityJump;
    else if (stress == "symmetric-gradient") stress_ = Stress::SymmetricGradient;
    else
        throw ConfigError(block.child("stress").path(),
                          "unknown stress '" + stress + "' (known: velocity-jump, symmetric-gradient)");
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
    else
        throw ConfigError(c.child("limiter").path(),
                          "unknown limiter '" + limiter +
                              "' (known: none, minbee, van-leer, van-albada, jameson, compression)");
    if (limiter_ == Limiter::Jameson) switch_scale_ = positive_or_zero(c, "switch_scale", 4.0);
    if (limiter_ == Limiter::Compression) compression_threshold_ = positive_or_zero(c, "compression_threshold", 0.01);
    if (limiter_ != Limiter::None && limiter_ != Limiter::Compression) {
        const bool jameson = limiter_ == Limiter::Jameson;
        const auto variable = c.get<std::string>("limiter_variable", jameson ? "pressure" : "energy");
        if (variable == "energy") indicator_ = Indicator::Energy;
        else if (variable == "density") indicator_ = Indicator::Density;
        else if (variable == "pressure") indicator_ = Indicator::Pressure;
        else if (variable == "channel") indicator_ = Indicator::Channel;
        else
            throw ConfigError(c.child("limiter_variable").path(),
                              "unknown limiter variable '" + variable + "' (known: energy, density, pressure, channel)");
    }
    if (stress_ == Stress::SymmetricGradient && (limiter_ != Limiter::None || face_max_))
        throw ConfigError(c.child(limiter_ != Limiter::None ? "limiter" : "face").path(),
                          "scales face viscosities and needs stress: velocity-jump");
    w_mass_ = positive_or_zero(block, "mass", 1.0);
    w_momentum_ = positive_or_zero(block, "momentum", 1.0);
    w_entropy_ = positive_or_zero(block, "entropy", 1.0);
}

ViscousRegularization::~ViscousRegularization() = default;

void ViscousRegularization::bind(const VariableSet& vars, const Hamiltonian& H)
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
    o.C = vars.space(fluid_->mass_variable());
    o.M = vars.dual_space("m");
    if (vars.space("m")->local_size() != o.C->local_size() * static_cast<std::size_t>(n))
        throw ConfigError(path_, "m and the densities do not share their cells (use twisted-on-primal)");
    o.volume = 1;
    for (int a = 0; a < n; ++a) o.volume *= ctx_->spacing(a);
    o.h = ctx_->min_spacing();
    try {
        o.ip = declib::InteriorProduct::create(o.M, o.C, declib::ExtrusionScheme::centered());
        o.F = o.ip->range();
        o.d = declib::ExteriorDerivative::create(o.F);
        o.ones_x = std::make_unique<declib::Form>(o.M->zeros());
        o.ones_x->fill(1);
        o.avg = o.ip->fix_left(*o.ones_x);
        o.grad = declib::VelocityGradient::create(o.M, o.C);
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
        if (limiter_ != Limiter::None) {
            o.axis.push_back(std::make_unique<declib::Form>(o.F->zeros()));
            Write ax(*o.axis.back());
            for (PetscInt f = 0; f < o.faces; ++f) ax.a[f] = std::abs(PetscRealPart(er.a[f])) > 0 ? 1 : 0;
        }
    }
    o.sign_m = declib::TopologicalPairing::signs(*vars.space("m"));
    o.sign_rho = declib::TopologicalPairing::signs(*o.C);
    for (auto* f : {&o.dmu, &o.Tface, &o.Tgeo, &o.Wmass, &o.Went, &o.Wmom, &o.f1, &o.f2}) *f = std::make_unique<declib::Form>(o.F->zeros());
    for (int a = 0; a < n; ++a) o.ubar.push_back(std::make_unique<declib::Form>(o.F->zeros()));
    for (auto* f : {&o.c1, &o.c2}) *f = std::make_unique<declib::Form>(o.C->zeros());
    for (auto* f : {&o.gm, &o.gm2}) *f = std::make_unique<declib::Form>(o.M->zeros());
    o.gsu = std::make_unique<declib::Form>(o.grad->range()->zeros());
    o.t1 = std::make_unique<declib::Form>(o.grad->range()->zeros());
}

void ViscousRegularization::prepare(const State& x, const Gradient& dH, const State& poisson) const
{
    auto& o = *ops_;
    const int n = o.n;
    const PetscInt N = o.cells;
    CellThermodynamics th;
    fluid_->thermodynamics(x, th);
    o.u.assign(static_cast<std::size_t>(N * n), 0);
    o.T.assign(static_cast<std::size_t>(N), 0);
    o.k.assign(static_cast<std::size_t>(N), 0);
    o.Lmom.assign(static_cast<std::size_t>(N), 0);
    nu_.assign(static_cast<std::size_t>(N), 0);

    // u, T and mu = phi(dH) from the frozen gradient.
    {
        Read gm(dH[im_]), gr(dH[irho_]), gs(dH[is_]), sm(o.sign_m), sr(o.sign_rho);
        Write mu(*o.c1);
        for (PetscInt c = 0; c < N; ++c) {
            Real u2 = 0;
            for (int a = 0; a < n; ++a) {
                const Real ua = PetscRealPart(sm.a[c * n + a] * gm.a[c * n + a]);
                o.u[c * n + a] = ua;
                u2 += ua * ua;
            }
            const Real T = PetscRealPart(sr.a[c] * gs.a[c]);
            if (!(T > 0)) throw Error("viscous-regularization: nonpositive temperature " + std::to_string(T));
            o.T[c] = T;
            o.k[c] = 0.5 * u2 / T;
            Real ug = 0;
            for (int a = 0; a < n; ++a) ug += o.u[c * n + a] * o.u[c * n + a];
            mu.a[c] = PetscRealPart(sr.a[c] * gr.a[c]) + ug - o.k[c] * T;
        }
    }
    o.d->apply_transpose(*o.c1, *o.dmu);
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
        nu_[c] = coefficient_ == Coefficient::Constant ? value_ : c_max_ * o.h * o.lam[c];
    }
    if (coefficient_ == Coefficient::EntropyViscosity) residual_viscosity(x, poisson, dH, th);
    max_nu_ = 0;
    for (PetscInt c = 0; c < N; ++c) max_nu_ = std::max(max_nu_, nu_[c]);
    MPI_Allreduce(MPI_IN_PLACE, &max_nu_, 1, MPIU_REAL, MPI_MAX, ctx_->comm());

    // Channel weights.
    for (PetscInt c = 0; c < N; ++c) o.Lmom[c] = w_momentum_ * o.volume * nu_[c] * th.density[c] * o.T[c];
    auto face_mean = [&](auto value, declib::Form& out) { o.face_mean_of(value, out); };
    declib::Form nuf = o.F->zeros(), rhof = o.F->zeros(), c2f = o.F->zeros(), Cf = o.F->zeros();
    // The face viscosity: the mean of nu over the two cells, or the larger value (Rusanov).
    if (face_max_) o.face_max_of([&](PetscInt c) { return nu_[c]; }, nuf);
    else face_mean([&](PetscInt c) { return nu_[c]; }, nuf);
    // Per-channel face viscosities, scaled by the limiter factors.
    declib::Form nuf_mass = nuf.copy(), nuf_mom = nuf.copy(), nuf_ent = nuf.copy();
    if (limiter_ != Limiter::None) {
        limit(th);
        VecPointwiseMult(nuf_mass.global_vec(), nuf.global_vec(), o.fac[0]->global_vec());
        VecPointwiseMult(nuf_mom.global_vec(), nuf.global_vec(), o.fac[1]->global_vec());
        VecPointwiseMult(nuf_ent.global_vec(), nuf.global_vec(), o.fac[2]->global_vec());
    }
    face_mean([&](PetscInt c) { return th.density[c]; }, rhof);
    face_mean([&](PetscInt c) { return th.sound_speed2[c]; }, c2f);
    face_mean([&](PetscInt c) { return th.heat_capacity[c]; }, Cf);
    // Face means of the velocity, for the mass channel's momentum flux mean(u) Y.
    for (int a = 0; a < n; ++a) {
        face_mean([&](PetscInt c) { return o.u[c * n + a]; }, *o.ubar[a]);
    }
    // The mass channel's force for G = dS, X = -[mu] / mean(T), and the density jump.
    // The weight makes the mass flux W X equal to -kappa [rho] (Guermond-Popov), capped by the
    // weight rho T / c^2 that gives that flux for isentropic variations; it is zero where X and
    // [rho] have the same sign.
    declib::Form X = o.F->zeros(), jrho = o.F->zeros();
    {
        Write x(X);
        Read tf(*o.Tface), dmu(*o.dmu);
        for (PetscInt f = 0; f < o.faces; ++f) x.a[f] = -dmu.a[f] / tf.a[f];
    }
    {
        Write a(*o.c2);
        for (PetscInt c = 0; c < N; ++c) a.a[c] = th.density[c];
    }
    o.d->apply_transpose(*o.c2, jrho);
    {
        Read m(*o.mask), w(*o.wface), nm(nuf_mass), nv(nuf_mom), ne(nuf_ent), rf(rhof), cf(c2f), hc(Cf), Tf(*o.Tface),
            x(X), jr(jrho);
        Write wm(*o.Wmass), we(*o.Went), wv(*o.Wmom);
        for (PetscInt f = 0; f < o.faces; ++f) {
            const PetscScalar base = m.a[f] * w.a[f];
            wv.a[f] = w_momentum_ * base * nv.a[f] * rf.a[f] * Tf.a[f];
            const Real cap = PetscRealPart(rf.a[f] * Tf.a[f] / cf.a[f]);
            const Real xf = PetscRealPart(x.a[f]), ratio = -PetscRealPart(jr.a[f]) * xf / (xf * xf + 1e-300);
            wm.a[f] = w_mass_ * base * nm.a[f] * std::clamp<Real>(ratio, 0, cap);
            we.a[f] = w_entropy_ * base * ne.a[f] * hc.a[f];
        }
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

    // Mass channel: Phi = [a_rho] + mean(u) . [a_m] - mean(a_s) / mean(T) [mu].
    if (w_mass_ > 0) {
        {
            Write phi(*o.c1);
            for (PetscInt c = 0; c < N; ++c) phi.a[c] = gr[c];
        }
        o.d->apply_transpose(*o.c1, *o.f1); // [a_rho]
        for (int a = 0; a < n; ++a) {
            {
                Write g(*o.c1);
                for (PetscInt c = 0; c < N; ++c) g.a[c] = gm[c * n + a];
            }
            o.d->apply_transpose(*o.c1, *o.f2); // [a_m,a]
            Write y(*o.f1);
            Read ub(*o.ubar[a]), j(*o.f2);
            for (PetscInt f = 0; f < o.faces; ++f) y.a[f] += ub.a[f] * j.a[f];
        }
        // avg(a_s / T) = mean(a_s) / mean(T): a temperature-weighted mean of a_s / T, which keeps
        // the entropy carried by the mass flux bounded across temperature jumps.
        {
            Write th(*o.c1);
            for (PetscInt c = 0; c < N; ++c) th.a[c] = gs[c];
        }
        declib::Form theta = o.F->zeros();
        {
            declib::Form tc = o.c1->copy();
            o.mean(tc, theta);
        }
        {
            Write y(*o.f1);
            Read t(theta), tf(*o.Tface), dmu(*o.dmu), w(*o.Wmass);
            for (PetscInt f = 0; f < o.faces; ++f) y.a[f] = w.a[f] * (y.a[f] - t.a[f] / tf.a[f] * dmu.a[f]);
        }
        o.d->apply(*o.f1, *o.c1); // d Y
        {
            Read z(*o.c1);
            for (PetscInt c = 0; c < N; ++c) drho[c] += PetscRealPart(z.a[c]);
        }
        // The momentum carried by the mass flux, mean(u) Y: a face flux, so momentum is conserved.
        for (int a = 0; a < n; ++a) {
            {
                Write y(*o.f2);
                Read ub(*o.ubar[a]), yy(*o.f1);
                for (PetscInt f = 0; f < o.faces; ++f) y.a[f] = ub.a[f] * yy.a[f];
            }
            o.d->apply(*o.f2, *o.c1);
            Read z(*o.c1);
            for (PetscInt c = 0; c < N; ++c) dm[c * n + a] += PetscRealPart(z.a[c]);
        }
        {
            Write y(*o.f1);
            Read dmu(*o.dmu), tf(*o.Tface);
            for (PetscInt f = 0; f < o.faces; ++f) y.a[f] *= dmu.a[f] / tf.a[f];
        }
        o.mean_transpose(*o.f1, *o.c1);
        {
            Read z(*o.c1);
            for (PetscInt c = 0; c < N; ++c) ds[c] -= PetscRealPart(z.a[c]);
        }
    }

    // Momentum channel, velocity jumps: Phi_k = [a_m,k] - mean(a_s) / mean(T) [u_k] on every face.
    if (w_momentum_ > 0 && stress_ == Stress::VelocityJump) {
        std::fill(o.ftmp.begin(), o.ftmp.end(), 0.0);
        for (int a = 0; a < n; ++a) {
            {
                Write g(*o.c1);
                for (PetscInt c = 0; c < N; ++c) g.a[c] = gm[c * n + a];
            }
            o.d->apply_transpose(*o.c1, *o.f1); // [a_m,a]
            {
                Write g(*o.c1);
                for (PetscInt c = 0; c < N; ++c) g.a[c] = o.u[c * n + a];
            }
            o.d->apply_transpose(*o.c1, *o.f2); // [u_a]
            {
                Write g(*o.c1);
                for (PetscInt c = 0; c < N; ++c) g.a[c] = gs[c];
            }
            declib::Form theta = o.F->zeros();
            {
                declib::Form tc = o.c1->copy();
                o.mean(tc, theta);
            }
            {
                Write y(*o.f1);
                Read ju(*o.f2), t(theta), tf(*o.Tface), w(*o.Wmom);
                for (PetscInt f = 0; f < o.faces; ++f) {
                    y.a[f] = w.a[f] * (y.a[f] - t.a[f] / tf.a[f] * ju.a[f]);
                    o.ftmp[f] += PetscRealPart(y.a[f] * ju.a[f] / tf.a[f]);
                }
            }
            o.d->apply(*o.f1, *o.c1);
            {
                Read z(*o.c1);
                for (PetscInt c = 0; c < N; ++c) dm[c * n + a] += PetscRealPart(z.a[c]);
            }
        }
        {
            Write y(*o.f1);
            for (PetscInt f = 0; f < o.faces; ++f) y.a[f] = o.ftmp[f];
        }
        o.mean_transpose(*o.f1, *o.c1);
        {
            Read z(*o.c1);
            for (PetscInt c = 0; c < N; ++c) ds[c] -= PetscRealPart(z.a[c]);
        }
    }

    // Momentum channel, symmetric gradient.
    if (w_momentum_ > 0 && stress_ == Stress::SymmetricGradient) {
        {
            Write g(*o.gm2);
            for (PetscInt i = 0; i < N * n; ++i) g.a[i] = gm[i];
        }
        o.grad->apply(*o.gm2, *o.t1);
        const int nn = n * n;
        {
            Write y(*o.t1);
            Read s(*o.gsu);
            for (PetscInt c = 0; c < N; ++c) {
                const Real th = gs[c] / o.T[c];
                Real contract = 0;
                // Y = L (sym(grad a_m) - theta grad^s u), symmetric.
                for (int a = 0; a < n; ++a)
                    for (int b = a; b < n; ++b) {
                        const PetscInt i = c * nn + a * n + b, j = c * nn + b * n + a;
                        const PetscScalar sym = 0.5 * (y.a[i] + y.a[j]);
                        const PetscScalar v = o.Lmom[c] * (sym - th * s.a[i]);
                        y.a[i] = y.a[j] = v;
                    }
                for (int a = 0; a < n; ++a)
                    for (int b = 0; b < n; ++b) contract += PetscRealPart(s.a[c * nn + a * n + b] * y.a[c * nn + a * n + b]);
                ds[c] -= contract / o.T[c];
            }
        }
        o.grad->apply_transpose(*o.t1, *o.gm2);
        {
            Read g(*o.gm2);
            for (PetscInt i = 0; i < N * n; ++i) dm[i] += PetscRealPart(g.a[i]);
        }
    }

    // Entropy channel.
    if (w_entropy_ > 0) {
        {
            Write psi(*o.c1);
            for (PetscInt c = 0; c < N; ++c) psi.a[c] = gs[c] / o.T[c];
        }
        o.d->apply_transpose(*o.c1, *o.f1);
        {
            Write y(*o.f1);
            Read t(*o.Tgeo), w(*o.Went); // Tgeo^2 [1/T] = -[T] across a face
            for (PetscInt f = 0; f < o.faces; ++f) y.a[f] = t.a[f] * w.a[f] * t.a[f] * y.a[f];
        }
        o.d->apply(*o.f1, *o.c1);
        {
            Read z(*o.c1);
            for (PetscInt c = 0; c < N; ++c) ds[c] += PetscRealPart(z.a[c]) / o.T[c];
        }
    }

    Write xr(xdot[irho_]), xs(xdot[is_]), xm(xdot[im_]);
    for (PetscInt c = 0; c < N; ++c) {
        xr.a[c] += drho[c];
        xs.a[c] += ds[c];
    }
    for (PetscInt i = 0; i < N * n; ++i) xm.a[i] += dm[i];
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
            for (PetscInt c = 0; c < N; ++c) a.a[c] = value(c) * o.volume;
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
                R[c] = std::abs(dE + div[c]) / o.volume;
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
                R[c] = std::abs(dsig + (dsu[c] - sigma[c] * du[c]) / o.volume);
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
                R[c] = std::abs(deta + div[c]) / o.volume;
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
    for (PetscInt c = 0; c < N; ++c) nu_[c] = std::min(nu_[c], c_E_ * o.h * o.h * R[c]);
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
    auto& o = *ops_;
    const int n = o.n;
    const PetscInt N = o.cells;
    for (auto& f : o.fac) {
        if (!f) f = std::make_unique<declib::Form>(o.F->zeros());
        f->fill(1);
    }
    if (limiter_ == Limiter::Compression) {
        std::vector<Real> psi(static_cast<std::size_t>(N), 0);
        for (PetscInt c = 0; c < N; ++c) {
            const Real d = o.divu[c], eps = compression_threshold_ * o.lam[c] / o.h;
            if (d < 0) psi[c] = d * d / (d * d + o.curl2[c] + eps * eps + 1e-300);
        }
        o.face_max_of([&](PetscInt c) { return psi[c]; }, *o.fac[0]);
        o.fac[1] = std::make_unique<declib::Form>(o.fac[0]->copy());
        o.fac[2] = std::make_unique<declib::Form>(o.fac[0]->copy());
    } else {
        const auto field = [&](Indicator ind) -> std::vector<Real> {
            switch (ind) {
            case Indicator::Density: return th.density;
            case Indicator::Pressure: return th.pressure;
            default: return th.energy;
            }
        };
        std::vector<std::vector<Real>> mass, mom, ent;
        if (indicator_ == Indicator::Channel) {
            mass.push_back(th.density);
            ent.push_back(o.T);
            if (limiter_ == Limiter::Jameson) {
                mom.push_back(th.pressure);
            } else {
                for (int a = 0; a < n; ++a) {
                    std::vector<Real> ua(static_cast<std::size_t>(N));
                    for (PetscInt c = 0; c < N; ++c) ua[c] = o.u[c * n + a];
                    mom.push_back(std::move(ua));
                }
            }
            indicator_factor(mass, *o.fac[0]);
            indicator_factor(mom, *o.fac[1]);
            indicator_factor(ent, *o.fac[2]);
        } else {
            mass.push_back(field(indicator_));
            indicator_factor(mass, *o.fac[0]);
            o.fac[1] = std::make_unique<declib::Form>(o.fac[0]->copy());
            o.fac[2] = std::make_unique<declib::Form>(o.fac[0]->copy());
        }
    }
    phi_.assign(static_cast<std::size_t>(o.faces), 0);
    Real loc[2] = {0, 0};
    {
        Read m(*o.mask), f0(*o.fac[0]), f1(*o.fac[1]), f2(*o.fac[2]);
        for (PetscInt f = 0; f < o.faces; ++f) {
            phi_[f] = 1 - PetscRealPart(f0.a[f]);
            if (PetscRealPart(m.a[f]) != 0) {
                loc[0] += PetscRealPart(f0.a[f] + f1.a[f] + f2.a[f]) / 3;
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

void ViscousRegularization::statistics(const State&, StatsRow& row) const
{
    row.add("max_viscosity", max_nu_);
    if (limiter_ != Limiter::None) row.add("mean_limiter_factor", mean_factor_);
}

} // namespace gemina
