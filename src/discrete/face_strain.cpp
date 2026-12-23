#include "gemina/discrete/face_strain.hpp"

#include <algorithm>
#include <cmath>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("face geometry: PETSc error");
}

std::vector<Real> values(const declib::Form& f)
{
    PetscInt n;
    const PetscScalar* a;
    check(VecGetLocalSize(f.global_vec(), &n));
    check(VecGetArrayRead(f.global_vec(), &a));
    std::vector<Real> v(static_cast<std::size_t>(n));
    for (PetscInt i = 0; i < n; ++i) v[static_cast<std::size_t>(i)] = PetscRealPart(a[i]);
    check(VecRestoreArrayRead(f.global_vec(), &a));
    return v;
}

void set_values(declib::Form& f, const std::vector<Real>& v)
{
    PetscScalar* a;
    check(VecGetArray(f.global_vec(), &a));
    std::copy(v.begin(), v.end(), a);
    check(VecRestoreArray(f.global_vec(), &a));
}

/// The flux of the unit vector e_b.
auto unit_flux(int b)
{
    return [b](std::span<const Real>, std::span<Scalar> v) {
        for (std::size_t k = 0; k < v.size(); ++k) v[k] = static_cast<int>(k) == b ? 1 : 0;
    };
}

/// Adds the term @p t to @p sum (empty: zero).
void add(declib::Expr& sum, const declib::Expr& t) { sum = sum ? sum + t : t; }

} // namespace

void FaceGeometry::build(const DecContext& ctx, const declib::SpacePtr& vectors, const declib::SpacePtr& densities)
{
    n = ctx.dim();
    mapped = ctx.mapped();
    C = densities;
    M = vectors;
    F = declib::InteriorProduct::create(M, C, declib::ExtrusionScheme::centered())->range();
    d = declib::ExteriorDerivative::create(F);
    grad = declib::VelocityGradient::create(M, C);
    fm = std::make_unique<FaceMean>(ctx, M, C, F, declib::ExtrusionScheme::centered());
    volume = values(ctx.cell_volumes());
    cells = static_cast<PetscInt>(C->local_size());
    h = ctx.cell_widths();
    if (h.size() != static_cast<std::size_t>(cells) || volume.size() != h.size())
        throw Error("face geometry: the cells of the densities are not the primal cells of the mesh");

    mask = std::make_unique<declib::Form>(F->zeros());
    mask->fill(1);
    const auto regions = ctx.boundary_regions();
    if (!regions.empty()) {
        declib::Form ones = mask->copy();
        declib::boundary_projection(F, regions)->apply(ones, *mask);
    }
    faces = static_cast<PetscInt>(values(*mask).size());
    const auto nf = static_cast<std::size_t>(faces);
    const auto nn = static_cast<std::size_t>(n);

    const auto face_mean = [this](const std::vector<Real>& v) {
        declib::Form c = C->zeros(), f = F->zeros();
        set_values(c, v);
        fm->mean(c, f);
        return values(f);
    };
    hf = face_mean(h);
    volf = face_mean(volume);

    faxis.assign(nf, -1);
    forient.assign(nf, 0);
    fh.assign(nf, 1);
    std::vector<Real> w(nf, 0);
    std::vector<Real> area(mapped ? nf * nn : 0, 0);
    const auto Fref = mapped ? ctx.reference_manifold().space(F->type()) : F;
    for (int b = 0; b < n; ++b) {
        const auto e = values(Fref->from_function(unit_flux(b), declib::FieldKind::NMinusOneForm));
        for (std::size_t f = 0; f < nf; ++f) {
            if (!mapped) w[f] += std::abs(e[f]) / ctx.spacing(b);
            if (e[f] == 0) continue;
            faxis[f] = b;
            forient[f] = e[f] > 0 ? 1 : -1;
            if (!mapped) fh[f] = ctx.spacing(b);
        }
        if (!mapped) continue;
        const auto p = values(F->from_function(unit_flux(b), declib::FieldKind::NMinusOneForm));
        for (std::size_t f = 0; f < nf; ++f) area[f * nn + static_cast<std::size_t>(b)] = p[f];
    }

    if (mapped) {
        // The vector from the cell behind to the cell ahead along +xi_b: kNormalSign forient [x] (the jump
        // of the centroids). Periodic perturbed-line axes wrap by their length.
        const auto& xc = ctx.cell_centroids();
        const auto to_faces = jump();
        std::vector<std::vector<Real>> dx;
        for (std::size_t k = 0; k < nn; ++k) {
            std::vector<Real> x(static_cast<std::size_t>(cells));
            for (std::size_t c = 0; c < x.size(); ++c) x[c] = xc[c * nn + k];
            declib::Form c = C->zeros();
            set_values(c, x);
            dx.push_back(values((*to_faces)(c)));
        }
        const bool wrap = ctx.geometry().type == MeshGeometry::Type::PerturbedLine;
        const auto inside = values(*mask);
        nrm.assign(nf * nn, 0);
        tc.assign(nf * nn, 0);
        for (std::size_t f = 0; f < nf; ++f) {
            Real a2 = 0, l2 = 0, delta[3] = {0, 0, 0};
            for (std::size_t k = 0; k < nn; ++k) {
                a2 += area[f * nn + k] * area[f * nn + k];
                delta[k] = kNormalSign * forient[f] * dx[k][f];
                if (wrap && ctx.periodic()[k]) delta[k] -= ctx.lengths()[k] * std::round(delta[k] / ctx.lengths()[k]);
                l2 += delta[k] * delta[k];
            }
            const Real A = std::sqrt(a2);
            // On boundary faces the jump is the inside cell alone: no distance, and no flux crosses them.
            const bool two_cells = inside[f] != 0 && l2 > 0;
            const Real ell = two_cells ? std::sqrt(l2) : hf[f];
            fh[f] = ell;
            w[f] = A / ell;
            for (std::size_t k = 0; k < nn; ++k) {
                // The area vector carries the face's own orientation: forient turns it to +xi_b.
                nrm[f * nn + k] = A > 0 ? forient[f] * area[f * nn + k] / A : 0;
                tc[f * nn + k] = two_cells ? delta[k] / ell : nrm[f * nn + k];
            }
        }
    }
    wface = std::make_unique<declib::Form>(F->zeros());
    set_values(*wface, w);
}

FaceStrain::FaceStrain(const FaceGeometry& g, Walls walls)
    : slip_(walls == Walls::Slip), n_(static_cast<std::size_t>(g.n)), C_(g.C), M_(g.M), mean_(g.mean()), mean_t_(declib::transpose(mean_)), jump_(g.jump()),
      d_(g.d)
{
    if (slip_ && g.mapped) throw Error("face strain: slip walls need a rectilinear mesh");
    const std::size_t nn = n_, nf = static_cast<std::size_t>(g.faces);
    const auto inside = values(*g.mask);
    for (std::size_t a = 0; a < nn; ++a) {
        std::vector<Scalar> e(nn, 0);
        e[a] = 1;
        pick_.push_back(declib::fiber_map(M_, C_, e));
        put_.push_back(declib::fiber_map(C_, M_, e));
    }
    if (nn > 1 && !slip_) {
        grad_ = g.grad;
        grad_t_ = declib::transpose(grad_);
        range_ = g.grad->range();
        for (std::size_t i = 0; i < nn * nn; ++i) {
            std::vector<Scalar> e(nn * nn, 0);
            e[i] = 1;
            pick_g_.push_back(declib::fiber_map(range_, C_, e));
            put_g_.push_back(declib::fiber_map(C_, range_, e));
        }
    }

    std::vector<Real> scale(nf);
    std::vector<std::vector<Real>> cd(nn * nn, std::vector<Real>(nf, 0)), cg(nn > 1 ? nn * nn * nn : 0, std::vector<Real>(nf, 0));
    for (std::size_t f = 0; f < nf; ++f) {
        scale[f] = FaceGeometry::kNormalSign * g.forient[f] / g.fh[f];
        Real t[3] = {0, 0, 0}, nv[3] = {0, 0, 0}, tn = 0;
        if (g.mapped) {
            for (std::size_t a = 0; a < nn; ++a) {
                t[a] = g.tc[f * nn + a];
                nv[a] = g.nrm[f * nn + a];
            }
        } else if (g.faxis[f] >= 0) {
            t[g.faxis[f]] = nv[g.faxis[f]] = 1;
        }
        for (std::size_t a = 0; a < nn; ++a) tn += t[a] * nv[a];
        if (slip_ && inside[f] == 0) {
            // The jump on a wall is the value of the cell inside, half a cell away.
            scale[f] *= 2;
            const auto b = static_cast<std::size_t>(g.faxis[f]);
            cd[b * nn + b][f] = 1;
            continue;
        }
        for (std::size_t k = 0; k < nn; ++k)
            for (std::size_t a = 0; a < nn; ++a) {
                cd[k * nn + a][f] = 0.5 * (tn * (a == k ? 1 : 0) + t[k] * nv[a]);
                for (std::size_t j = 0; j < nn && nn > 1; ++j)
                    cg[(k * nn + a) * nn + j][f] = 0.5 * ((a == k ? nv[j] : 0) + (j == k ? nv[a] : 0) -
                                                          (a == k ? tn * t[j] : 0) - t[k] * nv[a] * t[j]);
            }
    }
    const auto constant = [&g](const std::vector<Real>& v, const char* name) {
        declib::Form f = g.F->zeros();
        set_values(f, v);
        PetscReal big = 0;
        check(VecNorm(f.global_vec(), NORM_INFINITY, &big));
        return big == 0 ? declib::Expr{} : declib::Expr::constant(std::move(f), name);
    };
    scale_ = constant(scale, "normal differences");
    for (const auto& c : cd) cd_.push_back(constant(c, "face gradient weights"));
    for (const auto& c : cg) cg_.push_back(constant(c, "face gradient weights"));

    std::vector<Real> volume = g.volf;
    for (std::size_t f = 0; f < nf; ++f)
        if (inside[f] == 0) volume[f] *= slip_ ? 0.5 : 0;
    volumes_ = std::make_unique<declib::Form>(g.F->zeros());
    set_values(*volumes_, volume);
    if (!slip_) return;
    const auto w = values(*g.wface);
    for (std::size_t a = 0; a < nn; ++a)
        for (std::size_t j = 0; j < nn; ++j) {
            std::vector<Real> area(nf, 0);
            for (std::size_t f = 0; f < nf; ++f)
                if (g.faxis[f] == static_cast<int>(j) && (inside[f] != 0 || a != j)) area[f] = g.forient[f] * w[f] * g.fh[f];
            area_.push_back(constant(area, "face areas"));
        }
    std::vector<Real> inverse(g.volume.size());
    for (std::size_t c = 0; c < inverse.size(); ++c) inverse[c] = 1 / g.volume[c];
    declib::Form iv = C_->zeros();
    set_values(iv, inverse);
    inv_volume_ = declib::Expr::constant(std::move(iv), "1/|c|");
}

declib::Expr FaceStrain::slip_gradient(std::size_t a, std::size_t j, const declib::Expr& wa) const
{
    return vw::multiply(inv_volume_, (*d_)(vw::multiply(area_[a * n_ + j], (*mean_)(wa))));
}

declib::Expr FaceStrain::slip_gradient_transpose(std::size_t a, std::size_t j, const declib::Expr& y) const
{
    return (*mean_t_)(vw::multiply(area_[a * n_ + j], (*jump_)(vw::multiply(inv_volume_, y))));
}

declib::Expr FaceStrain::divergence(const declib::Expr& w) const
{
    if (!slip_) throw Error("face strain: divergence() needs slip walls");
    declib::Expr sum;
    for (std::size_t a = 0; a < n_; ++a) add(sum, slip_gradient(a, a, (*pick_[a])(w)));
    return sum;
}

declib::Expr FaceStrain::divergence_transpose(const declib::Expr& p) const
{
    if (!slip_) throw Error("face strain: divergence() needs slip walls");
    declib::Expr sum;
    for (std::size_t a = 0; a < n_; ++a) add(sum, (*put_[a])(slip_gradient_transpose(a, a, p)));
    return sum;
}

std::vector<declib::Expr> FaceStrain::operator()(const declib::Expr& w) const
{
    const std::size_t nn = n_;
    std::vector<declib::Expr> D(nn), Gb(nn * nn), psi(nn);
    for (std::size_t a = 0; a < nn; ++a) D[a] = vw::multiply(scale_, (*jump_)((*pick_[a])(w)));
    const declib::Expr Gw = nn > 1 && !slip_ ? (*grad_)(w) : declib::Expr{};
    for (std::size_t k = 0; k < nn; ++k) {
        for (std::size_t a = 0; a < nn; ++a)
            if (cd_[k * nn + a]) add(psi[k], vw::multiply(cd_[k * nn + a], D[a]));
        for (std::size_t a = 0; a < nn && nn > 1; ++a)
            for (std::size_t j = 0; j < nn; ++j) {
                const declib::Expr& c = cg_[(k * nn + a) * nn + j];
                if (!c) continue;
                if (!Gb[a * nn + j])
                    Gb[a * nn + j] = (*mean_)(slip_ ? slip_gradient(a, j, (*pick_[a])(w)) : (*pick_g_[a * nn + j])(Gw));
                add(psi[k], vw::multiply(c, Gb[a * nn + j]));
            }
    }
    return psi;
}

declib::Expr FaceStrain::transpose(const std::vector<declib::Expr>& y) const
{
    // sum_ka D_a^T (cd_ka y_k) + sum_kaj Gbar_aj^T (cg_kaj y_k)
    const std::size_t nn = n_;
    declib::Expr out, sum;
    for (std::size_t a = 0; a < nn; ++a) {
        declib::Expr fa;
        for (std::size_t k = 0; k < nn; ++k)
            if (cd_[k * nn + a]) add(fa, vw::multiply(cd_[k * nn + a], y.at(k)));
        if (fa) add(out, (*put_[a])((*d_)(vw::multiply(scale_, fa))));
    }
    for (std::size_t a = 0; a < nn && nn > 1; ++a)
        for (std::size_t j = 0; j < nn; ++j) {
            declib::Expr fa;
            for (std::size_t k = 0; k < nn; ++k)
                if (cg_[(k * nn + a) * nn + j]) add(fa, vw::multiply(cg_[(k * nn + a) * nn + j], y.at(k)));
            if (!fa) continue;
            if (slip_) add(out, (*put_[a])(slip_gradient_transpose(a, j, (*mean_t_)(fa))));
            else add(sum, (*put_g_[a * nn + j])((*mean_t_)(fa)));
        }
    if (sum) add(out, (*grad_t_)(sum));
    return out;
}

} // namespace gemina
