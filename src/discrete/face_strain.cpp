#include "gemina/discrete/face_strain.hpp"

#include <utility>

#include "declib/declib.hpp"
#include "boundary_faces.hpp"
#include "entry_formulas.hpp"
#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;
using Values = std::vector<declib::StencilValue>;

/// Adds the term @p t to @p sum (empty: zero).
void add(declib::Expr& sum, const declib::Expr& t) { sum = sum ? sum + t : t; }

declib::Expr constant(declib::Form f, const char* name) { return declib::Expr::constant(std::move(f), name); }

/// Takes the forms of a list one after the other as constants of a graph.
class Constants {
public:
    explicit Constants(std::vector<declib::Form> forms) : forms_(std::move(forms)) {}
    [[nodiscard]] declib::Expr next(const char* name) { return constant(std::move(forms_.at(at_++)), name); }
    /// Empty where the form is zero.
    [[nodiscard]] declib::Expr next_unless_zero(const char* name)
    {
        if (forms_.at(at_).norm2() > 0) return next(name);
        ++at_;
        return {};
    }

private:
    std::vector<declib::Form> forms_;
    std::size_t at_ = 0;
};

/// The entry @p d of the vector between two cells on an axis of period @p L (0: not periodic).
declib::Expr nearest(const declib::Expr& d, Real L)
{
    if (!(L > 0)) return d;
    return detail::formula("nearest periodic image", {d}, d.space(), [L](const Values& v) {
        using declib::stencil_math::select;
        return select(v[0] - 0.5 * L, v[0] - L, select(-0.5 * L - v[0], v[0] + L, v[0]));
    });
}

} // namespace

void FaceGeometry::build(const DecContext& ctx, const declib::SpacePtr& vectors, const declib::SpacePtr& densities)
{
    n = ctx.dim();
    mapped = ctx.mapped();
    C = densities;
    M = vectors;
    if (ctx.geometry().type == MeshGeometry::Type::Sheared)
        throw ConfigError("mesh.geometry", "the viscous fluxes do not take sheared grids");
    if (ctx.cell_volumes().space().local_size() != C->local_size() || ctx.cell_widths().space().local_size() != C->local_size())
        throw Error("face geometry: the cells of the densities are not the primal cells of the mesh");
    ip = declib::InteriorProduct::create(M, C, declib::ExtrusionScheme::centered());
    F = ip->range();
    d = declib::ExteriorDerivative::create(F);
    jump = declib::transpose(d);
    grad = declib::VelocityGradient::create(M, C);
    mean = face_mean_operator(C, F);
    meanT = declib::transpose(mean);

    declib::Form volumes = C->zeros(), widths = C->zeros();
    volumes.axpy(1, ctx.cell_volumes());
    widths.axpy(1, ctx.cell_widths());
    mask = std::make_unique<declib::Form>(vw::constant(F, 1));
    const auto regions = ctx.boundary_regions();
    if (!regions.empty()) declib::boundary_projection(F, regions)->apply(vw::constant(F, 1), *mask);
    open = std::make_unique<declib::Form>(detail::open_faces(ctx, F));

    // The fluxes of e_b on the reference grid are nonzero exactly on the faces normal to xi_b: they give the axis
    // and the orientation of every face.
    std::vector<declib::Form> reference;
    for (const auto& e : detail::unit_fluxes(*ctx.reference_manifold().space(F->type()), n)) {
        reference.push_back(F->zeros());
        VecCopy(e.global_vec(), reference.back().global_vec());
    }
    std::vector<declib::Form> physical = detail::unit_fluxes(*F, n);
    std::vector<const declib::Form*> in{&volumes, &widths, mask.get()};
    for (const std::vector<declib::Form>* list : {&std::as_const(reference), &std::as_const(physical)})
        for (const auto& f : *list) in.push_back(&f);
    for (const auto& f : ctx.cell_centroids()) in.push_back(&f);
    Constants g(detail::evaluated(in, [&](const std::vector<declib::Expr>& x) {
        const declib::Expr &V = x[0], &h = x[1], &interior = x[2];
        const declib::Expr *ref = &x[3], *flux = ref + n, *center = flux + n;
        const declib::Expr hf = (*mean)(h);
        std::vector<declib::Expr> on_axis, nv, tv;
        declib::Expr sum, dist, w;
        for (int b = 0; b < n; ++b) {
            on_axis.push_back(detail::nonzero(ref[b]));
            add(sum, ref[b]);
        }
        const declib::Expr sign = vw::sign(sum);
        if (!mapped) {
            for (int b = 0; b < n; ++b) {
                add(dist, ctx.spacing(b) * on_axis[static_cast<std::size_t>(b)]);
                add(w, 1 / ctx.spacing(b) * vw::abs(ref[b]));
            }
            nv = tv = on_axis;
        } else {
            // The vector from the cell behind to the cell ahead along +xi_b: minus orientation [x] (the jump of the
            // centroids). Periodic axes of a mapped box wrap by their length.
            const bool wrap = ctx.geometry().type != MeshGeometry::Type::Annulus;
            std::vector<declib::Expr> delta;
            declib::Expr a2, l2;
            for (int k = 0; k < n; ++k) {
                const auto to_cells = declib::layout_identity(center[k].space(), C);
                const declib::Expr v = -1.0 * vw::multiply(sign, (*jump)((*to_cells)(center[k])));
                delta.push_back(nearest(v, wrap && ctx.periodic()[k] ? ctx.lengths()[k] : 0));
                add(a2, vw::multiply(flux[k], flux[k]));
                add(l2, vw::multiply(delta.back(), delta.back()));
            }
            // On boundary faces the jump is the inside cell alone: no distance, and no flux crosses them.
            dist = detail::formula("distances of the cell centers", {l2, interior, hf}, F, [](const Values& v) {
                using namespace declib::stencil_math;
                return select(-1.0 * v[0] * abs(v[1]), v[2], sqrt(v[0]));
            });
            w = vw::divide(vw::sqrt(a2), dist);
            for (int k = 0; k < n; ++k)
                nv.push_back(detail::formula("face normals", {sign, flux[k], a2}, F, [](const Values& v) {
                    using namespace declib::stencil_math;
                    return select(-1.0 * v[2], 0.0 * v[1], v[0] * v[1] / sqrt(v[2]));
                }));
            for (int k = 0; k < n; ++k)
                tv.push_back(detail::formula("directions of the cell centers", {delta[static_cast<std::size_t>(k)], dist, l2, interior,
                                                                                nv[static_cast<std::size_t>(k)]},
                                             F, [](const Values& v) {
                                                 using namespace declib::stencil_math;
                                                 return select(-1.0 * v[2] * abs(v[3]), v[4], v[0] / v[1]);
                                             }));
        }
        std::vector<declib::Expr> out{hf, (*mean)(V), dist, vw::multiply(interior, w), sign};
        for (const auto* list : {&on_axis, &nv, &tv}) out.insert(out.end(), list->begin(), list->end());
        return out;
    }));
    volume = constant(std::move(volumes), "cell volumes");
    width = constant(std::move(widths), "cell widths");
    inside = constant(mask->copy(), "interior faces");
    mean_width = g.next("mean cell widths");
    mean_volume = g.next("mean cell volumes");
    distance = g.next("distances of the cell centers");
    weight = g.next("interior face weights");
    orientation = g.next("orientations of the faces");
    axis.clear();
    area.clear();
    normal.clear();
    direction.clear();
    beside.clear();
    for (int b = 0; b < n; ++b) axis.push_back(g.next("faces normal to an axis"));
    for (auto& f : physical) area.push_back(constant(std::move(f), "face areas"));
    for (int b = 0; b < n; ++b) normal.push_back(g.next("face normals"));
    for (int b = 0; b < n; ++b) direction.push_back(g.next("directions of the cell centers"));
    if (!(open->norm2() > 0)) return;
    for (int b = 0; b < n; ++b)
        beside.push_back(constant(detail::evaluated_form({open.get()}, [&](const std::vector<declib::Expr>& x) {
            return detail::nonzero((*meanT)(vw::multiply(axis[static_cast<std::size_t>(b)], x[0])));
        }), "cells beside open sides"));
}

FaceStrain::FaceStrain(const FaceGeometry& g, Walls walls)
    : slip_(walls == Walls::Slip), n_(static_cast<std::size_t>(g.n)), C_(g.C), M_(g.M), mean_(g.mean), mean_t_(g.meanT), jump_(g.jump),
      d_(g.d), axis_(g.axis), beside_(g.beside)
{
    if (slip_ && g.mapped) throw Error("face strain: slip walls need a rectilinear mesh");
    const std::size_t nn = n_;
    const bool opens = slip_ && !beside_.empty();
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

    Constants c(detail::evaluated({g.mask.get(), g.open.get()}, [&](const std::vector<declib::Expr>& x) {
        const declib::Expr &inside = x[0], &open = x[1], outside = vw::plus(-1.0 * (inside + open), 1);
        const auto &nv = g.normal, &tv = g.direction;
        // The derivative along +e_b is minus the jump times the orientation over the distance. The jump on a wall is
        // the value of the cell inside, half a cell away.
        const declib::Expr scale = -1.0 * vw::divide(g.orientation, g.distance);
        const declib::Expr volumes = vw::multiply(inside, g.mean_volume);
        std::vector<declib::Expr> out;
        if (slip_) out = {scale + vw::multiply(outside, scale), volumes + 0.5 * vw::multiply(outside, g.mean_volume)};
        else out = {scale, volumes};
        declib::Expr tn;
        for (std::size_t a = 0; a < nn; ++a) add(tn, vw::multiply(tv[a], nv[a]));
        for (std::size_t k = 0; k < nn; ++k)
            for (std::size_t a = 0; a < nn; ++a) {
                declib::Expr w = vw::multiply(tv[k], nv[a]);
                if (a == k) add(w, tn);
                w = 0.5 * w;
                if (slip_) w = vw::multiply(inside, w);
                if (slip_ && a == k) add(w, vw::multiply(outside, g.axis[k]));
                out.push_back(w);
            }
        for (std::size_t k = 0; k < nn && nn > 1; ++k)
            for (std::size_t a = 0; a < nn; ++a)
                for (std::size_t j = 0; j < nn; ++j) {
                    declib::Expr w = -1.0 * vw::multiply(vw::multiply(tv[k], nv[a]), tv[j]);
                    if (a == k) w = w + nv[j] - vw::multiply(tn, tv[j]);
                    if (j == k) w = w + nv[a];
                    w = 0.5 * w;
                    out.push_back(slip_ ? vw::multiply(inside, w) : w);
                }
        if (!slip_) return out;
        for (std::size_t a = 0; a < nn; ++a)
            for (std::size_t j = 0; j < nn; ++j) out.push_back(a == j ? vw::multiply(inside + open, g.area[j]) : 1.0 * g.area[j]);
        // The mean on an open face is the value of its cell, half a cell away: the gradient over the other half counts twice.
        std::vector<declib::Expr> twice;
        for (std::size_t j = 0; j < nn; ++j) {
            twice.push_back(vw::plus((*mean_t_)(vw::multiply(g.axis[j], open)), 1));
            out.push_back(vw::divide(twice[j], g.volume));
        }
        if (!opens) return out;
        declib::Expr all;
        for (std::size_t k = 0; k < nn; ++k) {
            const declib::Expr part = vw::pow(twice[k], -1);
            all = all ? vw::multiply(all, part) : part;
            out.push_back(vw::multiply(out[1], g.axis[k] + vw::multiply(vw::plus(-1.0 * g.axis[k], 1), (*mean_)(part))));
        }
        out.push_back(all);
        return out;
    }));
    scale_ = c.next("normal differences");
    volumes_.assign(nn, c.next("face volumes"));
    for (std::size_t i = 0; i < nn * nn; ++i) cd_.push_back(c.next_unless_zero("face gradient weights"));
    for (std::size_t i = 0; i < nn * nn * nn && nn > 1; ++i) cg_.push_back(c.next_unless_zero("face gradient weights"));
    if (!slip_) return;
    for (std::size_t i = 0; i < nn * nn; ++i) area_.push_back(c.next("face areas"));
    for (std::size_t j = 0; j < nn; ++j) inv_volume_.push_back(c.next("1/|c|"));
    if (!opens) return;
    for (auto& v : volumes_) v = c.next("face volumes");
    divergence_weight_ = c.next("parts of the cells");
}

declib::Expr FaceStrain::slip_gradient(std::size_t a, std::size_t j, const declib::Expr& wa) const
{
    return vw::multiply(inv_volume_[j], (*d_)(vw::multiply(area_[a * n_ + j], (*mean_)(wa))));
}

declib::Expr FaceStrain::slip_gradient_transpose(std::size_t a, std::size_t j, const declib::Expr& y) const
{
    return (*mean_t_)(vw::multiply(area_[a * n_ + j], (*jump_)(vw::multiply(inv_volume_[j], y))));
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

declib::Expr FaceStrain::divergence_transpose_at_sides(const declib::Expr& p) const
{
    if (!slip_) throw Error("face strain: divergence() needs slip walls");
    declib::Expr sum;
    for (std::size_t a = 0; a < n_ && !beside_.empty(); ++a) add(sum, (*put_[a])(vw::multiply(beside_[a], slip_gradient_transpose(a, a, p))));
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

declib::Expr FaceStrain::transposed(const std::vector<declib::Expr>& y, bool at_sides) const
{
    if (at_sides && (!slip_ || beside_.empty())) return {};
    // sum_ka D_a^T (cd_ka y_k) + sum_kaj Gbar_aj^T (cg_kaj y_k)
    const std::size_t nn = n_;
    declib::Expr out, sum;
    for (std::size_t a = 0; a < nn; ++a) {
        declib::Expr fa;
        for (std::size_t k = 0; k < nn; ++k)
            if (cd_[k * nn + a]) add(fa, vw::multiply(cd_[k * nn + a], y.at(k)));
        if (!fa) continue;
        fa = vw::multiply(scale_, fa);
        if (!at_sides) add(out, (*put_[a])((*d_)(fa)));
        for (std::size_t b = 0; b < nn && at_sides; ++b) add(out, (*put_[a])(vw::multiply(beside_[b], (*d_)(vw::multiply(axis_[b], fa)))));
    }
    for (std::size_t a = 0; a < nn && nn > 1; ++a)
        for (std::size_t j = 0; j < nn; ++j) {
            declib::Expr fa;
            for (std::size_t k = 0; k < nn; ++k)
                if (cg_[(k * nn + a) * nn + j]) add(fa, vw::multiply(cg_[(k * nn + a) * nn + j], y.at(k)));
            if (!fa) continue;
            if (slip_) {
                const declib::Expr f = slip_gradient_transpose(a, j, (*mean_t_)(fa));
                add(out, (*put_[a])(at_sides ? vw::multiply(beside_[j], f) : f));
            }
            else add(sum, (*put_g_[a * nn + j])((*mean_t_)(fa)));
        }
    if (sum) add(out, (*grad_t_)(sum));
    return out;
}

} // namespace gemina
