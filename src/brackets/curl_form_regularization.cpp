#include "gemina/brackets/curl_form_regularization.hpp"

#include <algorithm>
#include <cmath>

#include <petscvec.h>

#include "declib/declib.hpp"
#include "declib/operators/flux_limiter.hpp"
#include "../discrete/entry_formulas.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/compressible_euler.hpp"
#include "shallow_water_metric.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

declib::Expr in_space(const declib::Expr& e, const declib::SpacePtr& V)
{
    return e.space() == V ? e : (*declib::layout_identity(e.space(), V))(e);
}

/// sum_i a_i b_i per entry.
declib::Expr dot(const std::vector<declib::Expr>& a, const std::vector<declib::Expr>& b)
{
    declib::Expr sum = vw::multiply(a.at(0), b.at(0));
    for (std::size_t i = 1; i < a.size(); ++i) sum = sum + vw::multiply(a[i], b[i]);
    return sum;
}

declib::Expr square(const declib::Expr& e) { return vw::multiply(e, e); }

/// Sets every entry of @p f to 1 where it is at most @p small, else to 0.
void mark_zeros(declib::Form& f, Real small)
{
    PetscInt n = 0;
    PetscScalar* v = nullptr;
    VecGetLocalSize(f.global_vec(), &n);
    VecGetArray(f.global_vec(), &v);
    for (PetscInt i = 0; i < n; ++i) v[i] = PetscAbsScalar(v[i]) <= small ? 1 : 0;
    VecRestoreArray(f.global_vec(), &v);
}

} // namespace

struct CurlFormRegularization::Ops {
    declib::SpacePtr C, E;                          // the cells of h; the edges
    declib::OpPtr star, dv, R;                      // *U = u as a circulation, its vorticity, and cells -> vorticity points
    declib::Expr inverse_volume, volume, width;     // of the cells
    declib::Expr inverse_vertex_volume;             // 1 / R|c|, 0 on walls
    declib::Expr edge_width, edge_weight;           // w on the edges; |f| / l
    declib::Expr edge_inside;                       // order 4: 1 where the Laplacian of the velocity at an edge has all its points
    /// Order 4, the second difference along an axis.
    struct Axis {
        declib::Expr weight;                            // |f| / l of the edges across the axis, 0 on the others
        declib::Expr inside;                            // 1 in the cells with two neighbours
        declib::Expr sent_to_itself, sent_to_neighbour; // what -L^T takes of the value of a cell, at most
        std::shared_ptr<const declib::StencilOperator> least; // the smaller value of the two neighbours
    };
    std::array<Axis, 2> axes;
    std::shared_ptr<const declib::StencilOperator> least, most;
};

/// Point values in the cells at a state.
struct CurlFormRegularization::Fields {
    declib::Expr h, s, sigma, slope; // slope = d sigma / d s
    std::vector<declib::Expr> ratios, entropy; // entropy: the gradient (by h, S, Q) of the model's entropy
    declib::Expr size;                         // of h sigma, for the round-off
    declib::Expr pi, eta_S, speed;
};

CurlFormRegularization::CurlFormRegularization(std::shared_ptr<const DecContext> ctx, const Config& block, int order)
    : ctx_(std::move(ctx)), path_(block.path()), order_(order)
{
    block.expect_keys({"type", "strength", "velocity_strength", "limiter", "variable", "point_jacobians"});
    strength_ = block.get<Real>("strength", order_ == 2 ? 1.0 / 4 : 1.0 / 16);
    velocity_strength_ = block.get<Real>("velocity_strength", strength_);
    if (!(strength_ >= 0)) throw ConfigError(path_ + ".strength", "must be nonnegative");
    if (!(velocity_strength_ >= 0)) throw ConfigError(path_ + ".velocity_strength", "must be nonnegative");
    const auto limiter = block.get<std::string>("limiter", "relaxed");
    limited_ = order_ == 4 && limiter != "none";
    relaxed_ = limiter == "relaxed";
    variable_ = block.get<std::string>("variable", "entropy");
    ctx_->check_boundary_types({BoundaryType::SlipWall}, name() + " with curl-form");
    if (order_ == 4 && ctx_->mapped() && ctx_->geometry().type != MeshGeometry::Type::Stretched)
        throw ConfigError(path_, "fourth-order-regularization needs a rectilinear or a stretched mesh");
    if (order_ == 2 && ctx_->mapped())
        throw ConfigError(path_, "second-order-regularization with curl-form needs a rectilinear mesh (mesh.geometry: rectilinear)");
}

CurlFormRegularization::~CurlFormRegularization() = default;

void CurlFormRegularization::bind(const VariableSet& vars, const Hamiltonian& H)
{
    cells_ = std::make_unique<ShallowWaterCells>();
    cells_->bind(vars, H, path_, name());
    densities_ = {cells_->S};
    if (cells_->H->moist())
        for (const char* q : {"Qv", "Qc", "Qr"}) densities_.push_back(vars.index(q));
    ops_ = std::make_unique<Ops>();
    auto& o = *ops_;
    try {
        edges_ = std::make_unique<CellPairs>(*ctx_, vars.space("h"));
        force_ = std::make_unique<CurlFormForce>(*ctx_, vars);
        if (order_ == 2) stress_ = std::make_unique<CurlFormStress>(*ctx_, vars, 1.0, 0.0);
        o.C = vars.space("h");
        o.E = edges_->edges();
        o.star = declib::HodgeStar::create(vars.dual_space("v"));
        o.dv = force_->dv;
        o.R = declib::TriskR::create(o.C);
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
    const declib::Form one = ones(o.C), edge_one = ones(o.E);
    const auto evaluate = [](const declib::Form& x, const std::function<declib::Expr(const declib::Expr&)>& f) {
        return detail::evaluated_form({&x}, [&f](const std::vector<declib::Expr>& v) { return f(v.front()); });
    };
    const declib::Form volume = declib::trisk_cell_measures(o.C);
    o.volume = constant(volume, "|c|");
    o.inverse_volume = cells_->inverse_volumes();
    declib::Form width = o.C->zeros();
    VecCopy(ctx_->cell_widths().global_vec(), width.global_vec());
    o.width = constant(width, "smallest cell widths");
    o.edge_width = declib::Expr::constant(evaluate(width, [&](const declib::Expr& e) { return in_space(edges_->mean(e), o.E); }), "widths at the edges");
    o.edge_weight = in_space(edges_->weight, o.E);
    declib::Form inverse = o.dv->range()->zeros();
    o.R->apply(volume, inverse);
    VecReciprocal(inverse.global_vec());
    VecPointwiseMult(inverse.global_vec(), inverse.global_vec(), force_->vertex_weight->global_vec());
    o.inverse_vertex_volume = declib::Expr::constant(std::move(inverse), "1/R|c|, 0 on walls");
    if (order_ == 2) return;

    o.least = declib::NeighbourExtremum::create(o.C, declib::Extremum::Minimum);
    o.most = declib::NeighbourExtremum::create(o.C, declib::Extremum::Maximum);

    const auto w2 = [&](const declib::Expr& e) { return vw::multiply(square(o.width), e); };
    constexpr Real small = 1e-9;
    declib::Form open = evaluate(one, [&](const declib::Expr& e) { return in_space((*edges_->jump)(e), o.E); });
    mark_zeros(open, small); // 1 on the edges between two cells
    for (const int a : {0, 1}) {
        auto& axis = o.axes[static_cast<std::size_t>(a)];
        declib::Form across = axis_orientation(vars.dual_space("v"), a);
        VecAbs(across.global_vec());
        VecPointwiseMult(across.global_vec(), across.global_vec(), open.global_vec());
        const declib::Form mine = evaluate(across, [&](const declib::Expr& e) { return in_space(e, o.E); });
        const auto edges = [&](const std::function<declib::Expr(const declib::Expr&)>& f) { // the sum over those of a cell
            return evaluate(mine, [&](const declib::Expr& e) { return in_space(2 * edges_->mean_transpose(f(e)), o.C); });
        };
        declib::Form missing = edges([](const declib::Expr& e) { return e; });
        VecShift(missing.global_vec(), -2);
        mark_zeros(missing, small);
        axis.inside = declib::Expr::constant(std::move(missing), "1 in the cells with two neighbours");
        axis.weight = declib::Expr::constant(evaluate(mine, [&](const declib::Expr& e) { return vw::multiply(o.edge_weight, e); }), "edge weights of an axis");
        const auto weighted = [&](Real power) {
            return evaluate(edges([&](const declib::Expr& e) { return vw::multiply(vw::pow(o.edge_weight, power), e); }),
                            [&](const declib::Expr& e) { return w2(power == 1 ? e : vw::pow(e, 1 / power)); });
        };
        axis.sent_to_itself = declib::Expr::constant(weighted(1), "own weight");
        axis.sent_to_neighbour = declib::Expr::constant(weighted(8), "largest weight of a neighbour"); // (up to 2^(1/8))
    }

    for (const int a : {0, 1}) {
        std::array<int, 3> up{0, 0, 0}, down{0, 0, 0};
        up[static_cast<std::size_t>(a)] = 1;
        down[static_cast<std::size_t>(a)] = -1;
        o.axes[static_cast<std::size_t>(a)].least = declib::StencilOperator::create({o.C}, o.C, [up, down](declib::Stencil& t) {
            for (const unsigned cell : t.range_strata()) t.assign(cell, declib::stencil_math::min(t.read(0, cell, up), t.read(0, cell, down)));
        }, "smaller of two neighbours");
    }

    // Edges with a cell or a vorticity point on one side only, or with one on a wall, do not have a whole Laplacian.
    const auto curl = [&](const declib::Form& vertices) {
        return evaluate(vertices, [&](const declib::Expr& e) { return in_space((*declib::transpose(o.star))((*declib::transpose(o.dv))(e)), o.E); });
    };
    const declib::Form vertex_one = ones(o.dv->range());
    declib::Form on_wall = vertex_one.copy();
    on_wall.axpy(-1, *force_->vertex_weight);
    PetscInt first = 0, n = 0;
    PetscScalar* v = nullptr;
    VecGetOwnershipRange(on_wall.global_vec(), &first, nullptr);
    VecGetLocalSize(on_wall.global_vec(), &n);
    VecGetArray(on_wall.global_vec(), &v);
    for (PetscInt i = 0; i < n; ++i) { // (different numbers, so that no two of an edge cancel)
        const Real r = 0.6180339887498949 * static_cast<Real>(first + i + 1);
        v[i] *= 1 + r - std::floor(r);
    }
    VecRestoreArray(on_wall.global_vec(), &v);
    declib::Form single = curl(vertex_one), touching = curl(on_wall);
    for (declib::Form* f : {&single, &touching}) mark_zeros(*f, small); // 1: whole
    declib::Form inside = open.copy();
    VecPointwiseMult(inside.global_vec(), inside.global_vec(), single.global_vec());
    VecPointwiseMult(inside.global_vec(), inside.global_vec(), touching.global_vec());
    o.edge_inside = declib::Expr::constant(std::move(inside), "1 away from walls");
}

void CurlFormRegularization::bind_entropy(const Entropy& S)
{
    S_ = &S;
    const auto v = S.required_variables();
    if (std::find(v.begin(), v.end(), "S") == v.end())
        throw ConfigError(path_, name() + " needs an entropy that depends on S: shallow-water, moist-shallow-water, or "
                                          "total-entropy with variable: S");
    nonlinear_ = dynamic_cast<const TotalEntropy*>(&S) == nullptr;
}

void CurlFormRegularization::adjust_initial_state(State& x) const
{
    cells_->check_temperature(*ctx_, x, path_, name());
    cells_->check_buoyancy(*ctx_, x, path_, name());
}

CurlFormRegularization::Fields CurlFormRegularization::fields(const StateExprs& x, const GradientExprs& dH) const
{
    const auto& o = *ops_;
    Fields f;
    const auto density = [&](std::size_t i) { return vw::multiply(in_space(x.at(i), o.C), o.inverse_volume); };
    f.h = density(cells_->h);
    const declib::Expr S = density(cells_->S);
    f.s = f.sigma = vw::divide(S, f.h);
    f.size = S;
    for (std::size_t i = 1; i < densities_.size(); ++i) f.ratios.push_back(vw::divide(density(densities_[i]), f.h));
    const GradientExprs e = cells_->entropy_gradient(*S_, x);
    f.eta_S = cells_->point_values(e.at(cells_->S));
    f.pi = cells_->point_values(dH.at(cells_->S));
    if (nonlinear_) {
        const auto entry = [&](std::size_t i) { return e.at(i) ? cells_->point_values(e.at(i)) : vw::multiply(f.h, constant(o.C->zeros(), "0")); };
        f.entropy.push_back(entry(cells_->h));
        for (const std::size_t i : densities_) f.entropy.push_back(entry(i));
        if (variable_ == "entropy") {
            // (The density of the entropy is homogeneous of degree 1 in (h, S, Q).)
            f.slope = f.eta_S;
            f.sigma = f.entropy[0] + vw::multiply(f.s, f.eta_S);
            for (std::size_t i = 0; i < f.ratios.size(); ++i) f.sigma = f.sigma + vw::multiply(f.ratios[i], f.entropy[2 + i]);
            f.size = vw::multiply(S, f.slope);
        }
    }
    const declib::Expr U = vw::divide(dH.at(force_->v), edges_->mean(f.h));
    const declib::Expr div = vw::multiply(o.inverse_volume, in_space((*edges_->divergence)(U), o.C));
    const declib::Expr curl = vw::multiply(o.inverse_vertex_volume, (*o.dv)((*o.star)(U)));
    const declib::Expr jumps = square(div) + in_space((*declib::transpose(o.R))(square(curl)), o.C);
    f.speed = vw::sqrt(cells_->H->potential_factor() * S + vw::multiply(square(o.width), jumps));
    return f;
}

void CurlFormRegularization::velocity_part(const StateExprs& x, const Fields& f, const GradientExprs& dH, const GradientExprs& dS,
                                           std::vector<declib::Expr>& out) const
{
    const auto& o = *ops_;
    declib::Expr beta;
    if (dS.at(cells_->S)) beta = vw::divide(cells_->point_values(dS.at(cells_->S)), f.pi);
    if (order_ == 2) {
        stress_->tendency(*cells_, x, dH, dS, vw::divide(f.pi, f.eta_S), f.pi, beta, out, velocity_strength_ * vw::multiply(f.speed, o.width));
        return;
    }
    const declib::Expr depth = edges_->mean(f.h);
    // The Laplacian of the velocity of a volume flux, times -l: a symmetric matrix for the entries.
    const auto laplacian = [&](const declib::Expr& U) {
        return (*declib::transpose(edges_->divergence))(vw::multiply(o.inverse_volume, (*edges_->divergence)(U))) +
               (*declib::transpose(o.star))((*declib::transpose(o.dv))(vw::multiply(o.inverse_vertex_volume, (*o.dv)((*o.star)(U)))));
    };
    const declib::Expr Du = in_space(laplacian(vw::divide(dH.at(force_->v), depth)), o.E);
    // 1 / T at an edge is the mean of that of its cells, so the viscosity is nu for the total entropy.
    const declib::Expr weight = vw::divide(
        vw::multiply(vw::multiply(vw::multiply(velocity_strength_ * vw::multiply(o.edge_inside, o.edge_weight), in_space(depth, o.E)),
                                  in_space(edges_->mean(f.speed), o.E)), vw::multiply(o.edge_width, square(o.edge_width))),
        in_space(edges_->mean(vw::divide(f.eta_S, f.pi)), o.E));
    declib::Expr force;
    if (beta) force = -vw::multiply(in_space(edges_->mean(beta), o.E), Du);
    if (dS.at(force_->v)) {
        const declib::Expr G = in_space(laplacian(vw::divide(dS.at(force_->v), depth)), o.E);
        force = force ? force + G : G;
    }
    const declib::Expr stress = vw::multiply(weight, force);
    force_->apply(vw::divide(laplacian(stress), depth), out);
    out[cells_->S] = -vw::divide(in_space(edges_->mean_transpose(vw::multiply(stress, Du)), o.C), f.pi);
}

void CurlFormRegularization::density_part(const StateExprs& x, const Fields& f, const GradientExprs& dH, const GradientExprs& dS,
                                          std::vector<declib::Expr>& out, std::vector<declib::Expr>* factors) const
{
    (void)x;
    const auto& o = *ops_;
    const std::size_t k = densities_.size();
    const bool faces = order_ == 2;
    const auto values = [&](const GradientExprs& a) {
        std::vector<declib::Expr> v;
        for (const std::size_t i : densities_) v.push_back(a.at(i) ? cells_->point_values(a.at(i)) : vw::multiply(f.h, constant(o.C->zeros(), "0")));
        return v;
    };
    auto g = values(dH), a = values(dS);
    if (f.slope) { // by the chain rule: the density of the entropy takes the place of S
        for (auto* v : {&g, &a}) {
            (*v)[0] = vw::divide((*v)[0], f.slope);
            for (std::size_t i = 1; i < k; ++i) (*v)[i] = (*v)[i] - vw::multiply((*v)[0], f.entropy[1 + i]);
        }
    }
    const auto at = [&](const declib::Expr& e) { return faces ? in_space(edges_->mean(e), o.E) : e; };
    const auto jump = [&](const declib::Expr& e) { return in_space((*edges_->jump)(e), o.E); };
    const declib::Expr w2 = square(o.width);
    const declib::Expr h = at(f.h), T = at(g[0]), as = at(a[0]);
    std::vector<declib::Expr> ratios{f.sigma};
    ratios.insert(ratios.end(), f.ratios.begin(), f.ratios.end());
    // The size of the force: P h^2 ds^2 / (2 s), and the round-off of it.
    const Real P = cells_->H->potential_factor();
    std::vector<declib::Expr> rate(k); // as integrals over the cells
    const auto add = [](declib::Expr& sum, const declib::Expr& e) { sum = sum ? sum + e : e; };
    for (std::size_t axis = 0; axis < (faces ? 1U : 2U); ++axis) { // (order 2: all the edges at once)
        const declib::Expr& edge_weight = faces ? o.edge_weight : o.axes[axis].weight;
        const auto outflow = [&](const declib::Expr& F) { return in_space((*edges_->divergence)(vw::multiply(edge_weight, F)), o.C); };
        const auto difference = [&](const std::vector<declib::Expr>& v) {
            std::vector<declib::Expr> L;
            for (const auto& e : v)
                L.push_back(faces ? jump(e) : -vw::multiply(vw::multiply(vw::multiply(o.axes[axis].inside, o.inverse_volume), w2), outflow(jump(e))));
            return L;
        };
        std::vector<declib::Expr> d = difference(ratios);
        const declib::Expr ds = f.slope ? vw::divide(d[0], at(f.slope)) : d[0];
        const declib::Expr scale = 0.5 * P * vw::divide(square(h), at(f.s));
        declib::Expr floor = 2e-24 * vw::multiply(scale, square(at(f.s)));
        declib::Expr b = vw::multiply(scale, square(ds)) + floor;
        for (auto& e : d) e = vw::multiply(h, e);
        const declib::Expr heat = dot(d, difference(g));
        declib::Expr work = heat;
        if (nonlinear_ && !f.slope) {
            // The bracket acts on S, but S is not the entropy.
            const declib::Expr eta_S = at(f.eta_S);
            const std::vector<declib::Expr> e(f.entropy.begin() + 1, f.entropy.end());
            work = vw::multiply(eta_S, heat) - vw::multiply(T, dot(d, difference(e)));
            b = vw::multiply(eta_S, b);
            floor = vw::multiply(eta_S, floor);
        }
        // psi(z) = 1 / z above 1/10, and below it the cubic that reaches 0 at z = 0.
        const declib::Expr z = vw::divide(work + floor, b), t = vw::min(vw::max(10 * z, 0.0), 1.0);
        const declib::Expr psi = vw::divide(vw::multiply(t, vw::plus(-2 * t, 3.0)), vw::max(z, 0.1));
        const declib::Expr width = faces ? o.edge_width : o.width;
        // nu psi / (T b), per volume (order 4) or per |f| l (order 2, where the differences are not divided by l).
        declib::Expr weight = strength_ * vw::divide(vw::multiply(at(f.speed), psi), vw::multiply(T, b));
        weight = faces ? vw::multiply(weight, width) : vw::divide(weight, width);
        if (limited_) {
            // (Of the total entropy, so that the factor belongs to the state and the bracket stays linear in dS.)
            const declib::Expr flux = vw::multiply(vw::multiply(weight, T), work);
            std::vector<declib::Expr> parts;
            for (const auto& e : d) parts.push_back(vw::multiply(flux, e));
            const declib::Expr theta = limit(f, axis, parts);
            if (factors) factors->push_back(theta);
            weight = vw::multiply(weight, theta);
        }
        const declib::Expr p = vw::multiply(weight, vw::multiply(as, heat) - vw::multiply(T, dot(d, difference(a))));
        const declib::Expr Tp = vw::multiply(T, p), heating = vw::multiply(p, heat);
        for (std::size_t i = 0; i < k; ++i) {
            const declib::Expr F = vw::multiply(Tp, d[i]); // (0 where the difference is)
            add(rate[i], faces ? -outflow(F) : outflow(jump(vw::multiply(w2, F))));
        }
        add(rate[0], faces ? in_space(edges_->mean_transpose(vw::multiply(edge_weight, heating)), o.C) : vw::multiply(o.volume, heating));
        }
    if (f.slope) { // e_S S_t = e_t - e_Q Q_t
        for (std::size_t i = 1; i < k; ++i) rate[0] = rate[0] - vw::multiply(f.entropy[1 + i], rate[i]);
        rate[0] = vw::divide(rate[0], f.slope);
    }
    for (std::size_t i = 0; i < k; ++i) {
        auto& y = out[densities_[i]];
        y = y ? y + rate[i] : rate[i];
    }
}

declib::Expr CurlFormRegularization::limit(const Fields& f, std::size_t axis, const std::vector<declib::Expr>& parts) const
{
    const auto& o = *ops_;
    constexpr Real tolerance = 1e-10, share = 0.02;
    const auto lowest = [&](const declib::Expr& e) { return (*o.least)(std::vector<declib::Expr>{e}); };
    const auto highest = [&](const declib::Expr& e) { return (*o.most)(std::vector<declib::Expr>{e}); };
    // A cell receives a part from itself and from two neighbours per axis, and gives each the same share of its room over the step w / speed.
    const declib::Expr capacity = (1.0 / 6) * vw::divide(vw::multiply(o.volume, f.speed), o.width);
    const auto& sent = o.axes.at(axis);
    const auto beside = [&](const declib::Expr& e) { return (*sent.least)(std::vector<declib::Expr>{e}); };
    declib::Expr theta;
    for (std::size_t i = 0; i < parts.size(); ++i) {
        const declib::Expr& v = i == 0 ? f.sigma : f.ratios[i - 1];
        const declib::Expr low = lowest(v), high = highest(v);
        const declib::Expr round = tolerance * (i == 0 ? f.size : vw::multiply(f.h, vw::plus(highest(vw::abs(v)), 1e-12)));
        declib::Expr more_up = round, more_down = round;
        if (relaxed_) {
            // The curvature that all the cells around share, and a small part of their range.
            declib::Expr common;
            for (const auto& x : o.axes) {
                const declib::Expr F = vw::multiply(x.weight, in_space((*edges_->jump)(v), o.E));
                const declib::Expr L = -vw::multiply(vw::multiply(vw::multiply(x.inside, o.inverse_volume), square(o.width)), in_space((*edges_->divergence)(F), o.C));
                const declib::Expr c = vw::max(lowest(L), 0.0) + vw::max(-highest(L), 0.0);
                common = common ? common + c : c;
            }
            const declib::Expr extra = vw::multiply(f.h, 32 * strength_ * common + share * (high - low));
            more_up = more_up + extra;
            // (Water stays nonnegative: its ratio gets half of its lowest value at most.)
            more_down = more_down + (i == 0 ? extra : vw::min(extra, 0.5 * vw::multiply(f.h, low)));
        }
        const declib::Expr up = vw::multiply(capacity, vw::multiply(f.h, high - v) + more_up);
        const declib::Expr down = vw::multiply(capacity, vw::multiply(f.h, v - low) + more_down);
        // A positive part raises the cell itself and lowers its neighbours.
        theta = detail::formula("limiter", theta ? std::vector<declib::Expr>{parts[i], up, down, beside(up), beside(down), sent.sent_to_itself, sent.sent_to_neighbour, sent.inside, theta}
                                                 : std::vector<declib::Expr>{parts[i], up, down, beside(up), beside(down), sent.sent_to_itself, sent.sent_to_neighbour, sent.inside},
                                o.C, [](const std::vector<declib::StencilValue>& x) {
            namespace sm = declib::stencil_math;
            const auto zero = x[0].stencil()->constant(0), one = x[0].stencil()->constant(1);
            const auto fits = [&](const declib::StencilValue& room, const declib::StencilValue& need) {
                return sm::select(need - room, sm::max(room, zero) / sm::max(need, 1e-300 * one), one);
            };
            auto least = x.size() > 8 ? x[8] : one;
            least = sm::min(least, sm::min(fits(x[1], x[5] * x[0]), fits(x[2], -x[5] * x[0])));
            least = sm::min(least, sm::min(fits(x[4], x[6] * x[0]), fits(x[3], -x[6] * x[0])));
            return sm::select(x[7] - 0.5, least, one); // (a cell without two neighbours sends nothing)
        });
    }
    return theta;
}

std::vector<declib::Expr> CurlFormRegularization::expression(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                                                             const StateExprs&) const
{
    std::vector<declib::Expr> out(x.size());
    if (std::none_of(dS.begin(), dS.end(), [](const declib::Expr& e) { return static_cast<bool>(e); })) return out;
    const Fields f = fields(x, dH);
    velocity_part(x, f, dH, dS, out);
    density_part(x, f, dH, dS, out, nullptr);
    return out;
}

void CurlFormRegularization::statistics(const State& x, StatsRow& row) const
{
    const std::string label = order_ == 2 ? "second_order" : "fourth_order";
    if (S_) row.add("entropy_production_" + name(), cells_->entropy_production(*this, *S_, x), S_->unit() / Unit::time());
    const Real rate = stats_(x, "rate", [this](const StateExprs& v) {
        return declib::max_of(vw::divide(fields(v, cells_->energy_gradient(v)).speed, ops_->width));
    });
    row.add("max_" + label + "_rate", std::max(strength_, velocity_strength_) * rate, Unit::one() / Unit::time());
    if (!limited_) return;
    const auto factor = [&](const StateExprs& v) {
        const GradientExprs dH = cells_->energy_gradient(v);
        std::vector<declib::Expr> out(v.size());
        std::vector<declib::Expr> theta;
        density_part(v, fields(v, dH), dH, GradientExprs(v.size()), out, &theta);
        return theta;
    };
    PetscInt cells = 0;
    VecGetSize(ctx_->cell_volumes().global_vec(), &cells);
    row.add("min_fourth_order_factor", stats_(x, "least factor", [&](const StateExprs& v) { const auto t = factor(v);
        return declib::min_of(vw::min(t[0], t[1])); }), Unit::one());
    row.add("mean_fourth_order_factor", stats_(x, "sum of factors", [&](const StateExprs& v) { const auto t = factor(v);
        return declib::sum_of(t[0]) + declib::sum_of(t[1]); }) / static_cast<Real>(2 * cells), Unit::one());
}

} // namespace gemina
