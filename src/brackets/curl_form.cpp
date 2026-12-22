#include "gemina/brackets/curl_form.hpp"

#include <algorithm>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("curl-form: PETSc error");
}

std::unique_ptr<declib::Form> ones(const declib::SpacePtr& space)
{
    auto f = std::make_unique<declib::Form>(space->zeros());
    f->fill(1);
    return f;
}

bool is_density(const StateVariable& v)
{
    return v.type == declib::FormType{2, declib::Orientation::Twisted, declib::Bundle::scalar()};
}

} // namespace

CurlFormBracket::CurlFormBracket(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "coriolis", "vorticity", "transport"});
    if (ctx_->dim() != 2)
        throw ConfigError(path_, "curl-form needs mesh.dim 2, the mesh has dim " + std::to_string(ctx_->dim()));
    if (ctx_->mapped()) throw ConfigError(path_, "curl-form needs a rectilinear mesh (mesh.geometry: rectilinear)");
    ctx_->check_boundary_types({BoundaryType::SlipWall}, "curl-form");
    if (block.has("coriolis") && !block.child("coriolis").is_null()) {
        const Config c = block.child("coriolis");
        if (c.is_map()) f_profile_ = make_scalar_field(c, *ctx_);
        else f_value_ = c.as<Real>();
    }
    const Config z = block.child_or_empty("vorticity");
    if (!z.is_null()) {
        z.expect_keys({"wall_rule", "wall_circulation"});
        const auto w = z.get<std::string>("wall_circulation", "advance");
        if (w == "hold") hold_wall_velocity_ = true;
        else if (w != "advance") throw ConfigError(z.child("wall_circulation").path(), "must be advance or hold");
        const auto r = z.get<std::string>("wall_rule", "boundary-data");
        if (r == "loop-mean") wall_rule_ = declib::QWallRule::LoopMean;
        else if (r == "plain") wall_rule_ = declib::QWallRule::Plain;
        else if (r != "boundary-data")
            throw ConfigError(z.child("wall_rule").path(), "must be boundary-data, loop-mean or plain");
    }
    const Config t = block.child_or_empty("transport");
    if (!t.is_null()) {
        t.expect_keys({"buoyancy"});
        const auto b = t.get<std::string>("buoyancy", "ratio-of-means");
        if (b == "mean-of-ratios") edge_values_ = EdgeValues::MeanOfRatios;
        else if (b == "entropy-conserving") edge_values_ = EdgeValues::EntropyConserving;
        else if (b != "ratio-of-means")
            throw ConfigError(t.child("buoyancy").path(), "must be ratio-of-means, mean-of-ratios or entropy-conserving");
    }
}

std::vector<StateVariable> CurlFormBracket::variables() const
{
    StateVariable v;
    v.name = "v";
    v.type = declib::FormType{1, declib::Orientation::Straight, declib::Bundle::scalar()};
    v.role = Role::Momentum;
    v.dH_name = "F";
    const auto periodic = ctx_->periodic();
    if ((periodic[0] && periodic[1]) || hold_wall_velocity_ ||
        ctx_->space(v.type)->cells().complex == declib::Complex::Primal)
        return {v};
    StateVariable w = v;
    w.name = "v_wall";
    w.dH_name.clear();
    w.boundary = true;
    return {v, w};
}

void CurlFormBracket::bind(const VariableSet& vars)
{
    iv_ = vars.index("v");
    if (!vars.contains("h")) throw ConfigError(path_, "curl-form needs the depth 'h' (a shallow water Hamiltonian)");
    ih_ = vars.index("h");
    if (!is_density(vars[ih_])) throw ConfigError(path_, "curl-form needs 'h' to be a density (a twisted 2-form)");
    densities_.clear();
    for (std::size_t i = 0; i < vars.size(); ++i) {
        if (i == iv_ || i == ih_ || (vars[i].name == "v_wall" && vars[i].boundary)) continue;
        if (!is_density(vars[i]))
            throw ConfigError(path_, "curl-form advects densities (twisted 2-forms) only; '" + vars[i].name + "' is not one");
        densities_.push_back({i, vars[i].name});
    }

    const declib::SpacePtr S1 = vars.space("v"), T1 = vars.dual_space("v"), T2 = vars.space("h"), S0 = vars.dual_space("h");
    dv_ = declib::ExteriorDerivative::create(S1);
    dF_ = declib::ExteriorDerivative::create(T1);
    dB_ = declib::ExteriorDerivative::create(S0);
    R_ = declib::TriskR::create(T2);
    const declib::SpacePtr S2 = dv_->range(), T0 = S2->dual_space();
    to_vertices_ = declib::layout_identity(S2, T0);
    to_centers_ = declib::layout_identity(T2, S0);
    to_twisted_ = declib::layout_identity(S1, T1);
    star_vorticity_ = declib::HodgeStar::create(S2);
    declib::TriskQOptions vorticity;
    vorticity.wall_rule = wall_rule_;
    Q_ = declib::TriskQ::node(T1, vorticity);

    const ScalarField* prof = f_profile_.get();
    const Real value = f_value_;
    f_ = std::make_unique<declib::Form>(S2->from_function(
        [prof, value](std::span<const Real> x, std::span<Scalar> out) { out[0] = prof ? (*prof)(x) : value; }));

    inv_vol_ = ones(T2);
    const declib::Form volume = declib::trisk_cell_measures(T2);
    check(VecPointwiseDivide(inv_vol_->global_vec(), inv_vol_->global_vec(), volume.global_vec()));

    // The mean over the two cells of an edge is the transpose of Phi applied to a unit 1-form, up to a sign
    // per edge (the pairing's), which the same map applied to the unit density gives.
    const auto phi = declib::TriskPhi::create(S1);
    mean_twisted_ = declib::transpose_right(phi);
    mean_straight_ = declib::transpose_left(phi);
    one_straight_ = ones(S1);
    one_twisted_ = ones(T1);
    const auto one_density = ones(T2);
    sign_twisted_ = std::make_unique<declib::Form>((*mean_twisted_)(*one_straight_, *one_density));
    sign_straight_ = std::make_unique<declib::Form>((*mean_straight_)(*one_twisted_, *one_density));
    bind_walls(vars);
}

void CurlFormBracket::bind_walls(const VariableSet& vars)
{
    const auto periodic = ctx_->periodic();
    if (periodic[0] && periodic[1]) return;
    const declib::SpacePtr S1 = vars.space("v"), S2 = dv_->range();
    wall_pairing_ = declib::BoundaryTopologicalPairing::create(S1);
    if (S1->cells().complex == declib::Complex::Dual) {
        // Walls through the edges of v: the no-flux condition is essential, and the wall values of the
        // gradients and the velocity along the wall are the closure's.
        const auto closure = declib::TriskWallClosure::create(S1);
        wall_values_ = closure->wall_bernoulli_node();
        no_flux_ = declib::boundary_projection(vars.dual_space("v"), {declib::BoundaryRegion::all()});
        wall_d_ = declib::BoundaryExteriorDerivative::create(dB_->domain());
        wall_mean_ = declib::BoundaryMean::create(dB_->domain());
        zero_ = std::make_unique<declib::Form>(S1->zeros());
        if (vars.contains("v_wall")) iw_ = vars.index("v_wall");
    }

    // The loops: one around a box, one per wall of a channel.
    struct Face {
        int axis, side;
    };
    std::vector<std::vector<Face>> loops;
    if (!periodic[0] && !periodic[1]) loops = {{{0, 0}, {0, 1}, {1, 0}, {1, 1}}};
    else if (!periodic[0]) loops = {{{0, 0}}, {{0, 1}}};
    else loops = {{{1, 0}}, {{1, 1}}};
    for (const auto& faces : loops) {
        WallLoop loop;
        loop.cells = std::make_unique<declib::Form>(S2->zeros());
        for (const Face& f : faces) {
            if (no_flux_) break; // the cells are for q_wall_
            // d of the 1-form that is 1 on the edges of the face and 0 elsewhere: +-1 on the cells beside it.
            const auto region = declib::BoundaryRegion::face(f.axis, f.side == 0 ? declib::Side::Low : declib::Side::High);
            declib::Form edges = one_straight_->copy();
            edges.axpy(-1, (*declib::boundary_projection(S1, {region}))(*one_straight_));
            declib::Form cells = (*dv_)(edges);
            check(VecAbs(cells.global_vec()));
            loop.cells->axpy(1, cells);
        }
        const int a = faces.front().axis, side = faces.front().side;
        const Real middle = ctx_->origin()[a] + 0.5 * ctx_->lengths()[a];
        const bool box = faces.size() > 1;
        loop.indicator = std::make_unique<declib::Form>(wall_pairing_->right()->from_function(
            [box, a, side, middle](std::span<const Real> p, std::span<Scalar> out) {
                out[0] = box || (p[static_cast<std::size_t>(a)] > middle) == (side == 1) ? 1 : 0;
            }));
        if (!box) {
            loop.suffix = "_" + DecContext::face_name(a, side);
            std::replace(loop.suffix.begin(), loop.suffix.end(), '-', '_');
        }
        loops_.push_back(std::move(loop));
    }
    if (wall_rule_ == declib::QWallRule::BoundaryData && !no_flux_)
        q_wall_ = std::make_shared<declib::Form>(to_vertices_->range()->boundary_space()->zeros());
}

void CurlFormBracket::initialized(const State& x)
{
    if (!q_wall_) return;
    const auto fields = diagnostic_fields(x);
    const declib::Form& q = fields.front().second;
    // One constant per loop: the mean of q over the wall edges, each with the value of the cell beside it.
    std::vector<Real> mean;
    for (const auto& loop : loops_) {
        PetscScalar sum, edges;
        check(VecDot(q.global_vec(), loop.cells->global_vec(), &sum));
        check(VecSum(loop.cells->global_vec(), &edges));
        mean.push_back(PetscRealPart(sum) / PetscRealPart(edges));
    }
    const int a = ctx_->periodic()[0] ? 1 : 0;
    const Real middle = ctx_->origin()[a] + 0.5 * ctx_->lengths()[a];
    *q_wall_ = q_wall_->space().from_function([&mean, a, middle](std::span<const Real> p, std::span<Scalar> out) {
        out[0] = p[static_cast<std::size_t>(a)] > middle ? mean.back() : mean.front();
    });
}

void CurlFormBracket::bind_entropy(const Entropy& S)
{
    if (edge_values_ == EdgeValues::EntropyConserving)
        entropy_ = &moist_entropy(&S, path_ + ".transport.buoyancy", "entropy-conserving");
}

declib::Expr CurlFormBracket::with_wall_velocity(const StateExprs& x) const
{
    return iw_ ? declib::with_boundary_values(x.at(iv_), x.at(*iw_)) : x.at(iv_);
}

declib::Expr CurlFormBracket::with_wall_values(const declib::Expr& B, const declib::Expr& residual) const
{
    if (!wall_values_) return B;
    return (*wall_values_)({residual ? residual : declib::Expr::constant(zero_->copy(), "0"), B});
}

declib::Expr CurlFormBracket::absolute_vorticity(const StateExprs& x) const
{
    return (*dv_)(with_wall_velocity(x)) + declib::Expr::constant(f_->copy(), "f");
}

declib::Expr CurlFormBracket::potential_vorticity(const StateExprs& x) const
{
    return (*to_vertices_)(vw::divide(absolute_vorticity(x), (*R_)(x.at(ih_))));
}

declib::Expr CurlFormBracket::wall_ratio(const Density& q, const StateExprs& x) const
{
    const auto mean = [this](const declib::Expr& density) {
        return (*wall_mean_)(declib::boundary_values(with_wall_values((*to_centers_)(density))));
    };
    const declib::Expr &a = x.at(q.index), &h = x.at(ih_);
    if (edge_values_ != EdgeValues::RatioOfMeans) return mean(vw::divide(a, h));
    const declib::Expr iv = declib::Expr::constant(inv_vol_->copy(), "1/|c|");
    return vw::divide(mean(vw::multiply(a, iv)), mean(vw::multiply(h, iv)));
}

declib::Expr CurlFormBracket::wall_gradient(const StateExprs& x, const GradientExprs& a) const
{
    declib::Expr sum;
    for (const Density& q : densities_) {
        const declib::Expr& B = a.at(q.index);
        if (!B) continue;
        const declib::Expr e = no_flux_ ? vw::multiply(wall_ratio(q, x), (*wall_d_)(declib::boundary_values(with_wall_values(B))))
                                        : declib::boundary_values(vw::multiply(edge_ratio(q, x).second, (*dB_)(B)));
        sum = sum ? sum + e : e;
    }
    return sum;
}

std::pair<declib::Expr, declib::Expr> CurlFormBracket::edge_ratio(const Density& q, const StateExprs& x) const
{
    const declib::Expr &a = x.at(q.index), &h = x.at(ih_);
    const auto constant = [](const std::unique_ptr<declib::Form>& f, const char* name) {
        return declib::Expr::constant(f->copy(), name);
    };
    const declib::Expr u = constant(one_straight_, "1"), g = constant(one_twisted_, "1");
    if (edge_values_ != EdgeValues::RatioOfMeans) {
        const declib::Expr s = vw::divide(a, h);
        const declib::Expr twisted = vw::multiply(constant(sign_twisted_, "sign"), (*mean_twisted_)(u, s)),
                           straight = vw::multiply(constant(sign_straight_, "sign"), (*mean_straight_)(g, s));
        if (edge_values_ == EdgeValues::MeanOfRatios || q.name != "S") return {twisted, straight};
        if (!entropy_)
            throw ConfigError(path_ + ".transport.buoyancy",
                              "entropy-conserving needs the entropy moist-shallow-water (model.entropy.type)");
        const declib::Expr jump = (*dB_)(with_wall_values((*to_centers_)(s)));
        return {entropy_->entropy_conserving_buoyancy(twisted, (*to_twisted_)(jump)),
                entropy_->entropy_conserving_buoyancy(straight, jump)};
    }
    // The signs cancel in the quotients.
    const declib::Expr iv = constant(inv_vol_, "1/|c|");
    const declib::Expr ad = vw::multiply(a, iv), hd = vw::multiply(h, iv);
    return {vw::divide((*mean_twisted_)(u, ad), (*mean_twisted_)(u, hd)),
            vw::divide((*mean_straight_)(g, ad), (*mean_straight_)(g, hd))};
}

std::vector<declib::Expr> CurlFormBracket::expression(const StateExprs& x, const GradientExprs& frozen,
                                                      const GradientExprs& a) const
{
    (void)frozen;
    std::vector<declib::Expr> out(x.size());
    declib::Expr residual; // of v_t without d B_h
    const auto add_residual = [&residual](const declib::Expr& e) { residual = residual ? residual + e : e; };
    const auto subtract = [&out](std::size_t i, const declib::Expr& e) { out[i] = out[i] ? out[i] - e : -e; };
    declib::Expr F = a.at(iv_);
    if (F && no_flux_) F = (*no_flux_)(F);
    if (F) {
        declib::Expr pv = potential_vorticity(x);
        if (q_wall_)
            pv = declib::with_boundary_values(pv, declib::Expr::parameter(std::shared_ptr<const declib::Form>(q_wall_), "q_wall"));
        const declib::Expr QF = (*Q_)({pv, F, x.at(iv_)});
        subtract(iv_, QF);
        add_residual(QF);
        subtract(ih_, (*dF_)(F));
    }
    for (const Density& q : densities_) {
        const declib::Expr& B = a.at(q.index);
        if (!F && !B) continue;
        const auto [twisted, straight] = edge_ratio(q, x);
        if (F) subtract(q.index, (*dF_)(vw::multiply(twisted, F)));
        if (B) {
            const declib::Expr e = vw::multiply(straight, (*dB_)(with_wall_values(B)));
            subtract(iv_, e);
            add_residual(e);
        }
    }
    // On walls that cross edges of v, the wall value of B_h makes v_t zero there.
    declib::Expr Bh = a.at(ih_);
    if (!Bh && wall_values_ && residual) Bh = declib::Expr::constant(dB_->domain()->zeros(), "0");
    if (!Bh) return out;
    Bh = with_wall_values(Bh, residual);
    subtract(iv_, (*dB_)(Bh));
    if (iw_) {
        subtract(*iw_, (*wall_d_)(declib::boundary_values(Bh)));
        if (const declib::Expr e = wall_gradient(x, a)) subtract(*iw_, e);
    }
    return out;
}

void CurlFormBracket::statistics(const State& x, StatsRow& row) const
{
    const auto total = [&x](std::size_t i) {
        PetscScalar s;
        check(VecSum(x[i].global_vec(), &s));
        return PetscRealPart(s);
    };
    row.add("mass_h", total(ih_));
    for (const Density& q : densities_) row.add("mass_" + q.name, total(q.index));
    row.add("total_vorticity", stats_(x, "total vorticity",
                                      [this](const StateExprs& y) { return declib::sum_of(absolute_vorticity(y)); }));
    row.add("potential_enstrophy", stats_(x, "potential enstrophy", [this](const StateExprs& y) {
                const declib::Expr eta = absolute_vorticity(y);
                return 0.5 * declib::sum_of(vw::divide(vw::multiply(eta, eta), (*R_)(y.at(ih_))));
            }));
    for (const Density& q : densities_)
        if (q.name == "S")
            row.add("buoyancy_variance", stats_(x, "buoyancy variance", [this, i = q.index](const StateExprs& y) {
                        return declib::sum_of(vw::divide(vw::multiply(y.at(i), y.at(i)), y.at(ih_)));
                    }));
    if (loops_.empty()) return;
    const std::size_t m = x.size();
    const declib::MultiSpacePtr dual = x.space().dual_space();
    if (!wall_graph_) {
        StateExprs y;
        GradientExprs a;
        for (std::size_t i = 0; i < m; ++i) y.push_back(declib::Expr::argument(x[i].space_ptr(), "x" + std::to_string(i)));
        for (std::size_t i = 0; i < m; ++i) a.push_back(declib::Expr::argument(dual->component(i), "a" + std::to_string(i)));
        std::vector<declib::Expr> leaves = y;
        leaves.insert(leaves.end(), a.begin(), a.end());
        wall_graph_ = declib::ComposedOperator::create({declib::boundary_values(with_wall_velocity(y)), wall_gradient(y, a)}, leaves,
                                                       "curl-form walls");
    }
    Gradient g = dual->zeros();
    H_->gradient(x, g);
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < m; ++i) in.push_back(&x[i]);
    for (std::size_t i = 0; i < m; ++i) in.push_back(&g[i]);
    declib::Form v = wall_pairing_->left()->zeros(), source = v.copy();
    wall_graph_->apply(in, {&v, &source});
    for (const auto& loop : loops_) {
        row.add("wall_circulation" + loop.suffix, PetscRealPart((*wall_pairing_)(v, *loop.indicator)));
        row.add("baroclinic_wall_source" + loop.suffix, -PetscRealPart((*wall_pairing_)(source, *loop.indicator)));
    }
}

std::vector<std::pair<std::string, declib::Form>> CurlFormBracket::diagnostic_fields(const State& x) const
{
    if (!vorticity_graph_) {
        StateExprs y;
        for (std::size_t i = 0; i < x.size(); ++i) y.push_back(declib::Expr::argument(x[i].space_ptr(), "x" + std::to_string(i)));
        vorticity_graph_ = declib::ComposedOperator::create({potential_vorticity(y), (*star_vorticity_)((*dv_)(with_wall_velocity(y)))},
                                                            y, "curl-form vorticity");
    }
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < x.size(); ++i) in.push_back(&x[i]);
    declib::Form q = to_vertices_->range()->zeros(), zeta = star_vorticity_->range()->zeros();
    vorticity_graph_->apply(in, {&q, &zeta});
    std::vector<std::pair<std::string, declib::Form>> fields;
    fields.emplace_back("potential_vorticity", std::move(q));
    fields.emplace_back("relative_vorticity", std::move(zeta));
    return fields;
}

} // namespace gemina
