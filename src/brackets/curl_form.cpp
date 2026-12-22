#include "gemina/brackets/curl_form.hpp"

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
    block.expect_keys({"type", "coriolis", "transport"});
    if (ctx_->dim() != 2)
        throw ConfigError(path_, "curl-form needs mesh.dim 2, the mesh has dim " + std::to_string(ctx_->dim()));
    if (ctx_->mapped()) throw ConfigError(path_, "curl-form needs a rectilinear mesh (mesh.geometry: rectilinear)");
    for (int a = 0; a < 2; ++a)
        if (!ctx_->periodic()[static_cast<std::size_t>(a)])
            throw ConfigError(path_, "curl-form needs a periodic mesh (mesh.periodic: true)");
    if (block.has("coriolis") && !block.child("coriolis").is_null()) {
        const Config c = block.child("coriolis");
        if (c.is_map()) f_profile_ = make_scalar_field(c, *ctx_);
        else f_value_ = c.as<Real>();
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
    return {v};
}

void CurlFormBracket::bind(const VariableSet& vars)
{
    iv_ = vars.index("v");
    if (!vars.contains("h")) throw ConfigError(path_, "curl-form needs the depth 'h' (a shallow water Hamiltonian)");
    ih_ = vars.index("h");
    if (!is_density(vars[ih_])) throw ConfigError(path_, "curl-form needs 'h' to be a density (a twisted 2-form)");
    densities_.clear();
    for (std::size_t i = 0; i < vars.size(); ++i) {
        if (i == iv_ || i == ih_) continue;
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
    Q_ = declib::TriskQ::node(T1);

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
}

void CurlFormBracket::bind_entropy(const Entropy& S)
{
    if (edge_values_ == EdgeValues::EntropyConserving)
        entropy_ = &moist_entropy(&S, path_ + ".transport.buoyancy", "entropy-conserving");
}

declib::Expr CurlFormBracket::absolute_vorticity(const StateExprs& x) const
{
    return (*dv_)(x.at(iv_)) + declib::Expr::constant(f_->copy(), "f");
}

declib::Expr CurlFormBracket::potential_vorticity(const StateExprs& x) const
{
    return (*to_vertices_)(vw::divide(absolute_vorticity(x), (*R_)(x.at(ih_))));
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
        const declib::Expr jump = (*dB_)((*to_centers_)(s));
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
    const auto subtract = [&out](std::size_t i, const declib::Expr& e) { out[i] = out[i] ? out[i] - e : -e; };
    const declib::Expr& F = a.at(iv_);
    if (F) {
        subtract(iv_, (*Q_)({potential_vorticity(x), F, x.at(iv_)}));
        subtract(ih_, (*dF_)(F));
    }
    if (a.at(ih_)) subtract(iv_, (*dB_)(a.at(ih_)));
    for (const Density& q : densities_) {
        const declib::Expr& B = a.at(q.index);
        if (!F && !B) continue;
        const auto [twisted, straight] = edge_ratio(q, x);
        if (F) subtract(q.index, (*dF_)(vw::multiply(twisted, F)));
        if (B) subtract(iv_, vw::multiply(straight, (*dB_)(B)));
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
}

std::vector<std::pair<std::string, declib::Form>> CurlFormBracket::diagnostic_fields(const State& x) const
{
    if (!vorticity_graph_) {
        StateExprs y;
        for (std::size_t i = 0; i < x.size(); ++i) y.push_back(declib::Expr::argument(x[i].space_ptr(), "x" + std::to_string(i)));
        vorticity_graph_ = declib::ComposedOperator::create({potential_vorticity(y), (*star_vorticity_)((*dv_)(y.at(iv_)))},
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
