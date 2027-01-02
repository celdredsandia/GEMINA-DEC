#include "gemina/brackets/shallow_water_viscosity.hpp"

#include <algorithm>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "shallow_water_metric.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

/// One part of the strain on the staggered grid: E = d(u) - beta d(u[H]), with its weight.
struct Part {
    declib::Expr of_u;   // d(u[H])
    declib::Expr stress; // weight times E[S]
};

} // namespace

/// The strain of the velocity 1-form: d of the volume flux U = *v and of U and v with the y component flipped.
struct ShallowWaterViscosity::CurlForm {
    CurlForm(const DecContext& ctx, const VariableSet& vars, Real nu, Real lambda)
        : nu_(nu), lambda_(lambda), edges_(ctx, vars.space("h")), force_(ctx, vars), dF_(edges_.divergence), dv_(force_.dv),
          star_(declib::HodgeStar::create(vars.dual_space("v"))), R_(declib::TriskR::create(vars.space("h"))),
          flip_(axis_signs(vars.dual_space("v"))), volume_(declib::trisk_cell_measures(vars.space("h"))),
          vertex_volume_(dv_->range()->zeros())
    {
        R_->apply(volume_, vertex_volume_);
        if (edges_.beside.empty()) return;
        auto [normal, along] = edges_.edges_at_sides();
        normal_ = std::make_unique<declib::Form>(std::move(normal));
        along_ = std::make_unique<declib::Form>(std::move(along));
        if (!edges_.primal()) {
            weight_ = whole_cells(ctx, vars.space("h"));
            return;
        }
        for (const auto& b : edges_.beside) {
            const declib::Expr part = vw::plus(-0.25 * b, 1);
            thirds_ = thirds_ ? vw::multiply(thirds_, part) : part;
        }
    }

    [[nodiscard]] bool open() const { return normal_ != nullptr; }

    /// Adds the tendencies of v, S and v_wall, or with @p sides what the stress on open sides adds to them.
    void tendency(const ShallowWaterCells& cells, const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                  const declib::Expr& T, const declib::Expr& pi, const declib::Expr& beta, std::vector<declib::Expr>& out, bool sides) const
    {
        const declib::Expr& h = x.at(cells.h);
        const declib::Expr iv = cells.inverse_volumes(), flip = constant(flip_, "+1 (x) or -1 (y)");
        const declib::Expr depth = edges_.mean(vw::multiply(h, iv));
        const auto shearing = [&](const declib::Expr& U) { return (*dv_)((*star_)(vw::multiply(flip, U))); };
        const declib::Expr U = vw::divide(dH.at(force_.v), depth);
        declib::Expr G; // the velocity of the gradient dS, zero for an entropy of the densities
        if (dS.at(force_.v)) G = vw::divide(dS.at(force_.v), depth);
        const auto part = [&](const auto& strain, const declib::Expr& b, const declib::Expr& weight) {
            Part p;
            p.of_u = strain(U);
            declib::Expr E;
            if (b) E = -vw::multiply(b, p.of_u);
            if (G) E = E ? E + strain(G) : strain(G);
            p.stress = vw::multiply(weight, E);
            return p;
        };

        // The divergence and the stretching at the mass points, as integrals over the cells.
        declib::Expr W = vw::multiply(vw::multiply(h, T), vw::multiply(iv, iv));
        if (weight_) W = vw::multiply(constant(*weight_, "whole cells"), W);
        if (thirds_) W = vw::multiply(thirds_, W);
        const Part div = part([&](const declib::Expr& u) { return divergence(u); }, beta, (nu_ + lambda_) * W);
        // The force of the stresses in the cells and that of the shear at the vorticity points. On open sides the stress is the one next to
        // them, which takes away the force between the two.
        declib::Expr normal = divergence_transpose(div.stress), along, work = vw::multiply(div.stress, div.of_u);
        if (nu_ > 0) {
            const Part stretch = part([&](const declib::Expr& u) { return divergence(vw::multiply(flip, u)); }, beta, nu_ * W);
            // The shear at the vorticity points: weight h_v / (|v| mean(1 / T)).
            const declib::Expr volume = constant(volume_, "|c|"), Rc = constant(vertex_volume_, "R|c|");
            declib::Expr bv;
            if (beta) bv = vw::divide((*R_)(vw::multiply(beta, volume)), Rc);
            const declib::Expr Wv = vw::multiply(constant(*force_.vertex_weight, "0 on walls"),
                                                 vw::divide((*R_)(h), vw::multiply((*R_)(vw::divide(volume, T)), Rc)));
            const Part shear = part(shearing, bv, nu_ * Wv);
            normal = normal + vw::multiply(flip, divergence_transpose(stretch.stress));
            along = vw::multiply(flip, (*declib::transpose(star_))((*declib::transpose(dv_))(shear.stress)));
            work = work + vw::multiply(stretch.stress, stretch.of_u) +
                   vw::multiply(volume, (*declib::transpose(R_))(vw::divide(vw::multiply(shear.stress, shear.of_u), Rc)));
        }
        if (sides) {
            normal = -vw::multiply(constant(*normal_, "edges at open sides"), normal);
            if (along) along = -vw::multiply(constant(*along_, "edges along open sides"), along);
        }
        force_.apply(vw::divide(along ? normal + along : normal, depth), out);
        if (!sides) out[cells.S] = -vw::divide(work, pi);
    }

private:
    /// d of the fluxes @p U. On twisted-on-primal the last edge before an open side is half as long: its velocity is that a quarter of a
    /// cell inside, and the difference to the next edge counts 4/3.
    [[nodiscard]] declib::Expr divergence(const declib::Expr& U) const
    {
        return thirds_ ? (*dF_)(U) + (1.0 / 3) * edges_.at_sides(U) : (*dF_)(U);
    }
    [[nodiscard]] declib::Expr divergence_transpose(const declib::Expr& s) const
    {
        const auto t = declib::transpose(dF_);
        return thirds_ ? (*t)(s) + (1.0 / 3) * edges_.at_sides_transpose(s) : (*t)(s);
    }

    Real nu_, lambda_;
    CellPairs edges_;
    CurlFormForce force_;
    declib::OpPtr dF_, dv_, star_, R_;
    declib::Form flip_;                   // of the components of the velocity
    declib::Form volume_, vertex_volume_; // |c| and R|c|
    std::unique_ptr<declib::Form> normal_, along_; // the edges whose force an open side changes
    std::unique_ptr<declib::Form> weight_; // 0 in the half cells at open sides, which have no stress (null: none)
    declib::Expr thirds_;                  // the weight that goes with the factor of divergence() (empty: 1)
};

/// The stress on the faces between cells and the bulk stress in the cells, for the momentum m.
struct ShallowWaterViscosity::LiePoisson {
    LiePoisson(const DecContext& ctx, const VariableSet& vars, Real nu, Real lambda)
        : nu_(nu), lambda_(lambda), im_(vars.index("m")), signs_(pairing_signs(vars.space("m"), vars.dual_space("m")))
    {
        g_.build(ctx, vars.dual_space("m"), vars.space("h"));
        strain_ = std::make_unique<FaceStrain>(g_, FaceStrain::Walls::Slip);
        mean_ = g_.mean;
        to_m_ = declib::layout_identity(g_.M, vars.space("m"));
    }

    [[nodiscard]] bool open() const { return !g_.beside.empty(); }

    void tendency(const ShallowWaterCells& cells, const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                  const declib::Expr& eta_s, const declib::Expr& pi, const declib::Expr& beta, std::vector<declib::Expr>& out, bool sides) const
    {
        const declib::Expr& h = x.at(cells.h);
        const auto vectors = [this](const declib::Expr& e) { return vw::multiply(e, constant(signs_, "pairing signs of m")); };
        const declib::Expr u = vectors(dH.at(im_));
        declib::Expr w; // the velocity of the gradient dS, zero for an entropy of the densities
        if (dS.at(im_)) w = vectors(dS.at(im_));
        declib::Expr dm, ds;
        if (nu_ > 0) {
            const auto psi_u = (*strain_)(u);
            std::vector<declib::Expr> psi_w, y;
            if (w) psi_w = (*strain_)(w);
            const declib::Expr pif = (*mean_)(pi), depth = (*mean_)(vw::multiply(h, cells.inverse_volumes()));
            const declib::Expr temperature = vw::divide(pif, (*mean_)(eta_s));
            declib::Expr bf, work;
            if (beta) bf = vw::divide((*mean_)(vw::multiply(beta, pi)), pif);
            for (std::size_t k = 0; k < psi_u.size(); ++k) {
                declib::Expr E;
                if (bf) E = -vw::multiply(bf, psi_u[k]);
                if (w) E = E ? E + psi_w[k] : psi_w[k];
                y.push_back(vw::multiply(2 * nu_ * vw::multiply(vw::multiply(strain_->volumes(k), depth), temperature), E));
                const declib::Expr t = vw::divide(vw::multiply(y[k], psi_u[k]), pif);
                work = work ? work + t : t;
            }
            dm = sides ? strain_->transpose_at_sides(y) : strain_->transpose(y);
            ds = -(*declib::transpose(mean_))(work);
        }
        if (lambda_ > 0) {
            const declib::Expr div = strain_->divergence(u);
            declib::Expr E;
            if (beta) E = -vw::multiply(beta, div);
            if (w) E = E ? E + strain_->divergence(w) : strain_->divergence(w);
            declib::Expr p = lambda_ * vw::multiply(vw::multiply(h, vw::divide(pi, eta_s)), E);
            if (strain_->divergence_weight()) p = vw::multiply(strain_->divergence_weight(), p);
            const declib::Expr m = sides ? strain_->divergence_transpose_at_sides(p) : strain_->divergence_transpose(p), s = -vw::divide(vw::multiply(p, div), pi);
            dm = dm ? dm + m : m;
            ds = ds ? ds + s : s;
        }
        out[im_] = (*to_m_)(sides ? -dm : dm);
        if (!sides) out[cells.S] = ds;
    }

private:
    Real nu_, lambda_;
    std::size_t im_;
    declib::Form signs_; // of the pairing of m
    FaceGeometry g_;
    std::unique_ptr<FaceStrain> strain_;
    declib::OpPtr mean_, to_m_;
};

ShallowWaterViscosity::ShallowWaterViscosity(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "nu", "lambda"});
    if (ctx_->mapped()) throw ConfigError(path_, "shallow-water-viscosity needs a rectilinear mesh (mesh.geometry: rectilinear)");
    nu_ = block.get<Real>("nu", 0.0);
    if (!(nu_ >= 0)) throw ConfigError(path_ + ".nu", "must not be negative");
    lambda_ = block.get<Real>("lambda", 2 * nu_);
    if (!(lambda_ >= 0)) throw ConfigError(path_ + ".lambda", "must not be negative");
    nu_ = ctx_->scaled(nu_, Unit::velocity() * Unit::length());
    lambda_ = ctx_->scaled(lambda_, Unit::velocity() * Unit::length());
    if (nu_ == 0 && lambda_ == 0) throw ConfigError(path_, "shallow-water-viscosity needs a positive nu, lambda or both");
}

ShallowWaterViscosity::~ShallowWaterViscosity() = default;

void ShallowWaterViscosity::bind(const VariableSet& vars, const Hamiltonian& H)
{
    cells_ = std::make_unique<ShallowWaterCells>();
    cells_->bind(vars, H, path_, "shallow-water-viscosity");
    curl_.reset();
    lie_.reset();
    momentum_ = vars.index(vars.contains("v") ? "v" : "m");
    try {
        if (vars.contains("v")) curl_ = std::make_unique<CurlForm>(*ctx_, vars, nu_, lambda_);
        else lie_ = std::make_unique<LiePoisson>(*ctx_, vars, nu_, lambda_);
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
}

void ShallowWaterViscosity::bind_entropy(const Entropy& S)
{
    S_ = &S;
    const auto v = S.required_variables();
    if (std::find(v.begin(), v.end(), "S") == v.end())
        throw ConfigError(path_, "shallow-water-viscosity needs an entropy that depends on S: moist-shallow-water, or "
                                 "total-entropy with variable: S");
}

void ShallowWaterViscosity::adjust_initial_state(State& x) const
{
    cells_->check_temperature(*ctx_, x, path_, "shallow-water-viscosity");
}

std::vector<declib::Expr> ShallowWaterViscosity::expression(const StateExprs& x, const GradientExprs& dH,
                                                            const GradientExprs& dS, const StateExprs& poisson) const
{
    (void)poisson;
    return tendency(x, dH, dS, false);
}

std::vector<declib::Expr> ShallowWaterViscosity::boundary_expression(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS) const
{
    if (!(curl_ ? curl_->open() : lie_->open())) return {};
    return tendency(x, dH, dS, true);
}

std::vector<declib::Expr> ShallowWaterViscosity::tendency(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                                                          bool sides) const
{
    std::vector<declib::Expr> out(x.size());
    if (!dS.at(cells_->S) && !dS.at(momentum_)) return out;
    const declib::Expr pi = cells_->point_values(dH.at(cells_->S));
    const declib::Expr eta_s = cells_->point_values(cells_->entropy_gradient(*S_, x).at(cells_->S));
    declib::Expr beta;
    if (dS.at(cells_->S)) beta = vw::divide(cells_->point_values(dS.at(cells_->S)), pi);
    if (curl_) curl_->tendency(*cells_, x, dH, dS, vw::divide(pi, eta_s), pi, beta, out, sides);
    else lie_->tendency(*cells_, x, dH, dS, eta_s, pi, beta, out, sides);
    return out;
}

void ShallowWaterViscosity::statistics(const State& x, StatsRow& row) const
{
    row.add("entropy_production_shallow-water-viscosity", cells_->entropy_production(*this, *S_, x), S_->unit() / Unit::time());
}

} // namespace gemina
