#include "gemina/brackets/shallow_water_viscosity.hpp"

#include <algorithm>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "shallow_water_metric.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

} // namespace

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

    void tendency(const ShallowWaterCells& cells, const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                  const declib::Expr& eta_s, const declib::Expr& pi, const declib::Expr& beta, std::vector<declib::Expr>& out) const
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
            const declib::Expr W = 2 * nu_ * vw::multiply(vw::multiply(strain_->volumes(), depth),
                                                          vw::divide(pif, (*mean_)(eta_s)));
            declib::Expr bf, work;
            if (beta) bf = vw::divide((*mean_)(vw::multiply(beta, pi)), pif);
            for (std::size_t k = 0; k < psi_u.size(); ++k) {
                declib::Expr E;
                if (bf) E = -vw::multiply(bf, psi_u[k]);
                if (w) E = E ? E + psi_w[k] : psi_w[k];
                y.push_back(vw::multiply(W, E));
                const declib::Expr t = vw::divide(vw::multiply(y[k], psi_u[k]), pif);
                work = work ? work + t : t;
            }
            dm = strain_->transpose(y);
            ds = -(*declib::transpose(mean_))(work);
        }
        if (lambda_ > 0) {
            const declib::Expr div = strain_->divergence(u);
            declib::Expr E;
            if (beta) E = -vw::multiply(beta, div);
            if (w) E = E ? E + strain_->divergence(w) : strain_->divergence(w);
            const declib::Expr p = lambda_ * vw::multiply(vw::multiply(h, vw::divide(pi, eta_s)), E);
            const declib::Expr m = strain_->divergence_transpose(p), s = -vw::divide(vw::multiply(p, div), pi);
            dm = dm ? dm + m : m;
            ds = ds ? ds + s : s;
        }
        out[im_] = (*to_m_)(dm);
        out[cells.S] = ds;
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
    ctx_->check_boundary_types({BoundaryType::SlipWall}, "shallow-water-viscosity");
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
        if (vars.contains("v")) curl_ = std::make_unique<CurlFormStress>(*ctx_, vars, nu_, lambda_);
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
    std::vector<declib::Expr> out(x.size());
    if (!dS.at(cells_->S) && !dS.at(momentum_)) return out;
    const declib::Expr pi = cells_->point_values(dH.at(cells_->S));
    const declib::Expr eta_s = cells_->point_values(cells_->entropy_gradient(*S_, x).at(cells_->S));
    declib::Expr beta;
    if (dS.at(cells_->S)) beta = vw::divide(cells_->point_values(dS.at(cells_->S)), pi);
    if (curl_) curl_->tendency(*cells_, x, dH, dS, vw::divide(pi, eta_s), pi, beta, out);
    else lie_->tendency(*cells_, x, dH, dS, eta_s, pi, beta, out);
    return out;
}

void ShallowWaterViscosity::statistics(const State& x, StatsRow& row) const
{
    row.add("entropy_production_shallow-water-viscosity", cells_->entropy_production(*this, *S_, x), S_->unit() / Unit::time());
}

} // namespace gemina
