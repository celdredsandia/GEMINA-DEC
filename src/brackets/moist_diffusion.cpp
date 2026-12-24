#include "gemina/brackets/moist_diffusion.hpp"

#include <algorithm>

#include "declib/declib.hpp"
#include "gemina/brackets/step_limiter.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"
#include "shallow_water_metric.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

} // namespace

MoistDiffusionBracket::MoistDiffusionBracket(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    block.expect_keys({"type", "conductivity", "vapour_diffusivity"});
    if (ctx_->mapped()) throw ConfigError(path_, "moist-diffusion needs a rectilinear mesh (mesh.geometry: rectilinear)");
    ctx_->check_boundary_types({BoundaryType::SlipWall}, "moist-diffusion");
    const auto coefficient = [&block](const char* key) {
        const Real v = block.get<Real>(key, 0.0);
        if (!(v >= 0)) throw ConfigError(block.path() + "." + key, "must not be negative");
        return v;
    };
    kappa_ = coefficient("conductivity");
    diffusivity_ = coefficient("vapour_diffusivity");
    if (kappa_ == 0 && diffusivity_ == 0)
        throw ConfigError(path_, "moist-diffusion needs a positive conductivity, vapour_diffusivity or both");
}

MoistDiffusionBracket::~MoistDiffusionBracket() = default;

void MoistDiffusionBracket::bind(const VariableSet& vars, const Hamiltonian& H)
{
    cells_ = std::make_unique<ShallowWaterCells>();
    cells_->bind(vars, H, path_, "moist-diffusion");
    if (!cells_->H->moist()) throw ConfigError(path_, "moist-diffusion needs the moist-thermal-shallow-water Hamiltonian");
    iv_ = vars.index("Qv");
    try {
        edges_ = std::make_unique<CellPairs>(*ctx_, vars.space("h"));
    } catch (const declib::Error& e) {
        throw ConfigError(path_, e.what());
    }
}

void MoistDiffusionBracket::bind_entropy(const Entropy& S) { S_ = &moist_entropy(&S, path_, "moist-diffusion"); }

void MoistDiffusionBracket::adjust_initial_state(State& x) const { cells_->check_temperature(x, path_, "moist-diffusion"); }

void MoistDiffusionBracket::bind_poisson(const std::vector<const PoissonBracket*>& brackets)
{
    bounded_ = diffusivity_ > 0 &&
               std::any_of(brackets.begin(), brackets.end(), [this](const auto* b) { return b->limits_steps() && b->keeps_positive(iv_); });
    if (!bounded_) return;
    limiter_ = declib::FluxLimiter::create(edges_->divergence->range());
    theta_ = std::make_shared<declib::Form>(limiter_->fluxes()->zeros());
    theta_->fill(1);
}

bool MoistDiffusionBracket::step_sweep(int sweep, Real dt) const
{
    if (!bounded_) return false;
    sweep_ = sweep;
    dt_ = dt;
    if (sweep < 0) theta_->fill(1);
    return true;
}

void MoistDiffusionBracket::limit_step(const State& Y, const Gradient& dH, const Gradient& dS, const State& budget) const
{
    (void)dH;
    if (!flux_graph_) {
        StateExprs x;
        for (std::size_t i = 0; i < Y.size(); ++i) x.push_back(declib::Expr::argument(Y[i].space_ptr(), "x" + std::to_string(i)));
        std::vector<declib::Expr> leaves = x;
        leaves.push_back(declib::Expr::argument(dS[iv_].space_ptr(), "dS/dQv"));
        flux_graph_ = declib::ComposedOperator::create({-vapour_flux(x, leaves.back())}, leaves, "diffusive flux of vapour");
    }
    std::vector<const declib::Form*> in;
    for (std::size_t i = 0; i < Y.size(); ++i) in.push_back(&Y[i]);
    in.push_back(&dS[iv_]);
    declib::Form A = limiter_->fluxes()->zeros(), lower = limiter_->densities()->zeros();
    flux_graph_->apply(in, {&A});
    A.scale(dt_);
    if (sweep_ < StepLimiter::settle_sweep) theta_->fill(1);
    limiter_->factors(budget[iv_], &lower, nullptr, A, *theta_);
}

declib::Expr MoistDiffusionBracket::vapour_flux(const StateExprs& x, const declib::Expr& dSv) const
{
    const CellPairs& e = *edges_;
    const declib::Expr weight = vw::multiply(e.weight, e.mean(vw::multiply(x.at(cells_->h), cells_->inverse_volumes())));
    const SaturationCurve& c = S_->saturation();
    const Real K = diffusivity_ * c.q0 * c.H0 / (2 * S_->latent_energy());
    return K * vw::multiply(weight, (*e.jump)(cells_->point_values(dSv)));
}

std::vector<declib::Expr> MoistDiffusionBracket::expression(const StateExprs& x, const GradientExprs& dH,
                                                            const GradientExprs& dS, const StateExprs& poisson) const
{
    (void)poisson;
    std::vector<declib::Expr> out(x.size());
    const CellPairs& e = *edges_;
    const declib::Expr& h = x.at(cells_->h);
    const declib::Expr depth = vw::multiply(h, cells_->inverse_volumes());
    const declib::Expr weight = vw::multiply(e.weight, e.mean(depth));
    if (kappa_ > 0 && dS.at(cells_->S)) {
        const declib::Expr pi = cells_->point_values(dH.at(cells_->S));
        const declib::Expr T = vw::divide(pi, S_->saturation().exponential(vw::divide(x.at(cells_->S), h)));
        // T_1 T_2, the square of the mean less the square of half the difference.
        const declib::Expr mean = e.mean(T), half = 0.5 * (*e.jump)(T);
        const declib::Expr K = kappa_ * vw::multiply(weight, vw::multiply(mean, mean) - vw::multiply(half, half));
        const declib::Expr beta = vw::divide(cells_->point_values(dS.at(cells_->S)), pi);
        out[cells_->S] = vw::divide((*e.divergence)(vw::multiply(K, (*e.jump)(beta))), pi);
    }
    if (diffusivity_ > 0 && dS.at(iv_)) {
        const declib::Expr flux = vapour_flux(x, dS.at(iv_));
        out[iv_] = (*e.divergence)(bounded_ ? vw::multiply(declib::Expr::parameter(std::shared_ptr<const declib::Form>(theta_),
                                                                                   "limiter of the vapour"),
                                                           flux)
                                            : flux);
    }
    return out;
}

void MoistDiffusionBracket::statistics(const State& x, StatsRow& row) const
{
    row.add("entropy_production_moist-diffusion", cells_->entropy_production(*this, *S_, x));
    const auto temperature = [this](const StateExprs& v) {
        return vw::divide(cells_->H->buoyancy_gradient(v),
                          S_->saturation().exponential(vw::divide(v.at(cells_->S), v.at(cells_->h))));
    };
    const auto vapour = [this](const StateExprs& v) { return vw::divide(v.at(iv_), v.at(cells_->h)); };
    row.add("min_temperature", stats_(x, "min temperature", [&](const StateExprs& v) { return declib::min_of(temperature(v)); }));
    row.add("max_temperature", stats_(x, "max temperature", [&](const StateExprs& v) { return declib::max_of(temperature(v)); }));
    row.add("min_vapour", stats_(x, "min vapour", [&](const StateExprs& v) { return declib::min_of(vapour(v)); }));
    row.add("max_vapour", stats_(x, "max vapour", [&](const StateExprs& v) { return declib::max_of(vapour(v)); }));
}

} // namespace gemina
