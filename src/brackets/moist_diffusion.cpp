#include "gemina/brackets/moist_diffusion.hpp"

#include "declib/declib.hpp"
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
    const Unit diffusivity = Unit::velocity() * Unit::length();
    kappa_ = ctx_->scaled(kappa_, diffusivity * Unit::value("S") / Unit::value("h"));
    diffusivity_ = ctx_->scaled(diffusivity_, diffusivity);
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

void MoistDiffusionBracket::adjust_initial_state(State& x) const { cells_->check_temperature(*ctx_, x, path_, "moist-diffusion"); }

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
        const SaturationCurve& c = S_->saturation();
        const Real K = diffusivity_ * c.q0 * c.H0 / (2 * S_->latent_energy());
        out[iv_] = (*e.divergence)(K * vw::multiply(weight, (*e.jump)(cells_->point_values(dS.at(iv_)))));
    }
    return out;
}

void MoistDiffusionBracket::statistics(const State& x, StatsRow& row) const
{
    row.add("entropy_production_moist-diffusion", cells_->entropy_production(*this, *S_, x), S_->unit() / Unit::time());
    // T = pi / y with y a number.
    const Unit T = ThermalShallowWaterHamiltonian::buoyancy_gradient_unit(), ratio = Unit::value("Qv") / Unit::value("h");
    const auto temperature = [this](const StateExprs& v) {
        return vw::divide(cells_->H->buoyancy_gradient(v),
                          S_->saturation().exponential(vw::divide(v.at(cells_->S), v.at(cells_->h))));
    };
    const auto vapour = [this](const StateExprs& v) { return vw::divide(v.at(iv_), v.at(cells_->h)); };
    row.add("min_temperature", stats_(x, "min temperature", [&](const StateExprs& v) { return declib::min_of(temperature(v)); }), T);
    row.add("max_temperature", stats_(x, "max temperature", [&](const StateExprs& v) { return declib::max_of(temperature(v)); }), T);
    row.add("min_vapour", stats_(x, "min vapour", [&](const StateExprs& v) { return declib::min_of(vapour(v)); }), ratio);
    row.add("max_vapour", stats_(x, "max vapour", [&](const StateExprs& v) { return declib::max_of(vapour(v)); }), ratio);
}

} // namespace gemina
