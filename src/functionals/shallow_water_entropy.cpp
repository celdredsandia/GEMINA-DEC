#include "gemina/functionals/shallow_water_entropy.hpp"

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/dec_context.hpp"

namespace gemina {

ShallowWaterEntropy::ShallowWaterEntropy(std::shared_ptr<const DecContext> ctx, const Config& block) : ctx_(std::move(ctx))
{
    block.expect_keys({"type", "family", "g", "alpha"});
    const auto family = block.get<std::string>("family", "ideal-gas-like");
    if (family != "ideal-gas-like" && family != "zerroukat-allen")
        throw ConfigError(block.path() + ".family", "must be ideal-gas-like or zerroukat-allen");
    ideal_gas_ = family == "ideal-gas-like";
    if (ideal_gas_ && block.has("alpha")) throw ConfigError(block.path() + ".alpha", "is for the family zerroukat-allen only");
    g_ = block.get<Real>("g", g_);
    alpha_ = block.get<Real>("alpha", alpha_);
    if (!(g_ > 0)) throw ConfigError(block.path() + ".g", "must be positive");
    if (!(alpha_ > 0)) throw ConfigError(block.path() + ".alpha", "must be positive");
    g_ = ctx_->scaled(g_, Unit::value("S") / Unit::value("h"));
}

void ShallowWaterEntropy::bind(const VariableSet& vars)
{
    ih_ = vars.index("h");
    iS_ = vars.index("S");
}

std::optional<declib::ScalarExpr> ShallowWaterEntropy::expression(const StateExprs& x) const
{
    namespace vw = declib::valuewise;
    const declib::Expr& h = x.at(ih_);
    const declib::Expr s = vw::divide(x.at(iS_), h) * (1 / g_); // in units of g
    if (ideal_gas_) return declib::sum_of(g_ * vw::multiply(h, vw::log(s)));
    const declib::Expr y = vw::exp(alpha_ * vw::plus(-s, 1.0));
    return declib::sum_of((g_ / alpha_) * vw::multiply(h, vw::plus(-y, 1.0)));
}

} // namespace gemina
