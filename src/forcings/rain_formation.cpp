#include "gemina/forcings/rain_formation.hpp"

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"

namespace gemina {

RainFormation::RainFormation(std::shared_ptr<const DecContext> ctx, const Config& block)
{
    block.expect_keys({"type", "rate", "threshold"});
    if (!block.has("rate")) throw ConfigError(block.path() + ".rate", "missing (per second)");
    rate_ = block.get<Real>("rate", 0.0);
    if (!(rate_ >= 0)) throw ConfigError(block.path() + ".rate", "must not be negative");
    rate_ = ctx->scaled(rate_, Unit::one() / Unit::time());
    threshold_ = block.get<Real>("threshold", threshold_);
    if (!(threshold_ >= 0)) throw ConfigError(block.path() + ".threshold", "must not be negative");
    threshold_ = ctx->scaled(threshold_, Unit::value("Qc") / Unit::value("h"));
}

void RainFormation::bind(const VariableSet& vars, const Hamiltonian& H)
{
    (void)H;
    ih_ = vars.index("h");
    ic_ = vars.index("Qc");
    ir_ = vars.index("Qr");
}

std::vector<declib::Expr> RainFormation::expression(const StateExprs& x, const GradientExprs& dH) const
{
    (void)dH;
    std::vector<declib::Expr> out(x.size());
    out[ir_] = rate_ * declib::valuewise::max(x.at(ic_) - threshold_ * x.at(ih_), 0.0);
    out[ic_] = -out[ir_];
    return out;
}

} // namespace gemina
