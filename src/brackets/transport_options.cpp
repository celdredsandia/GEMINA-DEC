#include "gemina/brackets/transport_options.hpp"

#include <limits>

#include "gemina/core/errors.hpp"
#include "gemina/models/prescribed_advection.hpp"

namespace gemina {

namespace {

constexpr Real infinity = std::numeric_limits<Real>::infinity();

} // namespace

std::string AdvectedQuantity::description() const
{
    return "transport of '" + name + "'" + (mixing.carrier ? " carried by '" + carrier_name + "'" : "");
}

std::vector<std::pair<declib::Form*, declib::Expr>> AdvectedQuantity::coefficients(const StateExprs& x) const
{
    std::vector<std::pair<declib::Form*, declib::Expr>> c{{frozen.get(), x.at(index)}};
    if (mixing.carrier) c.emplace_back(const_cast<declib::Form*>(mixing.carrier), x.at(carrier_index));
    return c;
}

TransportOptions::TransportOptions(const Config& block, std::shared_ptr<const DecContext> ctx,
                                   std::vector<std::string> extra, bool mixing_ratios)
    : ctx_(std::move(ctx)), transport_(block.child_or_empty("transport")), per_variable_(block.child_or_empty("per_variable")),
      mixing_ratios_(mixing_ratios ? block.child_or_empty("mixing_ratios") : Config()), extra_(std::move(extra))
{
    (void)make_transport_scheme(transport_, extra_);
    if (!per_variable_.is_null()) {
        if (!per_variable_.is_map()) throw ConfigError(per_variable_.path(), "expected a map from variable names to schemes");
        for (const auto& k : per_variable_.keys()) (void)make_transport_scheme(per_variable_.child(k));
    }
    if (mixing_ratios_.is_null()) return;
    if (!mixing_ratios_.is_map())
        throw ConfigError(mixing_ratios_.path(), "expected a map from variable names to {carrier, lower, upper}");
    for (const auto& k : mixing_ratios_.keys()) {
        const Config c = mixing_ratios_.child(k);
        c.expect_keys({"carrier", "lower", "upper"});
        if (!c.has("carrier")) throw ConfigError(c.path(), "needs the carrier density ('carrier')");
        if (c.get<std::string>("carrier") == k) throw ConfigError(c.child("carrier").path(), "a density cannot carry itself");
        if (!(c.get<Real>("lower", -infinity) <= c.get<Real>("upper", infinity)))
            throw ConfigError(c.path(), "needs lower <= upper");
    }
}

Config TransportOptions::block(const std::string& name) const
{
    return !per_variable_.is_null() && per_variable_.has(name) ? per_variable_.child(name) : transport_;
}

std::shared_ptr<const declib::ExtrusionScheme> TransportOptions::scheme(const std::string& name) const
{
    return make_transport_scheme(block(name), extra_, ctx_->size(Unit::velocity()));
}

void TransportOptions::attach_carriers(const std::vector<AdvectedQuantity*>& quantities) const
{
    if (mixing_ratios_.is_null()) return;
    const auto find = [&quantities](const std::string& name) -> AdvectedQuantity* {
        for (auto* q : quantities)
            if (q->name == name) return q;
        return nullptr;
    };
    for (const auto& k : mixing_ratios_.keys()) {
        const Config c = mixing_ratios_.child(k);
        const std::string carrier = c.get<std::string>("carrier");
        AdvectedQuantity* q = find(k);
        const AdvectedQuantity* cq = find(carrier);
        if (!q) throw ConfigError(c.path(), "'" + k + "' is not an advected variable");
        if (!cq) throw ConfigError(c.child("carrier").path(), "'" + carrier + "' is not an advected variable");
        if (!q->density || !cq->density)
            throw ConfigError(c.path(), "a mixing ratio needs '" + k + "' and its carrier '" + carrier +
                                            "' to be densities (twisted n-forms)");
        // The ratio is transported by the carrier's mass flux, which the kernel recomputes: both need the
        // same reconstruction and bound (the ratio keys may differ).
        const auto base = [](std::string name) {
            for (const char* key : {"-ratio-global", "-ratio-relaxed", "-ratio-smooth", "-ratio-star", "-ratio-block"})
                if (const auto p = name.find(key); p != std::string::npos) name.erase(p, std::string(key).size());
            return name;
        };
        const std::string mine = scheme(k)->name(), its = scheme(carrier)->name();
        if (base(mine) != base(its))
            throw ConfigError(c.path(), "'" + k + "' (" + mine + ") and its carrier '" + carrier + "' (" + its +
                                            ") need the same transport scheme");
        q->mixing.carrier = cq->frozen.get();
        const Unit ratio = Unit::value(k) / Unit::value(carrier);
        q->mixing.lower = ctx_->scaled(c.get<Real>("lower", -infinity), ratio);
        q->mixing.upper = ctx_->scaled(c.get<Real>("upper", infinity), ratio);
        q->carrier_name = carrier;
        q->carrier_index = cq->index;
    }
}

} // namespace gemina
