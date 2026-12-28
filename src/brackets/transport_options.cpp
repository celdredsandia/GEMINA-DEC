#include "gemina/brackets/transport_options.hpp"

#include <limits>

#include "gemina/core/errors.hpp"
#include "gemina/models/prescribed_advection.hpp"

namespace gemina {

namespace {

constexpr Real infinity = std::numeric_limits<Real>::infinity();

/// A smooth switch without a width: only for a bracket that measures one.
bool lacks_width(const Config& block)
{
    if (block.is_null() || block.has("switch_width")) return false;
    if (!block.has("upwind_switch")) return false;
    const auto sw = block.get<std::string>("upwind_switch");
    return sw == "tanh" || sw == "algebraic";
}

/// @p block with a smooth switch of width 1. The run's metadata lists the switch and "measured" for its width.
Config with_unit_width(const Config& block)
{
    Config b = block.clone();
    if (!b.has("upwind_switch")) {
        block.note_default("upwind_switch", std::string("algebraic"));
        b.set("upwind_switch", "algebraic");
    }
    block.note_default("switch_width", std::string("measured"));
    b.set("switch_width", "1.0");
    return b;
}

/// @p block for a check of its keys before the bracket has chosen the default switch, which the check must not record.
Config without_default_switch(const Config& block)
{
    if (block.is_null() || block.has("upwind_switch")) return block;
    Config b = block.clone();
    b.set("upwind_switch", "sign");
    return b;
}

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
    // A missing width is an error of scheme(), unless the bracket measures one.
    (void)scheme_of(without_default_switch(transport_), lacks_width(transport_));
    if (!per_variable_.is_null()) {
        if (!per_variable_.is_map()) throw ConfigError(per_variable_.path(), "expected a map from variable names to schemes");
        for (const auto& k : per_variable_.keys()) {
            const Config c = per_variable_.child(k);
            (void)make_transport_scheme(lacks_width(c) ? with_unit_width(c) : without_default_switch(c));
        }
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

bool TransportOptions::measured_width(const std::string& name) const
{
    if (!measured_) return false;
    const Config b = block(name);
    if (lacks_width(b)) return true;
    if (!b.is_null() && (b.has("upwind_switch") || b.has("switch_width"))) return false;
    // The centered schemes have no upwind side, and first-order upwinding is chosen for its monotonicity.
    const auto rec = b.is_null() ? std::string("upwind") : b.get<std::string>("reconstruction", "upwind");
    return rec != "upwind" && rec.rfind("centered", 0) != 0;
}

std::shared_ptr<const declib::ExtrusionScheme> TransportOptions::scheme_of(const Config& block, bool measured) const
{
    if (!measured) return make_transport_scheme(block, extra_, ctx_->size(Unit::velocity()));
    return make_transport_scheme(with_unit_width(block), extra_);
}

std::shared_ptr<const declib::ExtrusionScheme> TransportOptions::scheme(const std::string& name) const
{
    return scheme_of(block(name), measured_width(name));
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
            for (const char* key : {"-ratio-global", "-ratio-relaxed", "-ratio-smooth", "-ratio-axis", "-ratio-star", "-ratio-block"})
                if (const auto p = name.find(key); p != std::string::npos) name.erase(p, std::string(key).size());
            return name;
        };
        const std::string mine = scheme(k)->name(), its = scheme(carrier)->name();
        if (base(mine) != base(its) || measured_width(k) != measured_width(carrier))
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
