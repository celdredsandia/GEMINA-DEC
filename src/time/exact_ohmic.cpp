#include "gemina/time/exact_ohmic.hpp"

#include "gemina/brackets/dissipative_em.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/metriplectic.hpp"

namespace gemina {

namespace {

/// The dissipative-em bracket if it is the only term of @p system, or null.
const DissipativeEM* conduction(const System& system)
{
    const auto target = metriplectic_target(system);
    if (!target.system || target.terms.at(0) || !target.brackets_only) return nullptr;
    const auto brackets = target.system->metric_brackets(target.terms);
    return brackets.size() == 1 ? dynamic_cast<const DissipativeEM*>(brackets[0]) : nullptr;
}

} // namespace

void ExactOhmic::check(const System& system, const std::string& path) const
{
    const auto* bracket = conduction(system);
    if (!bracket)
        throw ConfigError(path, "exact-ohmic advances the metric bracket dissipative-em alone: use it in a split group with "
                                "terms: [dissipative-em]");
    if (const std::string why = bracket->conduction_obstacle(Conduction::Exact); !why.empty()) throw ConfigError(path, "exact-ohmic: " + why);
}

void ExactOhmic::step(const System& system, State& x, Real t, Real dt)
{
    (void)t;
    const auto* bracket = conduction(system);
    if (!bracket) throw Error("exact-ohmic needs dissipative-em as the only term");
    bracket->advance(x, dt);
}

void register_exact_ohmic()
{
    IntegratorRegistry::instance().add(
        "exact-ohmic", [](const Config& block) { return std::make_unique<ExactOhmic>(block); },
        "exact decay of D by the conductivity of dissipative-em, whose energy heats the medium (a split group of its own)");
}

} // namespace gemina
