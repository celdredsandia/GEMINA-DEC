#include "gemina/time/saturation_adjustment.hpp"

#include "gemina/brackets/phase_change.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/metriplectic.hpp"

namespace gemina {

namespace {

/// The phase-change bracket if it is the only term of @p system, or null.
const PhaseChangeBracket* phase_change(const System& system)
{
    const auto target = metriplectic_target(system);
    if (!target.system || target.terms.at(0)) return nullptr;
    for (bool forcing : target.system->forcing_terms(target.terms))
        if (forcing) return nullptr;
    const auto brackets = target.system->metric_brackets(target.terms);
    return brackets.size() == 1 ? dynamic_cast<const PhaseChangeBracket*>(brackets[0]) : nullptr;
}

} // namespace

SaturationAdjustment::SaturationAdjustment(const Config& block)
{
    block.expect_keys({"iterations"});
    iterations_ = block.get<int>("iterations", 4);
    if (iterations_ < 1 || iterations_ > 20) throw ConfigError(block.child("iterations").path(), "must be 1 to 20");
}

void SaturationAdjustment::check(const System& system, const std::string& path) const
{
    if (!phase_change(system))
        throw ConfigError(path, "saturation-adjustment advances the metric bracket phase-change alone: use it in a split "
                                "group with terms: [phase-change]");
    if (const std::string why = phase_change(system)->advance_obstacle(); !why.empty()) throw ConfigError(path, why);
}

void SaturationAdjustment::step(const System& system, State& x, Real t, Real dt)
{
    (void)t;
    const auto* bracket = phase_change(system);
    if (!bracket) throw Error("saturation-adjustment needs phase-change as the only term");
    bracket->advance(x, dt, iterations_);
}

void register_saturation_adjustment()
{
    IntegratorRegistry::instance().add(
        "saturation-adjustment",
        [](const Config& block) { return std::make_unique<SaturationAdjustment>(block); },
        "backward Euler for the phase-change bracket alone, cell by cell (a split group of its own); key iterations");
}

} // namespace gemina
