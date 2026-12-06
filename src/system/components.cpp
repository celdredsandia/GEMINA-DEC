#include "gemina/system/components.hpp"

#include <sstream>

#include "gemina/ic/initial_condition.hpp"
#include "gemina/models/prescribed_advection.hpp"
#include "gemina/system/system.hpp"
#include "gemina/time/integrator.hpp"

namespace gemina {

void register_builtin_components()
{
    static bool done = false;
    if (done) return;
    done = true;
    SystemRegistry::instance().add(
        "prescribed-advection",
        [](std::shared_ptr<const DecContext> ctx, const Config& model) {
            return std::make_unique<PrescribedAdvection>(std::move(ctx), model);
        },
        "tracers advected by a prescribed velocity");
    InitialConditionRegistry::instance().add(
        "tracer-fields",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<TracerFields>(std::move(ctx), params);
        },
        "one scalar profile per field; params maps field names (or 'default') to profiles");
    register_builtin_integrators();
}

std::string describe_components()
{
    std::ostringstream out;
    auto section = [&out](const char* title, const auto& entries) {
        out << title << ":\n";
        for (const auto& [name, e] : entries) out << "  " << name << ": " << e.description << "\n";
    };
    section("model.type", SystemRegistry::instance().entries());
    section("initial-conditions.name", InitialConditionRegistry::instance().entries());
    section("timestepping.method", IntegratorRegistry::instance().entries());
    out << "scalar profile shapes:\n";
    for (const auto& s : scalar_field_shapes()) out << "  " << s << "\n";
    return out.str();
}

} // namespace gemina
