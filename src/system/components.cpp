#include "gemina/system/components.hpp"

#include <sstream>

#include "gemina/brackets/born_infeld.hpp"
#include "gemina/functionals/maxwell.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/ic/maxwell_fields.hpp"
#include "gemina/models/prescribed_advection.hpp"
#include "gemina/system/metriplectic.hpp"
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
    SystemRegistry::instance().add(
        "metriplectic",
        [](std::shared_ptr<const DecContext> ctx, const Config& model) {
            return std::make_unique<MetriplecticSystem>(std::move(ctx), model);
        },
        "brackets, Hamiltonian and entropy from the model block (the default when model.type is omitted)");
    PoissonBracketRegistry::instance().add(
        "born-infeld",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<BornInfeldBracket>(std::move(ctx), b);
        },
        "Maxwell bracket in D and B (3D): D_t = d H, B_t = -d E");
    HamiltonianRegistry::instance().add(
        "maxwell",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<MaxwellHamiltonian>(std::move(ctx), b);
        },
        "linear media: 1/2 <D, star_(1/eps) D> + 1/2 <B, star_(1/mu) B>, perfectly conducting walls");
    InitialConditionRegistry::instance().add(
        "tracer-fields",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<TracerFields>(std::move(ctx), params);
        },
        "one scalar profile per field; params maps field names (or 'default') to profiles");
    InitialConditionRegistry::instance().add(
        "plane-wave",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<PlaneWave>(std::move(ctx), params);
        },
        "electromagnetic plane wave in a periodic 3D box (exact solution)");
    InitialConditionRegistry::instance().add(
        "cavity-mode",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<CavityMode>(std::move(ctx), params);
        },
        "standing wave in a 3D box with perfectly conducting walls (exact solution)");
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
    section("model.poisson_brackets[].type", PoissonBracketRegistry::instance().entries());
    section("model.hamiltonian.type", HamiltonianRegistry::instance().entries());
    section("initial-conditions.name", InitialConditionRegistry::instance().entries());
    section("timestepping.method", IntegratorRegistry::instance().entries());
    out << "scalar profile shapes:\n";
    for (const auto& s : scalar_field_shapes()) out << "  " << s << "\n";
    return out.str();
}

} // namespace gemina
