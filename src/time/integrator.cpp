#include "gemina/time/integrator.hpp"

#include "gemina/time/butcher_rk.hpp"
#include "gemina/time/dirk.hpp"
#include "gemina/time/energy_conserving.hpp"
#include "gemina/time/exact_ohmic.hpp"
#include "gemina/time/leapfrog_ohmic.hpp"
#include "gemina/time/saturation_adjustment.hpp"
#include "gemina/time/split.hpp"
#include "gemina/time/staggered.hpp"

namespace gemina {

void check_integrator(const Integrator& integrator, const System& system, const std::string& path)
{
    integrator.check(system, path);
    if (system.constrained() && !integrator.applies_constraints())
        throw ConfigError(path, "'" + integrator.name() + "' does not apply the model's constraints (strong boundary "
                                "values) to its stage values; use an explicit Runge-Kutta or diagonally implicit method");
    // Whether the integrator tells the system the size of the steps that are to stay in their bounds.
    const bool tells = integrator.announces_sweeps() || (integrator.steps_by_euler() && system.limits_euler_steps());
    if (integrator.uses_tendency())
        if (const std::string why = tells ? system.step_obstacle() : system.tendency_obstacle(); !why.empty())
            throw ConfigError(path, "'" + integrator.name() + "' cannot advance this: " + why);
    if (integrator.uses_tendency() && system.limits_euler_steps() && !tells) {
        const bool sweeps = metriplectic_target(system).system != nullptr;
        throw ConfigError(path, "'" + integrator.name() + "' is not made of forward Euler steps, for which the model's flux "
                                "limiter keeps its bounds; use a strong stability preserving method (euler, ssprk2, ssprk3, "
                                "ssprk43, ssprk104, ...)" + (sweeps ? ", or energy-conserving with solver: sweeps" : ""));
    }
}

void register_builtin_integrators()
{
    auto& reg = IntegratorRegistry::instance();
    for (const auto& name : tableau_names()) {
        const Tableau t = tableau(name);
        reg.add(
            name,
            [name, ssp = t.shu_osher.has_value()](const Config& block) {
                if (!ssp) {
                    block.expect_keys({});
                    return std::make_unique<ButcherRK>(tableau(name));
                }
                block.expect_keys({"close_energy"});
                const auto close = block.get<std::string>("close_energy", "none");
                if (close != "velocity" && close != "none")
                    throw ConfigError(block.child("close_energy").path(), "must be velocity or none");
                return std::make_unique<ButcherRK>(tableau(name), close == "velocity");
            },
            t.shu_osher ? t.description + "; block key close_energy (none or velocity)" : t.description);
    }
    reg.add(
        "kinnmark-gray",
        [](const Config& block) {
            block.expect_keys({"stages", "order", "nonlinear_order"});
            const int s = block.get<int>("stages", 5);
            const int n = block.get<int>("nonlinear_order", 2);
            if (n < 2 || n > 3) throw ConfigError(block.path() + ".nonlinear_order", "must be 2 or 3");
            if (n == 3) {
                // The near-optimal methods: Heun's third-order method, RK4 (the four-stage one) and KGU35.
                if (block.has("order"))
                    throw ConfigError(block.path() + ".order", "not used with nonlinear_order: 3 (the linear order is "
                                                               "3, or 4 with 4 stages)");
                if (s < 3 || s > 5) throw ConfigError(block.path(), "kinnmark-gray stages must be 3, 4 or 5");
                return std::make_unique<ButcherRK>(tableau(s == 4 ? "rk4" : "kinnmark-gray-s" + std::to_string(s) + "-n3"));
            }
            const int p = block.get<int>("order", 3);
            if (s < 3 || s > 5) throw ConfigError(block.path(), "kinnmark-gray stages must be 3, 4 or 5");
            if (p < 2 || p > 3) throw ConfigError(block.path(), "kinnmark-gray order must be 2 or 3 (linear order)");
            return std::make_unique<ButcherRK>(tableau("kinnmark-gray-s" + std::to_string(s) + "-p" + std::to_string(p)));
        },
        "Kinnmark-Gray family; block keys stages (3..5), order (linear order 2 or 3) and nonlinear_order (2, or 3 for "
        "the near-optimal methods)");
    register_implicit_integrators();
    register_staggered_integrators();
    register_energy_conserving_integrators();
    register_split_integrator();
    register_saturation_adjustment();
    register_exact_ohmic();
    register_leapfrog_ohmic();
}

} // namespace gemina
