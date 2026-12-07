#include "gemina/time/integrator.hpp"

#include "gemina/time/butcher_rk.hpp"
#include "gemina/time/energy_conserving.hpp"
#include "gemina/time/split.hpp"
#include "gemina/time/staggered.hpp"

namespace gemina {

void register_builtin_integrators()
{
    auto& reg = IntegratorRegistry::instance();
    for (const auto& name : tableau_names()) {
        const Tableau t = tableau(name);
        reg.add(
            name,
            [name](const Config& block) {
                block.expect_keys({"coordinates", "entropy_floor"});
                return std::make_unique<ButcherRK>(tableau(name), butcher_rk_options(block));
            },
            t.description);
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
    register_staggered_integrators();
    register_energy_conserving_integrators();
    register_split_integrator();
}

} // namespace gemina
