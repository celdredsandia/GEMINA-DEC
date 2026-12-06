/**
 * @file initial_condition.hpp
 * @brief Initial conditions: pointwise physical fields that a model turns into its prognostic forms.
 */
#pragma once

#include <map>
#include <memory>
#include <string>

#include "gemina/core/config.hpp"
#include "gemina/core/registry.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

/**
 * @brief Pointwise physical fields for a model to discretize.
 *
 * An initial condition knows fields by name (a tracer `q`, later `h`, `rho`,
 * `p`, velocity, `E`, `B`); the model asks for the fields it needs and maps
 * them to its forms with the de Rham maps of DecLib++. Time-dependent
 * boundary data and exact solutions arrive through the same interface in
 * later phases.
 */
class InitialCondition {
public:
    virtual ~InitialCondition() = default;
    /// @brief The scalar profile of field @p name, or null if this IC does not define it.
    [[nodiscard]] virtual const ScalarField* scalar(const std::string& name) const = 0;
};

/// @brief Registry of initial conditions, keyed by `initial-conditions.name`; factories get the `params` block.
using InitialConditionRegistry = Registry<InitialCondition, std::shared_ptr<const DecContext>, const Config&>;

/**
 * @brief `tracer-fields`: one scalar profile per field.
 *
 * `params` maps field names to profile blocks (see make_scalar_field()); the
 * entry `default` applies to every field without its own entry.
 */
class TracerFields final : public InitialCondition {
public:
    /// @brief Build from the `params` block.
    TracerFields(std::shared_ptr<const DecContext> ctx, const Config& params);
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;

private:
    std::map<std::string, std::unique_ptr<ScalarField>> fields_;
};

/**
 * @brief Fill @p form with the de Rham map of @p f.
 *
 * Point values for 0-forms, cell integrals of the density for n-forms.
 * @throws ConfigError for other degrees (they need vector-valued fields).
 */
void discretize_scalar(const ScalarField& f, declib::Form& form, const std::string& path = "");

} // namespace gemina
