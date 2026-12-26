/**
 * @file scales.hpp
 * @brief The scales of a run in scaled (non-dimensional) variables, and the units of its results.
 */
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/core/types.hpp"

namespace gemina {

/**
 * @brief The unit of a number or a field, as a product of powers of named units.
 *
 * The named units are the length, the time, the velocity, the temperature, the energy and the point
 * value of each field of the model (`h`, `S`, `u`, a tracer's name). Scales gives each
 * of them its size. A default-constructed Unit is unknown: a run with a `scales` block
 * refuses to write a statistic with an unknown unit (OutputFrame).
 */
class Unit {
public:
    /// @brief An unknown unit.
    Unit() = default;
    /// @brief No unit: a ratio or a count.
    [[nodiscard]] static Unit one();
    /// @brief A length to the power @p p.
    [[nodiscard]] static Unit length(Real p = 1);
    /// @brief A time.
    [[nodiscard]] static Unit time();
    /// @brief A velocity.
    [[nodiscard]] static Unit velocity();
    /// @brief A temperature.
    [[nodiscard]] static Unit temperature();
    /// @brief The energy of the model.
    [[nodiscard]] static Unit energy();
    /// @brief The point value of the field @p name (for a k-form, of its components).
    [[nodiscard]] static Unit value(const std::string& name);

    /// @brief False for a default-constructed unit, and for products with one.
    [[nodiscard]] bool known() const noexcept { return known_; }
    /// @brief The factors: (named unit, power).
    [[nodiscard]] const std::vector<std::pair<std::string, Real>>& factors() const noexcept { return factors_; }

    /// @brief The product of two units.
    friend Unit operator*(const Unit& a, const Unit& b);
    /// @brief The quotient of two units.
    friend Unit operator/(const Unit& a, const Unit& b);

private:
    explicit Unit(std::vector<std::pair<std::string, Real>> factors) : factors_(std::move(factors)), known_(true) {}
    std::vector<std::pair<std::string, Real>> factors_;
    bool known_ = false;
};

/**
 * @brief The `scales` block: the sizes by which a run divides its variables.
 *
 * The configuration keeps its own units. With the block, the solver works in variables
 * divided by these scales, and the run reports in the configuration's units again. Time is over
 * T = `length` / `velocity`, so the Poisson brackets keep their form (the Coriolis parameter
 * becomes f T) and one number is left, in the Hamiltonian (`plans/non-dimensional-models.md`).
 *
 * For the Hamiltonians `thermal-shallow-water` and `moist-thermal-shallow-water` the keys are `length`, `depth` and
 * `buoyancy` (required), and at most one of `velocity` and `froude`; the default velocity is
 * the wave speed sqrt(buoyancy depth), so that the Froude number is 1. The moist model also takes `mixing_ratio`,
 * the size of Qv / h, Qc / h and Qr / h (default: `q0` of the entropy).
 *
 * For `compressible-euler` they are `length`, `density` and `pressure` (required), at most one of `velocity`
 * (default sqrt(pressure / density)) and `mach` (that velocity over the sound speed at the density and
 * pressure given), and `temperature` (default velocity^2 / c_v, which makes the specific heat 1). Pressures and
 * energies per volume are over density velocity^2, entropies per mass over velocity^2 / temperature.
 *
 * For `maxwell` the key is `length`, and `permittivity` and `permeability` where the Hamiltonian's `epsilon` and `mu`
 * are profiles (default: their numbers). Optional are `electric_field` (default 1), `velocity` (default the light speed
 * of the two, 1 / sqrt(permittivity permeability)) and with an internal energy `temperature` (default its
 * reference temperature). B is over electric_field / velocity and mu over 1 / (permittivity velocity^2), so that the
 * magnetic energy has the factor beta^2, beta = (light speed) / velocity.
 *
 * A field the model does not know (a tracer) has scale 1. Other Hamiltonians do not support the block yet.
 */
class Scales {
public:
    /// @brief Read the `scales` block @p block of a run with the `model` block @p model on a mesh of dimension @p dim.
    /// @throws ConfigError on bad keys, or for a model without scaled variables.
    [[nodiscard]] static std::shared_ptr<const Scales> create(const Config& block, const Config& model, int dim);

    /// @brief The size of @p unit in the configuration's units. @throws Error for an unknown unit.
    [[nodiscard]] Real size(const Unit& unit) const;
    /**
     * @brief The factor of the potential energy in the scaled Hamiltonian,
     *        1 / Fr^2 = `buoyancy` `depth` / `velocity`^2 (1 for `compressible-euler` and `maxwell`, whose equation
     *        of state and permeability hold the factor).
     */
    [[nodiscard]] Real potential_factor() const noexcept { return potential_factor_; }
    /// @brief The scales and the dimensionless numbers by name, for run-metadata.yaml.
    [[nodiscard]] std::vector<std::pair<std::string, Real>> summary() const;

private:
    Scales() = default;
    static std::shared_ptr<const Scales> shallow_water(const Config& block, const Config& model, int dim, bool moist);
    static std::shared_ptr<const Scales> euler(const Config& block, const Config& model, int dim);
    static std::shared_ptr<const Scales> maxwell(const Config& block, const Config& model);
    [[nodiscard]] Real named(const std::string& name) const;
    std::vector<std::pair<std::string, Real>> units_;   // by the names that Unit uses
    std::vector<std::pair<std::string, Real>> summary_; // as given, and the numbers
    Real potential_factor_ = 1;
};

} // namespace gemina
