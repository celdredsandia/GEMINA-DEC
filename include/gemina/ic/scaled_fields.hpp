/**
 * @file scaled_fields.hpp
 * @brief Profiles and initial conditions of the configuration, read in the solver's scaled variables.
 */
#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "gemina/core/scales.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

/// @brief The profile f(L x) / s of a profile f in the configuration's units, with L the length scale and s a unit's size.
class ScaledField final : public ScalarField {
public:
    /// @brief @p field over @p size, at @p length times the point. @p field is held by reference.
    ScaledField(const ScalarField& field, Real length, Real size) : f_(&field), length_(length), size_(size) {}
    /// @brief As above, owning @p field.
    ScaledField(std::unique_ptr<ScalarField> field, Real length, Real size)
        : owned_(std::move(field)), f_(owned_.get()), length_(length), size_(size)
    {
    }
    [[nodiscard]] Real operator()(std::span<const Real> x) const override;
    [[nodiscard]] std::optional<ScalarJet> jet(std::span<const Real> x) const override;
    [[nodiscard]] bool constant() const override { return f_->constant(); }
    [[nodiscard]] bool piecewise_constant() const override { return f_->piecewise_constant(); }
    [[nodiscard]] std::vector<std::vector<Real>> interfaces() const override;

private:
    std::unique_ptr<ScalarField> owned_;
    const ScalarField* f_;
    Real length_, size_;
};

/**
 * @brief An initial condition in the configuration's units, read in scaled variables.
 *
 * Every field a(x, t) is given as a(L x, T t) over the size of its point value
 * (Unit::value() of its name), so initial conditions and exact solutions need no
 * scaled version of their own.
 */
class ScaledInitialCondition final : public InitialCondition {
public:
    /// @brief Wrap @p ic, which was built on DecContext::configured() of @p ctx.
    ScaledInitialCondition(std::unique_ptr<InitialCondition> ic, std::shared_ptr<const DecContext> ctx);
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    bool scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return ic_->has_exact_solution(); }
    [[nodiscard]] bool exact_in_medium() const override { return ic_->exact_in_medium(); }
    [[nodiscard]] int quadrature_order() const override { return ic_->quadrature_order(); }

private:
    [[nodiscard]] Real size(const std::string& name) const;
    std::unique_ptr<InitialCondition> ic_;
    std::shared_ptr<const DecContext> ctx_;
    Real length_, time_;
    mutable std::map<std::string, std::unique_ptr<ScaledField>> cache_;
};

/// @brief The registered initial condition @p name for a model on @p ctx: with scales, built in the
///        configuration's units and wrapped (ScaledInitialCondition). @p path is the config path of the name.
[[nodiscard]] std::unique_ptr<InitialCondition> make_initial_condition(const std::string& name, const std::string& path,
                                                                       const std::shared_ptr<const DecContext>& ctx,
                                                                       const Config& params);

/// @brief make_scalar_field() for a coefficient of a model on @p ctx whose values have the unit @p unit: with
///        scales, the profile is read in the configuration's units and scaled (ScaledField).
[[nodiscard]] std::unique_ptr<ScalarField> make_coefficient_field(const Config& spec, const DecContext& ctx, const Unit& unit);

} // namespace gemina
