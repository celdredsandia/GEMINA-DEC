/**
 * @file form_fields.hpp
 * @brief The `form-fields` initial condition: k-forms of any degree and bundle from scalar profiles.
 */
#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "gemina/ic/initial_condition.hpp"

namespace gemina {

/// @brief The increasing index sets of size @p k in \f$\{0, \dots, n-1\}\f$, in lexicographic order.
[[nodiscard]] std::vector<std::vector<int>> index_sets(int n, int k);

/**
 * @brief A k-form given by scalar profiles: fiber component c is
 *        \f$f_c(x) \sum_I a_{c,I}\, dx^I\f$.
 *
 * One part per fiber component (one for scalar forms). The coefficients
 * \f$a_{c,I}\f$ are constants, one per basis k-form in the order of
 * index_sets(); an empty list means all 1.
 */
struct FormProfile {
    /// @brief One fiber component.
    struct Part {
        std::shared_ptr<const ScalarField> shape; ///< The profile \f$f_c\f$.
        std::vector<Real> components;             ///< The coefficients \f$a_{c,I}\f$; empty means all 1.
    };
    std::vector<Part> parts; ///< One per fiber component.
    bool potential = false;  ///< The parts are those of a (k-1)-form \f$\psi\f$, and the k-form is \f$d\psi\f$.

    /**
     * @brief The coefficients of part @p c, resolved for k-forms in dimension @p dim.
     * @throws ConfigError (at @p path) if their number is not the number of basis k-forms.
     */
    [[nodiscard]] std::vector<Real> coefficients(std::size_t c, int dim, int degree, const std::string& path = "") const;

    /// @brief The components of the form in the basis \f$dx^I\f$ (declib::FormFunction order: I r + c).
    [[nodiscard]] declib::FormFunction function(const declib::FormType& type, int dim, const std::string& path = "") const;
};

/// @brief How the components of a FormFunction for forms of @p type are read: as 1-form proxies for 1-forms in 2D, otherwise as coefficients.
[[nodiscard]] declib::FieldKind components_kind(const declib::FormType& type, int dim);

/// @brief The components of a form as a function, for forms of the type given (the form itself, or its potential).
using FormFunctionOfType = std::function<declib::FormFunction(const declib::FormType&)>;
/**
 * @brief Fill @p form with the de Rham map of @p f, or with d of the de Rham map of the potential @p f.
 *
 * The second is the de Rham map of \f$d\psi\f$ too, with a discrete exterior derivative that is zero to
 * round-off whatever the quadrature. A form with cut cells at a boundary takes the potential there as natural data.
 * @throws declib::TypeError for the potential of a 0-form or of a form in a tangent or cotangent bundle.
 */
void discretize_function(const FormFunctionOfType& f, bool potential, declib::Form& form, declib::Quadrature quad);

/**
 * @brief Fill @p form with the de Rham map of @p profile (sixth-order quadrature).
 * @throws ConfigError (at @p path) if the profile has the wrong number of fiber components or coefficients.
 */
void discretize_form(const FormProfile& profile, declib::Form& form, const std::string& path = "");

/**
 * @brief `form-fields`: one FormProfile per field.
 *
 * `params` maps field names (or `default`) to a profile block with the keys
 * of make_scalar_field() plus `components` (the coefficients on the basis
 * k-forms, default all 1), or to a block `{fiber: [...]}` with one such
 * profile per fiber component of a bundle-valued form. A scalar entry
 * without `components` is also a ScalarField, so models that ask for
 * scalar() fields read it like `tracer-fields`. A block `{potential: {...}}` with either
 * kind of profile inside gives the exterior derivative of that (k-1)-form.
 *
 * ```yaml
 * initial-conditions:
 *   name: form-fields
 *   params:
 *     alpha: {shape: gaussian, width: 0.1, components: [1, 0]}   # a 1-form in 2D
 *     v:                                                          # a vector-valued 0-form
 *       fiber:
 *         - {shape: gaussian, width: 0.1}
 *         - {shape: constant, value: 0}
 * ```
 */
class FormFields final : public InitialCondition {
public:
    /// @brief Build from the `params` block.
    FormFields(std::shared_ptr<const DecContext> ctx, const Config& params);
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    [[nodiscard]] const FormProfile* form(const std::string& name) const override;

private:
    [[nodiscard]] const FormProfile* find(const std::string& name) const;

    std::map<std::string, FormProfile> forms_;
    std::map<std::string, bool> plain_; // a single part without components
};

} // namespace gemina
