/**
 * @file initial_condition.hpp
 * @brief Initial conditions: pointwise physical fields that a model turns into its prognostic forms.
 */
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <string>

#include "gemina/core/config.hpp"
#include "gemina/core/registry.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/manufactured_form.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

struct FormProfile;

/**
 * @brief Pointwise physical fields for a model to discretize.
 *
 * An initial condition knows fields by name (a tracer `q`, the electric
 * field `E`, the magnetic intensity `H`); the model asks for the fields it
 * needs and maps them to its forms with the de Rham maps of DecLib++. An
 * initial condition with an exact solution gives its fields at every time.
 */
class InitialCondition {
public:
    /// @brief A vector field: fills the components at a point.
    using VectorFunction = std::function<void(std::span<const Real> x, std::span<Scalar> v)>;
    /// @brief A scalar field: the value at a point.
    using ScalarFunction = std::function<Real(std::span<const Real> x)>;

    virtual ~InitialCondition() = default;

    /// @brief The scalar profile of field @p name, or null if this IC does not define it.
    [[nodiscard]] virtual const ScalarField* scalar(const std::string& name) const
    {
        (void)name;
        return nullptr;
    }

    /**
     * @brief The k-form profile of field @p name (any degree and bundle; see FormFields), or null if
     *        this IC does not define one. Models that advect forms ask for it before scalar().
     */
    [[nodiscard]] virtual const FormProfile* form(const std::string& name) const
    {
        (void)name;
        return nullptr;
    }

    /**
     * @brief The vector field @p name at time @p t.
     * @return False if this IC does not define the field. At t > 0 the field
     *         is only meaningful when has_exact_solution() is true.
     */
    virtual bool vector_field(const std::string& name, Real t, VectorFunction& f) const
    {
        (void)name, (void)t, (void)f;
        return false;
    }

    /**
     * @brief The scalar field @p name at time @p t.
     *
     * The default gives scalar() at t = 0 and nothing later; initial
     * conditions with an exact solution override it.
     * @return False if the field is not defined at @p t.
     */
    virtual bool scalar_at(const std::string& name, Real t, ScalarFunction& f) const
    {
        if (t > 0) return false;
        const ScalarField* s = scalar(name);
        if (!s) return false;
        f = [s](std::span<const Real> x) { return (*s)(x); };
        return true;
    }

    /// @brief True when the fields at t > 0 are the exact solution of the model.
    [[nodiscard]] virtual bool has_exact_solution() const { return false; }

    /**
     * @brief True when the exact solution holds in the model's spatially
     *        varying medium too (a layered dielectric whose layers the
     *        initial condition knows). Models whose exact solutions assume a
     *        uniform medium ask this before they use one in a varying medium.
     */
    [[nodiscard]] virtual bool exact_in_medium() const { return false; }

    /**
     * @brief The polynomial degree that the integrals of the fields over cells are exact for. The default is that of
     *        DecLib++; fields that solve the discrete equations exactly ask for kExactIntegrals.
     */
    [[nodiscard]] virtual int quadrature_order() const { return declib::Quadrature{}.order; }
    /// @brief Gauss points enough for round-off with a few cells per wavelength.
    static constexpr int kExactIntegrals = 12;

    /**
     * @brief The exact steady \f$k\f$-form of a Hodge Laplacian problem in the mesh's box (its
     *        traces are the boundary data and its Laplacian the source), or nothing if this IC
     *        has none for @p degree.
     */
    [[nodiscard]] virtual std::optional<ManufacturedForm> manufactured_form(int degree) const
    {
        (void)degree;
        return std::nullopt;
    }

    /**
     * @brief When manufactured_form(@p degree) is an eigenform of the box's Hodge Laplacian with
     *        homogeneous traces, its eigenvalue \f$\lambda\f$: the heat flow without a source then
     *        decays it as \f$e^{-\lambda t}\f$. Nothing otherwise.
     */
    [[nodiscard]] virtual std::optional<Real> manufactured_eigenvalue(int degree) const
    {
        (void)degree;
        return std::nullopt;
    }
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
