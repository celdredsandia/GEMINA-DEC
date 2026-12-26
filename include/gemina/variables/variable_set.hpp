/**
 * @file variable_set.hpp
 * @brief Prognostic variables and their DecLib++ form types (DIMSWE's FormVariable and FormVariableSet).
 */
#pragma once

#include <string>
#include <vector>

#include "gemina/core/scales.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"

namespace gemina {

/// @brief What a variable does in the bracket structure.
enum class Role {
    Momentum, ///< The momentum-like variable of a Poisson bracket (v for CF, m for LP).
    Active,   ///< An advected quantity that the Hamiltonian depends on (h, rho, S, s, B).
    Inactive, ///< A passive tracer: advected, absent from the Hamiltonian.
    Field,    ///< A field of a non-advective bracket (Maxwell D and B).
    Diagnostic ///< An accumulator that a forcing integrates (no bracket or functional reads it).
};

/// @brief "momentum", "active", "inactive", "field" or "diagnostic".
std::string to_string(Role role);

/// @brief One prognostic variable.
struct StateVariable {
    std::string name;       ///< Name in YAML, output files and statistics ("v", "m", "h", "q").
    declib::FormType type;  ///< Degree, orientation and bundle.
    Role role = Role::Inactive;
    std::string dH_name;    ///< Name of its functional derivative (empty for inactive variables).
    std::string dS_name;    ///< Name of its entropy derivative, if any.
    /// A form on the boundary of the domain (declib::BoundaryFormSpace) of the given degree and orientation:
    /// one value per boundary cell. Functionals do not depend on it, and it has no error norms.
    bool boundary = false;
};

/// @brief A field computed from the state for output, with the unit of its values (Unit).
struct DiagnosticField {
    std::string name;
    declib::Form form;
    Unit unit;
};

/// @brief The unit of the coefficients of @p v: the integrals over k-cells of a field with the values Unit::value().
[[nodiscard]] Unit coefficient_unit(const StateVariable& v);

/**
 * @brief The ordered variables of a model, and the product spaces they live in.
 *
 * The state is one declib::MultiForm over the variables' spaces (one PETSc
 * vector, zero-copy component views), and gradients live in the dual spaces,
 * so a bracket pairs two dual-space forms without a mass matrix.
 */
class VariableSet {
public:
    /// @brief An empty set on @p ctx.
    explicit VariableSet(std::shared_ptr<const DecContext> ctx);

    /// @brief Append @p v. @throws ConfigError if its name is taken or its degree is out of range.
    void add(StateVariable v, const std::string& config_path = "");

    /// @brief Number of variables.
    [[nodiscard]] std::size_t size() const noexcept { return vars_.size(); }
    /// @brief Variable @p i.
    [[nodiscard]] const StateVariable& operator[](std::size_t i) const { return vars_.at(i); }
    /// @brief All variables in order.
    [[nodiscard]] const std::vector<StateVariable>& all() const noexcept { return vars_; }
    /// @brief Index of the variable named @p name. @throws Error if there is none.
    [[nodiscard]] std::size_t index(const std::string& name) const;
    /// @brief True if a variable is named @p name.
    [[nodiscard]] bool contains(const std::string& name) const;

    /// @brief The space of variable @p i: forms of its type on the domain, or on the boundary.
    [[nodiscard]] declib::SpacePtr space(std::size_t i) const;
    /// @brief The space of variable @p name.
    [[nodiscard]] declib::SpacePtr space(const std::string& name) const;
    /// @brief The dual space (derivatives) of variable @p name.
    [[nodiscard]] declib::SpacePtr dual_space(const std::string& name) const;

    /// @brief The product space of the state. Built on first use; add() afterwards throws.
    [[nodiscard]] const declib::MultiSpacePtr& state_space() const;
    /// @brief The product of the dual spaces.
    [[nodiscard]] const declib::MultiSpacePtr& gradient_space() const;
    /// @brief A zero state.
    [[nodiscard]] State make_state() const;
    /// @brief A zero gradient.
    [[nodiscard]] Gradient make_gradient() const;

    /// @brief The discrete context.
    [[nodiscard]] const DecContext& context() const noexcept { return *ctx_; }

private:
    std::shared_ptr<const DecContext> ctx_;
    std::vector<StateVariable> vars_;
    mutable declib::MultiSpacePtr state_space_, gradient_space_;
};

} // namespace gemina
