/**
 * @file functional.hpp
 * @brief Functionals of the state: Hamiltonians and entropies.
 */
#pragma once

#include <optional>
#include <string>
#include <vector>

#include "gemina/core/errors.hpp"
#include "gemina/core/types.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

/**
 * @brief A functional F(x) of the state with its gradient in the dual spaces.
 *
 * The gradient g satisfies F(x + e d) = F(x) + e <d, g> + O(e^2), with <., .>
 * DecLib++'s topological pairing of each variable with its dual space, so a
 * bracket pairs gradients without a mass matrix.
 */
class Functional {
public:
    virtual ~Functional() = default;

    /// @brief True when every dimensional key and statistic is scaled (DecContext::scaled(), Unit), so that a
    ///        run may have a `scales` block. False by default: such a run then refuses the component.
    [[nodiscard]] virtual bool supports_scales() const { return false; }
    /// @brief Names of the state variables the functional reads.
    [[nodiscard]] virtual std::vector<std::string> required_variables() const = 0;

    /**
     * @brief Variables the functional introduces (a Hamiltonian's active
     *        quantities, such as h and S for shallow water). Empty by default.
     */
    [[nodiscard]] virtual std::vector<StateVariable> variables() const { return {}; }

    /// @brief Look up variable indices and build operators once the variable set is complete.
    virtual void bind(const VariableSet& vars) = 0;

    /**
     * @brief F(x), reduced over all ranks.
     *
     * By default the value of the expression() graph (a declib::ComposedFunctional built on first use
     * for the state's space); a functional without an expression overrides it.
     */
    [[nodiscard]] virtual Real value(const State& x) const;

    /// @brief Overwrite @p g with the gradient of F at @p x (zero in the components F does not read): by
    ///        default the reverse sweep of the expression() graph.
    virtual void gradient(const State& x, Gradient& g) const;

    /**
     * @brief F as a scalar expression of the state, or nothing when the
     *        functional has no expression graph (then value() and gradient()
     *        are its only definition).
     *
     * @p x holds one leaf per state variable, in VariableSet order. The
     * system builds a declib::ComposedFunctional from the expression once,
     * after bind(), and takes the gradient as its reverse sweep
     * (ComposedFunctional::gradient_expression()), inside the graphs of the
     * tendency; value() and gradient() evaluate the same graph. A functional
     * without an expression (empty by default) overrides value() and
     * gradient() instead.
     */
    [[nodiscard]] virtual std::optional<declib::ScalarExpr> expression(const StateExprs& x) const
    {
        (void)x;
        return std::nullopt;
    }

    /// @brief Polynomial degree of F in the state, or -1 if F is not polynomial.
    [[nodiscard]] virtual int polynomial_degree() const { return -1; }

    /// @brief Extra statistics (for example the parts of the energy).
    virtual void statistics(const State& x, StatsRow& row) const { (void)x, (void)row; }

private:
    /// The graph of expression() for the space of @p x (built on first use).
    const declib::ComposedFunctional& graph(const State& x) const;
    mutable std::shared_ptr<const declib::ComposedFunctional> graph_;
    mutable declib::MultiSpacePtr graph_space_;
};

/**
 * @brief The energy of a model.
 */
class Hamiltonian : public Functional {
public:
    /// @brief Largest characteristic speed, for CFL-based time steps.
    [[nodiscard]] virtual Real max_wavespeed(const State& x) const = 0;

    /// @brief The speed of its pressure waves in the cells as values on the space of the mass, or an empty expression if it has none.
    [[nodiscard]] virtual declib::Expr sound_speed(const StateExprs& x) const
    {
        (void)x;
        return {};
    }

    /// @brief Polynomial degree of H in the variables @p group, the others fixed, or -1 if it is no polynomial of them.
    [[nodiscard]] virtual int polynomial_degree_in(const std::vector<std::size_t>& group) const
    {
        (void)group;
        return polynomial_degree();
    }

    /**
     * @brief True when the gradient components of the variables in @p group
     *        depend only on those variables (H = H_1(group) + H_2(rest)).
     */
    [[nodiscard]] virtual bool separable(const std::vector<std::size_t>& group) const
    {
        (void)group;
        return false;
    }

    /**
     * @brief Overwrite the components of @p g listed in @p vars with the
     *        gradient of H at @p x. Other components are left unspecified.
     * The default computes the whole gradient.
     */
    virtual void partial_gradient(const State& x, const std::vector<std::size_t>& vars, Gradient& g) const
    {
        (void)vars;
        gradient(x, g);
    }

    /**
     * @brief Discretize state variable @p var from the physical fields of @p ic at time @p t.
     *
     * A Hamiltonian that owns a constitutive relation (D = epsilon E) turns the
     * IC's physical fields into its variables. Returns false for variables it
     * does not handle.
     */
    virtual bool discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const
    {
        (void)var, (void)ic, (void)t, (void)out;
        return false;
    }

    /// @brief The errors of the physical fields the energy defines (System::field_errors()). None by default.
    virtual void field_errors(const InitialCondition& ic, Real t, const State& x, StatsRow& row) const
    {
        (void)ic, (void)t, (void)x, (void)row;
    }

    /**
     * @brief Discretize the vector field @p f as a tendency of state variable @p var.
     *
     * For a source such as a current density in D_t. The components of D may hold other numbers than fluxes
     * (weighted integrals, for some Hodge stars), and a source has to hold the same ones. Returns false when the
     * variable holds fluxes, which the caller computes.
     */
    virtual bool discretize_source(std::size_t var, const InitialCondition::VectorFunction& f, declib::Form& out) const
    {
        (void)var, (void)f, (void)out;
        return false;
    }

    /**
     * @brief False for a variable whose exact solution the Hamiltonian
     *        cannot give even when the initial condition has one (such as an
     *        entropy density that the fields heat): exact states and errors
     *        leave it out. True by default.
     */
    [[nodiscard]] virtual bool exact_variable(std::size_t var) const
    {
        (void)var;
        return true;
    }

    /// @brief True when restore_local_energy() is available: H is a sum of cell energies and has an
    ///        entropy density to shift.
    [[nodiscard]] virtual bool has_local_energy() const { return false; }

    /**
     * @brief Shift the entropy density of @p x in every cell so that the
     *        cell's energy is H_c(x0) + <g, x - x0>_c, the energy that a
     *        tendency paired with the gradient @p g gives the cell.
     *
     * For g the average of grad H along the segment from @p x0 to @p x the
     * relation holds as it stands, so this changes nothing at the fixed
     * point of an energy-conserving step. Inside the iteration for that
     * step it replaces the entropy that the lagged gradient predicts with
     * the one the cell's energy balance gives, a scalar equation per cell
     * that uses values of H only. The other variables are not touched.
     * Returns the entropy scale of the energy balance: the 2-norm over
     * the cells of the size of the terms of a cell's balance divided by
     * dH/ds. An entropy is known from an energy to a relative tolerance
     * times this scale only, which is far more than that tolerance times
     * the entropy where the thermal energy is a small part of the
     * balance. The default throws (see has_local_energy()).
     * @throws Error if a cell has no state with the required energy.
     */
    virtual Real restore_local_energy(const State& x0, const Gradient& g, State& x) const
    {
        (void)x0, (void)g, (void)x;
        throw Error("this Hamiltonian has no local energy balance to restore");
    }

    /// @brief True when close_energy() is available.
    [[nodiscard]] virtual bool can_close_energy() const { return false; }
    /**
     * @brief Change H(x) by @p change through one factor on the velocity or
     *        momentum of @p x, whose kinetic energy is quadratic in it. The
     *        densities do not change.
     *
     * Returns the factor less 1. Leaves @p x as it is, and returns 0, where
     * the kinetic energy is below round-off of @p scale, the size of H. The
     * default throws (see can_close_energy()).
     * @throws Error if the kinetic energy is less than what has to be taken from it.
     */
    virtual Real close_energy(Real change, Real scale, State& x) const
    {
        (void)change, (void)scale, (void)x;
        throw Error("this Hamiltonian has no kinetic energy to close an energy balance with");
    }

    /// @brief Whether close_energy() moves @p x: its kinetic energy is not below round-off of @p scale.
    [[nodiscard]] virtual bool closes_energy(Real scale, const State& x) const
    {
        (void)scale, (void)x;
        return can_close_energy();
    }
    /// @brief The state after close_energy() where closes_energy() holds, as expressions of the change of H and the
    ///        state @p x, with an empty entry for a variable that does not change.
    [[nodiscard]] virtual StateExprs closure_expression(const declib::ScalarExpr& change, const StateExprs& x) const
    {
        (void)change;
        return StateExprs(x.size());
    }

    /**
     * @brief True if H and its gradient can be evaluated at @p x (for
     *        instance, every density is positive), decided for all ranks
     *        together. An iteration that extrapolates from earlier iterates
     *        (EnergyConserving's Anderson acceleration) asks this before it
     *        evaluates the model at such a state. True by default.
     */
    [[nodiscard]] virtual bool admissible(const State& x) const
    {
        (void)x;
        return true;
    }

    /**
     * @brief Fill @p w with weights 1 / q^2, q the size of each entry of
     *        the state near @p x, so that sum w d^2 measures a change d of
     *        the state without units. Used for the least-squares problems of
     *        an accelerated iteration; the default is 1 everywhere.
     */
    virtual void state_weights(const State& x, State& w) const
    {
        (void)x;
        w.fill(1);
    }

    /**
     * @brief Project the components of @p v listed in @p vars onto the
     *        constrained subspace of a boundary condition the Hamiltonian owns.
     *
     * @p v is a state, a tendency or a gradient (the constraint zeroes the
     * same degrees of freedom of a variable and of its gradient). The system
     * applies it to the initial state and to every tendency and gradient, so
     * the bracket acts as P J P and stays skew. The default does nothing.
     */
    virtual void constrain(declib::MultiForm& v, const std::vector<std::size_t>& vars) const { (void)v, (void)vars; }

    /// @brief True when constrain() changes anything (after bind()). False by default.
    [[nodiscard]] virtual bool has_constraint() const { return false; }

    /**
     * @brief constrain() as expressions: @p v (one entry per state
     *        variable, each in the space of its variable) with the entries
     *        @p vars projected, or an empty list when the constraint has no
     *        expression graph (the system then applies constrain() as one
     *        hand-written node). Entries not in @p vars are returned as they
     *        are. Empty by default.
     */
    [[nodiscard]] virtual std::vector<declib::Expr> constraint_expression(const StateExprs& v,
                                                                          const std::vector<std::size_t>& vars) const
    {
        (void)v, (void)vars;
        return {};
    }
};

/// @brief The entropy of a model with metric brackets.
class Entropy : public Functional {
public:
    /// @brief The unit of S, for the statistics of a run with scales. Unknown by default.
    [[nodiscard]] virtual Unit unit() const { return {}; }
    /**
     * @brief Called before bind() with the model's energy (bound), for an
     *        entropy that shares constants with it. The default ignores it.
     */
    virtual void bind_energy(const Hamiltonian& H) { (void)H; }
};

} // namespace gemina
