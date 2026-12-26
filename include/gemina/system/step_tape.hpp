/**
 * @file step_tape.hpp
 * @brief The record of time steps, and their derivatives forward and backward.
 */
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <utility>
#include <variant>
#include <vector>

#include <declib/operators/composed.hpp>

#include "gemina/core/types.hpp"

namespace gemina {

/**
 * @brief The operations of one or more time steps in the order in which they ran, with the values that the nonlinear ones
 *        read, and the derivative of the final state with respect to the first one.
 *
 * @code
 * StepTape tape;
 * tape.start(x);
 * integrator.record(&tape);
 * for (int n = 0; n < steps; ++n) integrator.step(system, x, n * dt, dt);
 * integrator.record(nullptr);
 * State dx = tape.tangent(v);   // d x_n / d x_0 [v]
 * State g = tape.adjoint(w);    // (d x_n / d x_0)^T w
 * @endcode
 *
 * There are two operations: a linear combination of forms, and an expression graph (declib::ComposedOperator), whose
 * derivatives DecLib++ makes. So the derivative is that of the steps as they ran, with the number of sweeps, the donor-cell
 * substeps and the energy closure that they had. Switches (limiters, upwind sides) give the derivative of the active branch
 * (declib::Linearization::Piecewise). The size of the step and the coefficients of the model are constants.
 *
 * A form is known by its address, and a form that no operation has written is a constant. The forms must therefore stay
 * where they are while the tape records. A form that was changed outside the tape is found when an operation reads it.
 *
 * Covectors, such as the argument and the result of adjoint(), are coefficient vectors: the sum over all coefficients of
 * w times dx equals that of g times v.
 */
class StepTape {
public:
    StepTape() = default;
    StepTape(const StepTape&) = delete;
    StepTape& operator=(const StepTape&) = delete;

    /// @brief Forget everything and make @p x the state to differentiate in; the steps to record must change this object.
    void start(const State& x);
    /// @brief The number of operations.
    [[nodiscard]] std::size_t size() const noexcept { return operations_.size(); }

    /// @brief The derivative of the state after the recorded steps in the direction @p v of the first state.
    [[nodiscard]] State tangent(const State& v) const;
    /// @brief The transposed derivative applied to the covector @p w of the state after the recorded steps.
    [[nodiscard]] State adjoint(const State& w) const;

    /// @name For integrators and systems
    /// @{
    /// @brief @p y = @p keep @p y + @p a @p x, and record it.
    void combine(Real keep, declib::Form& y, Real a, const declib::Form& x);
    /// @brief @p y = @p values, recorded as @p y = @p x, which is the same up to round-off.
    void copy(declib::Form& y, const declib::Form& x, const declib::Form& values);
    /// @brief @p y = 0, and record it.
    void clear(declib::Form& y);
    /**
     * @brief @p out = @p G(@p in), and record it.
     * @param run Evaluates it in place of G.apply(), with the same result up to round-off. The forms of @p out may be among those of @p in.
     * @throws Error if a node of @p G has no derivative.
     */
    void apply(const declib::ComposedOperator& G, const std::vector<const declib::Form*>& in,
               const std::vector<declib::Form*>& out, const std::function<void()>& run = {});
    /// @}

private:
    struct Combination {
        declib::Form* y;
        const declib::Form* x; // null for none
        Real keep, a;
    };
    struct Graph {
        declib::ComposedPtr op;
        std::shared_ptr<declib::MultiForm> at;
        std::vector<const declib::Form*> in; // null for a constant
        std::vector<const declib::Form*> out;
    };
    /// Whether @p f is not a constant. @throws Error if it was changed since the tape saw it.
    [[nodiscard]] bool reads(const declib::Form& f) const;
    void wrote(const declib::Form& f) { states_[&f] = f.state(); }

    declib::MultiSpacePtr space_;
    std::vector<const declib::Form*> state_;
    std::vector<std::variant<Combination, Graph>> operations_;
    std::map<const declib::Form*, PetscObjectState> states_;
    std::map<const declib::ComposedOperator*, bool> checked_;
};

/// @brief @p y = @p x, recorded if @p tape is not null.
void assign(StepTape* tape, declib::MultiForm& y, const declib::MultiForm& x);
/// @brief @p y += @p a @p x, recorded if @p tape is not null.
void axpy(StepTape* tape, declib::MultiForm& y, Real a, const declib::MultiForm& x);
/// @brief @p y = 0, recorded if @p tape is not null.
void clear(StepTape* tape, declib::MultiForm& y);

} // namespace gemina
