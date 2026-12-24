/**
 * @file output_frame.hpp
 * @brief The units in which a run writes its results.
 */
#pragma once

#include <memory>

#include "gemina/core/scales.hpp"
#include "gemina/core/types.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

/**
 * @brief Turns what the solver holds into what the run writes.
 *
 * Without a `scales` block, and with `output.units: scaled`, everything is written as the
 * solver holds it. Otherwise (`output.units: physical`, the default) statistics are multiplied
 * by the size of their unit, and fields are copied to the mesh in the configuration's units and
 * multiplied by the size of their values, so that files look like those of the unscaled run.
 */
class OutputFrame {
public:
    /// @brief For the variables @p vars of a run; @p scaled for `output.units: scaled`.
    OutputFrame(const VariableSet& vars, bool scaled);

    /// @brief True when results change on the way out.
    [[nodiscard]] bool converts() const noexcept { return converted_ != nullptr; }
    /// @brief The variables on the mesh that is written.
    [[nodiscard]] const VariableSet& variables() const noexcept { return converted_ ? *converted_ : vars_; }
    /// @brief @p x as it is written: @p x itself, or a copy that is valid until the next call.
    [[nodiscard]] const State& state(const State& x);
    /// @brief The field @p f, whose values have the unit @p unit, as it is written.
    [[nodiscard]] declib::Form field(const declib::Form& f, const Unit& unit) const;
    /// @brief @p row as it is written. @throws Error naming a statistic without a unit.
    [[nodiscard]] StatsRow row(const StatsRow& row) const;

private:
    const VariableSet& vars_;
    std::unique_ptr<VariableSet> converted_; // on DecContext::configured(), or null
    std::unique_ptr<State> buffer_;
};

} // namespace gemina
