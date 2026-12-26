/**
 * @file velocity_jumps.hpp
 * @brief The jumps of a cell value to the neighbours, for speeds that do not depend on the frame (internal).
 */
#pragma once

#include <array>
#include <memory>
#include <vector>

#include "declib/declib.hpp"

namespace gemina::detail {

/// Per cell the mean of the two squared jumps to the neighbours along @p axis (@p periodic: that axis is); a neighbour
/// beyond a boundary counts as equal. Summed over the axes and the components of u and added to c^2: the square of a
/// wave speed that is the same in every frame moving with a constant velocity.
inline std::shared_ptr<const declib::StencilOperator> mean_squared_jump(const declib::SpacePtr& C, int axis, bool periodic)
{
    std::array<int, 3> up{0, 0, 0}, down{0, 0, 0};
    up[static_cast<std::size_t>(axis)] = 1;
    down[static_cast<std::size_t>(axis)] = -1;
    // (Coefficient 0 is 1 in every cell, and read as 0 beyond a boundary.)
    std::vector<std::shared_ptr<const declib::Form>> ones;
    if (!periodic) ones.push_back(std::make_shared<const declib::Form>(declib::valuewise::constant(C, 1)));
    return declib::StencilOperator::create(
        {C}, C,
        [up, down, periodic](declib::Stencil& s) {
            for (const unsigned cell : s.range_strata()) {
                const auto jump = [&](const std::array<int, 3>& to) {
                    const auto d = s.read(0, cell, to) - s.read(0, cell);
                    return periodic ? d : declib::stencil_math::select(s.coefficient(0, cell, to) - 0.5, d, s.constant(0));
                };
                const auto p = jump(up), q = jump(down);
                s.assign(cell, 0.5 * (p * p + q * q));
            }
        },
        "mean squared jump", ones);
}

} // namespace gemina::detail
