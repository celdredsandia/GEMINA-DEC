/**
 * @file bracket_geometry.hpp
 * @brief Building blocks that the metric brackets share (internal): the entry formulas and the wave speed of a cell.
 */
#pragma once

#include <memory>
#include <string>
#include <utility>

#include "../discrete/entry_formulas.hpp"
#include "gemina/core/types.hpp"
#include "gemina/system/kernel_functions.hpp"

namespace gemina::detail {

/// kernels::WaveSpeed for the bracket @p bracket, whose name starts its message.
inline std::shared_ptr<const declib::PointFunction> wave_speed(const std::string& bracket, int n)
{
    KernelOptions o;
    o.message = [n](int, const Real* in) { return "nonpositive temperature " + std::to_string(in[n + 1]); };
    return kernel_function<kernels::WaveSpeed>(bracket, n, std::move(o));
}

} // namespace gemina::detail
