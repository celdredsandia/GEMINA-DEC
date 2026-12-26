/**
 * @file bracket_geometry.hpp
 * @brief Building blocks that the metric brackets share (internal): the entry formulas and the wave speed of a cell.
 */
#pragma once

#include <cmath>
#include <string>

#include "../discrete/entry_formulas.hpp"
#include "gemina/core/dual.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/core/types.hpp"

namespace gemina::detail {

/// The wave speed |u| + c of a cell from u (n values) and c^2; throws where the temperature (the last input) is not
/// positive, with a message that starts with the bracket's name.
struct WaveSpeedKernel {
    int n = 1;
    const char* bracket = "";

    template <class S>
    void operator()(const S* in, S* out) const
    {
        using std::sqrt;
        const Real T = value(in[n + 1]);
        if (!(T > 0)) throw Error(std::string(bracket) + ": nonpositive temperature " + std::to_string(T));
        S u2 = 0;
        for (int a = 0; a < n; ++a) u2 += in[a] * in[a];
        // (At rest |u| has no derivative: 0 is the mean of its one-sided ones.)
        out[0] = (value(u2) > 0 ? sqrt(u2) : S(0)) + (value(in[n]) > 0 ? sqrt(in[n]) : S(0));
    }
};

} // namespace gemina::detail
