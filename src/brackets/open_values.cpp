#include "open_values.hpp"

#include <array>

#include <petscvec.h>

namespace gemina::detail {

OpenValues::OpenValues(const declib::SpacePtr& V, const declib::Form& cell_volumes, int axis, bool low)
{
    declib::ComposedOptions kernels; // kernels of their own also with -declib_kernels pernode, as in OpenWaves
    kernels.evaluation = declib::Evaluation::Compiled;
    const auto n = static_cast<int>(V->local_size() / cell_volumes.space().local_size());
    const auto volume = std::make_shared<declib::Form>(cell_volumes.copy());
    const auto inverse = std::make_shared<declib::Form>(cell_volumes.copy());
    VecReciprocal(inverse->global_vec());
    const std::vector<std::shared_ptr<const declib::Form>> geometry{volume, inverse};
    const auto at = [axis, low](int steps) {
        std::array<int, 3> o{0, 0, 0};
        o[static_cast<std::size_t>(axis)] = low ? steps : -steps;
        return o;
    };
    leaves_ = declib::StencilOperator::create({V}, V, [n, at](declib::Stencil& s) {
        namespace sm = declib::stencil_math;
        for (const unsigned cell : s.range_strata())
            for (int b = 0; b < n; ++b) {
                const auto p = [&](int k) { return s.read(0, cell, at(k), b) * s.coefficient(1, cell, at(k)); };
                const auto zero = s.constant(0);
                const auto p0 = p(0), p1 = p(1), d1 = p0 - p1, d2 = p1 - p(2), slope = (5.0 / 3) * d1 - (2.0 / 3) * d2;
                const auto rise = sm::max(zero, sm::min(sm::min(2.0 * d1, 2.0 * d2), slope));
                const auto fall = sm::min(zero, sm::max(sm::max(2.0 * d1, 2.0 * d2), slope));
                s.assign(cell, s.coefficient(0, cell, at(0)) * (p0 + sm::max(0.5 * (rise + fall), -0.5 * sm::abs(p0))), b);
            }
    }, "values in the faces of an open side", geometry, kernels);
    enters_ = declib::StencilOperator::create({V, V}, V, [n, at](declib::Stencil& s) {
        for (const unsigned cell : s.range_strata())
            for (int b = 0; b < n; ++b) {
                const auto p0 = s.read(1, cell, at(0), b), p1 = s.read(1, cell, at(1), b) * s.coefficient(1, cell, at(1)) * s.coefficient(0, cell, at(0));
                s.assign(cell, (1.0 / 3) * s.read(0, cell, at(0), b) + (5.0 / 6) * p0 - (1.0 / 6) * p1, b);
            }
    }, "exterior values in the faces of an open side", geometry, kernels);
}

} // namespace gemina::detail
