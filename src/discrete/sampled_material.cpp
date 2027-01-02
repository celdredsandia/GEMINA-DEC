#include "gemina/discrete/sampled_material.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

namespace gemina {

std::function<Real(std::span<const Real>)> sampled_function(const DecContext& ctx, std::function<Real(std::span<const Real>)> f, InterfaceMean mean)
{
    if (!ctx.keeps_box()) return f;
    const std::vector<Real> low = ctx.origin(), length = ctx.lengths();
    const std::vector<bool> periodic(ctx.periodic().begin(), ctx.periodic().end());
    return [=, f = std::move(f)](std::span<const Real> x) {
        Real sum = 0;
        for (int corner = 0; corner < 8; ++corner) {
            std::array<Real, 3> y{};
            for (std::size_t a = 0; a < 3; ++a) {
                const Real hair = 1e-9 * length[a];
                y[a] = x[a] + ((corner >> a) & 1 ? hair : -hair);
                if (periodic[a]) y[a] -= length[a] * std::floor((y[a] - low[a]) / length[a]);
                else y[a] = std::clamp(y[a], low[a] + hair, low[a] + length[a] - hair);
            }
            const Real value = f(y);
            sum += mean == InterfaceMean::Arithmetic ? value : 1 / value;
        }
        return mean == InterfaceMean::Arithmetic ? sum / 8 : 8 / sum;
    };
}

declib::MaterialPtr sampled_material(const DecContext& ctx, std::function<Real(std::span<const Real>)> f, InterfaceMean mean)
{
    return declib::Material::from_function(ctx.manifold().geometry_ptr(), [f = sampled_function(ctx, std::move(f), mean)](std::span<const Real> x, std::span<Real> v) { v[0] = f(x); });
}

} // namespace gemina
