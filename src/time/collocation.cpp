#include "gemina/time/collocation.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace gemina {

QuadratureRule gauss_legendre(int q)
{
    if (q < 1) throw std::invalid_argument("gauss_legendre: q must be at least 1");
    QuadratureRule r;
    for (int i = 1; i <= q; ++i) {
        // Newton on P_q(x) in [-1, 1].
        Real x = std::cos(std::numbers::pi * (i - 0.25) / (q + 0.5));
        Real dp = 0;
        for (int it = 0; it < 100; ++it) {
            Real p0 = 1, p1 = x;
            for (int k = 2; k <= q; ++k) {
                const Real p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            dp = q * (x * p1 - p0) / (x * x - 1);
            const Real dx = p1 / dp;
            x -= dx;
            if (std::abs(dx) < 1e-16) break;
        }
        // Recompute the derivative at the converged root.
        Real p0 = 1, p1 = x;
        for (int k = 2; k <= q; ++k) {
            const Real p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k;
            p0 = p1;
            p1 = p2;
        }
        dp = q == 1 ? 1 : q * (x * p1 - p0) / (x * x - 1);
        const Real w = 2 / ((1 - x * x) * dp * dp);
        r.nodes.push_back(0.5 * (1 - x)); // ascending on [0, 1]
        r.weights.push_back(0.5 * w);
    }
    return r;
}

QuadratureRule gauss_lobatto(int q)
{
    QuadratureRule r;
    switch (q) {
    case 2: r = {{0.0, 1.0}, {0.5, 0.5}}; break;
    case 3: r = {{0.0, 0.5, 1.0}, {1.0 / 6, 2.0 / 3, 1.0 / 6}}; break;
    case 4: {
        const Real a = 0.5 * (1 - 1 / std::sqrt(5.0));
        r = {{0.0, a, 1 - a, 1.0}, {1.0 / 12, 5.0 / 12, 5.0 / 12, 1.0 / 12}};
        break;
    }
    case 5: {
        const Real a = 0.5 * (1 - std::sqrt(3.0 / 7.0));
        r = {{0.0, a, 0.5, 1 - a, 1.0}, {1.0 / 20, 49.0 / 180, 16.0 / 45, 49.0 / 180, 1.0 / 20}};
        break;
    }
    default: throw std::invalid_argument("gauss_lobatto: q must be 2 to 5");
    }
    return r;
}

LagrangeBasis::LagrangeBasis(std::vector<Real> nodes) : nodes_(std::move(nodes))
{
    const std::size_t s = nodes_.size();
    for (std::size_t j = 0; j < s; ++j) {
        std::vector<Real> c{1.0};
        for (std::size_t m = 0; m < s; ++m) {
            if (m == j) continue;
            const Real den = nodes_[j] - nodes_[m];
            std::vector<Real> next(c.size() + 1, 0.0);
            for (std::size_t k = 0; k < c.size(); ++k) {
                next[k + 1] += c[k] / den;
                next[k] -= c[k] * nodes_[m] / den;
            }
            c = std::move(next);
        }
        coeffs_.push_back(std::move(c));
    }
}

Real LagrangeBasis::value(std::size_t j, Real tau) const
{
    Real v = 0;
    const auto& c = coeffs_.at(j);
    for (std::size_t k = c.size(); k-- > 0;) v = v * tau + c[k];
    return v;
}

Real LagrangeBasis::integral(std::size_t j, Real tau) const
{
    Real v = 0;
    const auto& c = coeffs_.at(j);
    for (std::size_t k = c.size(); k-- > 0;) v = v * tau + c[k] / static_cast<Real>(k + 1);
    return v * tau;
}

} // namespace gemina
