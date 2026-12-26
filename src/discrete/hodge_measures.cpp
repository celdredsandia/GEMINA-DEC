#include "gemina/discrete/hodge_measures.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

Real dot(const declib::Form& a, const declib::Form& b)
{
    PetscScalar d = 0;
    if (VecDot(a.global_vec(), b.global_vec(), &d)) throw Error("Hodge measures: PETSc error in VecDot");
    return PetscRealPart(d);
}

} // namespace

Real CommonNorm::operator()(const declib::Form& e) const { return std::sqrt(std::max<Real>(0, dot(e, (*mass_)(e)))); }

std::pair<std::vector<Real>, std::vector<std::vector<Real>>> symmetric_eigen(int n, std::vector<Real> a)
{
    const auto at = [n](int i, int j) { return static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + static_cast<std::size_t>(j); };
    if (a.size() != static_cast<std::size_t>(n) * static_cast<std::size_t>(n)) throw Error("symmetric_eigen: wrong size");
    std::vector<Real> v(a.size(), 0);
    for (int i = 0; i < n; ++i) v[at(i, i)] = 1;
    Real norm = 0;
    for (const Real x : a) norm += x * x;
    for (int sweep = 0; sweep < 60; ++sweep) {
        Real off = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < i; ++j) off += a[at(i, j)] * a[at(i, j)];
        if (off <= 1e-32 * norm) break;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) {
                if (a[at(p, q)] == 0) continue;
                const Real theta = (a[at(q, q)] - a[at(p, p)]) / (2 * a[at(p, q)]);
                const Real t = (theta >= 0 ? 1 : -1) / (std::abs(theta) + std::hypot(theta, Real(1)));
                const Real c = 1 / std::hypot(t, Real(1)), s = t * c;
                for (int i = 0; i < n; ++i) {
                    const Real x = a[at(i, p)], y = a[at(i, q)];
                    a[at(i, p)] = c * x - s * y;
                    a[at(i, q)] = s * x + c * y;
                }
                for (int i = 0; i < n; ++i) {
                    const Real x = a[at(p, i)], y = a[at(q, i)];
                    a[at(p, i)] = c * x - s * y;
                    a[at(q, i)] = s * x + c * y;
                }
                for (int i = 0; i < n; ++i) {
                    const Real x = v[at(i, p)], y = v[at(i, q)];
                    v[at(i, p)] = c * x - s * y;
                    v[at(i, q)] = s * x + c * y;
                }
            }
    }
    std::vector<int> order(static_cast<std::size_t>(n));
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int i, int j) { return a[at(i, i)] < a[at(j, j)]; });
    std::vector<Real> values;
    std::vector<std::vector<Real>> vectors;
    for (const int j : order) {
        values.push_back(a[at(j, j)]);
        std::vector<Real> x;
        for (int i = 0; i < n; ++i) x.push_back(v[at(i, j)]);
        vectors.push_back(std::move(x));
    }
    return {std::move(values), std::move(vectors)};
}

Real largest_angle(const std::vector<declib::Form>& e, const std::vector<declib::Form>& u, const declib::OpPtr& M)
{
    const int n = static_cast<int>(e.size());
    if (n == 0) return 0;
    if (u.size() < e.size()) throw Error("largest_angle: the second span is smaller than the first");
    // An orthonormal basis of the first span (Gram-Schmidt, twice).
    std::vector<declib::Form> x, Mx;
    for (const auto& form : e) {
        declib::Form y = form.copy();
        const Real before = std::sqrt(std::max<Real>(0, dot(y, (*M)(y))));
        for (int pass = 0; pass < 2; ++pass)
            for (std::size_t j = 0; j < x.size(); ++j) y.axpy(-dot(Mx[j], y), x[j]);
        const Real after = std::sqrt(std::max<Real>(0, dot(y, (*M)(y))));
        if (!(after > 1e-8 * before)) return std::numeric_limits<Real>::quiet_NaN();
        y.scale(1 / after);
        Mx.push_back((*M)(y));
        x.push_back(std::move(y));
    }
    // Its part outside the second span.
    for (int pass = 0; pass < 2; ++pass)
        for (const auto& w : u) {
            const declib::Form Mw = (*M)(w);
            for (auto& y : x) y.axpy(-dot(Mw, y), w);
        }
    std::vector<Real> gram(static_cast<std::size_t>(n) * static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const declib::Form My = (*M)(x[static_cast<std::size_t>(i)]);
        for (int j = 0; j <= i; ++j) {
            const Real g = dot(My, x[static_cast<std::size_t>(j)]);
            gram[static_cast<std::size_t>(i * n + j)] = gram[static_cast<std::size_t>(j * n + i)] = g;
        }
    }
    const Real sine2 = symmetric_eigen(n, std::move(gram)).first.back();
    return std::asin(std::min<Real>(1, std::sqrt(std::max<Real>(0, sine2))));
}

} // namespace gemina
