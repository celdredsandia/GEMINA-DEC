/**
 * @file viscous_regularization_impl.hpp
 * @brief The operators, constants and state of the viscous-regularization bracket (internal), shared by its
 *        two sources: the bracket itself (viscous_regularization.cpp) and `target: guermond-popov`
 *        (viscous_target.cpp).
 */
#pragma once

#include <cmath>
#include <deque>
#include <memory>
#include <string>
#include <vector>

#include "declib/declib.hpp"
#include "gemina/brackets/viscous_regularization.hpp"
#include "gemina/core/dual.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/face_strain.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/point_nodes.hpp"

namespace gemina {

struct ViscousRegularization::Ops : FaceGeometry {
    std::unique_ptr<FaceStrain> strain;  // the symmetric face gradient of a vector per cell
    std::vector<declib::OpPtr> pick;     // component a of a vector per cell
    std::vector<declib::OpPtr> put;      // its transpose
    std::vector<declib::OpPtr> pick_grad; // the n^2 entries of grad
    // target: guermond-popov.
    declib::OpPtr G;                   // M -> F: w -> |f| (centered normal face velocity of w)
    std::unique_ptr<declib::Form> vol; // the cell volumes (held by G)

    std::vector<std::shared_ptr<const declib::StencilOperator>> squared_jumps; // `speed: relative`, per axis
    declib::Expr sign, sign_m;         // per cell: the signs of the topological pairing (of vectors: sign_m)
    std::vector<declib::Expr> share;   // per axis and cell: half the number of the cell's faces inside
    std::vector<declib::Expr> balance; // per axis and cell: their incidences' sum

    // The values of the last evaluation, or of the last statistics() with exact derivatives, for statistics() and tests.
    std::shared_ptr<const declib::ComposedOperator> coefficients; // x -> (nu[, factor]) with exact derivatives
    std::unique_ptr<declib::Form> nu, factor;

    [[nodiscard]] declib::Expr inner_jump(const declib::Expr& v) const;
    /// The larger of the two cell values of @p v on every face.
    [[nodiscard]] declib::Expr face_max(const declib::Expr& v) const;

    // target: guermond-popov (viscous_target.cpp).
    std::unique_ptr<Target> target;

    Ops();
    ~Ops();
};

/// The physical values per cell at a state x and gradient dH: the temperature T = dH/ds, r = dH/drho and the
/// velocity u = dH/dm (as one vector and by component), and the seven fields of CellThermodynamics of x.
struct ViscousRegularization::Fields {
    declib::Expr T, r, uM;
    std::vector<declib::Expr> u, th;
};

/// The coefficient block: the base viscosity nu and the wave speed |u| + c per cell, the limiter factor per face
/// (empty without a limiter) and the face viscosity.
struct ViscousRegularization::Viscosity {
    declib::Expr nu, wave_speed, factor, face;
};

/// The values per cell that map gradients of the conservative variables (rho, m, E) to those of (rho, m, s) and
/// back: r, u, 1 / T, r / T and u / T.
struct ViscousRegularization::Chain {
    declib::Expr r, invT, rT;
    std::vector<declib::Expr> u, uT;
};

namespace detail {

/// @p sum += @p t, from an empty sum.
inline void accumulate(declib::Expr& sum, const declib::Expr& t) { sum = sum ? sum + t : t; }

/// The secant (BFGS) update of the symmetric positive definite k x k matrix @p L (row major, in
/// place) such that L z = d, kept symmetric positive definite because z . d > 0; L is left
/// unchanged where z . d is too small to resolve.
template <class S>
void secant_update(int k, S* L, const S* z, const S* d)
{
    S zd = 0, zz = 0, dd = 0;
    for (int i = 0; i < k; ++i) {
        zd += z[i] * d[i];
        zz += z[i] * z[i];
        dd += d[i] * d[i];
    }
    if (!(value(zd) > 1e-12 * std::sqrt(value(zz) * value(dd))) || value(zd) <= 0) return;
    std::vector<S> Lz(static_cast<std::size_t>(k), S(0));
    S zLz = 0;
    for (int i = 0; i < k; ++i) {
        for (int j = 0; j < k; ++j) Lz[i] += L[i * k + j] * z[j];
        zLz += z[i] * Lz[i];
    }
    if (!(value(zLz) > 0)) return;
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) L[i * k + j] += d[i] * d[j] / zd - Lz[i] * Lz[j] / zLz;
}

/// The k x k symmetric matrix @p L from its upper triangle @p t, row by row.
template <class S>
void from_triangle(int k, const S* t, S* L)
{
    for (int i = 0; i < k; ++i)
        for (int j = i; j < k; ++j) L[i * k + j] = L[j * k + i] = *t++;
}

} // namespace detail

} // namespace gemina
