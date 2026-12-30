#include "gemina/discrete/conduction_factors.hpp"

#include <array>
#include <cmath>

#include <petscvec.h>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

/// decay, gain, dd, da and aa at z.
std::array<Real, 5> factors(Real z, Conduction how)
{
    if (how == Conduction::Midpoint) {
        const Real g = 1 / (1 + z / 2), k = z * g * g;
        return {(1 - z / 2) * g, g, k, k / 2, k / 4};
    }
    if (z == 0) return {1, 1, 0, 0, 0};
    const Real lost = -std::expm1(-z), twice = -std::expm1(-2 * z) / 2;
    Real aa = 0;
    if (z < 1) {
        // The integral of z ((1 - e^-zs) / z)^2 over 0 < s < 1, by the series sum_(n>=2) (2^n - 2) (-z)^n / (n! (n+1)) / z.
        Real term = 1, power = 1; // (-z)^n / n! and 2^n
        for (int n = 1; n < 30; ++n) {
            term *= -z / n;
            power *= 2;
            aa += (power - 2) * term / (n + 1);
        }
        aa /= z;
    } else {
        aa = (z - 2 * lost + twice) / (z * z);
    }
    return {std::exp(-z), lost / z, twice, lost * lost / (2 * z), aa};
}

} // namespace

ConductionFactors conduction_factors(const declib::Form& rate, Real h, Conduction how)
{
    const auto make = [&] { return rate.space().zeros(); };
    ConductionFactors f{make(), make(), make(), make(), make()};
    const std::array<Vec, 5> out{f.decay.global_vec(), f.gain.global_vec(), f.dd.global_vec(), f.da.global_vec(), f.aa.global_vec()};
    std::array<PetscScalar*, 5> v{};
    const PetscScalar* r = nullptr;
    PetscInt n = 0;
    bool failed = VecGetLocalSize(rate.global_vec(), &n) || VecGetArrayRead(rate.global_vec(), &r);
    for (std::size_t k = 0; k < 5; ++k) failed = failed || VecGetArray(out[k], &v[k]);
    if (failed) throw Error("conduction_factors: PETSc error");
    for (PetscInt i = 0; i < n; ++i) {
        const auto w = factors(PetscRealPart(r[i]) * h, how);
        for (std::size_t k = 0; k < 5; ++k) v[k][i] = w[k];
    }
    for (std::size_t k = 0; k < 5; ++k) failed = failed || VecRestoreArray(out[k], &v[k]);
    if (failed || VecRestoreArrayRead(rate.global_vec(), &r)) throw Error("conduction_factors: PETSc error");
    return f;
}

} // namespace gemina
