#include "gemina/discrete/conduction_factors.hpp"

#include <limits>

#include <declib/operators/pointwise.hpp>

namespace gemina {

namespace {

enum class Factor { Decay, Gain, DD, DA, AA };

/// One of the factors as a function of the rate, for value-wise maps.
struct FactorOfRate {
    Factor which;
    Conduction how;
    Real h;

    KOKKOS_INLINE_FUNCTION Scalar operator()(Scalar rate) const
    {
        const Real z = PetscRealPart(rate) * h;
        return how == Conduction::Midpoint ? midpoint(z) : exact(z);
    }

private:
    KOKKOS_INLINE_FUNCTION Real midpoint(Real z) const
    {
        const Real g = 1 / (1 + z / 2), k = z * g * g;
        switch (which) {
        case Factor::Decay: return (1 - z / 2) * g;
        case Factor::Gain: return g;
        case Factor::DD: return k;
        case Factor::DA: return k / 2;
        case Factor::AA: break;
        }
        return k / 4;
    }

    KOKKOS_INLINE_FUNCTION Real exact(Real z) const
    {
        const Real lost = -Kokkos::expm1(-z), twice = -Kokkos::expm1(-2 * z) / 2;
        switch (which) {
        case Factor::Decay: return Kokkos::exp(-z);
        case Factor::Gain: return z == 0 ? 1 : lost / z;
        case Factor::DD: return twice;
        case Factor::DA: return z == 0 ? 0 : lost * lost / (2 * z);
        case Factor::AA: break;
        }
        if (z == 0) return 0;
        if (z >= 1) return (z - 2 * lost + twice) / (z * z);
        // The integral of z ((1 - e^-zs) / z)^2 over 0 < s < 1, by the series sum_(n>=2) (2^n - 2) (-z)^n / (n! (n+1)) / z.
        Real sum = 0, term = 1, power = 1; // (-z)^n / n! and 2^n
        for (int n = 1; n < 30; ++n) {
            term *= -z / n;
            power *= 2;
            sum += (power - 2) * term / (n + 1);
        }
        return sum / z;
    }
};

/// The factors are coefficients of a step, not differentiated in the rate: a derivative would show as NaN.
struct NoDerivative {
    KOKKOS_INLINE_FUNCTION Scalar operator()(Scalar) const { return std::numeric_limits<Real>::quiet_NaN(); }
};

} // namespace

ConductionFactors conduction_factors(const declib::Form& rate, Real h, Conduction how)
{
    const auto factor = [&](Factor which, const char* name) {
        return (*declib::PointwiseMap::on_values(rate.space_ptr(), FactorOfRate{which, how, h}, NoDerivative{}, name))(rate);
    };
    return {factor(Factor::Decay, "decay"), factor(Factor::Gain, "gain"), factor(Factor::DD, "dd"), factor(Factor::DA, "da"),
            factor(Factor::AA, "aa")};
}

} // namespace gemina
