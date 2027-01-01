#include "gemina/functionals/equation_of_state.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include <Kokkos_Core.hpp>
#include <declib/operators/pointwise.hpp>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

constexpr Real inf = std::numeric_limits<Real>::infinity();

Real re(Scalar x) { return PetscRealPart(x); }

namespace vw = declib::valuewise;

/// The value form of @p like's space with every value @p c, as a constant of the graph.
declib::Expr constant_like(const declib::Expr& like, Real c, const std::string& name)
{
    declib::Form f = like.space()->zeros();
    f.fill(c);
    return declib::Expr::constant(std::move(f), name);
}

/// a ln(rho / (1 - b rho)) + L0.
declib::Expr log_covolume(const declib::Expr& rho, Real a, Real b, Real L0)
{
    declib::Expr l = vw::log(rho);
    if (b != 0) l = l - vw::log(vw::plus(-b * rho, 1.0));
    return vw::plus(a * l, L0);
}

Real positive(const Config& b, const std::string& key, Real fallback)
{
    const Real v = b.get<Real>(key, fallback);
    if (!(v > 0) || !std::isfinite(v)) throw ConfigError(b.path() + "." + key, "must be positive");
    return v;
}

Real nonnegative(const Config& b, const std::string& key, Real fallback)
{
    const Real v = b.get<Real>(key, fallback);
    if (!(v >= 0) || !std::isfinite(v)) throw ConfigError(b.path() + "." + key, "must be nonnegative");
    return v;
}

Real finite(const Config& b, const std::string& key, Real fallback)
{
    const Real v = b.get<Real>(key, fallback);
    if (!std::isfinite(v)) throw ConfigError(b.path() + "." + key, "must be finite");
    return v;
}

Real ratio_of_specific_heats(const Config& b)
{
    const Real g = b.get<Real>("gamma", 1.4);
    if (!(g > 1) || !std::isfinite(g)) throw ConfigError(b.path() + ".gamma", "must be greater than 1");
    return g;
}

/// kernels::Nasg: the stiffened, the Noble-Abel and the Noble-Abel stiffened gas.
class NasgEos : public GruneisenEquationOfState {
public:
    /// @p L1 is added to L (zero in the units of the configuration), here and in the other classes.
    NasgEos(std::string type, Real gamma, Real cv, Real pinf, Real b, Real q, Real L1 = 0)
        : GruneisenEquationOfState(cv), type_(std::move(type)), g_(gamma), pinf_(pinf), b_(b), q_(q), L1_(L1),
          L0_(-std::log((gamma - 1) * cv) + L1)
    {
        k_.cv = cv;
        k_.gamma = gamma;
        k_.pinf = pinf;
        k_.b = b;
        k_.q = q;
        k_.L0 = L0_;
    }
    [[nodiscard]] std::unique_ptr<EquationOfState> scaled(const Sizes& z) const override
    {
        return std::make_unique<NasgEos>(type_, g_, cv_ / z.entropy, pinf_ / (z.density * z.energy), b_ * z.density,
                                         q_ / z.energy, scaled_shift(z));
    }
    [[nodiscard]] std::string type() const override { return type_; }
    void curves(Scalar rho, Curves& c) const override { k_.curves(rho, c); }
    [[nodiscard]] KernelEos kernel() const override { return k_; }
    [[nodiscard]] declib::Expr cold_energy(const declib::Expr& rho) const override
    {
        if (pinf_ == 0) return q_ == 0 ? declib::Expr{} : constant_like(rho, q_, "q");
        return vw::plus(pinf_ * vw::divide(1.0, rho), q_ - pinf_ * b_);
    }
    [[nodiscard]] declib::Expr log_temperature(const declib::Expr& rho) const override
    {
        return log_covolume(rho, g_ - 1, b_, L0_);
    }
    [[nodiscard]] Real max_density() const override { return b_ > 0 ? 1 / b_ : inf; }
    bool intensive_state(Real mu, Real T, Real& rho, Real& eta) const override
    {
        if (b_ > 0) return EquationOfState::intensive_state(mu, T, rho, eta);
        // b = 0: mu = q + gamma c_v T - T eta, T = rho^(gamma - 1) exp(L0 + eta / c_v).
        if (!(T > 0)) return false;
        eta = g_ * cv_ + (q_ - mu) / T;
        rho = std::exp((std::log(T) - L0_ - eta / cv_) / (g_ - 1));
        return std::isfinite(rho) && rho > 0;
    }

protected:
    /// The constant L1 of scaled(): p = K rho^gamma exp(eta / c_v) without p_inf and b, K = exp(L1).
    [[nodiscard]] Real scaled_shift(const Sizes& z) const
    {
        return L1_ + (g_ - 1) * std::log(z.density) - std::log(z.energy);
    }

private:
    std::string type_;
    Real g_, pinf_, b_, q_, L1_, L0_;
    kernels::Nasg k_;
};

/// kernels::IdealGas: the formulas of the ideal gas, in place of those of NasgEos.
class IdealGasEos final : public NasgEos {
public:
    IdealGasEos(Real gamma, Real R, Real L1 = 0)
        : NasgEos("ideal-gas", gamma, R / (gamma - 1), 0, 0, 0, L1), gamma_(gamma), R_(R), k_(L1), gas_{gamma, R, cv_, L1}
    {
    }
    [[nodiscard]] std::unique_ptr<EquationOfState> scaled(const Sizes& z) const override
    {
        return std::make_unique<IdealGasEos>(gamma_, R_ / z.entropy, scaled_shift(z));
    }
    [[nodiscard]] KernelEos kernel() const override { return gas_; }
    void evaluate(Scalar rho, Scalar eta, Scalar& e, Scalar& T, Scalar& p) const override
    {
        EosPointValues<Real> v;
        gas_.point_values(rho, eta, v);
        e = v.e;
        T = v.T;
        p = v.p;
    }
    [[nodiscard]] Scalar chemical_potential(Scalar, Scalar eta, Scalar, Scalar T, Scalar) const override
    {
        return (gamma_ * cv_ - eta) * T;
    }
    void response(Real rho, Real eta, Real& c2, Real& cv, Real& pT) const override
    {
        EosPointValues<Real> v;
        gas_.point_values(rho, eta, v);
        c2 = v.c2;
        cv = v.cv;
        pT = v.pT;
    }
    [[nodiscard]] bool entropy(Real rho, Real p, Real& eta) const override { return gas_.entropy(rho, p, eta); }
    bool ideal_gas(Real& gamma, Real& R) const override
    {
        gamma = gamma_;
        R = R_;
        return true;
    }
    [[nodiscard]] bool has_point_values() const noexcept override { return true; }
    bool point_values(const Real& rho, const Real& eta, EosPointValues<Real>& v) const override
    {
        gas_.point_values(rho, eta, v);
        return true;
    }
    bool point_values(const Dual& rho, const Dual& eta, EosPointValues<Dual>& v) const override
    {
        gas_.point_values(rho, eta, v);
        return true;
    }
    bool point_values(const HyperDual& rho, const HyperDual& eta, EosPointValues<HyperDual>& v) const override
    {
        gas_.point_values(rho, eta, v);
        return true;
    }
    bool intensive_state(Real mu, Real T, Real& rho, Real& eta) const override
    {
        if (!(T > 0)) return false;
        eta = gamma_ * cv_ - mu / T;
        rho = std::pow(R_ * T * std::exp(-eta / cv_ - k_), 1 / (gamma_ - 1));
        return std::isfinite(rho) && rho > 0;
    }

private:
    Real gamma_, R_, k_;
    kernels::IdealGas gas_;
};

/// kernels::VanDerWaals.
class VanDerWaalsEos final : public GruneisenEquationOfState {
public:
    VanDerWaalsEos(Real a, Real b, Real gamma, Real R, Real L1 = 0)
        : GruneisenEquationOfState(R / (gamma - 1)), a_(a), b_(b), gamma_(gamma), R_(R), d_(gamma - 1), L1_(L1),
          L0_(-std::log(R) + L1)
    {
        k_.cv = cv_;
        k_.a = a;
        k_.b = b;
        k_.d = d_;
        k_.L0 = L0_;
    }
    [[nodiscard]] std::unique_ptr<EquationOfState> scaled(const Sizes& z) const override
    {
        return std::make_unique<VanDerWaalsEos>(a_ * z.density / z.energy, b_ * z.density, gamma_, R_ / z.entropy,
                                                L1_ + d_ * std::log(z.density) - std::log(z.energy));
    }
    [[nodiscard]] std::string type() const override { return "van-der-waals"; }
    void curves(Scalar rho, Curves& c) const override { k_.curves(rho, c); }
    [[nodiscard]] KernelEos kernel() const override { return k_; }
    [[nodiscard]] declib::Expr cold_energy(const declib::Expr& rho) const override
    {
        return a_ == 0 ? declib::Expr{} : -a_ * rho;
    }
    [[nodiscard]] declib::Expr log_temperature(const declib::Expr& rho) const override
    {
        return log_covolume(rho, d_, b_, L0_);
    }
    [[nodiscard]] Real max_density() const override { return b_ > 0 ? 1 / b_ : inf; }

private:
    Real a_, b_, gamma_, R_, d_, L1_, L0_;
    kernels::VanDerWaals k_;
};

/// kernels::Jwl.
class JwlEos final : public GruneisenEquationOfState {
public:
    JwlEos(Real A, Real B, Real R1, Real R2, Real omega, Real rho0, Real cv, Real q, Real L1 = 0)
        : GruneisenEquationOfState(cv), A_(A), B_(B), R1_(R1), R2_(R2), w_(omega), r0_(rho0), q_(q), L1_(L1),
          L0_(-std::log(omega * cv) + L1)
    {
        k_.cv = cv;
        k_.A = A;
        k_.B = B;
        k_.R1 = R1;
        k_.R2 = R2;
        k_.omega = omega;
        k_.rho0 = rho0;
        k_.q = q;
        k_.L0 = L0_;
    }
    [[nodiscard]] std::unique_ptr<EquationOfState> scaled(const Sizes& z) const override
    {
        const Real p = z.density * z.energy;
        return std::make_unique<JwlEos>(A_ / p, B_ / p, R1_, R2_, w_, r0_ / z.density, cv_ / z.entropy, q_ / z.energy,
                                        L1_ + w_ * std::log(z.density) - std::log(z.energy));
    }
    [[nodiscard]] std::string type() const override { return "jwl"; }
    void curves(Scalar rho, Curves& c) const override { k_.curves(rho, c); }
    [[nodiscard]] KernelEos kernel() const override { return k_; }
    [[nodiscard]] declib::Expr cold_energy(const declib::Expr& rho) const override
    {
        const declib::Expr x1 = vw::exp(vw::divide(-R1_ * r0_, rho)), x2 = vw::exp(vw::divide(-R2_ * r0_, rho));
        return vw::plus(A_ / (R1_ * r0_) * x1 + B_ / (R2_ * r0_) * x2, q_);
    }
    [[nodiscard]] declib::Expr log_temperature(const declib::Expr& rho) const override
    {
        return log_covolume(rho, w_, 0, L0_);
    }

private:
    Real A_, B_, R1_, R2_, w_, r0_, q_, L1_, L0_;
    kernels::Jwl k_;
};

/// The quintic Hermite interpolant on a cell of width @p h at t in [0, 1] from the node values e0 and
/// e1 = e0 + de, the scaled slopes m = h e' and curvatures k = h^2 e'', and its first four derivatives in
/// chi. It is C2 across cells, so the third and fourth derivatives (the second derivatives of the energy's
/// gradient and of the sound speed) are piecewise continuous. The derivatives use the difference de of the node values, stored to full
/// precision: (e1 - e0) / h^3 would lose the third derivative to round-off on fine tables.
KOKKOS_INLINE_FUNCTION void hermite_cell(Scalar t, Real e0, Real e1, Real de, Real m0, Real m1, Real k0, Real k1,
                                         Real h, Scalar out[5])
{
    const Scalar t2 = t * t, t3 = t2 * t, t4 = t3 * t, t5 = t4 * t;
    // The basis of e1 (H5; e0's is 1 - H5), m0 (H1), k0 (H2), k1 (H3) and m1 (H4), and its derivatives in t.
    const Scalar H5 = 10.0 * t3 - 15.0 * t4 + 6.0 * t5, H1 = t - 6.0 * t3 + 8.0 * t4 - 3.0 * t5,
                 H2 = 0.5 * t2 - 1.5 * t3 + 1.5 * t4 - 0.5 * t5, H3 = 0.5 * t3 - t4 + 0.5 * t5,
                 H4 = -4.0 * t3 + 7.0 * t4 - 3.0 * t5;
    out[0] = (1.0 - H5) * e0 + H5 * e1 + H1 * m0 + H2 * k0 + H3 * k1 + H4 * m1;
    out[1] = ((30.0 * t2 - 60.0 * t3 + 30.0 * t4) * de + (1.0 - 18.0 * t2 + 32.0 * t3 - 15.0 * t4) * m0 +
              (t - 4.5 * t2 + 6.0 * t3 - 2.5 * t4) * k0 + (1.5 * t2 - 4.0 * t3 + 2.5 * t4) * k1 +
              (-12.0 * t2 + 28.0 * t3 - 15.0 * t4) * m1) / h;
    out[2] = ((60.0 * t - 180.0 * t2 + 120.0 * t3) * de + (-36.0 * t + 96.0 * t2 - 60.0 * t3) * m0 +
              (1.0 - 9.0 * t + 18.0 * t2 - 10.0 * t3) * k0 + (3.0 * t - 12.0 * t2 + 10.0 * t3) * k1 +
              (-24.0 * t + 84.0 * t2 - 60.0 * t3) * m1) / (h * h);
    out[3] = ((60.0 - 360.0 * t + 360.0 * t2) * de + (-36.0 + 192.0 * t - 180.0 * t2) * m0 +
              (-9.0 + 36.0 * t - 30.0 * t2) * k0 + (3.0 - 24.0 * t + 30.0 * t2) * k1 +
              (-24.0 + 168.0 * t - 180.0 * t2) * m1) / (h * h * h);
    out[4] = ((-360.0 + 720.0 * t) * de + (192.0 - 360.0 * t) * m0 + (36.0 - 60.0 * t) * k0 +
              (-24.0 + 60.0 * t) * k1 + (168.0 - 360.0 * t) * m1) / (h * h * h * h);
}

/// The tabulated cold curve of MieGruneisenEos and its first three derivatives in rho, as a Kokkos
/// functor (quintic Hermite in chi = 1 - rho0 / rho); NaN outside the table.
struct HermiteColdCurve {
    Kokkos::View<const Real*, declib::MemSpace> e, d, k, de; // node values, first and second chi-derivatives,
                                                             // differences
    Real r0 = 1, lo = 0, h = 1;
    int n = 1, order = 0;

    KOKKOS_INLINE_FUNCTION Scalar operator()(Scalar rho) const
    {
        const Scalar chi = 1.0 - r0 / rho;
        const Real xr = PetscRealPart(chi);
        if (!(xr >= lo && xr <= lo + n * h)) return Kokkos::Experimental::quiet_NaN<Real>::value;
        int i = static_cast<int>((xr - lo) / h);
        if (i > n - 1) i = n - 1;
        const Scalar t = (chi - (lo + i * h)) / h;
        Scalar v[5];
        hermite_cell(t, e(i), e(i + 1), de(i), d(i) * h, d(i + 1) * h, k(i) * h * h, k(i + 1) * h * h, h, v);
        if (order == 0) return v[0];
        // chi' = r0 / rho^2, chi'' = -2 r0 / rho^3, chi''' = 6 r0 / rho^4.
        const Scalar r2 = rho * rho, c1 = r0 / r2, c2 = -2.0 * r0 / (r2 * rho), c3 = 6.0 * r0 / (r2 * r2);
        if (order == 1) return v[1] * c1;
        if (order == 2) return v[2] * c1 * c1 + v[1] * c2;
        return v[3] * c1 * c1 * c1 + 3.0 * v[2] * c1 * c2 + v[1] * c3;
    }
};

/**
 * Mie-Gruneisen with the linear U_s-u_p Hugoniot as reference and Gamma rho = Gamma0 rho0:
 * p = p_H(rho) + Gamma0 rho0 (e - e_H(rho)), p_H = rho0 c0^2 chi / (1 - s chi)^2, e_H = p_H chi / (2 rho0),
 * chi = 1 - rho0 / rho, completed with a constant c_v. The cold curve solves
 * de_c/dchi = Gamma0 e_c + (p_H - Gamma0 rho0 e_H) / rho0 with e_c(0) = 0; it is tabulated on a
 * uniform grid in chi (exact integrating factor and 8-point Gauss quadrature per interval) and
 * interpolated by quintic Hermite polynomials with the exact first and second node derivatives (C2).
 */
class MieGruneisenEos final : public GruneisenEquationOfState {
public:
    /// @p density_size only serves the messages, which give densities in the units of the configuration.
    MieGruneisenEos(Real rho0, Real c0, Real s, Real Gamma0, Real cv, Real chi_lo, Real chi_hi, int cells, Real L1 = 0,
                    Real density_size = 1)
        : GruneisenEquationOfState(cv), r0_(rho0), c0_(c0), s_(s), G0_(Gamma0), lo_(chi_lo), hi_(chi_hi), n_(cells),
          L1_(L1), L0_(-std::log(Gamma0 * cv) + L1), density_size_(density_size)
    {
        h_ = (hi_ - lo_) / n_;
        e_.assign(static_cast<std::size_t>(n_ + 1), 0);
        d_.assign(static_cast<std::size_t>(n_ + 1), 0);
        static const Real xq[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                                   0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363};
        static const Real wq[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                                   0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
        // e(b) = exp(G0 (b - a)) e(a) + integral_a^b exp(G0 (b - x)) g(x) dx; also e(b) - e(a), to full precision.
        auto step = [&](Real a, Real b, Real ea, Real& diff) {
            Real I = 0;
            for (int q = 0; q < 8; ++q) {
                const Real x = 0.5 * (a + b) + 0.5 * (b - a) * xq[q];
                I += 0.5 * (b - a) * wq[q] * std::exp(G0_ * (b - x)) * g(x);
            }
            diff = std::expm1(G0_ * (b - a)) * ea + I;
            return std::exp(G0_ * (b - a)) * ea + I;
        };
        de_.assign(static_cast<std::size_t>(n_), 0);
        // Start at the grid node nearest chi = 0, reached from 0 exactly.
        const int i0 = std::clamp(static_cast<int>(std::lround(-lo_ / h_)), 0, n_);
        Real diff = 0;
        e_[i0] = step(0, node(i0), 0, diff);
        for (int i = i0; i < n_; ++i) e_[i + 1] = step(node(i), node(i + 1), e_[i], de_[i]);
        for (int i = i0; i > 0; --i) {
            e_[i - 1] = step(node(i), node(i - 1), e_[i], diff);
            de_[i - 1] = -diff;
        }
        k_.assign(static_cast<std::size_t>(n_ + 1), 0);
        for (int i = 0; i <= n_; ++i) {
            d_[i] = G0_ * e_[i] + g(node(i));
            k_[i] = G0_ * d_[i] + dg(node(i));
        }
    }
    [[nodiscard]] std::string type() const override { return "mie-gruneisen"; }
    [[nodiscard]] std::unique_ptr<EquationOfState> scaled(const Sizes& z) const override
    {
        return std::make_unique<MieGruneisenEos>(r0_ / z.density, c0_ / std::sqrt(z.energy), s_, G0_, cv_ / z.entropy, lo_,
                                                 hi_, n_, L1_ - std::log(z.energy), density_size_ * z.density);
    }
    void curves(Scalar rho, Curves& c) const override
    {
        const Scalar chi = 1.0 - r0_ / rho;
        const Real xr = re(chi);
        if (!(xr >= lo_ && xr <= hi_))
            throw Error("mie-gruneisen: density " + std::to_string(density_size_ * re(rho)) +
                        " outside the tabulated range [" + std::to_string(density_size_ * r0_ / (1 - lo_)) + ", " +
                        std::to_string(density_size_ * r0_ / (1 - hi_)) +
                        "] (widen chi_range)");
        const int i = std::min(static_cast<int>((xr - lo_) / h_), n_ - 1);
        const Scalar t = (chi - node(i)) / h_;
        Scalar v[5];
        hermite_cell(t, e_[i], e_[i + 1], de_[i], d_[i] * h_, d_[i + 1] * h_, k_[i] * h_ * h_, k_[i + 1] * h_ * h_, h_, v);
        const Scalar ech = v[0], d1 = v[1], d2 = v[2], d3 = v[3], d4 = v[4];
        const Scalar r2 = rho * rho;
        // chi' = r0 / rho^2, chi'' = -2 r0 / rho^3, chi''' = 6 r0 / rho^4, chi'''' = -24 r0 / rho^5.
        const Scalar x1 = r0_ / r2, x2 = -2.0 * r0_ / (r2 * rho), x3 = 6.0 * r0_ / (r2 * r2),
                     x4 = -24.0 * r0_ / (r2 * r2 * rho);
        c.ec = ech;
        c.ec1 = d1 * x1;
        c.ec2 = d2 * x1 * x1 + d1 * x2;
        c.ec3 = d3 * x1 * x1 * x1 + 3.0 * d2 * x1 * x2 + d1 * x3;
        c.ec4 = d4 * x1 * x1 * x1 * x1 + 6.0 * d3 * x1 * x1 * x2 + d2 * (3.0 * x2 * x2 + 4.0 * x1 * x3) + d1 * x4;
        c.L = G0_ * chi + L0_;
        c.L1 = G0_ * x1;
        c.L2 = G0_ * x2;
        c.L3 = G0_ * x3;
        c.L4 = G0_ * x4;
    }
    [[nodiscard]] declib::Expr cold_energy(const declib::Expr& rho) const override
    {
        Kokkos::View<Real*, declib::MemSpace> e("mie-gruneisen e_c", e_.size()), d("mie-gruneisen e_c'", d_.size()),
            k("mie-gruneisen e_c''", k_.size()), de("mie-gruneisen differences", de_.size());
        Kokkos::deep_copy(e, Kokkos::View<const Real*, Kokkos::HostSpace>(e_.data(), e_.size()));
        Kokkos::deep_copy(d, Kokkos::View<const Real*, Kokkos::HostSpace>(d_.data(), d_.size()));
        Kokkos::deep_copy(k, Kokkos::View<const Real*, Kokkos::HostSpace>(k_.data(), k_.size()));
        Kokkos::deep_copy(de, Kokkos::View<const Real*, Kokkos::HostSpace>(de_.data(), de_.size()));
        HermiteColdCurve c{e, d, k, de, r0_, lo_, h_, n_, 0};
        HermiteColdCurve c1 = c, c2 = c, c3 = c;
        c1.order = 1;
        c2.order = 2;
        c3.order = 3;
        // The chain e_c -> (e_c', e_c'') -> (e_c'', e_c'''), so that the gradient of the energy (e_c') has
        // exact first and second derivatives: the tendency's Hessian-vector products need e_c'''.
        using declib::PointwiseMap;
        using Kernel = declib::detail::UnaryKernel<HermiteColdCurve, HermiteColdCurve>;
        const std::string name = "mie-gruneisen cold curve";
        const auto space = rho.space();
        auto second = PointwiseMap::from_kernel(space, std::make_shared<const Kernel>(c2, c3), name + "''", true);
        auto first = PointwiseMap::from_kernel(space, std::make_shared<const Kernel>(c1, c2), name + "'", true,
                                               std::move(second));
        return (*PointwiseMap::from_kernel(space, std::make_shared<const Kernel>(c, c1), name, true,
                                           std::move(first)))(rho);
    }
    [[nodiscard]] declib::Expr log_temperature(const declib::Expr& rho) const override
    {
        return vw::plus(vw::divide(-G0_ * r0_, rho), G0_ + L0_);
    }
    [[nodiscard]] Real max_density() const override { return r0_ / (1 - hi_); }
    [[nodiscard]] Real min_density() const override { return r0_ / (1 - lo_); }

private:
    [[nodiscard]] Real node(int i) const { return lo_ + i * h_; }
    [[nodiscard]] Real g(Real x) const
    {
        const Real w = 1 - s_ * x;
        return c0_ * c0_ * x * (1 - 0.5 * G0_ * x) / (w * w);
    }
    [[nodiscard]] Real dg(Real x) const
    {
        const Real w = 1 - s_ * x, P = c0_ * c0_ * x / (w * w), P1 = c0_ * c0_ * (1 + s_ * x) / (w * w * w);
        return P1 * (1 - 0.5 * G0_ * x) - 0.5 * G0_ * P;
    }
    Real r0_, c0_, s_, G0_, lo_, hi_;
    int n_;
    Real L1_, L0_, density_size_, h_ = 0;
    std::vector<Real> e_, d_, k_, de_; // node values, chi-derivatives (first, second), differences e_{i+1} - e_i
};

} // namespace

// ------------------------------------------------------------------------------------------ base

bool EquationOfState::intensive_state(Real mu, Real T, Real& rho, Real& eta) const
{
    if (!(T > 0) || !std::isfinite(mu)) return false;
    const Real xmax = std::isfinite(max_density()) ? std::log(max_density()) : inf;
    const Real xmin = min_density() > 0 ? std::log(min_density()) : -inf;
    Real lo = xmin, hi = xmax;
    Real x = std::isfinite(xmax) ? (std::isfinite(xmin) ? 0.5 * (xmin + xmax) : xmax - 1) : (std::isfinite(xmin) ? xmin + 1 : 0);
    // A guess inside the domain: start there, with unbounded steps of at most a quarter in ln rho, so
    // that the iteration stays on the guess's branch of a non-monotone isotherm.
    const bool guess = std::isfinite(rho) && rho > 0 && std::log(rho) < xmax && std::log(rho) > xmin;
    const Real step = guess ? 0.25 : 2;
    if (guess) x = std::log(rho);
    auto f_at = [&](Real xv, Real& d) {
        const Real r = std::exp(xv), e = entropy_at_temperature(r, T);
        Real p, m;
        pressure_and_potential(r, e, p, m);
        d = isothermal_stiffness(r, T);
        return m - mu;
    };
    for (int it = 0; it < 200; ++it) {
        Real d;
        const Real f = f_at(x, d);
        if (!std::isfinite(f)) {
            // Outside the domain of the equation of state: move towards lower densities.
            hi = x;
            x = std::isfinite(lo) ? 0.5 * (lo + hi) : x - 2;
            continue;
        }
        if (f == 0) {
            rho = std::exp(x);
            eta = entropy_at_temperature(rho, T);
            return std::isfinite(rho) && rho > min_density() && rho < max_density() && std::isfinite(eta);
        }
        if (f > 0) hi = x;
        else lo = x;
        Real xn = d > 0 ? x - f / d : std::numeric_limits<Real>::quiet_NaN();
        if (!std::isfinite(xn) || xn <= lo || xn >= hi || std::abs(xn - x) > step) {
            if (std::isfinite(lo) && std::isfinite(hi) && (!guess || hi - lo <= 2 * step)) xn = 0.5 * (lo + hi);
            else xn = f > 0 ? std::max(x - step, std::isfinite(lo) ? 0.5 * (x + lo) : x - step)
                            : std::min(x + step, std::isfinite(hi) ? 0.5 * (x + hi) : x + step);
        }
        const bool done = std::abs(xn - x) <= 1e-15 * (1 + std::abs(x)) || (std::isfinite(lo) && std::isfinite(hi) &&
                                                                          hi - lo <= 4e-16 * (1 + std::abs(x)));
        x = xn;
        if (done) {
            rho = std::exp(x);
            eta = entropy_at_temperature(rho, T);
            return std::isfinite(rho) && rho > min_density() && rho < max_density() && std::isfinite(eta);
        }
    }
    return false;
}

Real EquationOfState::temperature(Real rho, Real eta) const
{
    Scalar e, T, p;
    evaluate(rho, eta, e, T, p);
    return re(T);
}

Real EquationOfState::max_density() const { return inf; }

Real EquationOfState::min_density() const { return 0; }

void EquationOfState::pressure_and_potential(Real rho, Real eta, Real& p, Real& mu) const
{
    Scalar e, T, ps;
    evaluate(rho, eta, e, T, ps);
    p = re(ps);
    mu = re(e) + p / rho - re(T) * eta;
}

std::vector<std::string> EquationOfState::types()
{
    return {"ideal-gas", "stiffened-gas", "noble-abel", "noble-abel-stiffened-gas", "van-der-waals", "jwl",
            "mie-gruneisen"};
}

std::unique_ptr<EquationOfState> EquationOfState::make_ideal_gas(Real gamma, Real gas_constant)
{
    return std::make_unique<IdealGasEos>(gamma, gas_constant);
}

std::unique_ptr<EquationOfState> EquationOfState::of_hamiltonian(const Config& block)
{
    if (block.has("eos")) {
        if (block.has("gamma") || block.has("gas_constant"))
            throw ConfigError(block.path() + ".eos", "give either 'eos' or the ideal-gas keys 'gamma' and 'gas_constant'");
        return create(block.child("eos"));
    }
    return make_ideal_gas(ratio_of_specific_heats(block), positive(block, "gas_constant", 1.0));
}

std::unique_ptr<EquationOfState> EquationOfState::create(const Config& b)
{
    if (!b.is_map() || !b.has("type")) throw ConfigError(b.path(), "expected a map with the equation of state 'type'");
    const std::string type = b.get<std::string>("type");
    if (type == "ideal-gas") {
        b.expect_keys({"type", "gamma", "gas_constant"});
        return make_ideal_gas(ratio_of_specific_heats(b), positive(b, "gas_constant", 1.0));
    }
    if (type == "stiffened-gas" || type == "noble-abel" || type == "noble-abel-stiffened-gas") {
        if (type == "stiffened-gas") b.expect_keys({"type", "gamma", "p_inf", "cv", "q"});
        else if (type == "noble-abel") b.expect_keys({"type", "gamma", "b", "cv", "q"});
        else b.expect_keys({"type", "gamma", "p_inf", "b", "cv", "q"});
        const Real g = ratio_of_specific_heats(b);
        return std::make_unique<NasgEos>(type, g, positive(b, "cv", 1 / (g - 1)), nonnegative(b, "p_inf", 0),
                                         nonnegative(b, "b", 0), finite(b, "q", 0));
    }
    if (type == "van-der-waals") {
        b.expect_keys({"type", "a", "b", "gamma", "gas_constant"});
        return std::make_unique<VanDerWaalsEos>(nonnegative(b, "a", 0), nonnegative(b, "b", 0),
                                                ratio_of_specific_heats(b), positive(b, "gas_constant", 1.0));
    }
    if (type == "jwl") {
        b.expect_keys({"type", "A", "B", "R1", "R2", "omega", "rho0", "cv", "q"});
        for (const char* k : {"A", "B", "R1", "R2", "omega", "rho0"})
            if (!b.has(k)) throw ConfigError(b.path(), std::string("jwl needs '") + k + "'");
        return std::make_unique<JwlEos>(finite(b, "A", 0), finite(b, "B", 0), positive(b, "R1", 1),
                                        positive(b, "R2", 1), positive(b, "omega", 1), positive(b, "rho0", 1),
                                        positive(b, "cv", 1), finite(b, "q", 0));
    }
    if (type == "mie-gruneisen") {
        b.expect_keys({"type", "rho0", "c0", "s", "Gamma0", "cv", "chi_range", "table_cells"});
        for (const char* k : {"rho0", "c0", "s", "Gamma0"})
            if (!b.has(k)) throw ConfigError(b.path(), std::string("mie-gruneisen needs '") + k + "'");
        const Real s = nonnegative(b, "s", 0);
        Real lo = -1, hi = s > 0 ? 0.9 / s : 0.9;
        if (b.has("chi_range")) {
            const Config c = b.child("chi_range");
            if (!c.is_sequence() || c.size() != 2) throw ConfigError(c.path(), "expected [lower, upper]");
            lo = c.at(0).as<Real>();
            hi = c.at(1).as<Real>();
        }
        if (!(lo < 0 && hi > 0 && hi < 1 && (s <= 0 || hi < 1 / s)))
            throw ConfigError(b.path() + ".chi_range", "needs lower < 0 < upper < min(1, 1/s)");
        const int cells = b.get<int>("table_cells", 4096);
        if (cells < 16) throw ConfigError(b.path() + ".table_cells", "must be at least 16");
        return std::make_unique<MieGruneisenEos>(positive(b, "rho0", 1), positive(b, "c0", 1), s,
                                                 positive(b, "Gamma0", 1), positive(b, "cv", 1), lo, hi, cells);
    }
    throw ConfigError(b.path() + ".type", "unknown equation of state '" + type + "'");
}

// ------------------------------------------------------------------------------- Gruneisen family

namespace {

/// The formulas of kernels::Gruneisen with the curves of @p eos.
struct CalledCurves : kernels::Gruneisen<CalledCurves> {
    explicit CalledCurves(const GruneisenEquationOfState& e) : cv(e.cv()), eos(e) {}
    void curves(Real rho, kernels::Curves& c) const { eos.curves(rho, c); }
    [[nodiscard]] bool in_domain(Real rho) const { return rho > eos.min_density() && rho < eos.max_density(); }
    Real cv;
    const GruneisenEquationOfState& eos;
};

} // namespace

void GruneisenEquationOfState::evaluate(Scalar rho, Scalar eta, Scalar& e, Scalar& T, Scalar& p) const
{
    EosPointValues<Real> v;
    CalledCurves(*this).point_values(rho, eta, v);
    e = v.e;
    T = v.T;
    p = v.p;
}

declib::Expr GruneisenEquationOfState::specific_energy(const declib::Expr& rho, const declib::Expr& eta) const
{
    const declib::Expr e = cv_ * vw::exp(log_temperature(rho) + (1 / cv_) * eta);
    const declib::Expr ec = cold_energy(rho);
    return ec ? ec + e : e;
}

void GruneisenEquationOfState::response(Real rho, Real eta, Real& c2, Real& cv, Real& pT) const
{
    EosPointValues<Real> v;
    CalledCurves(*this).point_values(rho, eta, v);
    c2 = v.c2;
    cv = v.cv;
    pT = v.pT;
}

bool GruneisenEquationOfState::entropy(Real rho, Real p, Real& eta) const { return CalledCurves(*this).entropy(rho, p, eta); }

Real GruneisenEquationOfState::temperature(Real rho, Real eta) const
{
    Curves c;
    curves(rho, c);
    return std::exp(re(c.L) + eta / cv_);
}

Real GruneisenEquationOfState::entropy_at_temperature(Real rho, Real T) const
{
    Curves c;
    curves(rho, c);
    return cv_ * (std::log(T) - re(c.L));
}

Real GruneisenEquationOfState::cold_pressure(Real rho) const
{
    Curves c;
    curves(rho, c);
    return rho * rho * re(c.ec1);
}

bool GruneisenEquationOfState::point_values(const Real& rho, const Real& eta, EosPointValues<Real>& v) const
{
    CalledCurves(*this).point_values(rho, eta, v);
    return true;
}

bool GruneisenEquationOfState::point_values(const Dual& rho, const Dual& eta, EosPointValues<Dual>& v) const
{
    CalledCurves(*this).point_values(rho, eta, v);
    return true;
}

bool GruneisenEquationOfState::point_values(const HyperDual& rho, const HyperDual& eta,
                                            EosPointValues<HyperDual>& v) const
{
    CalledCurves(*this).point_values(rho, eta, v);
    return true;
}

bool GruneisenEquationOfState::helmholtz(Real rho, Real T, HelmholtzDerivatives& h) const
{
    // F = h(rho) + c_v rho T (1 - log T) + c_v T k(rho), with h = rho e_c and k = rho L.
    if (!(rho > 0 && T > 0)) return false;
    Curves c;
    curves(rho, c);
    const Real h2 = re(2.0 * c.ec1 + rho * c.ec2), h3 = re(3.0 * c.ec2 + rho * c.ec3);
    const Real k1 = re(c.L + rho * c.L1), k2 = re(2.0 * c.L1 + rho * c.L2), k3 = re(3.0 * c.L2 + rho * c.L3);
    h.rr = h2 + cv_ * T * k2;
    h.rT = cv_ * (k1 - std::log(T));
    h.TT = -cv_ * rho / T;
    h.rrr = h3 + cv_ * T * k3;
    h.rrT = cv_ * k2;
    h.rTT = -cv_ / T;
    h.TTT = cv_ * rho / (T * T);
    return std::isfinite(h.rr) && std::isfinite(h.rT) && std::isfinite(h.rrr);
}

Real GruneisenEquationOfState::isothermal_stiffness(Real rho, Real T) const
{
    Curves c;
    curves(rho, c);
    const Real r2 = rho * rho;
    return 2 * rho * re(c.ec1) + r2 * re(c.ec2) + cv_ * T * (2 * rho * re(c.L1) + r2 * re(c.L2));
}

} // namespace gemina
