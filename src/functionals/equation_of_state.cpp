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
    bool intensive_state(Real mu, Real T, Real& rho, Real& eta) const override { return k_.intensive_state(mu, T, rho, eta); }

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
    bool intensive_state(Real mu, Real T, Real& rho, Real& eta) const override { return gas_.intensive_state(mu, T, rho, eta); }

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

/// The cold curve of @c eos or a derivative of it in rho, as a Kokkos functor; NaN outside the table.
struct ColdCurve {
    kernels::MieGruneisen eos;
    int order = 0;

    KOKKOS_INLINE_FUNCTION Scalar operator()(Scalar rho) const
    {
        kernels::Curves c;
        eos.curves(rho, c);
        return order == 0 ? c.ec : order == 1 ? c.ec1 : order == 2 ? c.ec2 : c.ec3;
    }
};

/**
 * Mie-Gruneisen with the linear U_s-u_p Hugoniot as reference and Gamma rho = Gamma0 rho0:
 * p = p_H(rho) + Gamma0 rho0 (e - e_H(rho)), p_H = rho0 c0^2 chi / (1 - s chi)^2, e_H = p_H chi / (2 rho0),
 * chi = 1 - rho0 / rho, completed with a constant c_v. The cold curve solves
 * de_c/dchi = Gamma0 e_c + (p_H - Gamma0 rho0 e_H) / rho0 with e_c(0) = 0; it is tabulated on a
 * uniform grid in chi (exact integrating factor and 8-point Gauss quadrature per interval) and
 * interpolated by quintic Hermite polynomials with the exact first and second node derivatives (C2):
 * kernels::MieGruneisen.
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
        std::vector<Scalar> all;
        for (const auto* part : {&e_, &d_, &k_, &de_}) all.insert(all.end(), part->begin(), part->end());
        table_ = std::make_unique<const declib::KernelTable>(all);
        kernel_.cv = cv;
        kernel_.rho0 = rho0;
        kernel_.Gamma0 = Gamma0;
        kernel_.lo = lo_;
        kernel_.hi = hi_;
        kernel_.h = h_;
        kernel_.L0 = L0_;
        kernel_.n = n_;
        kernel_.table = table_->host();
    }
    [[nodiscard]] std::string type() const override { return "mie-gruneisen"; }
    [[nodiscard]] std::unique_ptr<EquationOfState> scaled(const Sizes& z) const override
    {
        return std::make_unique<MieGruneisenEos>(r0_ / z.density, c0_ / std::sqrt(z.energy), s_, G0_, cv_ / z.entropy, lo_,
                                                 hi_, n_, L1_ - std::log(z.energy), density_size_ * z.density);
    }
    void curves(Scalar rho, Curves& c) const override
    {
        if (!kernel_.in_table(rho)) throw Error(outside(rho));
        kernel_.curves(rho, c);
    }
    [[nodiscard]] std::string outside(Real rho) const override
    {
        return "mie-gruneisen: density " + std::to_string(density_size_ * rho) + " outside the tabulated range [" +
               std::to_string(density_size_ * min_density()) + ", " + std::to_string(density_size_ * max_density()) +
               "] (widen chi_range)";
    }
    [[nodiscard]] KernelEos kernel() const override { return kernel_; }
    [[nodiscard]] KernelEos device_kernel() const override { return on_device(); }
    [[nodiscard]] std::vector<declib::KernelTable> tables() const override { return {*table_}; }
    [[nodiscard]] declib::Expr cold_energy(const declib::Expr& rho) const override
    {
        // The chain e_c -> (e_c', e_c'') -> (e_c'', e_c'''), so that the gradient of the energy (e_c') has
        // exact first and second derivatives: the tendency's Hessian-vector products need e_c'''.
        using declib::PointwiseMap;
        const std::string name = "mie-gruneisen cold curve";
        std::shared_ptr<const PointwiseMap> map;
        for (int order = 2; order >= 0; --order)
            map = PointwiseMap::from_kernel(rho.space(), derivative_and_next(order),
                                            name + std::string(static_cast<std::size_t>(order), '\''), true, std::move(map));
        return (*map)(rho);
    }
    [[nodiscard]] declib::Expr log_temperature(const declib::Expr& rho) const override
    {
        return vw::plus(vw::divide(-G0_ * r0_, rho), G0_ + L0_);
    }
    [[nodiscard]] Real max_density() const override { return kernel_.max_density(); }
    [[nodiscard]] Real min_density() const override { return kernel_.min_density(); }

private:
    [[nodiscard]] kernels::MieGruneisen on_device() const
    {
        auto k = kernel_;
        k.table = table_->device();
        return k;
    }
    /// The derivatives @p order and order + 1 of the cold curve, with the table they read.
    [[nodiscard]] std::shared_ptr<const declib::detail::PointwiseKernel> derivative_and_next(int order) const
    {
        struct Kept {
            declib::KernelTable table;
            declib::detail::UnaryKernel<ColdCurve, ColdCurve> kernel;
        };
        const auto kept = std::make_shared<const Kept>(Kept{*table_, {ColdCurve{on_device(), order}, ColdCurve{on_device(), order + 1}}});
        return {kept, &kept->kernel};
    }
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
    std::unique_ptr<const declib::KernelTable> table_; // the same, one after the other
    kernels::MieGruneisen kernel_;                     // with the table on the host
};

} // namespace

// ------------------------------------------------------------------------------------------ base

bool EquationOfState::intensive_state(Real mu, Real T, Real& rho, Real& eta) const
{
    return kernels::find_density(CalledEos{this}, mu, T, rho, eta);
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
    [[nodiscard]] Real min_density() const { return eos.min_density(); }
    [[nodiscard]] Real max_density() const { return eos.max_density(); }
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

Real GruneisenEquationOfState::temperature(Real rho, Real eta) const { return CalledCurves(*this).temperature(rho, eta); }

Real GruneisenEquationOfState::entropy_at_temperature(Real rho, Real T) const
{
    return CalledCurves(*this).entropy_at_temperature(rho, T);
}

Real GruneisenEquationOfState::cold_pressure(Real rho) const { return CalledCurves(*this).cold_pressure(rho); }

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
    return CalledCurves(*this).helmholtz(rho, T, h);
}

Real GruneisenEquationOfState::isothermal_stiffness(Real rho, Real T) const
{
    return CalledCurves(*this).isothermal_stiffness(rho, T);
}

} // namespace gemina
