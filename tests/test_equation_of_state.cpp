// Equations of state of the compressible Euler Hamiltonian: thermodynamic consistency of every type
// (T = de/deta, p = rho^2 de/drho, the sound speed and the other responses by finite differences),
// the inversions entropy(rho, p) and intensive_state(mu, T), the Helmholtz derivatives, and configuration errors.
#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/equation_of_state.hpp"
#include "gemina/system/kernel_functions.hpp"

using namespace gemina;

namespace {

/// An equation of state and a few (rho, p) states inside its domain.
struct Case {
    std::string block;
    std::vector<std::pair<Real, Real>> states;
};

std::vector<Case> cases()
{
    return {
        {"{type: ideal-gas, gamma: 1.4}", {{1.0, 1.0}, {0.125, 0.1}, {5.0, 460.0}}},
        {"{type: ideal-gas, gamma: 1.6666666666666667, gas_constant: 287.0}", {{1.2, 1e5}, {1e-3, 1e-2}}},
        {"{type: stiffened-gas, gamma: 4.4, p_inf: 6e8, cv: 1816.0}", {{1000.0, 1e9}, {1000.0, 1e5}, {990.0, -1e8}}},
        {"{type: stiffened-gas, gamma: 4.4, p_inf: 1.0}", {{1.0, 1e-6}, {3.0, 5.0}}},
        {"{type: noble-abel, gamma: 1.4, b: 0.5}", {{1.0, 1.0}, {1.9, 10.0}}},
        {"{type: noble-abel-stiffened-gas, gamma: 1.19, p_inf: 6.217e8, b: 6.61e-4, cv: 3610.0, q: -1.177788e6}",
         {{1050.0, 1e9}, {1000.0, 1e5}}},
        {"{type: van-der-waals, a: 1.0, b: 0.075, gamma: 1.4}", {{1.0, 1.0}, {0.1, 0.09}, {10.0, 50.0}, {1.0, 5.0}}},
        {"{type: van-der-waals, a: 3.0, b: 0.3333333333333333, gamma: 1.0125, gas_constant: 2.6666666666666665}",
         {{0.8, 1.05}, {0.4, 0.78}}},
        {"{type: jwl, A: 8.545, B: 0.205, R1: 4.6, R2: 1.35, omega: 0.25, rho0: 1.84}", {{1.7, 10.0}, {1.0, 1.0}}},
        {"{type: jwl, A: 1.0, B: -1.0, R1: 2.0, R2: 1.0, omega: 1.0, rho0: 1.0}", {{1.0, 1.0}, {1.2, 1.5}}},
        {"{type: mie-gruneisen, rho0: 2790.0, c0: 5330.0, s: 1.34, Gamma0: 2.0, cv: 900.0}",
         {{3200.0, 4e10}, {2790.0, 1e9}, {3500.0, 1e11}}},
    };
}

std::unique_ptr<EquationOfState> make(const std::string& block) { return EquationOfState::create(Config::load_string(block)); }

struct Values {
    Real e, T, p, mu;
};

Values at(const EquationOfState& eos, Real rho, Real eta)
{
    Scalar e, T, p;
    eos.evaluate(rho, eta, e, T, p);
    const Scalar mu = eos.chemical_potential(rho, eta, e, T, p);
    return {PetscRealPart(e), PetscRealPart(T), PetscRealPart(p), PetscRealPart(mu)};
}

/// Central difference of f in x with the step h.
template <class F>
Real diff(F f, Real x, Real h)
{
    return (f(x + h) - f(x - h)) / (2 * h);
}

} // namespace

TEST(EquationOfState, ResponsesFollowFromTheFundamentalRelation)
{
    for (const auto& c : cases()) {
        const auto eos = make(c.block);
        for (const auto& [rho, p0] : c.states) {
            Real eta;
            ASSERT_TRUE(eos->entropy(rho, p0, eta)) << c.block << " rho " << rho << " p " << p0;
            const Values v = at(*eos, rho, eta);
            const std::string what = c.block + " rho " + std::to_string(rho) + " p " + std::to_string(p0);
            EXPECT_NEAR(v.p, p0, 1e-10 * std::abs(p0) + 1e-12 * rho * std::abs(v.e)) << what;
            EXPECT_GT(v.T, 0) << what;
            const Real hr = 1e-5 * rho, he = 1e-5 * std::max(1.0, std::abs(eta));
            // T = de/deta, p = rho^2 de/drho, mu = e + p / rho - T eta.
            const Real dedeta = diff([&](Real s) { return at(*eos, rho, s).e; }, eta, he);
            const Real dedrho = diff([&](Real r) { return at(*eos, r, eta).e; }, rho, hr);
            const Real escale = std::abs(v.e) + v.T * std::max(1.0, std::abs(eta)) + std::abs(v.p) / rho;
            EXPECT_NEAR(dedeta, v.T, 1e-7 * escale / std::max(1.0, std::abs(eta))) << what;
            EXPECT_NEAR(rho * rho * dedrho, v.p, 1e-7 * rho * escale) << what;
            EXPECT_NEAR(v.mu, v.e + v.p / rho - v.T * eta, 1e-12 * escale) << what;
            // c^2 = (dp/drho)_eta, c_v = T / (dT/deta)_rho, p_T = (dp/dT)_rho.
            Real c2, cv, pT;
            eos->response(rho, eta, c2, cv, pT);
            const Real dpdrho = diff([&](Real r) { return at(*eos, r, eta).p; }, rho, hr);
            const Real dTdeta = diff([&](Real s) { return at(*eos, rho, s).T; }, eta, he);
            const Real dpdeta = diff([&](Real s) { return at(*eos, rho, s).p; }, eta, he);
            EXPECT_GT(c2, 0) << what;
            EXPECT_NEAR(c2, dpdrho, 1e-6 * (c2 + std::abs(v.p) / rho)) << what;
            EXPECT_NEAR(cv, v.T / dTdeta, 1e-6 * cv) << what;
            EXPECT_NEAR(pT, dpdeta / dTdeta, 1e-6 * std::abs(pT)) << what;
            // The thermal pressure T (dp/dT)_rho is the pressure above the cold curve.
            EXPECT_NEAR(v.p - eos->cold_pressure(rho), v.T * pT, 1e-9 * (std::abs(v.p) + std::abs(eos->cold_pressure(rho))))
                << what;
        }
    }
}

TEST(EquationOfState, IntensiveStateInvertsTheChemicalPotentialAndTemperature)
{
    for (const auto& c : cases()) {
        const auto eos = make(c.block);
        for (const auto& [rho, p0] : c.states) {
            Real eta;
            ASSERT_TRUE(eos->entropy(rho, p0, eta));
            const Values v = at(*eos, rho, eta);
            EXPECT_NEAR(eos->temperature(rho, eta), v.T, 1e-12 * v.T) << c.block;
            EXPECT_NEAR(eos->entropy_at_temperature(rho, v.T), eta, 1e-10 * std::max(1.0, std::abs(eta))) << c.block;
            // From a guess 20% off, and without a guess where the isotherm is monotone (everywhere but
            // below the van der Waals critical temperature 8 a / (27 b R)).
            Real cv, c2, pT;
            eos->response(rho, eta, c2, cv, pT);
            const bool vdw_subcritical = c.block.find("van-der-waals") != std::string::npos &&
                                         c.block.find("a: 1.0, b: 0.075") != std::string::npos && v.T < 8 / (27 * 0.075);
            for (Real guess : {1.2 * rho, 0.8 * rho, vdw_subcritical ? 0.9 * rho : 0.0}) {
                Real r2 = guess, e2;
                ASSERT_TRUE(eos->intensive_state(v.mu, v.T, r2, e2)) << c.block << " rho " << rho << " p " << p0;
                EXPECT_NEAR(r2, rho, 1e-9 * rho) << c.block << " p " << p0 << " guess " << guess;
                EXPECT_NEAR(e2, eta, 1e-8 * std::max(1.0, std::abs(eta))) << c.block << " p " << p0 << " guess " << guess;
            }
        }
    }
}

TEST(EquationOfState, HelmholtzDerivativesFollowFromTheFundamentalRelation)
{
    // F(rho, T) = rho e - T s has F_rho = mu and F_T = -s; its second and third derivatives (helmholtz(), the
    // derivatives of the Gibbs-Duhem face values) match central differences of mu, s and of themselves.
    for (const auto& c : cases()) {
        const auto eos = make(c.block);
        for (const auto& [rho, p0] : c.states) {
            Real eta;
            ASSERT_TRUE(eos->entropy(rho, p0, eta));
            const Real T = at(*eos, rho, eta).T;
            const std::string what = c.block + " rho " + std::to_string(rho) + " p " + std::to_string(p0);
            auto mu = [&](Real r, Real t) { return at(*eos, r, eos->entropy_at_temperature(r, t)).mu; };
            auto s = [&](Real r, Real t) { return r * eos->entropy_at_temperature(r, t); };
            auto H = [&](Real r, Real t) {
                HelmholtzDerivatives h;
                EXPECT_TRUE(eos->helmholtz(r, t, h)) << what;
                return h;
            };
            const HelmholtzDerivatives h = H(rho, T);
            const Real hr = 1e-4 * rho, hT = 1e-4 * T;
            // |f| / h bounds the round-off of a central difference of f.
            auto check = [&](Real exact, Real fp, Real fm, Real step, const char* name) {
                const Real fd = (fp - fm) / (2 * step);
                EXPECT_NEAR(fd, exact, 1e-6 * std::abs(exact) + 1e-6 * (std::abs(fp) + std::abs(fm)) / step + 1e-7 * std::abs(fd))
                    << what << " " << name;
            };
            check(h.rr, mu(rho + hr, T), mu(rho - hr, T), hr, "F_rr");
            check(h.rT, mu(rho, T + hT), mu(rho, T - hT), hT, "F_rT");
            check(h.TT, -s(rho, T + hT), -s(rho, T - hT), hT, "F_TT");
            check(h.rrr, H(rho + hr, T).rr, H(rho - hr, T).rr, hr, "F_rrr");
            check(h.rrT, H(rho, T + hT).rr, H(rho, T - hT).rr, hT, "F_rrT");
            check(h.rTT, H(rho, T + hT).rT, H(rho, T - hT).rT, hT, "F_rTT");
            check(h.TTT, H(rho, T + hT).TT, H(rho, T - hT).TT, hT, "F_TTT");
        }
    }
}

TEST(EquationOfState, PointValuesCarryExactDerivatives)
{
    // point_values() in Real numbers is evaluate() and response() exactly; in Dual numbers its first
    // derivatives in rho and eta, and in HyperDual numbers its second, match central differences of the
    // values and of the first derivatives. They rest on the fourth derivatives of the curves.
    for (const auto& c : cases()) {
        const auto eos = make(c.block);
        for (const auto& [rho, p0] : c.states) {
            Real eta;
            ASSERT_TRUE(eos->entropy(rho, p0, eta));
            const std::string what = c.block + " rho " + std::to_string(rho) + " p " + std::to_string(p0);
            EosPointValues<Real> v;
            ASSERT_TRUE(eos->point_values(rho, eta, v)) << what;
            const Values w = at(*eos, rho, eta);
            Real c2, cv, pT;
            eos->response(rho, eta, c2, cv, pT);
            EXPECT_EQ(v.e, w.e) << what;
            EXPECT_EQ(v.T, w.T) << what;
            EXPECT_EQ(v.p, w.p) << what;
            EXPECT_EQ(v.c2, c2) << what;
            EXPECT_EQ(v.pT, pT) << what;
            EXPECT_EQ(v.cv, cv) << what;

            // Values (order 0), first derivatives along (dr, de) (order 1) of e, T, p, c2, pT.
            auto fields = [&](Real r, Real t, Real dr, Real de, int order) {
                std::vector<Real> out;
                if (order == 0) {
                    EosPointValues<Real> q;
                    EXPECT_TRUE(eos->point_values(r, t, q));
                    out = {q.e, q.T, q.p, q.c2, q.pT};
                } else {
                    EosPointValues<Dual> q;
                    EXPECT_TRUE(eos->point_values(Dual(r, dr), Dual(t, de), q));
                    out = {q.e.d, q.T.d, q.p.d, q.c2.d, q.pT.d};
                }
                return out;
            };
            // Directions scaled to the state; central differences with the step hr along them.
            const Real se = std::max(std::abs(eta), cv), hr = 1e-5;
            const char* names[] = {"e", "T", "p", "c2", "pT"};
            for (const auto& [dr, de] : {std::pair<Real, Real>{rho, 0}, {0, se}, {0.5 * rho, 0.7 * se}}) {
                const std::vector<Real> fp0 = fields(rho + hr * dr, eta + hr * de, 0, 0, 0),
                                        fm0 = fields(rho - hr * dr, eta - hr * de, 0, 0, 0),
                                        f0 = fields(rho, eta, 0, 0, 0), d1 = fields(rho, eta, dr, de, 1),
                                        fp1 = fields(rho + hr * dr, eta + hr * de, dr, de, 1),
                                        fm1 = fields(rho - hr * dr, eta - hr * de, dr, de, 1);
                EosPointValues<HyperDual> q;
                ASSERT_TRUE(eos->point_values(HyperDual(rho, dr, dr), HyperDual(eta, de, de), q));
                const Real d2[] = {q.e.ab, q.T.ab, q.p.ab, q.c2.ab, q.pT.ab};
                const Real d1h[] = {q.e.a, q.T.a, q.p.a, q.c2.a, q.pT.a};
                for (int k = 0; k < 5; ++k) {
                    const auto kk = static_cast<std::size_t>(k);
                    const Real fd1 = (fp0[kk] - fm0[kk]) / (2 * hr), fd2 = (fp1[kk] - fm1[kk]) / (2 * hr);
                    // Truncation, round-off of the differences, and a floor for derivatives that vanish.
                    const Real floor = 1e-10 * std::abs(f0[kk]);
                    const Real tol1 = 1e-6 * std::abs(d1[kk]) + 1e-8 * (std::abs(fp0[kk]) + std::abs(fm0[kk])) / hr + floor;
                    const Real tol2 = 1e-6 * std::abs(d2[k]) + 1e-8 * (std::abs(fp1[kk]) + std::abs(fm1[kk])) / hr + floor;
                    EXPECT_NEAR(fd1, d1[kk], tol1) << what << " d " << names[k] << " along " << dr << ", " << de;
                    EXPECT_NEAR(fd2, d2[k], tol2) << what << " d2 " << names[k] << " along " << dr << ", " << de;
                    EXPECT_EQ(d1h[k], d1[kk]) << what << " " << names[k];
                }
            }
        }
    }
}

TEST(EquationOfState, KernelsOfAPlainTypeGiveTheValuesOfTheObject)
{
    // The kernels of a cell with the equation of state as a plain type, whose code generated loops contain, against the
    // same kernels calling the object: values, Jacobians and second derivatives.
    for (const auto& c : cases()) {
        const auto eos = make(c.block);
        EXPECT_FALSE(std::holds_alternative<std::monostate>(eos->kernel()));
        for (const auto& [rho, p0] : c.states) {
            SCOPED_TRACE(c.block + " rho " + std::to_string(rho) + " p " + std::to_string(p0));
            Real eta;
            ASSERT_TRUE(eos->entropy(rho, p0, eta));
            const Real w = 8, r = rho / w; // a cell of volume 1 / 8
            const auto f = kernel_function<kernels::CellThermodynamics>("cell", *eos, 2);
            const auto g = kernel_function("cell", kernels::CellThermodynamics<CalledEos, 2>{{eos.get()}}, {.code = false});
            EXPECT_NE(f->code(), nullptr);
            EXPECT_EQ(g->code(), nullptr);
            const std::vector<Real> x{r, r * eta, w, 0.3 * r, -0.2 * r}, v{0.1 * r, 0.2 * r * eta, 0, r, r};
            std::vector<Real> a(35), b(35);
            const auto same = [&](std::size_t n, const char* what) {
                for (std::size_t i = 0; i < n; ++i)
                    EXPECT_NEAR(a[i], b[i], 1e-13 * (1e-300 + std::abs(b[i]))) << what << " " << i;
            };
            f->value(x.data(), a.data());
            g->value(x.data(), b.data());
            same(7, "value");
            f->jacobian(x.data(), a.data());
            g->jacobian(x.data(), b.data());
            same(35, "Jacobian");
            f->second_derivatives(x.data(), v.data(), a.data());
            g->second_derivatives(x.data(), v.data(), b.data());
            same(35, "second derivatives");

            // The energy balance finds the entropy of the energy it is given, from another one: no work, no motion.
            const auto balance = kernel_function<kernels::EnergyBalance>("balance", *eos, 1, {.iterates = true});
            Real cv, c2, pT;
            eos->response(rho, eta, c2, cv, pT);
            std::vector<Real> in{w, r, r * eta, 0, 0, 0, 0, r, r * (eta + 0.1 * cv), 0};
            balance->value(in.data(), a.data());
            EXPECT_NEAR(a[0], r * eta, 1e-9 * r * (std::abs(eta) + cv * (1 + std::abs(at(*eos, rho, eta).e / (cv * at(*eos, rho, eta).T)))));
            in[7] = -r;
            EXPECT_THROW(balance->value(in.data(), a.data()), declib::Error);
        }
    }
}

TEST(EquationOfState, DensitiesOutsideTheTableAreAnError)
{
    const auto eos = make("{type: mie-gruneisen, rho0: 1.0, c0: 1.0, s: 1.5, Gamma0: 1.0, cv: 1.0, chi_range: [-0.5, 0.5]}");
    KernelOptions o;
    o.message = [&eos](int, const Real* in) { return eos->outside(in[0] * in[2]); };
    const auto cell = kernel_function<kernels::CellThermodynamics>("cell", *eos, 1, std::move(o));
    std::vector<Real> x{1.2, 0.1, 1, 0}, y(7);
    cell->value(x.data(), y.data());
    x[0] = 2.5; // the table ends at 2
    try {
        cell->value(x.data(), y.data());
        ADD_FAILURE() << "no error";
    } catch (const declib::Error& e) {
        EXPECT_NE(std::string(e.what()).find("density 2.5"), std::string::npos) << e.what();
        EXPECT_NE(std::string(e.what()).find("widen chi_range"), std::string::npos) << e.what();
    }
}

TEST(EquationOfState, GibbsDuhemKernelsGiveTheValuesOfTheObject)
{
    // The face values between two states, with the equation of state as a plain type and as an object: the values with
    // rho_f [mu] + s_f [T] = [p], Jacobians and second derivatives, and the error of a face without a state.
    for (const auto& c : cases()) {
        const auto eos = make(c.block);
        for (std::size_t i = 0; i + 1 < c.states.size(); ++i) {
            SCOPED_TRACE(c.block + " states " + std::to_string(i));
            Values v[2];
            Real rho[2];
            for (std::size_t j = 0; j < 2; ++j) {
                Real eta;
                rho[j] = c.states[i + j].first;
                ASSERT_TRUE(eos->entropy(rho[j], c.states[i + j].second, eta));
                v[j] = at(*eos, rho[j], eta);
            }
            const auto f = eos_kernel_function("face", *eos, []<class E>(const E& e) { return kernels::GibbsDuhemValues<E>{{e, {}}}; });
            const auto g = kernel_function("face", kernels::GibbsDuhemValues<CalledEos>{{{eos.get()}, {}}}, {.code = false});
            EXPECT_NE(f->code(), nullptr);
            EXPECT_EQ(g->code(), nullptr);
            std::vector<Real> x{0.5 * (v[0].mu + v[1].mu), v[0].mu - v[1].mu, 0.5 * (v[0].T + v[1].T), v[0].T - v[1].T,
                                0.5 * (rho[0] + rho[1]), rho[0] - rho[1], 1};
            const std::vector<Real> d{0.01 * v[0].T, 0.02 * v[0].T, 0.01 * v[0].T, -0.01 * v[0].T, 0, 0, 0};
            std::vector<Real> a(14), b(14);
            const auto same = [&](std::size_t n, const char* what) {
                Real size = 0;
                for (std::size_t k = 0; k < n; ++k) size = std::max(size, std::abs(b[k]));
                for (std::size_t k = 0; k < n; ++k) EXPECT_NEAR(a[k], b[k], 1e-11 * size) << what << " " << k;
            };
            f->value(x.data(), a.data());
            g->value(x.data(), b.data());
            same(2, "value");
            // Between the later states of the first van der Waals gas the path crosses its two-phase region, where rho
            // jumps from one branch of the isotherm to the other and the integrals do not add up to [p].
            const bool two_phases = c.block.starts_with("{type: van-der-waals, a: 1.0") && i > 0;
            const Real terms = std::abs(a[0] * x[1]) + std::abs(a[1] * x[3]) + std::abs(v[0].p) + std::abs(v[1].p);
            if (!two_phases) EXPECT_NEAR(a[0] * x[1] + a[1] * x[3], v[0].p - v[1].p, 1e-10 * terms);
            f->jacobian(x.data(), a.data());
            g->jacobian(x.data(), b.data());
            same(14, "Jacobian");
            f->second_derivatives(x.data(), d.data(), a.data());
            g->second_derivatives(x.data(), d.data(), b.data());
            same(14, "second derivatives");
            x[2] = -1; // no state has a negative temperature
            EXPECT_THROW(f->value(x.data(), a.data()), declib::Error);
            x[6] = 0; // a face of the boundary has no values
            f->value(x.data(), a.data());
            EXPECT_EQ(a[0], 0);
        }
    }
}

TEST(EquationOfState, ScaledIsTheSameEquationOfState)
{
    for (const Case& c : cases()) {
        const auto eos = make(c.block);
        const auto [r0, p0] = c.states[0];
        // The entropy size is not c_v, and the energy size not p / rho.
        const EquationOfState::Sizes z{.density = 1.3 * r0, .energy = 0.6 * p0 / r0, .entropy = 0.7 * eos->specific_heat()};
        const Real psize = z.density * z.energy, Tsize = z.energy / z.entropy;
        const auto once = eos->scaled(z);
        // Scaling twice is scaling by the product.
        const auto twice = eos->scaled({.density = 5.0, .energy = 0.2, .entropy = 3.0})
                               ->scaled({.density = z.density / 5, .energy = z.energy / 0.2, .entropy = z.entropy / 3});
        EXPECT_EQ(once->type(), eos->type());
        for (const auto* hat : {once.get(), twice.get()})
            for (const auto& [rho, p] : c.states) {
                SCOPED_TRACE(c.block + " rho " + std::to_string(rho));
                Real eta = 0, etahat = 0;
                ASSERT_TRUE(eos->entropy(rho, p, eta));
                ASSERT_TRUE(hat->entropy(rho / z.density, p / psize, etahat));
                const Real cv = eos->specific_heat(), r = rho / z.density;
                EXPECT_NEAR(hat->specific_heat() * z.entropy, cv, 1e-14 * cv);
                EXPECT_NEAR(etahat * z.entropy, eta, 1e-13 * (cv + std::abs(eta)));
                const Values a = at(*eos, rho, eta), b = at(*hat, r, eta / z.entropy);
                // The pressure and the energy are sums of a cold and a thermal part.
                const Real cold = std::abs(eos->cold_pressure(rho)), P = cold + std::abs(p), E = std::abs(a.e) + P / rho;
                EXPECT_NEAR(b.T * Tsize, a.T, 1e-12 * a.T);
                EXPECT_NEAR(b.p * psize, a.p, 1e-12 * P);
                EXPECT_NEAR(b.e * z.energy, a.e, 1e-12 * E);
                EXPECT_NEAR(b.mu * z.energy, a.mu, 1e-12 * (E + std::abs(a.T * eta)));
                Real c2, cva, pT, d2, cvb, qT;
                eos->response(rho, eta, c2, cva, pT);
                hat->response(r, eta / z.entropy, d2, cvb, qT);
                EXPECT_NEAR(d2 * z.energy, c2, 1e-12 * (std::abs(c2) + P / rho));
                EXPECT_NEAR(qT * psize / Tsize, pT, 1e-12 * pT);
                Real rback = r, eback = 0;
                ASSERT_TRUE(hat->intensive_state(b.mu, b.T, rback, eback));
                EXPECT_NEAR(rback, r, 1e-8 * r);
                EosPointValues<Real> v;
                ASSERT_TRUE(hat->point_values(r, eta / z.entropy, v));
                EXPECT_NEAR(v.p, b.p, 1e-13 * P / psize);
                EXPECT_NEAR(v.T, b.T, 1e-13 * b.T);
            }
    }
}

TEST(EquationOfState, IdealGasMatchesTheClosedForm)
{
    const auto eos = make("{type: ideal-gas, gamma: 1.4, gas_constant: 2.0}");
    Real gamma = 0, R = 0;
    ASSERT_TRUE(eos->ideal_gas(gamma, R));
    EXPECT_EQ(gamma, 1.4);
    EXPECT_EQ(R, 2.0);
    const Real cv = R / (gamma - 1), rho = 0.7, p = 3.0;
    Real eta;
    ASSERT_TRUE(eos->entropy(rho, p, eta));
    EXPECT_NEAR(eta, cv * std::log(p / std::pow(rho, gamma)), 1e-13);
    const Values v = at(*eos, rho, eta);
    EXPECT_NEAR(v.T, p / (rho * R), 1e-13);
    EXPECT_NEAR(v.e, cv * v.T, 1e-13);
    EXPECT_NEAR(v.mu, (gamma * cv - eta) * v.T, 1e-12);
    Real c2, cvr, pT;
    eos->response(rho, eta, c2, cvr, pT);
    EXPECT_NEAR(c2, gamma * p / rho, 1e-12);
    // A stiffened gas with p_inf = 0 and the legacy factory are the same ideal gas.
    for (const auto& other : {make("{type: stiffened-gas, gamma: 1.4, p_inf: 0.0, cv: 5.0}"),
                              EquationOfState::make_ideal_gas(1.4, 2.0)}) {
        const Values w = at(*other, rho, eta);
        EXPECT_NEAR(w.p, p, 1e-12) << other->type();
        EXPECT_NEAR(w.T, v.T, 1e-12) << other->type();
    }
}

TEST(EquationOfState, DomainLimits)
{
    EXPECT_NEAR(make("{type: van-der-waals, a: 1.0, b: 0.075, gamma: 1.4}")->max_density(), 1 / 0.075, 1e-12);
    EXPECT_NEAR(make("{type: noble-abel, gamma: 1.4, b: 0.5}")->max_density(), 2.0, 1e-12);
    EXPECT_TRUE(std::isinf(make("{type: stiffened-gas, gamma: 4.4, p_inf: 1.0}")->max_density()));
    Real eta;
    // Below the cold curve there is no state with positive temperature.
    EXPECT_FALSE(make("{type: stiffened-gas, gamma: 4.4, p_inf: 1.0}")->entropy(1.0, -2.0, eta));
    EXPECT_FALSE(make("{type: ideal-gas, gamma: 1.4}")->entropy(1.0, -1.0, eta));
    EXPECT_FALSE(make("{type: van-der-waals, a: 1.0, b: 0.075, gamma: 1.4}")->entropy(20.0, 1.0, eta));
}

TEST(EquationOfState, ConfigurationErrors)
{
    auto fails = [](const std::string& block) {
        EXPECT_THROW(EquationOfState::create(Config::load_string(block)), ConfigError) << block;
    };
    fails("{type: bogus}");
    fails("{gamma: 1.4}");
    fails("{type: ideal-gas, gamma: 1.0}");
    fails("{type: ideal-gas, gamma: 1.4, bogus: 1}");
    fails("{type: ideal-gas, gamma: 1.4, gas_constant: -1}");
    fails("{type: stiffened-gas, gamma: 4.4, p_inf: -1}");
    fails("{type: stiffened-gas, gamma: 4.4, cv: 0}");
    fails("{type: noble-abel, gamma: 1.4, b: -0.1}");
    fails("{type: van-der-waals, a: -1, b: 0.1}");
    fails("{type: jwl, A: 1.0, B: 1.0, R1: 2.0, R2: 1.0, omega: 0.0, rho0: 1.0}");
    fails("{type: jwl, A: 1.0, B: 1.0, R1: -2.0, R2: 1.0, omega: 0.3, rho0: 1.0}");
    fails("{type: mie-gruneisen, rho0: 2790.0, c0: 5330.0, s: 1.34, Gamma0: 2.0, cv: 900.0, chi_range: [0.5]}");
    fails("{type: mie-gruneisen, rho0: -1.0, c0: 5330.0, s: 1.34, Gamma0: 2.0, cv: 900.0}");
    EXPECT_EQ(EquationOfState::types().size(), 7u);
}
