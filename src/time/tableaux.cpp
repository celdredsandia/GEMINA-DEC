#include "gemina/time/tableaux.hpp"

#include <cmath>
#include <functional>
#include <map>

#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

using Matrix = std::vector<std::vector<Real>>;

Matrix zeros(int s) { return Matrix(s, std::vector<Real>(s, 0.0)); }

std::vector<Real> row_sums(const Matrix& A)
{
    std::vector<Real> c;
    for (const auto& r : A) {
        Real sum = 0;
        for (Real v : r) sum += v;
        c.push_back(sum);
    }
    return c;
}

Tableau from_shu_osher(std::string name, int order, ShuOsher so, Real ssp, Real imag, std::string description)
{
    Tableau t;
    t.name = std::move(name);
    t.stages = static_cast<int>(so.alpha.size());
    t.order = order;
    t.linear_order = order;
    t.A = shu_osher_to_butcher(so, t.b);
    t.c = row_sums(t.A);
    t.shu_osher = std::move(so);
    t.ssp_coefficient = ssp;
    t.imaginary_stability = imag;
    t.description = std::move(description);
    return t;
}

Tableau from_butcher(std::string name, int order, int linear_order, Matrix A, std::vector<Real> b, Real imag,
                     std::string description)
{
    Tableau t;
    t.name = std::move(name);
    t.stages = static_cast<int>(b.size());
    t.order = order;
    t.linear_order = linear_order;
    t.A = std::move(A);
    t.b = std::move(b);
    t.c = row_sums(t.A);
    t.imaginary_stability = imag;
    t.description = std::move(description);
    return t;
}

/**
 * Kinnmark-Gray low-storage form: Y_1 = y^n, Y_k = y^n + beta_{k-1} dt f(Y_{k-1}),
 * y^{n+1} = y^n + dt f(Y_s). The stability polynomial is
 * R(z) = 1 + z + beta_{s-1} z^2 + beta_{s-1} beta_{s-2} z^3 + ..., and the free
 * coefficients maximize the imaginary-axis stability interval
 * (tools/kinnmark_gray.py recomputes them). The nonlinear order of this form is
 * at most 2; the linear order is the stated one.
 */
Tableau kinnmark_gray(int s, int linear_order, std::vector<Real> beta, Real imag)
{
    Matrix A = zeros(s);
    for (int i = 1; i < s; ++i) A[i][i - 1] = beta[i - 1];
    std::vector<Real> b(s, 0.0);
    b[s - 1] = 1.0;
    const std::string name = "kinnmark-gray-s" + std::to_string(s) + "-p" + std::to_string(linear_order);
    return from_butcher(name, 2, linear_order, A, b, imag,
                        "Kinnmark-Gray low-storage, " + std::to_string(s) + " stages, linear order " +
                            std::to_string(linear_order) + ", nonlinear order 2, maximal imaginary-axis stability");
}

/**
 * Kinnmark-Gray near-optimal methods of nonlinear order 3, in the form of
 * Guerra and Ullrich (2016, eq. 56): Y_1 = y^n, Y_k = y^n + c_{k-1} dt f(Y_{k-1})
 * (k = 2..s), y^{n+1} = (1 - a) y^n + a Y_2 + b dt f(Y_s). Their stability
 * polynomials are Kinnmark and Gray's (1984b) near-optimal ones, stable on
 * the imaginary axis up to sqrt((s - 1)^2 - 1).
 */
Tableau kinnmark_gray_n3(int s, std::vector<Real> c, Real a, Real bs, std::string description)
{
    Matrix A = zeros(s);
    for (int i = 1; i < s; ++i) A[i][i - 1] = c[i - 1];
    std::vector<Real> b(s, 0.0);
    b[0] = a * c[0];
    b[s - 1] = bs;
    const Real imag = std::sqrt(static_cast<Real>((s - 1) * (s - 1) - 1));
    return from_butcher("kinnmark-gray-s" + std::to_string(s) + "-n3", 3, 3, A, b, imag, std::move(description));
}

/// Rows i = 1..s of an empty Shu-Osher form.
ShuOsher empty_shu_osher(int s)
{
    ShuOsher so;
    so.alpha.assign(s, {});
    so.beta.assign(s, {});
    for (int i = 1; i <= s; ++i) {
        so.alpha[i - 1].assign(i, 0.0);
        so.beta[i - 1].assign(i, 0.0);
    }
    return so;
}

/**
 * The optimal second-order SSP method with s stages, C = s - 1 (Ketcheson,
 * SIAM J. Sci. Comput. 30, 2008): s - 1 Euler steps of dt/(s - 1), then the
 * average u^(s) = u^n / s + (s - 1)/s (u^(s-1) + dt/(s - 1) F(u^(s-1))).
 */
Tableau ssprk_s2(int s)
{
    ShuOsher so = empty_shu_osher(s);
    for (int i = 0; i < s - 1; ++i) {
        so.alpha[i][i] = 1.0;
        so.beta[i][i] = 1.0 / (s - 1);
    }
    so.alpha[s - 1][0] = 1.0 / s;
    so.alpha[s - 1][s - 1] = (s - 1.0) / s;
    so.beta[s - 1][s - 1] = 1.0 / s;
    const std::string name = "ssprk" + std::to_string(s) + "2";
    return from_shu_osher(name, 2, so, s - 1.0, 0.0,
                          "SSPRK(" + std::to_string(s) + ",2) of Ketcheson, C = " + std::to_string(s - 1));
}

/**
 * The optimal third-order SSP method with s = m^2 stages, C = s - m
 * (Ketcheson 2008): Euler steps of dt/(s - m), except that stage
 * k = m(m+1)/2 blends in u^(k1), k1 = (m-1)(m-2)/2.
 */
Tableau ssprk_m2_3(int m)
{
    const int s = m * m;
    const Real r = s - m;
    ShuOsher so = empty_shu_osher(s);
    const int k = m * (m + 1) / 2, k1 = (m - 1) * (m - 2) / 2;
    for (int i = 1; i <= s; ++i) {
        if (i == k) {
            so.alpha[i - 1][k1] = m / (2.0 * m - 1);
            so.alpha[i - 1][i - 1] = (m - 1) / (2.0 * m - 1);
            so.beta[i - 1][i - 1] = (m - 1) / ((2.0 * m - 1) * r);
        } else {
            so.alpha[i - 1][i - 1] = 1.0;
            so.beta[i - 1][i - 1] = 1.0 / r;
        }
    }
    const std::string name = "ssprk" + std::to_string(s) + "3";
    return from_shu_osher(name, 3, so, r, 0.0,
                          "SSPRK(" + std::to_string(s) + ",3) of Ketcheson, C = " + std::to_string(s - m));
}

const std::map<std::string, std::function<Tableau()>>& catalogue()
{
    static const std::map<std::string, std::function<Tableau()>> cat = [] {
    std::map<std::string, std::function<Tableau()>> c = {
        {"euler",
         [] {
             return from_shu_osher("euler", 1, ShuOsher{{{1.0}}, {{1.0}}}, 1.0, 0.0, "forward Euler (testing only)");
         }},
        {"ssprk2",
         [] {
             ShuOsher so{{{1.0}, {0.5, 0.5}}, {{1.0}, {0.0, 0.5}}};
             return from_shu_osher("ssprk2", 2, so, 1.0, 0.0, "SSPRK(2,2), Heun's method, C = 1");
         }},
        {"ssprk3",
         [] {
             ShuOsher so{{{1.0}, {0.75, 0.25}, {1.0 / 3.0, 0.0, 2.0 / 3.0}},
                         {{1.0}, {0.0, 0.25}, {0.0, 0.0, 2.0 / 3.0}}};
             return from_shu_osher("ssprk3", 3, so, 1.0, std::sqrt(3.0), "SSPRK(3,3) of Shu and Osher, C = 1");
         }},
        {"ssprk43",
         [] {
             ShuOsher so{{{1.0}, {0.0, 1.0}, {2.0 / 3.0, 0.0, 1.0 / 3.0}, {0.0, 0.0, 0.0, 1.0}},
                         {{0.5}, {0.0, 0.5}, {0.0, 0.0, 1.0 / 6.0}, {0.0, 0.0, 0.0, 0.5}}};
             return from_shu_osher("ssprk43", 3, so, 2.0, 0.0, "SSPRK(4,3) of Kraaijevanger, C = 2");
         }},
        {"ssprk104",
         [] {
             // Ketcheson's SSPRK(10,4) (SIAM J. Sci. Comput. 30, 2008), written out stage by stage.
             ShuOsher so;
             so.alpha.assign(10, {});
             so.beta.assign(10, {});
             for (int i = 1; i <= 10; ++i) {
                 so.alpha[i - 1].assign(i, 0.0);
                 so.beta[i - 1].assign(i, 0.0);
             }
             for (int i : {1, 2, 3, 4, 6, 7, 8, 9}) {
                 so.alpha[i - 1][i - 1] = 1.0;
                 so.beta[i - 1][i - 1] = 1.0 / 6.0;
             }
             so.alpha[4][0] = 3.0 / 5.0; // u5 = 3/5 u0 + 2/5 u4 + dt/15 F(u4)
             so.alpha[4][4] = 2.0 / 5.0;
             so.beta[4][4] = 1.0 / 15.0;
             so.alpha[9][0] = 1.0 / 25.0; // u10 = 1/25 u0 + 9/25 u4 + 3/50 dt F(u4) + 3/5 u9 + dt/10 F(u9)
             so.alpha[9][4] = 9.0 / 25.0;
             so.beta[9][4] = 3.0 / 50.0;
             so.alpha[9][9] = 3.0 / 5.0;
             so.beta[9][9] = 1.0 / 10.0;
             return from_shu_osher("ssprk104", 4, so, 6.0, 0.0, "SSPRK(10,4) of Ketcheson, C = 6");
         }},
        {"rk4",
         [] {
             Matrix A = zeros(4);
             A[1][0] = 0.5;
             A[2][1] = 0.5;
             A[3][2] = 1.0;
             return from_butcher("rk4", 4, 4, A, {1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0}, 2.0 * std::sqrt(2.0),
                                 "classical fourth-order Runge-Kutta");
         }},
        {"kinnmark-gray-s3-p2", [] { return kinnmark_gray(3, 2, {0.5, 0.5, 1.0}, 2.0); }},
        {"kinnmark-gray-s3-p3", [] { return kinnmark_gray(3, 3, {1.0 / 3.0, 0.5, 1.0}, std::sqrt(3.0)); }},
        // For four stages the optimum for linear order 2 and 3 is the RK4 polynomial (linear order 4).
        {"kinnmark-gray-s4-p2",
         [] {
             auto t = kinnmark_gray(4, 2, {0.25, 1.0 / 3.0, 0.5, 1.0}, 2.0 * std::sqrt(2.0));
             t.linear_order = 4;
             return t;
         }},
        {"kinnmark-gray-s4-p3",
         [] {
             auto t = kinnmark_gray(4, 3, {0.25, 1.0 / 3.0, 0.5, 1.0}, 2.0 * std::sqrt(2.0));
             t.linear_order = 4;
             return t;
         }},
        {"kinnmark-gray-s5-p2", [] { return kinnmark_gray(5, 2, {0.25, 1.0 / 6.0, 0.375, 0.5, 1.0}, 4.0); }},
        {"kinnmark-gray-s5-p3",
         [] {
             return kinnmark_gray(5, 3, {0.19110828655212483, 0.1935818228898793, 1.0 / 3.0, 0.5, 1.0}, 3.913);
         }},
        {"kinnmark-gray-s3-n3",
         [] {
             return kinnmark_gray_n3(3, {1.0 / 3.0, 2.0 / 3.0}, 0.75, 0.75,
                                     "Kinnmark-Gray near-optimal, 3 stages, nonlinear order 3 (Heun's third-order "
                                     "method), imaginary axis to sqrt(3)");
         }},
        {"kinnmark-gray-s5-n3",
         [] {
             return kinnmark_gray_n3(5, {0.2, 0.2, 1.0 / 3.0, 2.0 / 3.0}, 1.25, 0.75,
                                     "Kinnmark-Gray near-optimal, 5 stages, nonlinear order 3 (KGU35 of Guerra and "
                                     "Ullrich 2016), imaginary axis to sqrt(15)");
         }},
    };
    // The SSP families: ssprk<s>2 for s = 3..10 (ssprk2 has two stages) and ssprk<m^2>3 for m = 3..5
    // (ssprk43 is the member m = 2).
    for (int st = 3; st <= 10; ++st) c.emplace("ssprk" + std::to_string(st) + "2", [st] { return ssprk_s2(st); });
    for (int m = 3; m <= 5; ++m) c.emplace("ssprk" + std::to_string(m * m) + "3", [m] { return ssprk_m2_3(m); });
    return c;
    }();
    return cat;
}

} // namespace

std::vector<std::vector<Real>> stage_powers(const std::vector<std::vector<Real>>& A, int order)
{
    std::vector<std::vector<Real>> powers(A.size(), std::vector<Real>(static_cast<std::size_t>(order) + 1, 1.0));
    for (std::size_t m = 1; m <= static_cast<std::size_t>(order); ++m)
        for (std::size_t i = 0; i < A.size(); ++i) {
            powers[i][m] = 0;
            for (std::size_t j = 0; j < A[i].size(); ++j) powers[i][m] += A[i][j] * powers[j][m - 1];
        }
    return powers;
}

std::vector<std::vector<Real>> shu_osher_to_butcher(const ShuOsher& so, std::vector<Real>& b)
{
    // Stage values u^(i) = u^n + dt sum_j a_ij F(u^(j)) for i = 0..s; row s gives b.
    const int s = static_cast<int>(so.alpha.size());
    Matrix full(s + 1, std::vector<Real>(s + 1, 0.0)); // full[i][j], j < i
    for (int i = 1; i <= s; ++i) {
        for (int k = 0; k < i; ++k) {
            const Real al = so.alpha[i - 1][k], be = so.beta[i - 1][k];
            for (int j = 0; j < k; ++j) full[i][j] += al * full[k][j];
            full[i][k] += be;
        }
    }
    Matrix A = zeros(s);
    for (int i = 0; i < s; ++i)
        for (int j = 0; j < i; ++j) A[i][j] = full[i][j];
    b.assign(s, 0.0);
    for (int j = 0; j < s; ++j) b[j] = full[s][j];
    return A;
}

Tableau tableau(const std::string& name)
{
    const auto& cat = catalogue();
    auto it = cat.find(name);
    if (it == cat.end()) {
        std::string known;
        for (const auto& [k, f] : cat) known += (known.empty() ? "" : ", ") + k;
        throw ConfigError("timestepping.method", "unknown Runge-Kutta method '" + name + "' (known: " + known + ")");
    }
    return it->second();
}

std::vector<std::string> tableau_names()
{
    std::vector<std::string> out;
    for (const auto& [k, f] : catalogue()) out.push_back(k);
    return out;
}

std::vector<Real> stability_polynomial(const Tableau& t)
{
    // r_0 = 1, r_k = b^T A^{k-1} 1.
    std::vector<Real> r{1.0};
    std::vector<Real> v(t.stages, 1.0);
    for (int k = 1; k <= t.stages; ++k) {
        Real dot = 0;
        for (int i = 0; i < t.stages; ++i) dot += t.b[i] * v[i];
        r.push_back(dot);
        std::vector<Real> w(t.stages, 0.0);
        for (int i = 0; i < t.stages; ++i)
            for (int j = 0; j < t.stages; ++j) w[i] += t.A[i][j] * v[j];
        v = w;
    }
    return r;
}

} // namespace gemina
