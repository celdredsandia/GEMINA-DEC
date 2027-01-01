// Compressible Euler on the Lie-Poisson bracket, the viscous regularization
// (metric bracket) and open boundaries. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <optional>
#include <petscvec.h>

#include "declib/declib.hpp"
#include "bracket_graph.hpp"
#include "fingerprints.hpp"
#include "gemina/brackets/lie_poisson.hpp"
#include "gemina/brackets/viscous_regularization.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/linearizable.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/time/energy_conserving.hpp"

using namespace gemina;

namespace {

const char* kSod = R"(
mesh: {dim: 1, cells: [64], lengths: [1.0], periodic: false, boundaries: {default: transmissive}}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: viscous-regularization}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann
  params: {left: {rho: 1.0, u: 0.0, p: 1.0}, right: {rho: 0.125, u: 0.0, p: 0.1}}
timestepping: {method: ssprk3, cfl: 0.3, final_time: 0.05}
)";

const char* kBox2D = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: true}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: upwind}}]
  metric_brackets: [{type: viscous-regularization}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann-2d
  params:
    ne: {rho: 1.5, u: 0.0, v: 0.0, p: 1.5}
    nw: {rho: 0.5323, u: 1.206, v: 0.0, p: 0.3}
    sw: {rho: 0.138, u: 1.206, v: 1.206, p: 0.029}
    se: {rho: 0.5323, u: 0.0, v: 1.206, p: 0.3}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 2}
)";

const char* kGibbsDuhem = "[{type: lie-poisson, transport: {reconstruction: centered}, face_means: gibbs-duhem}]";

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

class CompressibleEuler : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

void randomize(declib::MultiForm& f, unsigned seed, Real lo = -1, Real hi = 1)
{
    PetscRandom r;
    PetscRandomCreate(PETSC_COMM_WORLD, &r);
    PetscRandomSetSeed(r, seed);
    PetscRandomSeed(r);
    PetscRandomSetInterval(r, lo, hi);
    VecSetRandom(f.global_vec(), r);
    PetscRandomDestroy(&r);
}

/// A random fluid state: rho in [1, 2] and s in [-0.5, 0.5] per unit volume, |u| below 1.
State random_state(const MetriplecticSystem& sys, unsigned seed, Real volume)
{
    const auto& vars = sys.variables();
    State x = vars.make_state();
    randomize(x, seed);
    const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
    VecShift(x[ir].global_vec(), 3.0);
    VecScale(x[ir].global_vec(), 0.5 * volume); // [1, 2] volume
    VecScale(x[is].global_vec(), 0.5 * volume);
    VecScale(x[im].global_vec(), 0.5 * volume);
    return x;
}

Real cell_volume(const Config& c)
{
    const Config m = c.child("mesh");
    const auto n = m.get<int>("dim");
    Real v = 1;
    for (int a = 0; a < n; ++a) v *= m.child("lengths").at(a).as<Real>() / m.child("cells").at(a).as<Real>();
    return v;
}

std::vector<std::string> metric_variants()
{
    return {"[{type: viscous-regularization}]",
            "[{type: viscous-regularization, stress: full}]",
            "[{type: viscous-regularization, stress_factor: 2.0, heat_flux: {type: scaled, coefficient: 0.5}}]",
            "[{type: viscous-regularization, stress: full, heat_flux: {type: prandtl, prandtl: 0.7}}]",
            "[{type: viscous-regularization, heat_flux: {type: constant, value: 0.01}, coefficient: {limiter: minbee}}]",
            "[{type: viscous-regularization, stress: full, coefficient: {type: entropy-viscosity, face: max}}]",
            "[{type: viscous-regularization, coefficient: {type: constant, value: 0.01}}]",
            "[{type: viscous-regularization, coefficient: {type: entropy-viscosity}}]",
            "[{type: viscous-regularization, coefficient: {limiter: minbee}}]",
            "[{type: viscous-regularization, coefficient: {type: entropy-viscosity, limiter: minbee, limiter_variable: density}}]",
            "[{type: viscous-regularization, coefficient: {limiter: van-albada}}]",
            "[{type: viscous-regularization, coefficient: {limiter: compression}}]",
            "[{type: viscous-regularization, coefficient: {type: entropy-viscosity, residual: specific-entropy}}]",
            "[{type: viscous-regularization, coefficient: {type: entropy-viscosity, residual: [energy, specific-entropy], "
            "limiter: van-leer}}]",
            "[{type: viscous-regularization, coefficient: {type: entropy-viscosity, residual: entropy-function, "
            "limiter: jameson}}]",
            "[{type: viscous-regularization, coefficient: {limiter: second-difference}}]",
            "[{type: viscous-regularization, coefficient: {limiter: jameson, speed: relative}}]",
            "[{type: viscous-regularization, stress: full, coefficient: {limiter: jameson, derivatives: frozen}}]",
            "[{type: viscous-regularization, stress: full, target: guermond-popov}]",
            "[{type: viscous-regularization, stress: full, target: guermond-popov, convex_limiter: true, "
            "coefficient: {limiter: second-difference}}]",
            "[{type: viscous-regularization, stress: full, target: guermond-popov, convex_limiter: true, "
            "coefficient: {type: entropy-viscosity}}]",
            "[{type: entropy-dissipation}]",
            "[{type: entropy-dissipation, reconstruction: jump}]",
            "[{type: entropy-dissipation, reconstruction: weno3, coefficient: 0.5}, {type: viscous-regularization}]"};
}

/// Per component k: the sum over cells of the momentum (or its rate) @p m, and the sum of magnitudes.
void momentum_sums(const declib::Form& m, int n, std::vector<Real>& sum, std::vector<Real>& mag)
{
    const Vec v = m.global_vec();
    PetscInt lo, hi;
    VecGetOwnershipRange(v, &lo, &hi);
    const PetscScalar* a;
    VecGetArrayRead(v, &a);
    sum.assign(static_cast<std::size_t>(n), 0);
    mag.assign(static_cast<std::size_t>(n), 0);
    for (PetscInt i = 0; i < hi - lo; ++i) {
        sum[static_cast<std::size_t>((lo + i) % n)] += PetscRealPart(a[i]);
        mag[static_cast<std::size_t>((lo + i) % n)] += std::abs(PetscRealPart(a[i]));
    }
    VecRestoreArrayRead(v, &a);
    MPI_Allreduce(MPI_IN_PLACE, sum.data(), n, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, mag.data(), n, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD);
}

} // namespace

TEST_F(CompressibleEuler, HamiltonianAndEntropyPassTaylorTests)
{
    for (const char* cfg : {kSod, kBox2D}) {
        Config c = Config::load_string(cfg);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = random_state(sys, 3, cell_volume(c));
        State d = vars.make_state();
        randomize(d, 4);
        d.scale(0.1 * cell_volume(c));
        Gradient g = vars.make_gradient(), gs = vars.make_gradient();
        sys.energy_gradient(x, g);
        sys.entropy_gradient(x, gs);
        const Real H0 = sys.energy(x), dH = sys.pair(d, g);
        std::vector<Real> r;
        for (Real e = 1e-1; e > 1e-5; e /= 2) {
            State xe = x.copy();
            xe.axpy(e, d);
            r.push_back(std::abs(sys.energy(xe) - H0 - e * dH));
            EXPECT_NEAR(sys.entropy(xe) - sys.entropy(x), e * sys.pair(d, gs), 1e-12 * std::abs(sys.entropy(x)) + 1e-14);
        }
        for (std::size_t i = 1; i < r.size(); ++i) EXPECT_NEAR(r[i - 1] / r[i], 4.0, 0.2) << "halving " << i;
    }
}

TEST_F(CompressibleEuler, MetricBracketIsSymmetricPositiveAndDegenerate)
{
    for (const char* cfg : {kSod, kBox2D})
        for (bool walls : {false, true})
            for (const auto& metric : metric_variants()) {
                Config c = Config::load_string(cfg);
                if (walls) {
                    c.set("mesh.periodic", "false");
                    c.set("mesh.boundaries", "{default: slip-wall}");
                }
                c.set("model.metric_brackets", metric);
                // The Guermond-Popov target is defined relative to the Gibbs-Duhem fluxes.
                if (metric.find("guermond-popov") != std::string::npos) c.set("model.poisson_brackets", kGibbsDuhem);
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = random_state(sys, 5, cell_volume(c));
                Gradient a = vars.make_gradient(), b = vars.make_gradient(), dH = vars.make_gradient();
                randomize(a, 6);
                randomize(b, 7);
                sys.energy_gradient(x, dH);
                const Real ab = sys.metric_bilinear(x, a, b), ba = sys.metric_bilinear(x, b, a);
                const Real aa = sys.metric_bilinear(x, a, a), bb = sys.metric_bilinear(x, b, b);
                const std::string what = std::string(cfg == kSod ? "1D" : "2D") + (walls ? " walls " : " ") + metric;
                EXPECT_LT(std::abs(ab - ba), 1e-12 * (std::abs(aa) + std::abs(bb))) << what;
                EXPECT_GE(aa, 0) << what;
                EXPECT_GT(aa, 0) << what;
                EXPECT_LE(ab * ab, aa * bb * (1 + 1e-12)) << what;
                // Degeneracy: M(x; dH) dH = 0, so (A, H) = 0 for every A.
                const Real ah = sys.metric_bilinear(x, a, dH), hh = sys.metric_bilinear(x, dH, dH);
                EXPECT_LT(std::abs(ah), 1e-13 * std::sqrt(aa * sys.metric_bilinear(x, dH, dH) + aa * aa) + 1e-300) << what;
                EXPECT_LT(std::abs(hh), 1e-13 * aa) << what;
            }
}

TEST_F(CompressibleEuler, MetricBracketConservesMomentum)
{
    // Every channel's momentum update is a difference of face fluxes (the mass channel carries
    // mean(u) Y), so sum_i (M G)_m,i = 0 for every gradient G. The entropy-variable dissipation
    // also dissipates against the mirror state at slip walls, a force normal to the wall: with it,
    // the walls are on the last axis only and the momentum along the other axes is conserved.
    for (const char* cfg : {kSod, kBox2D})
        for (bool walls : {false, true})
            for (const auto& metric : metric_variants()) {
                Config c = Config::load_string(cfg);
                const bool wall_force = walls && metric.find("entropy-dissipation") != std::string::npos;
                if (wall_force && cfg == kSod) continue; // no axis along the walls
                if (wall_force) {
                    c.set("mesh.periodic", "[true, false]");
                    c.set("mesh.boundaries", "{default: slip-wall}");
                } else if (walls) {
                    c.set("mesh.periodic", "false");
                    c.set("mesh.boundaries", "{default: slip-wall}");
                }
                c.set("model.metric_brackets", metric);
                // The Guermond-Popov target is defined relative to the Gibbs-Duhem fluxes.
                if (metric.find("guermond-popov") != std::string::npos) c.set("model.poisson_brackets", kGibbsDuhem);
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = random_state(sys, 8, cell_volume(c));
                Gradient b = vars.make_gradient(), dH = vars.make_gradient();
                randomize(b, 9);
                sys.energy_gradient(x, dH);
                State zero = vars.make_state(), mb = vars.make_state();
                zero.fill(0);
                mb.fill(0);
                for (const auto& br : sys.metric_brackets()) test::apply_metric(*br, vars, x, dH, b, zero, mb);
                const int n = c.child("mesh").get<int>("dim");
                std::vector<Real> sum, mag;
                momentum_sums(mb[vars.index("m")], n, sum, mag);
                const std::string what = std::string(cfg == kSod ? "1D" : "2D") + (walls ? " walls " : " ") + metric;
                for (int k = 0; k < (wall_force ? n - 1 : n); ++k) {
                    EXPECT_GT(mag[static_cast<std::size_t>(k)], 0) << what;
                    EXPECT_LT(std::abs(sum[static_cast<std::size_t>(k)]), 1e-13 * mag[static_cast<std::size_t>(k)]) << what << " axis " << k;
                }
                if (wall_force) // the walls push along their normal
                    EXPECT_GT(std::abs(sum[static_cast<std::size_t>(n - 1)]), 1e-8 * mag[static_cast<std::size_t>(n - 1)]) << what;
            }
}

/// The whole of @p v on every rank.
std::vector<Real> gather(const declib::Form& f)
{
    Vec all;
    VecScatter sc;
    VecScatterCreateToAll(f.global_vec(), &sc, &all);
    VecScatterBegin(sc, f.global_vec(), all, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(sc, f.global_vec(), all, INSERT_VALUES, SCATTER_FORWARD);
    PetscInt n;
    VecGetSize(all, &n);
    const PetscScalar* a;
    VecGetArrayRead(all, &a);
    std::vector<Real> out(static_cast<std::size_t>(n));
    for (PetscInt i = 0; i < n; ++i) out[static_cast<std::size_t>(i)] = PetscRealPart(a[i]);
    VecRestoreArrayRead(all, &a);
    VecScatterDestroy(&sc);
    VecDestroy(&all);
    return out;
}

/// M(x; dH) dS, the metric tendency.
State metric_tendency(const MetriplecticSystem& sys, const State& x)
{
    const auto& vars = sys.variables();
    Gradient dH = vars.make_gradient(), gs = vars.make_gradient();
    sys.energy_gradient(x, dH);
    sys.entropy_gradient(x, gs);
    State zero = vars.make_state(), mb = vars.make_state();
    zero.fill(0);
    mb.fill(0);
    for (const auto& br : sys.metric_brackets()) test::apply_metric(*br, vars, x, dH, gs, zero, mb);
    return mb;
}

/// kSod's 64 cells with the profiles rho(x), p(x), u(x) (gamma 1.4, gas constant 1).
template <class R, class P, class U>
State profile_state(const MetriplecticSystem& sys, Real vol, R rho, P pressure, U velocity)
{
    const auto& vars = sys.variables();
    State x = vars.make_state();
    Vec r = x[vars.index("rho")].global_vec(), s = x[vars.index("s")].global_vec(), m = x[vars.index("m")].global_vec();
    PetscInt lo, hi;
    VecGetOwnershipRange(r, &lo, &hi);
    PetscScalar *ra, *sa, *ma;
    VecGetArray(r, &ra);
    VecGetArray(s, &sa);
    VecGetArray(m, &ma);
    const Real cv = 1 / 0.4;
    for (PetscInt k = lo; k < hi; ++k) {
        const Real xc = (k + 0.5) / 64.0, rh = rho(xc);
        ra[k - lo] = rh * vol;
        sa[k - lo] = rh * cv * std::log(pressure(xc) / std::pow(rh, 1.4)) * vol;
        ma[k - lo] = velocity(xc) * rh * vol;
    }
    VecRestoreArray(r, &ra);
    VecRestoreArray(s, &sa);
    VecRestoreArray(m, &ma);
    return x;
}

const ViscousRegularization& regularization(const MetriplecticSystem& sys)
{
    return dynamic_cast<const ViscousRegularization&>(*sys.metric_brackets().front());
}

/// The owned entries of a form.
std::vector<Real> local_values(const declib::Form& f)
{
    PetscInt n = 0;
    const PetscScalar* a = nullptr;
    VecGetLocalSize(f.global_vec(), &n);
    VecGetArrayRead(f.global_vec(), &a);
    std::vector<Real> out(static_cast<std::size_t>(n));
    for (PetscInt i = 0; i < n; ++i) out[static_cast<std::size_t>(i)] = PetscRealPart(a[i]);
    VecRestoreArrayRead(f.global_vec(), &a);
    return out;
}

/// phi = 1 - factor of the viscosity limiter per face, at @p x (the state of the last application).
std::vector<Real> limiter_values(const MetriplecticSystem& sys, const State& x)
{
    StatsRow row;
    regularization(sys).statistics(x, row); // evaluates a factor with exact derivatives
    std::vector<Real> phi = local_values(regularization(sys).limiter_factor());
    for (Real& p : phi) p = 1 - p;
    return phi;
}

TEST_F(CompressibleEuler, AbdTendencyIsExactDiscreteDiffusionOfMassAndMomentum)
{
    // Periodic 1D, constant eps: the mass and momentum tendencies are exactly eps Lap_h rho and
    // eps Lap_h (rho u) (the secant mobility makes the mass flux eps [rho] / h, and the momentum flux is
    // mean(u) eps [rho] / h + eps mean(rho) [u] / h = eps [rho u] / h), for both stresses.
    for (const char* stress : {"symmetric", "full"}) {
        Config c = Config::load_string(kSod);
        c.set("mesh.periodic", "true");
        c.set("model.metric_brackets", std::string("[{type: viscous-regularization, stress: ") + stress +
                                           ", coefficient: {type: constant, value: 0.01}}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const Real vol = cell_volume(c), h = 1.0 / 64, eps = 0.01;
        const State x = random_state(sys, 21, vol);
        const State mb = metric_tendency(sys, x);
        const auto rho = gather(x[vars.index("rho")]), m = gather(x[vars.index("m")]);
        const auto drho = gather(mb[vars.index("rho")]), dm = gather(mb[vars.index("m")]);
        Real err[2] = {0, 0}, mag[2] = {0, 0};
        for (std::size_t k = 0; k < 64; ++k) {
            const std::size_t l = (k + 63) % 64, r = (k + 1) % 64;
            const Real lr = eps * (rho[l] - 2 * rho[k] + rho[r]) / vol / h;
            const Real lm = eps * (m[l] - 2 * m[k] + m[r]) / vol / h;
            err[0] = std::max(err[0], std::abs(drho[k] - lr));
            err[1] = std::max(err[1], std::abs(dm[k] - lm));
            mag[0] = std::max(mag[0], std::abs(lr));
            mag[1] = std::max(mag[1], std::abs(lm));
        }
        EXPECT_LT(err[0], 1e-11 * mag[0]) << stress;
        EXPECT_LT(err[1], 1e-11 * mag[1]) << stress;
    }
}

TEST_F(CompressibleEuler, AbdRegularizationKeepsTheInvariantDomain)
{
    // The invariant set {rho > 0, s >= sigma_min rho} is linear in (rho, m, s). The bracket gives
    // rho_i' = sum_j w_ij (rho_j - rho_i) (exact secant mass flux) and, by concavity of s(rho, rho e)
    // and the face-wise cancellation of the kinetic-energy exchange, s_i' >= sum_j w_ij (s_j - s_i),
    // while the stress only adds heat. So at the cell of smallest specific entropy s_i' - sigma_i rho_i'
    // >= 0, and a forward-Euler step with dt sum_j w_ij <= 1 stays in the set. Rough states: density
    // and pressure over two decades, |u| up to 2.
    for (const char* cfg : {kSod, kBox2D})
        for (const char* stress : {"symmetric", "full"})
            for (bool walls : {false, true}) {
                Config c = Config::load_string(cfg);
                if (walls) {
                    c.set("mesh.periodic", "false");
                    c.set("mesh.boundaries", "{default: slip-wall}");
                } else {
                    c.set("mesh.periodic", "true");
                }
                const Real eps = 0.01;
                c.set("model.metric_brackets", std::string("[{type: viscous-regularization, stress: ") + stress +
                                                   ", coefficient: {type: constant, value: 0.01}}]");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const Real vol = cell_volume(c);
                const int n = c.child("mesh").get<int>("dim");
                State x = vars.make_state();
                randomize(x, 31);
                const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
                {
                    PetscScalar *ra, *sa, *ma;
                    PetscInt nl;
                    VecGetLocalSize(x[ir].global_vec(), &nl);
                    VecGetArray(x[ir].global_vec(), &ra);
                    VecGetArray(x[is].global_vec(), &sa);
                    VecGetArray(x[im].global_vec(), &ma);
                    for (PetscInt k = 0; k < nl; ++k) {
                        const Real rho = std::pow(10.0, PetscRealPart(ra[k]) - 1), p = std::pow(10.0, PetscRealPart(sa[k]) - 1);
                        ra[k] = rho * vol;
                        sa[k] = rho * 2.5 * std::log(p / std::pow(rho, 1.4)) * vol;
                        for (int a = 0; a < n; ++a) ma[k * n + a] *= 2 * rho * vol;
                    }
                    VecRestoreArray(x[ir].global_vec(), &ra);
                    VecRestoreArray(x[is].global_vec(), &sa);
                    VecRestoreArray(x[im].global_vec(), &ma);
                }
                const State mb = metric_tendency(sys, x);
                const auto rho = gather(x[ir]), sv = gather(x[is]), drho = gather(mb[ir]), ds = gather(mb[is]);
                std::size_t imin = 0;
                for (std::size_t k = 0; k < rho.size(); ++k)
                    if (sv[k] / rho[k] < sv[imin] / rho[imin]) imin = k;
                const Real smin = sv[imin] / rho[imin];
                const std::string what = std::string(n == 1 ? "1D " : "2D ") + stress + (walls ? " walls" : "");
                EXPECT_GE(ds[imin] - smin * drho[imin], -1e-12 * (std::abs(ds[imin]) + std::abs(smin * drho[imin]))) << what;
                Real h2 = 0; // sum_b 2 / h_b^2
                for (int b = 0; b < n; ++b) {
                    const Real hb = c.child("mesh").child("lengths").at(b).as<Real>() / c.child("mesh").child("cells").at(b).as<Real>();
                    h2 += 2 / (hb * hb);
                }
                const Real dt = 0.95 / (eps * h2);
                Real worst = 1, minrho = 1e300;
                for (std::size_t k = 0; k < rho.size(); ++k) {
                    const Real r1 = rho[k] + dt * drho[k], s1 = sv[k] + dt * ds[k];
                    minrho = std::min(minrho, r1);
                    worst = std::min(worst, (s1 - smin * r1) / (std::abs(s1) + std::abs(smin * r1)));
                }
                EXPECT_GT(minrho, 0) << what;
                EXPECT_GE(worst, -1e-12) << what;
            }
}

TEST_F(CompressibleEuler, AbdSymmetricStressDampsOddEvenModesAndSparesRigidRotation)
{
    // A uniform gas with an odd-even velocity u = +-0.1 (1D): the compact normal jumps of the face
    // gradient dissipate it.
    {
        Config c = Config::load_string(kSod);
        c.set("mesh.periodic", "true");
        c.set("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: constant, value: 0.01}}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const State x = profile_state(
            sys, cell_volume(c), [](Real) { return 1.0; }, [](Real) { return 1.0; },
            [](Real x) { return (static_cast<int>(std::floor(x * 64)) % 2) ? 0.1 : -0.1; });
        Gradient gs = sys.variables().make_gradient();
        sys.entropy_gradient(x, gs);
        EXPECT_GT(sys.metric_bilinear(x, gs, gs), 1.0);
    }
    // A rigid rotation u = 0.5 (-(y - 1/2), x - 1/2) of a uniform gas in a walled box: grad^s u = 0, so
    // the symmetric stress produces no entropy (to rounding), while the full gradient does.
    Real production[2];
    int i = 0;
    for (const char* stress : {"symmetric", "full"}) {
        Config c = Config::load_string(kBox2D);
        c.set("mesh.periodic", "false");
        c.set("mesh.boundaries", "{default: slip-wall}");
        c.set("model.metric_brackets", std::string("[{type: viscous-regularization, stress: ") + stress +
                                           ", coefficient: {type: constant, value: 0.01}}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const Real vol = cell_volume(c);
        // Cell centers from the integrals of x and y over the cells.
        const auto space = vars.space("rho");
        std::vector<std::vector<Real>> xc;
        for (int b = 0; b < 2; ++b) {
            declib::Form f = space->from_function(
                [b](std::span<const Real> p, std::span<Scalar> v) { v[0] = p[static_cast<std::size_t>(b)]; },
                declib::FieldKind::Components);
            const Vec v = f.global_vec();
            PetscInt nl;
            VecGetLocalSize(v, &nl);
            const PetscScalar* a;
            VecGetArrayRead(v, &a);
            xc.emplace_back(static_cast<std::size_t>(nl));
            for (PetscInt k = 0; k < nl; ++k) xc[b][static_cast<std::size_t>(k)] = PetscRealPart(a[k]) / vol;
            VecRestoreArrayRead(v, &a);
        }
        State x = vars.make_state();
        x[vars.index("rho")].fill(vol);
        x[vars.index("s")].fill(0);
        {
            const Vec m = x[vars.index("m")].global_vec();
            PetscScalar* a;
            VecGetArray(m, &a);
            for (std::size_t k = 0; k < xc[0].size(); ++k) {
                ASSERT_GT(xc[0][k], 0);
                ASSERT_LT(xc[0][k], 1);
                a[2 * k] = -0.5 * (xc[1][k] - 0.5) * vol;
                a[2 * k + 1] = 0.5 * (xc[0][k] - 0.5) * vol;
            }
            VecRestoreArray(m, &a);
        }
        Gradient gs = vars.make_gradient();
        sys.entropy_gradient(x, gs);
        production[i++] = sys.metric_bilinear(x, gs, gs);
    }
    EXPECT_GT(production[1], 0);
    EXPECT_LT(std::abs(production[0]), 1e-12 * production[1]);
}


TEST_F(CompressibleEuler, LimitersSpareSmoothDataAndKeepSteps)
{
    // 1D, 64 cells: entropy production (S, S) of the wavespeed viscosity with and without each
    // limiter, for a smooth periodic isentropic state and for an isentropic step.
    for (const std::string limiter :
         {"limiter: minbee", "limiter: van-leer", "limiter: van-albada", "limiter: jameson",
          "limiter: van-albada, limiter_variable: density",
          "limiter: jameson, switch_scale: 10", "limiter: second-difference"}) {
        const bool ratio = limiter.find("jameson") == std::string::npos && limiter.find("second") == std::string::npos;
        for (bool smooth : {true, false}) {
            Real production[2];
            std::vector<Real> phi;
            for (int limited = 0; limited < 2; ++limited) {
                Config c = Config::load_string(kSod);
                if (smooth) c.set("mesh.periodic", "true");
                c.set("model.metric_brackets", limited ? "[{type: viscous-regularization, coefficient: {" + limiter + "}}]"
                                                       : std::string("[{type: viscous-regularization}]"));
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto rho = [smooth](Real x) { return smooth ? 1 + 0.2 * std::sin(2 * M_PI * x) : (x < 0.5 ? 1.0 : 0.125); };
                const State x = profile_state(
                    sys, cell_volume(c), rho, [&](Real x) { return std::pow(rho(x), 1.4); }, [](Real) { return 0.1; });
                Gradient gs = sys.variables().make_gradient();
                sys.entropy_gradient(x, gs);
                production[limited] = sys.metric_bilinear(x, gs, gs);
                if (limited) phi = limiter_values(sys, x);
            }
            ASSERT_GT(production[0], 0) << limiter;
            if (smooth) {
                // 1 - phi ~ h |q'' / q'| (ratio limiters) or h^2 |q'' / q| (Jameson): the limited
                // production is O(h) of the full one (0.07 with minbee at 64 cells).
                EXPECT_LT(production[1], 0.1 * production[0]) << limiter;
                Real big = 0;
                for (Real p : phi) big = std::max(big, p);
                MPI_Allreduce(MPI_IN_PLACE, &big, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
                EXPECT_GT(big, 0.95) << limiter;
            } else {
                // The step face keeps the full viscosity, and only it has a jump (with Jameson's switch
                // the temperature ratio 2.3 needs switch_scale 10 to reach it: psi = 0.16 there).
                EXPECT_NEAR(production[1], production[0], 1e-12 * production[0]) << limiter;
                if (ratio)
                    for (Real p : phi) EXPECT_EQ(p, 0) << limiter;
            }
        }
    }
}

TEST_F(CompressibleEuler, CompressionSwitchActsOnlyWhereTheFlowCompresses)
{
    // Uniform gas, u = 0.1 sin(2 pi x): the switch is off on faces between two expanding cells
    // (half of them) and on in compression.
    Config c = Config::load_string(kSod);
    c.set("mesh.periodic", "true");
    c.set("model.metric_brackets", "[{type: viscous-regularization, coefficient: {limiter: compression}}]");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const State x = profile_state(
        sys, cell_volume(c), [](Real) { return 1.0; }, [](Real) { return 1.0; },
        [](Real x) { return 0.1 * std::sin(2 * M_PI * x); });
    Gradient gs = sys.variables().make_gradient();
    sys.entropy_gradient(x, gs);
    EXPECT_GT(sys.metric_bilinear(x, gs, gs), 0);
    Real counts[3] = {0, 0, 0}; // faces, faces switched off, largest factor
    for (Real p : limiter_values(sys, x)) {
        counts[0] += 1;
        if (p == 1) counts[1] += 1;
        counts[2] = std::max(counts[2], 1 - p);
    }
    MPI_Allreduce(MPI_IN_PLACE, counts, 2, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, counts + 2, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
    EXPECT_GT(counts[1], 0.4 * counts[0]);
    EXPECT_LT(counts[1], 0.6 * counts[0]);
    EXPECT_GT(counts[2], 0.2);
}

TEST_F(CompressibleEuler, FaceMaxViscosityIsAtLeastTheMean)
{
    // (A, A) with the larger cell viscosity on every face is at least that with the mean, and equal
    // where nu is uniform.
    for (bool uniform : {true, false}) {
        Real aa[2];
        for (int face_max = 0; face_max < 2; ++face_max) {
            Config c = Config::load_string(kSod);
            c.set("mesh.periodic", "true");
            c.set("model.metric_brackets", std::string("[{type: viscous-regularization, coefficient: {face: ") +
                                               (face_max ? "max" : "mean") + "}}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const State x = uniform ? profile_state(
                                          sys, cell_volume(c), [](Real) { return 1.0; }, [](Real) { return 1.0; },
                                          [](Real) { return 0.3; })
                                    : random_state(sys, 11, cell_volume(c));
            Gradient a = sys.variables().make_gradient();
            randomize(a, 12);
            aa[face_max] = sys.metric_bilinear(x, a, a);
        }
        if (uniform) EXPECT_NEAR(aa[1], aa[0], 1e-10 * aa[0]);
        else EXPECT_GT(aa[1], aa[0] * (1 + 1e-6));
    }
}

TEST_F(CompressibleEuler, EntropyResidualsAreSmallInSmoothFlowAndFullAtContacts)
{
    // An advected entropy wave (p = 1, u = 0.5): every residual keeps nu far below the wavespeed
    // value. A contact (density step at constant p and u): the entropy residuals, alone or in a list
    // with the energy residual (the largest one counts), reach the wavespeed value next to it.
    for (const char* residual : {"energy", "specific-entropy", "entropy-function", "[energy, specific-entropy]",
                                 "[energy, entropy-function]"})
        for (bool smooth : {true, false}) {
            Config c = Config::load_string(kSod);
            if (smooth) c.set("mesh.periodic", "true");
            c.set("model.metric_brackets", std::string("[{type: viscous-regularization, coefficient: {type: "
                                                       "entropy-viscosity, residual: ") +
                                               residual + "}}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto rho = [smooth](Real x) { return smooth ? 1 + 0.2 * std::sin(2 * M_PI * x) : (x < 0.5 ? 1.0 : 0.125); };
            const State x = profile_state(sys, cell_volume(c), rho, [](Real) { return 1.0; }, [](Real) { return 0.5; });
            State xdot = sys.variables().make_state();
            sys.rhs(0, x, xdot); // prepares the bracket with the Poisson tendency
            const auto nu = local_values(regularization(sys).viscosity());
            Vec r = x[sys.variables().index("rho")].global_vec();
            const PetscScalar* ra;
            VecGetArrayRead(r, &ra);
            Real ratio = 0;
            const Real vol = cell_volume(c);
            for (std::size_t k = 0; k < nu.size(); ++k) {
                const Real rh = PetscRealPart(ra[k]) / vol, wave = 0.5 / 64 * (0.5 + std::sqrt(1.4 / rh));
                ratio = std::max(ratio, nu[k] / wave);
            }
            VecRestoreArrayRead(r, &ra);
            MPI_Allreduce(MPI_IN_PLACE, &ratio, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
            if (smooth) EXPECT_LT(ratio, 0.05) << residual;
            else if (std::string(residual) != "energy") EXPECT_NEAR(ratio, 1.0, 1e-12) << residual;
        }
}

TEST_F(CompressibleEuler, RightHandSideConservesEnergyAndProducesEntropy)
{
    // Periodic and walled domains: dH/dt = 0 exactly and dS/dt >= 0, mass conserved.
    for (const char* cfg : {kSod, kBox2D})
        for (bool walls : {false, true}) {
            Config c = Config::load_string(cfg);
            c.set("mesh.periodic", walls ? "false" : "true");
            if (walls) c.set("mesh.boundaries", "{default: slip-wall}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = random_state(sys, 9, cell_volume(c));
            State xdot = vars.make_state();
            Gradient g = vars.make_gradient(), gs = vars.make_gradient();
            sys.rhs(0, x, xdot);
            sys.energy_gradient(x, g);
            sys.entropy_gradient(x, gs);
            const Real scale = xdot.norm2() * g.norm2();
            EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * scale) << cfg << " walls " << walls;
            EXPECT_GT(sys.pair(xdot, gs), 0) << walls;
            PetscScalar mass_rate;
            VecSum(xdot[vars.index("rho")].global_vec(), &mass_rate);
            EXPECT_LT(std::abs(PetscRealPart(mass_rate)), 1e-13 * xdot.norm2()) << walls;
        }
}

TEST_F(CompressibleEuler, GibbsDuhemFaceMeansConserveMomentumAndStaySkew)
{
    // face_means: gibbs-duhem makes the Lie-Poisson momentum update a difference of face fluxes:
    // sum_i m_t,i = 0 to round-off on periodic meshes, where the centered face values leave a
    // Gibbs-Duhem defect. The bracket stays skew (also with walls), so energy is conserved.
    for (const char* cfg : {kSod, kBox2D})
        for (bool walls : {false, true})
            for (bool gd : {false, true}) {
                Config c = Config::load_string(cfg);
                c.set("mesh.periodic", walls ? "false" : "true");
                if (walls) c.set("mesh.boundaries", "{default: slip-wall}");
                c.set("model.poisson_brackets", std::string("[{type: lie-poisson, transport: {reconstruction: centered}, "
                                                            "face_means: ") +
                                                    (gd ? "gibbs-duhem" : "reconstruction") + "}]");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = random_state(sys, 11, cell_volume(c));
                const std::string what = std::string(cfg == kSod ? "1D" : "2D") + (walls ? " walls" : "") + (gd ? " gd" : "");
                // Skewness of the frozen bracket.
                Gradient dH = vars.make_gradient(), a = vars.make_gradient(), b = vars.make_gradient();
                sys.energy_gradient(x, dH);
                randomize(a, 12);
                randomize(b, 13);
                State ja = vars.make_state(), jb = vars.make_state();
                ja.fill(0);
                jb.fill(0);
                for (const auto& br : sys.poisson_brackets()) {
                    gemina::test::apply_poisson(*br, vars, x, dH, a, ja);
                    gemina::test::apply_poisson(*br, vars, x, dH, b, jb);
                }
                const Real ab = sys.pair(jb, a), ba = sys.pair(ja, b);
                EXPECT_LT(std::abs(ab + ba), 1e-13 * (ja.norm2() * b.norm2() + jb.norm2() * a.norm2())) << what;
                // Energy and momentum of the whole right-hand side.
                State xdot = vars.make_state();
                sys.rhs(0, x, xdot);
                EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-13 * xdot.norm2() * dH.norm2()) << what;
                if (walls) continue;
                const int n = c.child("mesh").get<int>("dim");
                std::vector<Real> sum, mag;
                momentum_sums(xdot[vars.index("m")], n, sum, mag);
                for (int k = 0; k < n; ++k) {
                    const auto i = static_cast<std::size_t>(k);
                    if (gd) EXPECT_LT(std::abs(sum[i]), 1e-13 * mag[i]) << what << " axis " << k;
                    else EXPECT_GT(std::abs(sum[i]), 1e-6 * mag[i]) << what << " axis " << k;
                }
            }
}

TEST_F(CompressibleEuler, GibbsDuhemFaceValuesHaveExactDerivatives)
{
    // face_means: gibbs-duhem as a graph: the face values are line integrals of rho(mu, T) and s(mu, T) between
    // the states of the two cells, differentiated by the implicit function theorem (Helmholtz energies with
    // three derivatives), so the Poisson tendency has exact first and second derivatives for every equation
    // of state: the Taylor remainders fall by 4 per halving, the second-order adjoint is symmetric.
    const std::vector<std::string> eos = {
        "{type: ideal-gas, gamma: 1.4}",
        "{type: noble-abel-stiffened-gas, gamma: 1.4, p_inf: 0.5, b: 0.2, q: 0.3}",
        "{type: van-der-waals, a: 0.1, b: 0.075, gamma: 1.4}",
        "{type: jwl, A: 1.0, B: -1.0, R1: 2.0, R2: 1.0, omega: 1.0, rho0: 1.0}",
        "{type: mie-gruneisen, rho0: 1.0, c0: 1.0, s: 1.5, Gamma0: 1.0, cv: 1.0, chi_range: [-0.5, 0.6]}"};
    for (const char* cfg : {kSod, kBox2D})
        for (const auto& block : eos) {
            Config c = Config::load_string(cfg);
            c.set("mesh.periodic", "true");
            c.set("mesh.cells", cfg == kSod ? "[16]" : "[8, 8]");
            c.set("model.hamiltonian", "{type: compressible-euler, eos: " + block + "}");
            c.set("model.poisson_brackets", kGibbsDuhem);
            c.set("model.metric_brackets", "[]");
            if (block.find("mie-gruneisen") != std::string::npos) // states inside its table
                c.set("initial-conditions", cfg == kSod ? "{name: riemann, params: {left: {rho: 1.5, u: 0.0, p: 2.0}, "
                                                          "right: {rho: 1.2, u: 0.0, p: 1.0}}}"
                                                        : "{name: riemann-2d, params: {ne: {rho: 1.5, u: 0.0, v: 0.0, p: 2.0}, "
                                                          "nw: {rho: 1.2, u: 0.0, v: 0.0, p: 1.0}, sw: {rho: 1.5, u: 0.0, "
                                                          "v: 0.0, p: 2.0}, se: {rho: 1.2, u: 0.0, v: 0.0, p: 1.0}}}");
            const std::string what = std::string(cfg == kSod ? "1D " : "2D ") + block;
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const auto& G = sys.tendency_graph(sys.all_terms());
            EXPECT_EQ(G.derivative_quality(1), declib::DerivativeQuality::Exact) << what;
            EXPECT_EQ(G.derivative_quality(2), declib::DerivativeQuality::Exact) << what;
            EXPECT_EQ(sys.linearization_quality(), LinearizationQuality::Exact) << what;
            const Real vol = cell_volume(c);
            const State x = random_state(sys, 31, vol);
            State v = vars.make_state(), u = vars.make_state(), w = vars.make_state();
            randomize(v, 32);
            randomize(u, 33);
            randomize(w, 34);
            v.scale(0.2 * vol);
            u.scale(0.2 * vol);
            State g0 = vars.make_state(), gh = vars.make_state(), jv = vars.make_state();
            G.apply(x, g0);
            G.jacobian(x)->apply(v, jv);
            std::vector<Real> r;
            for (Real h = 1e-1; r.size() < 5; h /= 2) {
                State xh = x.copy();
                xh.axpy(h, v);
                G.apply(xh, gh);
                gh.axpy(-1, g0);
                gh.axpy(-h, jv);
                r.push_back(gh.norm2());
            }
            for (std::size_t i = 1; i < r.size(); ++i) EXPECT_NEAR(r[i - 1] / r[i], 4.0, 0.5) << what << " halving " << i;
            const auto s = declib::check_second_derivative(G, x, v, u, w, 1e-1, 5);
            for (std::size_t i = 1; i < s.remainders.size(); ++i)
                EXPECT_NEAR(s.remainders[i - 1] / s.remainders[i], 4.0, 0.5) << what << " second, halving " << i;
            EXPECT_LT(s.symmetry, 1e-10) << what;
        }
    // Upwind transport (no Gibbs-Duhem means) switches its upwind sides: piecewise.
    Config c = Config::load_string(kBox2D);
    c.set("mesh.cells", "[8, 8]");
    c.set("model.metric_brackets", "[]");
    Simulation sim(PETSC_COMM_WORLD, c);
    EXPECT_EQ(metriplectic(sim).linearization_quality(), LinearizationQuality::Piecewise);
}

TEST_F(CompressibleEuler, GibbsDuhemPointJacobiansCachedOrOnTheFly)
{
    // point_jacobians: the Gibbs-Duhem face node stores its Jacobian blocks (cached) or runs its kernel in
    // dual numbers at every product (on-the-fly): the same exact derivative to round-off.
    auto system_with = [](const std::string& mode) {
        Config c = Config::load_string(kBox2D);
        c.set("mesh.periodic", "true");
        c.set("mesh.cells", "[8, 8]");
        c.set("model.metric_brackets", "[]");
        c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered}, "
                                        "face_means: gibbs-duhem, point_jacobians: " + mode + "}]");
        return std::make_unique<Simulation>(PETSC_COMM_WORLD, c);
    };
    const auto cached = system_with("cached"), fly = system_with("on-the-fly");
    const auto& sc = metriplectic(*cached);
    const auto& sf = metriplectic(*fly);
    Config box = Config::load_string(kBox2D);
    box.set("mesh.cells", "[8, 8]");
    const Real vol = cell_volume(box);
    const State x = random_state(sc, 41, vol);
    State v = sc.variables().make_state(), w = sc.variables().make_state();
    randomize(v, 42);
    randomize(w, 43);
    v.scale(0.2 * vol);
    const auto& Gc = sc.tendency_graph(sc.all_terms());
    const auto& Gf = sf.tendency_graph(sf.all_terms());
    EXPECT_EQ(Gf.derivative_quality(2), declib::DerivativeQuality::Exact);
    // The same values in the spaces of the second simulation.
    auto in_fly = [&](const State& s) {
        State t = sf.variables().make_state();
        VecCopy(s.global_vec(), t.global_vec());
        return t;
    };
    const State xf = in_fly(x), vf = in_fly(v), wf = in_fly(w);
    State yc = sc.variables().make_state(), yf = sf.variables().make_state();
    State zc = sc.variables().make_state(), zf = sf.variables().make_state();
    Gc.jacobian(x)->apply(v, yc);
    Gf.jacobian(xf)->apply(vf, yf);
    Gc.jacobian(x)->apply_transpose(w, zc);
    Gf.jacobian(xf)->apply_transpose(wf, zf);
    VecAXPY(yf.global_vec(), -1, yc.global_vec());
    VecAXPY(zf.global_vec(), -1, zc.global_vec());
    EXPECT_LT(yf.norm2(), 1e-12 * yc.norm2());
    EXPECT_LT(zf.norm2(), 1e-12 * zc.norm2());

    for (const char* bad : {"[{type: lie-poisson, face_means: gibbs-duhem, point_jacobians: stored}]",
                            "[{type: lie-poisson, point_jacobians: cached}]"}) {
        Config c = Config::load_string(kBox2D);
        c.set("model.poisson_brackets", bad);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << bad;
    }
}

TEST_F(CompressibleEuler, ThermodynamicsNodesHaveExactDerivatives)
{
    // thermodynamics_nodes(): the fields of thermodynamics() as point nodes of the state. Their values are
    // thermodynamics()'s exactly; the first and second derivatives pass Taylor, dot-product and symmetry tests
    // for every equation of state, cached or on the fly.
    const std::vector<std::string> eos = {
        "{type: ideal-gas, gamma: 1.4}",
        "{type: noble-abel-stiffened-gas, gamma: 1.4, p_inf: 0.5, b: 0.2, q: 0.3}",
        "{type: van-der-waals, a: 0.1, b: 0.075, gamma: 1.4}",
        "{type: jwl, A: 1.0, B: -1.0, R1: 2.0, R2: 1.0, omega: 1.0, rho0: 1.0}",
        "{type: mie-gruneisen, rho0: 1.0, c0: 1.0, s: 1.5, Gamma0: 1.0, cv: 1.0, chi_range: [-0.5, 0.6]}"};
    for (const char* cfg : {kSod, kBox2D})
        for (const auto& block : eos)
            for (const auto mode : {PointJacobians::Cached, PointJacobians::OnTheFly}) {
                Config c = Config::load_string(cfg);
                c.set("mesh.periodic", "true");
                c.set("mesh.cells", cfg == kSod ? "[16]" : "[8, 8]");
                c.set("model.hamiltonian", "{type: compressible-euler, eos: " + block + "}");
                if (block.find("mie-gruneisen") != std::string::npos) // states inside its table
                    c.set("initial-conditions",
                          cfg == kSod ? "{name: riemann, params: {left: {rho: 1.5, u: 0.0, p: 2.0}, "
                                        "right: {rho: 1.2, u: 0.0, p: 1.0}}}"
                                      : "{name: riemann-2d, params: {ne: {rho: 1.5, u: 0.0, v: 0.0, p: 2.0}, "
                                        "nw: {rho: 1.2, u: 0.0, v: 0.0, p: 1.0}, sw: {rho: 1.5, u: 0.0, "
                                        "v: 0.0, p: 2.0}, se: {rho: 1.2, u: 0.0, v: 0.0, p: 1.0}}}");
                const std::string what = std::string(cfg == kSod ? "1D " : "2D ") + block +
                                         (mode == PointJacobians::Cached ? " cached" : " on the fly");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const auto& fluid = dynamic_cast<const FluidHamiltonian&>(sys.hamiltonian());
                const Real vol = cell_volume(c);
                const std::size_t ir = vars.index("rho");
                const State x0 = random_state(sys, 51, vol);
                std::vector<declib::Expr> leaves;
                for (std::size_t i = 0; i < x0.size(); ++i) leaves.push_back(declib::Expr::argument(x0[i].space_ptr()));
                const auto nodes = fluid.thermodynamics_nodes(leaves, mode);
                ASSERT_EQ(nodes.size(), 7u) << what;
                const auto G = declib::ComposedOperator::create(nodes, leaves, "thermodynamics");
                EXPECT_EQ(G->derivative_quality(2), declib::DerivativeQuality::Exact) << what;
                declib::MultiForm x(G->domains()), v(G->domains()), u(G->domains()), w(G->ranges()), y(G->ranges());
                for (std::size_t i = 0; i < x0.size(); ++i) VecCopy(x0[i].global_vec(), x[i].global_vec());
                G->apply(x, y);
                CellThermodynamics th;
                fluid.thermodynamics(x0, th);
                const std::vector<const std::vector<Real>*> fields = {&th.density, &th.temperature, &th.sound_speed2,
                                                                       &th.heat_capacity, &th.pressure, &th.energy,
                                                                       &th.pressure_temperature};
                for (std::size_t k = 0; k < fields.size(); ++k) {
                    const PetscScalar* a;
                    VecGetArrayRead(y[k].global_vec(), &a);
                    Real err = 0;
                    for (std::size_t i = 0; i < fields[k]->size(); ++i)
                        err = std::max(err, std::abs(PetscRealPart(a[i]) - (*fields[k])[i]));
                    VecRestoreArrayRead(y[k].global_vec(), &a);
                    EXPECT_EQ(err, 0.0) << what << " field " << k;
                }
                // Directions relative to the state, entry by entry, so that every cell moves by a few percent.
                State dv = vars.make_state(), du = vars.make_state(), dw = vars.make_state();
                randomize(dv, 52);
                randomize(du, 53);
                randomize(dw, 54);
                for (std::size_t i = 0; i < x0.size(); ++i) {
                    VecPointwiseMult(v[i].global_vec(), dv[i].global_vec(), x0[i].global_vec());
                    VecPointwiseMult(u[i].global_vec(), du[i].global_vec(), x0[i].global_vec());
                    VecScale(v[i].global_vec(), 0.2);
                    VecScale(u[i].global_vec(), 0.2);
                }
                for (std::size_t k = 0; k < w.size(); ++k) VecCopy(dw[ir].global_vec(), w[k].global_vec());
                VecScale(w[1].global_vec(), -0.5);
                declib::MultiForm g0(G->ranges()), gh(G->ranges()), jv(G->ranges());
                G->apply(x, g0);
                G->apply_jacobian(x, v, jv);
                std::vector<Real> r;
                for (Real h = 1e-1; r.size() < 5; h /= 2) {
                    declib::MultiForm xh = x.copy();
                    xh.axpy(h, v);
                    G->apply(xh, gh);
                    gh.axpy(-1, g0);
                    gh.axpy(-h, jv);
                    r.push_back(gh.norm2());
                }
                for (std::size_t i = 1; i < r.size(); ++i)
                    EXPECT_NEAR(r[i - 1] / r[i], 4.0, 0.5) << what << " halving " << i;
                EXPECT_LT(declib::check_adjoint(*G, x, v, w), 1e-12) << what;
                const auto sd = declib::check_second_derivative(*G, x, v, u, w, 1e-1, 5);
                for (std::size_t i = 1; i < sd.remainders.size(); ++i)
                    EXPECT_NEAR(sd.remainders[i - 1] / sd.remainders[i], 4.0, 0.5) << what << " second, halving " << i;
                EXPECT_LT(sd.symmetry, 1e-10) << what;
            }
}

/// The metric bracket of @p c through its expression graph at a random state: the derivatives of the active branch of the
/// secant update, and of the face viscosity where that is a formula of a few cells, else with that (or a flux limiter) a frozen
/// node; the assembled Jacobian against the matrix-free one.
namespace {
State random_mapped_state(const MetriplecticSystem& sys, const DecContext& ctx, unsigned seed);
} // namespace

static void expect_metric_graph_assembles(const Config& c, const std::string& what)
{
    const test::NodeByNode node_by_node; // the kernels of a Jacobian per configuration take minutes to compile
    bool exact = what.find("[{type: viscous-regularization") != std::string::npos;
    for (const char* frozen : {"guermond-popov", "entropy-viscosity", "minbee", "van-leer", "van-albada", "compression", "derivatives: frozen"})
        exact = exact && what.find(frozen) == std::string::npos;
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const auto& br = *sys.metric_brackets().at(0);
    const std::size_t m = vars.size();
    const State x = sim.context().mapped() ? random_mapped_state(sys, sim.context(), 61)
                                           : random_state(sys, 61, cell_volume(c));
    Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
    sys.energy_gradient(x, dH);
    randomize(dS, 62);

    StateExprs xs, ps;
    GradientExprs hs, ss;
    for (std::size_t i = 0; i < m; ++i) {
        xs.push_back(declib::Expr::argument(vars.space(vars[i].name)));
        hs.push_back(declib::Expr::argument(vars.dual_space(vars[i].name)));
        ss.push_back(declib::Expr::argument(vars.dual_space(vars[i].name)));
        ps.push_back(declib::Expr::argument(vars.space(vars[i].name)));
    }
    const auto e = br.expression(xs, hs, ss, ps);
    ASSERT_EQ(e.size(), m) << what;
    std::vector<declib::Expr> y, args = xs;
    for (std::size_t i = 0; i < m; ++i) y.push_back(or_zero(e[i], vars.space(vars[i].name)));
    for (const auto* v : {&hs, &ss, &ps}) args.insert(args.end(), v->begin(), v->end());
    const auto G = declib::ComposedOperator::create(y, args, "metric bracket");
    EXPECT_EQ(G->derivative_quality(1),
              exact ? declib::DerivativeQuality::Piecewise : declib::DerivativeQuality::Approximate) << what;
    declib::MultiForm X(G->domains());
    for (std::size_t i = 0; i < m; ++i) {
        VecCopy(x[i].global_vec(), X[i].global_vec());
        VecCopy(dH[i].global_vec(), X[m + i].global_vec());
        VecCopy(dS[i].global_vec(), X[2 * m + i].global_vec());
        VecSet(X[3 * m + i].global_vec(), 0);
    }
    // The assembled Jacobian (the frozen viscosity held) applies like the matrix-free one.
    declib::MultiForm V(G->domains()), J1(G->ranges());
    for (std::size_t i = 0; i < X.size(); ++i) VecCopy(X[i].global_vec(), V[i].global_vec());
    V.scale(0.5);
    const auto kind = exact ? declib::Linearization::Piecewise : declib::Linearization::Approximate;
    G->apply_jacobian(X, V, J1, kind);
    const auto A = G->jacobian(X, kind);
    Mat M = A->assemble();
    Vec v = nullptr, j = nullptr;
    MatCreateVecs(M, &v, &j);
    VecCopy(V.global_vec(), v);
    MatMult(M, v, j);
    VecAXPY(j, -1, J1.global_vec());
    PetscReal err = 0, ref = 0;
    VecNorm(j, NORM_2, &err);
    VecNorm(J1.global_vec(), NORM_2, &ref);
    EXPECT_LE(err, 1e-11 * ref) << what << " assembled Jacobian";
    VecDestroy(&v);
    VecDestroy(&j);
    MatDestroy(&M);
}

TEST_F(CompressibleEuler, ViscousRegularizationGraphAssemblesItsJacobian)
{
    // The bracket as an expression graph (both stresses), for every coefficient, heat flux and limiter, on a bounded
    // 1D grid and a periodic 2D grid.
    for (const char* cfg : {kSod, kBox2D})
        for (const auto& metric : metric_variants()) {
            if (metric.rfind("[{type: viscous-regularization", 0) != 0) continue;
            Config c = Config::load_string(cfg);
            if (cfg == kBox2D) c.set("mesh.cells", "[8, 8]");
            c.set("model.metric_brackets", metric);
            if (metric.find("guermond-popov") != std::string::npos) c.set("model.poisson_brackets", kGibbsDuhem);
            expect_metric_graph_assembles(c, std::string(cfg == kSod ? "1D " : "2D ") + metric);
        }
}

/// Taylor tests (first and second order), the dot-product test and the symmetry of the second-order adjoint of the
/// first metric bracket's graph in x, dH and dS, with derivatives of @p kind: a random state, its energy gradient, a
/// random dS, directions relative to each entry. With frozen coefficients (an approximate derivative) the steps
/// hold them (HoldFrozenNodes), so that the test checks the derivative of everything else.
static void expect_metric_graph_derivatives(const Config& c, const std::string& what, declib::DerivativeQuality quality,
                                            declib::Linearization kind)
{
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const auto& br = *sys.metric_brackets().at(0);
    const std::size_t m = vars.size();
    StateExprs xs, ps;
    GradientExprs hs, ss;
    for (std::size_t i = 0; i < m; ++i) {
        xs.push_back(declib::Expr::argument(vars.space(vars[i].name)));
        hs.push_back(declib::Expr::argument(vars.dual_space(vars[i].name)));
        ss.push_back(declib::Expr::argument(vars.dual_space(vars[i].name)));
        ps.push_back(declib::Expr::argument(vars.space(vars[i].name)));
    }
    const auto e = br.expression(xs, hs, ss, ps);
    ASSERT_EQ(e.size(), m) << what;
    std::vector<declib::Expr> y, args = xs;
    for (std::size_t i = 0; i < m; ++i) y.push_back(or_zero(e[i], vars.space(vars[i].name)));
    for (const auto* v : {&hs, &ss}) args.insert(args.end(), v->begin(), v->end());
    for (std::size_t i = 0; i < m; ++i) args.push_back(ps[i]);
    const auto G = declib::ComposedOperator::create(y, args, "metric bracket");
    EXPECT_EQ(G->derivative_quality(1), quality) << what;
    EXPECT_EQ(G->derivative_quality(2), quality) << what;
    // A point: a random state, its energy gradient, a random dS; directions relative to each entry.
    const Real vol = cell_volume(c);
    const State x = random_state(sys, 71, vol);
    Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
    sys.energy_gradient(x, dH);
    randomize(dS, 72);
    declib::MultiForm X(G->domains()), V(G->domains()), U(G->domains()), W(G->ranges());
    State rv = vars.make_state(), ru = vars.make_state();
    for (std::size_t i = 0; i < m; ++i) {
        VecCopy(x[i].global_vec(), X[i].global_vec());
        VecCopy(dH[i].global_vec(), X[m + i].global_vec());
        VecCopy(dS[i].global_vec(), X[2 * m + i].global_vec());
        VecSet(X[3 * m + i].global_vec(), 0);
    }
    randomize(rv, 73);
    randomize(ru, 74);
    for (std::size_t j = 0; j < 3 * m; ++j) {
        const std::size_t i = j % m;
        VecPointwiseMult(V[j].global_vec(), rv[i].global_vec(), X[j].global_vec());
        VecPointwiseMult(U[j].global_vec(), ru[i].global_vec(), X[j].global_vec());
        VecScale(V[j].global_vec(), 0.05);
        VecScale(U[j].global_vec(), 0.05);
    }
    for (std::size_t i = 0; i < m; ++i) {
        VecSet(V[3 * m + i].global_vec(), 0);
        VecSet(U[3 * m + i].global_vec(), 0);
        VecCopy(rv[i].global_vec(), W[i].global_vec());
    }
    declib::MultiForm g0(G->ranges()), gh(G->ranges()), jv(G->ranges());
    G->apply(X, g0);
    std::optional<gemina::HoldFrozenNodes> hold;
    if (kind == declib::Linearization::Approximate) hold.emplace();
    G->apply_jacobian(X, V, jv, kind);
    std::vector<Real> r;
    for (Real h = 1e-2; r.size() < 7; h /= 2) {
        declib::MultiForm xh = X.copy();
        xh.axpy(h, V);
        G->apply(xh, gh);
        gh.axpy(-1, g0);
        gh.axpy(-h, jv);
        r.push_back(gh.norm2());
    }
    for (std::size_t i = 1; i < r.size(); ++i) EXPECT_NEAR(r[i - 1] / r[i], 4.0, 0.5) << what << " halving " << i;
    EXPECT_LT(declib::check_adjoint(*G, X, V, W, kind), 1e-11) << what;
    const auto sd = declib::check_second_derivative(*G, X, V, U, W, 1e-2, 7, kind);
    for (std::size_t i = 1; i < sd.remainders.size(); ++i)
        EXPECT_NEAR(sd.remainders[i - 1] / sd.remainders[i], 4.0, 0.5) << what << " second, halving " << i;
    EXPECT_LT(sd.symmetry, 1e-10) << what;
}

TEST_F(CompressibleEuler, ViscousRegularizationGraphHasExactDerivatives)
{
    // With a constant viscosity the bracket's graph has the first and second derivatives of the active branch of
    // the secant update in x, dH and dS: Taylor tests, the dot-product test and the symmetry of the second-order
    // adjoint, with every heat flux and both stresses, cached or on the fly.
    for (const char* cfg : {kSod, kBox2D})
        for (const char* heat : {"{type: none}", "{type: scaled, coefficient: 0.5}", "{type: prandtl, prandtl: 0.7}",
                                 "{type: constant, value: 0.01}", "full"})
            for (const auto mode : {"cached", "on-the-fly"}) {
                Config c = Config::load_string(cfg);
                if (cfg == kBox2D) c.set("mesh.cells", "[8, 8]");
                const bool full = std::string(heat) == "full";
                c.set("model.metric_brackets",
                      std::string("[{type: viscous-regularization, coefficient: {type: constant, value: 0.01}, ") +
                          (full ? "stress: full" : "stress_factor: 1.5") + ", point_jacobians: " + mode +
                          ", heat_flux: " + (full ? "{type: scaled, coefficient: 0.5}" : heat) + "}]");
                const std::string what = std::string(cfg == kSod ? "1D " : "2D ") + heat + " " + mode;
                expect_metric_graph_derivatives(c, what, declib::DerivativeQuality::Piecewise, // secant branch
                                                declib::Linearization::Piecewise);
            }
}

TEST_F(CompressibleEuler, LocalViscositiesHaveExactDerivatives)
{
    // The same for the viscosities that are formulas of a few cells, with both speeds; `derivatives: frozen` gives the same
    // tendency. (Node by node: the point is the derivative, not the kernels.)
    const test::NodeByNode node_by_node;
    for (const char* cfg : {kSod, kBox2D})
        for (const char* limiter : {"none", "jameson", "second-difference"})
            for (const char* rest : {"speed: absolute", "speed: relative, face: max"}) {
                Config c = Config::load_string(cfg);
                if (cfg == kBox2D) c.set("mesh.cells", "[8, 8]");
                const auto metric = [&](const char* derivatives) {
                    return std::string("[{type: viscous-regularization, coefficient: {limiter: ") + limiter + ", " + rest +
                           ", derivatives: " + derivatives + "}}]";
                };
                c.set("model.metric_brackets", metric("exact"));
                const std::string what = std::string(cfg == kSod ? "1D " : "2D ") + metric("exact");
                expect_metric_graph_derivatives(c, what, declib::DerivativeQuality::Piecewise, declib::Linearization::Piecewise);
                Config f = c;
                f.set("model.metric_brackets", metric("frozen"));
                Simulation exact(PETSC_COMM_WORLD, c), frozen(PETSC_COMM_WORLD, f);
                const State x = random_state(metriplectic(exact), 71, cell_volume(c)), z = random_state(metriplectic(frozen), 71, cell_volume(c));
                State y = metric_tendency(metriplectic(exact), x);
                const State w = metric_tendency(metriplectic(frozen), z);
                const Real size = w.norm2();
                for (std::size_t i = 0; i < y.size(); ++i) VecAXPY(y[i].global_vec(), -1, w[i].global_vec()); // (two meshes)
                EXPECT_LT(y.norm2(), 1e-13 * size) << what;
                EXPECT_EQ(metriplectic(frozen).linearization_quality(), LinearizationQuality::Approximate) << what;
                StatsRow a, b;
                metriplectic(exact).metric_brackets().at(0)->statistics(x, a);
                metriplectic(frozen).metric_brackets().at(0)->statistics(z, b);
                EXPECT_NEAR(a.get("max_viscosity"), b.get("max_viscosity"), 1e-13 * b.get("max_viscosity")) << what;
            }
    // A fluid at rest, where |u| has a kink: the derivative is finite.
    Config c = Config::load_string(kSod);
    c.set("model.metric_brackets", "[{type: viscous-regularization}]");
    Simulation sim(PETSC_COMM_WORLD, c);
    const State& x = sim.state();
    State v = x.space_ptr()->zeros(), Jv = x.space_ptr()->zeros();
    VecSetRandom(v.global_vec(), nullptr);
    as_linearizable(sim.system())->linearization(0, x)->apply(v, Jv);
    EXPECT_TRUE(std::isfinite(Jv.norm2()));
}

TEST_F(CompressibleEuler, RelativeSpeedIsTheSameInMovingFrames)
{
    // With `speed: relative` the bracket's rate of a boosted state is the boosted rate, m_t + V rho_t and the same rho_t and
    // s_t; the default |u| + c depends on the frame. (Also Jameson's switch, which reads the pressure.)
    const auto change = [](const char* speed) {
        Config c = Config::load_string(kSod);
        c.set("model.metric_brackets", std::string("[{type: viscous-regularization, coefficient: {limiter: jameson, speed: ") + speed + "}}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto ir = sys.variables().index("rho"), im = sys.variables().index("m"), is = sys.variables().index("s");
        const Real V = 7.3;
        const State x = random_state(sys, 33, cell_volume(c));
        State b = x.copy();
        VecAXPY(b[im].global_vec(), V, x[ir].global_vec());
        const State y = metric_tendency(sys, x);
        State z = metric_tendency(sys, b);
        VecAXPY(z[im].global_vec(), -V, y[ir].global_vec());
        z.axpy(-1, y);
        return std::max({z[ir].norm2() / y[ir].norm2(), z[im].norm2() / (V * y[ir].norm2()), z[is].norm2() / y[is].norm2()});
    };
    EXPECT_LT(change("relative"), 1e-10);
    EXPECT_GT(change("absolute"), 1);
}

TEST_F(CompressibleEuler, GeneralEquationsOfStateKeepTheDiscreteStructure)
{
    // With any `eos`: the Hamiltonian passes the Taylor test, the right-hand side (Gibbs-Duhem face
    // means, either metric bracket) conserves energy, mass and momentum and produces entropy.
    const std::vector<std::string> eos = {
        "{type: ideal-gas, gamma: 1.4}",
        "{type: stiffened-gas, gamma: 4.4, p_inf: 1.0}",
        "{type: noble-abel-stiffened-gas, gamma: 1.4, p_inf: 0.5, b: 0.2, q: 0.3}",
        "{type: van-der-waals, a: 0.1, b: 0.075, gamma: 1.4}",
        "{type: jwl, A: 1.0, B: -1.0, R1: 2.0, R2: 1.0, omega: 1.0, rho0: 1.0}"};
    for (const auto& block : eos)
      for (const char* metric : {"[{type: viscous-regularization}]", "[{type: entropy-dissipation}]"}) {
        Config c = Config::load_string(kSod);
        c.set("mesh.periodic", "true");
        c.set("model.hamiltonian", "{type: compressible-euler, eos: " + block + "}");
        c.set("model.poisson_brackets", kGibbsDuhem);
        c.set("model.metric_brackets", metric);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = random_state(sys, 21, cell_volume(c));
        State d = vars.make_state();
        randomize(d, 22);
        d.scale(0.1 * cell_volume(c));
        Gradient g = vars.make_gradient(), gs = vars.make_gradient();
        sys.energy_gradient(x, g);
        sys.entropy_gradient(x, gs);
        const Real H0 = sys.energy(x), dH = sys.pair(d, g);
        std::vector<Real> r;
        for (Real e = 1e-1; e > 1e-4; e /= 2) {
            State xe = x.copy();
            xe.axpy(e, d);
            r.push_back(std::abs(sys.energy(xe) - H0 - e * dH));
        }
        for (std::size_t i = 1; i < r.size(); ++i) EXPECT_NEAR(r[i - 1] / r[i], 4.0, 0.25) << block << " halving " << i;
        State xdot = vars.make_state();
        sys.rhs(0, x, xdot);
        EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-12 * xdot.norm2() * g.norm2()) << block;
        EXPECT_GT(sys.pair(xdot, gs), 0) << block;
        PetscScalar mass_rate;
        VecSum(xdot[vars.index("rho")].global_vec(), &mass_rate);
        EXPECT_LT(std::abs(PetscRealPart(mass_rate)), 1e-13 * xdot.norm2()) << block;
        std::vector<Real> sum, mag;
        momentum_sums(xdot[vars.index("m")], 1, sum, mag);
        EXPECT_LT(std::abs(sum[0]), 1e-12 * mag[0]) << block << " " << metric;
      }
}

TEST_F(CompressibleEuler, PiecewiseAndSimpleWaveInitialConditions)
{
    // piecewise: three states between two interfaces; simple-wave: an isentropic wave whose Riemann
    // invariant u - 2c / (gamma - 1) is uniform.
    Config c = Config::load_string(kSod);
    c.set("initial-conditions", "{name: piecewise, params: {interfaces: [0.25, 0.75], states: "
                                "[{rho: 1.0, u: 0.5, p: 1.0}, {rho: 2.0, u: 0.0, p: 3.0}, {rho: 0.5, u: -0.5, p: 0.2}]}}");
    {
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        PetscScalar mass;
        VecSum(sim.state()[vars.index("rho")].global_vec(), &mass);
        EXPECT_NEAR(PetscRealPart(mass), 0.25 * 1.0 + 0.5 * 2.0 + 0.25 * 0.5, 1e-12);
        PetscScalar mom;
        VecSum(sim.state()[vars.index("m")].global_vec(), &mom);
        EXPECT_NEAR(PetscRealPart(mom), 0.25 * 0.5 - 0.25 * 0.25, 1e-12);
    }
    auto fails = [](const std::string& key, const std::string& value) {
        Config b = Config::load_string(kSod);
        b.set(key, value);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, b), ConfigError) << key << " = " << value;
    };
    fails("initial-conditions", "{name: piecewise, params: {interfaces: [0.5], states: [{rho: 1.0, u: 0.0, p: 1.0}]}}");
    fails("initial-conditions", "{name: piecewise, params: {interfaces: [0.7, 0.3], states: "
                                "[{rho: 1, u: 0, p: 1}, {rho: 1, u: 0, p: 1}, {rho: 1, u: 0, p: 1}]}}");
    fails("initial-conditions", "{name: piecewise, params: {interfaces: [0.5], states: "
                                "[{rho: 1, u: 0, p: 1}, {rho: -1, u: 0, p: 1}]}}");
    fails("model.hamiltonian", "{type: compressible-euler, eos: {type: bogus}}");
    fails("model.hamiltonian", "{type: compressible-euler, gamma: 1.4, eos: {type: ideal-gas}}");
    fails("model.hamiltonian", "{type: compressible-euler, eos: {type: stiffened-gas, gamma: 4.4, p_inf: 1.0}, "
                               "gas_constant: 2.0}");
    // A state outside the equation of state's domain (density above 1 / b, pressure below -p_inf).
    c = Config::load_string(kSod);
    c.set("model.hamiltonian", "{type: compressible-euler, eos: {type: van-der-waals, a: 0.1, b: 1.5}}");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
    c = Config::load_string(kSod);
    c.set("model.hamiltonian", "{type: compressible-euler, eos: {type: stiffened-gas, gamma: 4.4, p_inf: 0.05}}");
    c.set("initial-conditions", "{name: piecewise, params: {interfaces: [0.5], states: "
                                "[{rho: 1.0, u: 0.0, p: 1.0}, {rho: 0.125, u: 0.0, p: -0.1}]}}");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
}

TEST_F(CompressibleEuler, GibbsDuhemTransportKeepsConstantSpecificEntropyAcrossStrongJumps)
{
    // Between cells of equal specific entropy the Gibbs-Duhem face values satisfy s_f = sigma rho_f, so the
    // transport of s is sigma times the transport of rho, also across density jumps of 10^3 with strong
    // oscillations, where the line integrals need the adaptive quadrature. On a state with pressure jumps
    // of 10^5 at uneven specific entropy the momentum update is still a difference of face fluxes.
    Config c = Config::load_string(kSod);
    c.set("mesh.periodic", "true");
    c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered}, face_means: gibbs-duhem}]");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const Real vol = cell_volume(c), sigma = 0.7, cv = 1 / 0.4;
    const auto rho = [](Real x) { return (x < 0.5 ? 1.0 : 1e-3) * std::exp(2 * std::sin(150 * x)); };
    const auto vel = [](Real x) { return 0.8 * std::cos(90 * x) + (x < 0.3 ? 2.0 : -1.0); };
    for (bool homentropic : {true, false}) {
        const auto pressure = [&](Real x) {
            return homentropic ? std::exp(sigma / cv) * std::pow(rho(x), 1.4) : (x < 0.4 ? 1e3 : 1e-2) * (1 + 0.5 * std::sin(70 * x));
        };
        const State x = profile_state(sys, vol, rho, pressure, vel);
        Gradient dH = vars.make_gradient();
        sys.energy_gradient(x, dH);
        State xdot = vars.make_state();
        xdot.fill(0);
        for (const auto& br : sys.poisson_brackets()) {
            gemina::test::apply_poisson(*br, vars, x, dH, dH, xdot);
        }
        EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-12 * xdot.norm2() * dH.norm2()) << homentropic;
        std::vector<Real> sum, mag;
        momentum_sums(xdot[vars.index("m")], 1, sum, mag);
        EXPECT_LT(std::abs(sum[0]), 1e-12 * mag[0]) << homentropic;
        if (!homentropic) continue;
        Vec r = xdot[vars.index("rho")].global_vec(), s = xdot[vars.index("s")].global_vec();
        const PetscScalar *ra, *sa;
        PetscInt nloc;
        VecGetLocalSize(r, &nloc);
        VecGetArrayRead(r, &ra);
        VecGetArrayRead(s, &sa);
        Real defect = 0, scale = 0;
        for (PetscInt k = 0; k < nloc; ++k) {
            defect = std::max(defect, std::abs(PetscRealPart(sa[k]) - sigma * PetscRealPart(ra[k])));
            scale = std::max(scale, std::abs(PetscRealPart(sa[k])));
        }
        VecRestoreArrayRead(r, &ra);
        VecRestoreArrayRead(s, &sa);
        MPI_Allreduce(MPI_IN_PLACE, &defect, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, &scale, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
        EXPECT_GT(scale, 0);
        EXPECT_LT(defect, 1e-12 * scale);
    }
}

TEST_F(CompressibleEuler, GibbsDuhemQuadratureEndsWhereTheEntropyVanishes)
{
    // Isentropic states of specific entropy 0 up to round-off with jumps that need the adaptive quadrature: it must not
    // chase the relative error of s, which is round-off (it bisected 2^20 times per face). s is transported as 0.
    Config c = Config::load_string(kSod);
    c.set("mesh.periodic", "true");
    c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered}, face_means: gibbs-duhem}]");
    c.set("model.metric_brackets", "[]");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto rho = [](Real x) { return 1 + 0.8 * std::sin(140 * x); };
    const State x = profile_state(sys, cell_volume(c), rho, [&](Real x) { return std::pow(rho(x), 1.4); }, [](Real) { return 0.3; });
    State xdot = sys.variables().make_state();
    sys.rhs(0, x, xdot);
    EXPECT_GT(xdot[sys.variables().index("rho")].norm2(), 0);
    EXPECT_LT(xdot[sys.variables().index("s")].norm2(), 1e-12 * xdot[sys.variables().index("rho")].norm2());
}

TEST_F(CompressibleEuler, GibbsDuhemBracketIsADifferenceOfConservativeFaceFluxes)
{
    // With face_means: gibbs-duhem the tendency J dH of the mass density, of every momentum component and of the
    // energy density E_t = B rho_t + u . m_t + T s_t is minus the divergence of the face fluxes that
    // conservative_fluxes() returns, cell by cell (1D with jumps of 10 in density and 100 in pressure, 2D).
    for (const char* cfg : {kSod, kBox2D}) {
        Config c = Config::load_string(cfg);
        c.set("mesh.periodic", "true");
        c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered}, face_means: gibbs-duhem}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const int n = c.child("mesh").get<int>("dim");
        const Real vol = cell_volume(c);
        const State x = n == 1 ? profile_state(sys, vol, [](Real x) { return (x < 0.5 ? 1.0 : 0.1) * (1.5 + std::sin(40 * x)); },
                                               [](Real x) { return (x < 0.4 ? 100.0 : 1.0) * (1.5 + std::cos(70 * x)); },
                                               [](Real x) { return 0.8 * std::cos(90 * x) + (x < 0.3 ? 2.0 : -1.0); })
                                : random_state(sys, 41, vol);
        const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
        Gradient dH = vars.make_gradient();
        sys.energy_gradient(x, dH);
        State xdot = vars.make_state();
        xdot.fill(0);
        const auto& lp = dynamic_cast<const LiePoissonBracket&>(*sys.poisson_brackets().front());
        gemina::test::apply_poisson(lp, vars, x, dH, dH, xdot);
        std::vector<declib::Form> flux;
        ASSERT_TRUE(lp.conservative_fluxes(x, dH, flux));
        ASSERT_EQ(flux.size(), static_cast<std::size_t>(n) + 2);
        const auto d = declib::ExteriorDerivative::create(flux[0].space_ptr());
        std::vector<std::vector<Real>> div;
        for (const auto& f : flux) {
            declib::Form out = d->range()->zeros();
            d->apply(f, out);
            div.push_back(gather(out));
        }
        // The energy rate per cell: the pointwise pairing of the tendency with the gradient.
        const auto rate = [&](std::size_t var) {
            declib::Form e = xdot[var].copy();
            Vec sg = declib::TopologicalPairing::signs(*vars.space(vars[var].name));
            VecPointwiseMult(e.global_vec(), xdot[var].global_vec(), dH[var].global_vec());
            VecPointwiseMult(e.global_vec(), e.global_vec(), sg);
            VecDestroy(&sg);
            return gather(e);
        };
        const auto dr = gather(xdot[ir]), dm = gather(xdot[im]), er = rate(ir), es = rate(is), em = rate(im);
        const std::size_t N = dr.size();
        const auto nn = static_cast<std::size_t>(n);
        std::vector<Real> err(nn + 2, 0), mag(nn + 2, 0);
        for (std::size_t k = 0; k < N; ++k) {
            err[0] = std::max(err[0], std::abs(dr[k] + div[0][k]));
            mag[0] = std::max(mag[0], std::abs(dr[k]));
            Real dE = er[k] + es[k];
            for (std::size_t a = 0; a < nn; ++a) {
                err[1 + a] = std::max(err[1 + a], std::abs(dm[k * nn + a] + div[1 + a][k]));
                mag[1 + a] = std::max(mag[1 + a], std::abs(dm[k * nn + a]));
                dE += em[k * nn + a];
            }
            err[nn + 1] = std::max(err[nn + 1], std::abs(dE + div[nn + 1][k]));
            mag[nn + 1] = std::max(mag[nn + 1], std::abs(er[k]) + std::abs(es[k]));
        }
        for (std::size_t k = 0; k < nn + 2; ++k) {
            EXPECT_GT(mag[k], 0) << n << "D component " << k;
            EXPECT_LT(err[k], 1e-11 * mag[k]) << n << "D component " << k;
        }
    }
}

/// The energy rate of every cell: the pointwise pairing of the tendency @p xdot with the gradient @p dH.
std::vector<Real> energy_rate(const MetriplecticSystem& sys, const State& xdot, const Gradient& dH)
{
    const auto& vars = sys.variables();
    const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
    const auto rate = [&](std::size_t var) {
        declib::Form e = xdot[var].copy();
        Vec sg = declib::TopologicalPairing::signs(*vars.space(vars[var].name));
        VecPointwiseMult(e.global_vec(), xdot[var].global_vec(), dH[var].global_vec());
        VecPointwiseMult(e.global_vec(), e.global_vec(), sg);
        VecDestroy(&sg);
        return gather(e);
    };
    auto out = rate(ir);
    const auto es = rate(is), em = rate(im);
    const std::size_t n = em.size() / out.size();
    for (std::size_t k = 0; k < out.size(); ++k) {
        out[k] += es[k];
        for (std::size_t a = 0; a < n; ++a) out[k] += em[k * n + a];
    }
    return out;
}

std::string expanding_bracket(const std::string& block)
{
    return "[{type: lie-poisson, transport: {reconstruction: centered}, face_means: gibbs-duhem, expanding_faces: " + block + "}]";
}

TEST_F(CompressibleEuler, ExpandingFacesUpwindInsideTheSkewBracket)
{
    // expanding_faces blends the Gibbs-Duhem face values with bounded upwind-biased ones where the frozen
    // velocity expands a face. For every blend the bracket stays skew and conserves energy, and the mass and
    // the energy tendencies stay differences of the face fluxes of conservative_fluxes(), cell by cell.
    for (const char* cfg : {kSod, kBox2D})
        for (const char* block : {"{}", "{width: 0, defect_bound: 1e300}",
                                  "{width: 1.0, switch_width: 0, transport: {reconstruction: weno3}}",
                                  "{transport: {reconstruction: upwind}}"}) {
            Config c = Config::load_string(cfg);
            c.set("mesh.periodic", "true");
            c.set("model.poisson_brackets", expanding_bracket(block));
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const int n = c.child("mesh").get<int>("dim");
            const std::string what = std::to_string(n) + "D " + block;
            const State x = random_state(sys, 51, cell_volume(c));
            Gradient dH = vars.make_gradient(), a = vars.make_gradient(), b = vars.make_gradient();
            sys.energy_gradient(x, dH);
            randomize(a, 52);
            randomize(b, 53);
            State ja = vars.make_state(), jb = vars.make_state(), xdot = vars.make_state();
            ja.fill(0);
            jb.fill(0);
            xdot.fill(0);
            const auto& lp = dynamic_cast<const LiePoissonBracket&>(*sys.poisson_brackets().front());
            gemina::test::apply_poisson(lp, vars, x, dH, a, ja);
            gemina::test::apply_poisson(lp, vars, x, dH, b, jb);
            gemina::test::apply_poisson(lp, vars, x, dH, dH, xdot);
            const Real ab = sys.pair(jb, a), ba = sys.pair(ja, b);
            EXPECT_LT(std::abs(ab + ba), 1e-13 * (ja.norm2() * b.norm2() + jb.norm2() * a.norm2())) << what;
            EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-13 * xdot.norm2() * dH.norm2()) << what;
            // Both kinds of faces are present.
            const auto* chi = lp.compression_indicator();
            ASSERT_NE(chi, nullptr);
            Real count[3] = {0, 0, 0};
            for (const Real v : local_values(*chi)) {
                EXPECT_GE(v, 0);
                EXPECT_LE(v, 1);
                count[0] += v == 1;
                count[1] += v < 1;
                count[2] += v == 0;
            }
            MPI_Allreduce(MPI_IN_PLACE, count, 3, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD);
            EXPECT_GT(count[0], 0) << what;
            EXPECT_GT(count[1], 0) << what;
            // The sharp switch without a defect budget has no partly upwinded face.
            if (std::string(block).rfind("{width: 0,", 0) == 0) EXPECT_EQ(count[1], count[2]) << what;
            // Flux form of mass and energy.
            std::vector<declib::Form> flux;
            ASSERT_TRUE(lp.conservative_fluxes(x, dH, flux));
            const auto d = declib::ExteriorDerivative::create(flux[0].space_ptr());
            declib::Form dm = d->range()->zeros(), dE = d->range()->zeros();
            d->apply(flux.front(), dm);
            d->apply(flux.back(), dE);
            const auto divm = gather(dm), divE = gather(dE), dr = gather(xdot[vars.index("rho")]);
            const auto rate = energy_rate(sys, xdot, dH);
            Real err[2] = {0, 0}, mag[2] = {0, 0};
            for (std::size_t k = 0; k < dr.size(); ++k) {
                err[0] = std::max(err[0], std::abs(dr[k] + divm[k]));
                mag[0] = std::max(mag[0], std::abs(dr[k]));
                err[1] = std::max(err[1], std::abs(rate[k] + divE[k]));
                mag[1] = std::max(mag[1], std::abs(divE[k]));
            }
            for (int k = 0; k < 2; ++k) {
                EXPECT_GT(mag[k], 0) << what;
                EXPECT_LT(err[k], 1e-11 * mag[k]) << what << (k ? " energy" : " mass");
            }
            // The momentum is no longer conserved (the price of upwinding without heat).
            State rhs = vars.make_state();
            sys.rhs(0, x, rhs);
            std::vector<Real> sum, mg;
            momentum_sums(rhs[vars.index("m")], n, sum, mg);
            EXPECT_GT(std::abs(sum[0]), 1e-8 * mg[0]) << what;
        }
}

TEST_F(CompressibleEuler, ExpandingFacesLeaveCompressedCellsAndConstantSpecificEntropyAlone)
{
    // u = sin(2 pi x) compresses the faces in (1/4, 3/4) and expands the others. (1) The tendencies of the
    // cells whose faces are all compressed are those of the Gibbs-Duhem bracket, so the momentum defect is
    // confined to the expanding faces. (2) Between cells of equal specific entropy the blended face values
    // satisfy s_f = sigma rho_f, so s_t = sigma rho_t in every cell, with density jumps of 10^3. (3) With the
    // Guermond-Popov target the metric bracket leaves fully expanding faces without dissipation.
    const Real sigma = 0.7, cv = 1 / 0.4, pi = std::acos(-1.0);
    const auto rho = [](Real x) { return (x < 0.5 ? 1.0 : 1e-3) * std::exp(std::sin(150 * x)); };
    const auto vel = [pi](Real x) { return std::sin(2 * pi * x); };
    const auto homentropic = [&](Real x) { return std::exp(sigma / cv) * std::pow(rho(x), 1.4); };
    const auto rough = [](Real x) { return (x < 0.4 ? 10.0 : 1.0) * (1 + 0.5 * std::sin(70 * x)); };
    for (const char* block : {"{}", "{width: 0}", "{width: 0, transport: {reconstruction: upwind}}"}) {
        std::vector<State> xdot;
        std::vector<Real> chi;
        for (const bool expanding : {false, true})
            for (const bool hom : {false, true}) {
                Config c = Config::load_string(kSod);
                c.set("mesh.periodic", "true");
                c.set("model.poisson_brackets", expanding ? expanding_bracket(block) : std::string(kGibbsDuhem));
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = hom ? profile_state(sys, cell_volume(c), rho, homentropic, vel)
                                    : profile_state(sys, cell_volume(c), rho, rough, vel);
                Gradient dH = vars.make_gradient();
                sys.energy_gradient(x, dH);
                State t = vars.make_state();
                t.fill(0);
                for (const auto& br : sys.poisson_brackets()) {
                    gemina::test::apply_poisson(*br, vars, x, dH, dH, t);
                }
                const auto dr = gather(t[vars.index("rho")]), ds = gather(t[vars.index("s")]), dm = gather(t[vars.index("m")]);
                if (hom) {
                    Real defect = 0, scale = 0;
                    for (std::size_t k = 0; k < dr.size(); ++k) {
                        defect = std::max(defect, std::abs(ds[k] - sigma * dr[k]));
                        scale = std::max(scale, std::abs(ds[k]));
                    }
                    EXPECT_GT(scale, 0);
                    EXPECT_LT(defect, 1e-12 * scale) << block << " expanding " << expanding;
                    continue;
                }
                static std::vector<Real> ref_r, ref_s, ref_m;
                if (!expanding) {
                    ref_r = dr, ref_s = ds, ref_m = dm;
                    continue;
                }
                // Cells 20..43 (x in (0.31, 0.69)) have compressed faces only; cells 0..11 and 52..63 differ.
                Real inside = 0, outside = 0, scale = 0;
                for (std::size_t k = 0; k < 64; ++k) {
                    const Real diff = std::abs(dr[k] - ref_r[k]) + std::abs(ds[k] - ref_s[k]) + std::abs(dm[k] - ref_m[k]);
                    scale = std::max(scale, std::abs(ref_m[k]));
                    if (k >= 20 && k <= 43) inside = std::max(inside, diff);
                    if (k <= 11 || k >= 52) outside = std::max(outside, diff);
                }
                EXPECT_EQ(inside, 0) << block;
                EXPECT_GT(outside, 1e-3 * scale) << block;
            }
    }
    // The metric bracket with the Guermond-Popov target and the full wave-speed viscosity (c_H = 1): no
    // tendency where every face is fully expanding (width: 0, no defect budget), the local Lax-Friedrichs
    // dissipation elsewhere.
    Config c = Config::load_string(kSod);
    c.set("mesh.periodic", "true");
    c.set("model.poisson_brackets", expanding_bracket("{width: 0, defect_bound: 1e300}"));
    c.set("model.metric_brackets", "[{type: viscous-regularization, stress: full, target: guermond-popov}]");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const State x = profile_state(sys, cell_volume(c), rho, rough, vel);
    const State mt = metric_tendency(sys, x);
    const auto dr = gather(mt[vars.index("rho")]), ds = gather(mt[vars.index("s")]), dm = gather(mt[vars.index("m")]);
    Real expanding = 0, compressed = 0;
    for (std::size_t k = 0; k < 64; ++k) {
        const Real v = std::abs(dr[k]) + std::abs(ds[k]) + std::abs(dm[k]);
        if (k <= 11 || k >= 52) expanding = std::max(expanding, v);
        if (k >= 20 && k <= 43) compressed = std::max(compressed, v);
    }
    EXPECT_EQ(expanding, 0);
    EXPECT_GT(compressed, 0);
}

TEST_F(CompressibleEuler, ExpandingFacesKeepTheMomentumDefectWithinItsBudget)
{
    // A contact with density ratio 100 at uniform pressure, with a velocity perturbation that expands some of
    // its faces: any upwind face value leaves a pressure force there. The total momentum rate of the bracket
    // (the sum of the face defects on a periodic mesh) stays below defect_bound times the sum over the
    // expanding faces of mean(rho) mean(c) [u], which the unbounded blend exceeds; defect_bound: 0 is the
    // Gibbs-Duhem bracket.
    const Real pi = std::acos(-1.0);
    const auto rho = [](Real x) { return x > 0.25 && x < 0.75 ? 100.0 : 1.0; };
    const auto pre = [](Real) { return 1.0; };
    const auto vel = [pi](Real x) { return 1.0 + 0.05 * std::sin(8 * pi * x) + 0.02 * std::cos(34 * pi * x); };
    Real budget = 0;
    for (int k = 0; k < 64; ++k) {
        const Real xa = (k + 0.5) / 64.0, xb = ((k + 1) % 64 + 0.5) / 64.0;
        const Real ca = std::sqrt(1.4 * pre(xa) / rho(xa)), cb = std::sqrt(1.4 * pre(xb) / rho(xb));
        budget += 0.5 * (rho(xa) + rho(xb)) * 0.5 * (ca + cb) * std::max<Real>(0, vel(xb) - vel(xa));
    }
    std::vector<Real> ref;
    Real unbounded = 0;
    for (const char* block : {"gd", "{defect_bound: 0}", "{defect_bound: 1e300}", "{}", "{defect_bound: 0.1, width: 0}"}) {
        Config c = Config::load_string(kSod);
        c.set("mesh.periodic", "true");
        const bool gd = std::string(block) == "gd";
        c.set("model.poisson_brackets", gd ? std::string(kGibbsDuhem) : expanding_bracket(block));
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = profile_state(sys, cell_volume(c), rho, pre, vel);
        Gradient dH = vars.make_gradient();
        sys.energy_gradient(x, dH);
        State t = vars.make_state();
        t.fill(0);
        for (const auto& br : sys.poisson_brackets()) {
            gemina::test::apply_poisson(*br, vars, x, dH, dH, t);
        }
        EXPECT_LT(std::abs(sys.pair(t, dH)), 1e-12 * t.norm2() * dH.norm2()) << block;
        std::vector<Real> sum, mag;
        momentum_sums(t[vars.index("m")], 1, sum, mag);
        const auto dm = gather(t[vars.index("m")]);
        const std::string b = block;
        if (gd) {
            ref = dm;
            EXPECT_LT(std::abs(sum[0]), 1e-12 * mag[0]);
        } else if (b == "{defect_bound: 0}") {
            for (std::size_t k = 0; k < dm.size(); ++k) EXPECT_EQ(dm[k], ref[k]) << k;
        } else if (b == "{defect_bound: 1e300}") {
            unbounded = std::abs(sum[0]);
            EXPECT_GT(unbounded, 2 * budget);
        } else {
            const Real bound = b == "{}" ? 0.5 : 0.1;
            EXPECT_GT(std::abs(sum[0]), 1e-3 * bound * budget) << block;
            EXPECT_LE(std::abs(sum[0]), bound * budget * (1 + 1e-10)) << block;
        }
    }
}

TEST_F(CompressibleEuler, GuermondPopovTargetIsTheLocalLaxFriedrichsScheme)
{
    // target: guermond-popov at factor 1: the Lie-Poisson bracket and the metric bracket together advance
    // (rho, m, E) by the flux (F(U_i) + F(U_j)) / 2 - max(|u| + c) (U_j - U_i) / 2 (periodic 1D, jumps of 8 in
    // density and 10 in pressure), and the entropy by the matching rate (E_t - B rho_t - u m_t) / T.
    Config c = Config::load_string(kSod);
    c.set("mesh.periodic", "true");
    c.set("model.poisson_brackets", kGibbsDuhem);
    c.set("model.metric_brackets", "[{type: viscous-regularization, stress: full, target: guermond-popov}]");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const Real vol = cell_volume(c);
    const auto rho = [](Real x) { return (x < 0.5 ? 1.0 : 0.125) * (1.3 + 0.3 * std::sin(40 * x)); };
    const auto pre = [](Real x) { return (x < 0.4 ? 1.0 : 0.1) * (1.3 + 0.3 * std::cos(70 * x)); };
    const auto vel = [](Real x) { return 0.4 * std::cos(90 * x) + (x < 0.3 ? 0.5 : -0.3); };
    const State x = profile_state(sys, vol, rho, pre, vel);
    State xdot = vars.make_state();
    Gradient dH = vars.make_gradient();
    sys.rhs(0, x, xdot);
    sys.energy_gradient(x, dH);
    const auto dr = gather(xdot[vars.index("rho")]), dm = gather(xdot[vars.index("m")]), dE = energy_rate(sys, xdot, dH);
    const std::size_t N = 64;
    std::vector<std::array<Real, 3>> U(N), Fc(N);
    std::vector<Real> lam(N);
    for (std::size_t k = 0; k < N; ++k) {
        const Real xc = (k + 0.5) / 64.0, r = rho(xc), p = pre(xc), u = vel(xc), E = 0.5 * r * u * u + p / 0.4;
        U[k] = {r, r * u, E};
        Fc[k] = {r * u, r * u * u + p, (E + p) * u};
        lam[k] = std::abs(u) + std::sqrt(1.4 * p / r);
    }
    const auto flux = [&](std::size_t k, int i) { // between cells k and k + 1
        const std::size_t r = (k + 1) % N;
        return 0.5 * (Fc[k][i] + Fc[r][i]) - 0.5 * std::max(lam[k], lam[r]) * (U[r][i] - U[k][i]);
    };
    Real err[3] = {0, 0, 0}, mag[3] = {0, 0, 0};
    for (std::size_t k = 0; k < N; ++k) {
        const Real got[3] = {dr[k], dm[k], dE[k]};
        for (int i = 0; i < 3; ++i) {
            const Real want = -(flux(k, i) - flux((k + N - 1) % N, i));
            err[i] = std::max(err[i], std::abs(got[i] - want));
            mag[i] = std::max(mag[i], std::abs(want));
        }
    }
    for (int i = 0; i < 3; ++i) EXPECT_LT(err[i], 1e-11 * mag[i]) << "component " << i;
}

/// The lexicographic index i + nx j of every cell, in the order of gather().
std::vector<std::size_t> cell_ids(const MetriplecticSystem& sys, const Config& c)
{
    const Config m = c.child("mesh");
    const int n = m.get<int>("dim");
    std::array<Real, 3> h{1, 1, 1};
    std::array<long, 3> cells{1, 1, 1};
    for (int a = 0; a < n; ++a) {
        cells[a] = m.child("cells").at(a).as<long>();
        h[a] = m.child("lengths").at(a).as<Real>() / static_cast<Real>(cells[a]);
    }
    const auto centers = sys.variables().space("rho")->dual_space();
    const declib::Form id = centers->from_function([=](std::span<const Real> x, std::span<Scalar> out) {
        long k = 0, stride = 1;
        for (int a = 0; a < n; ++a) {
            k += stride * static_cast<long>(std::floor(x[a] / h[a]));
            stride *= cells[a];
        }
        out[0] = static_cast<Real>(k);
    });
    std::vector<std::size_t> out;
    for (Real v : gather(id)) out.push_back(static_cast<std::size_t>(std::lround(v)));
    return out;
}

TEST_F(CompressibleEuler, ConvexLimiterKeepsTheInvariantDomain)
{
    // target: guermond-popov with c_E = 0: the high-order target is the entropy-conservative Lie-Poisson flux
    // alone. On rough states (density and pressure over a factor 9, |u| up to 1) a forward-Euler step at the
    // low-order scheme's limit, dt = h / (2 n max(|u| + c)), leaves the set {rho > 0, s >= sigma_min rho}
    // (sigma_min over the cell and its face neighbours) without the limiter and stays in it with it, in
    // (rho, m, s), while energy, mass and momentum are still conserved. The factor uses no time step.
    for (const char* cfg : {kSod, kBox2D})
        for (bool limited : {false, true}) {
            Config c = Config::load_string(cfg);
            c.set("mesh.periodic", "true");
            c.set("model.poisson_brackets", kGibbsDuhem);
            c.set("model.metric_brackets", std::string("[{type: viscous-regularization, stress: full, target: guermond-popov, "
                                                       "convex_limiter: ") +
                                               (limited ? "true" : "false") + ", coefficient: {type: entropy-viscosity, c_E: 0}}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const Real vol = cell_volume(c);
            const int n = c.child("mesh").get<int>("dim");
            const auto nn = static_cast<std::size_t>(n);
            const long nx = c.child("mesh").child("cells").at(0).as<long>();
            const Real h = c.child("mesh").child("lengths").at(0).as<Real>() / static_cast<Real>(nx);
            State x = vars.make_state();
            randomize(x, 51);
            const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
            Real lam = 0;
            {
                PetscScalar *ra, *sa, *ma;
                PetscInt nl;
                VecGetLocalSize(x[ir].global_vec(), &nl);
                VecGetArray(x[ir].global_vec(), &ra);
                VecGetArray(x[is].global_vec(), &sa);
                VecGetArray(x[im].global_vec(), &ma);
                for (PetscInt k = 0; k < nl; ++k) {
                    const Real rho = std::pow(3.0, PetscRealPart(ra[k])), p = std::pow(3.0, PetscRealPart(sa[k]));
                    ra[k] = rho * vol;
                    sa[k] = rho * 2.5 * std::log(p / std::pow(rho, 1.4)) * vol;
                    Real u2 = 0;
                    for (int a = 0; a < n; ++a) {
                        u2 += PetscRealPart(ma[k * n + a] * ma[k * n + a]) / n;
                        ma[k * n + a] *= rho * vol / std::sqrt(static_cast<Real>(n));
                    }
                    lam = std::max(lam, std::sqrt(u2) + std::sqrt(1.4 * p / rho));
                }
                VecRestoreArray(x[ir].global_vec(), &ra);
                VecRestoreArray(x[is].global_vec(), &sa);
                VecRestoreArray(x[im].global_vec(), &ma);
            }
            MPI_Allreduce(MPI_IN_PLACE, &lam, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
            State xdot = vars.make_state();
            Gradient dH = vars.make_gradient();
            sys.rhs(0, x, xdot);
            sys.energy_gradient(x, dH);
            const std::string what = std::string(n == 1 ? "1D" : "2D") + (limited ? " limited" : "");
            EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-13 * xdot.norm2() * dH.norm2()) << what;
            PetscScalar mass_rate;
            VecSum(xdot[ir].global_vec(), &mass_rate);
            EXPECT_LT(std::abs(PetscRealPart(mass_rate)), 1e-13 * xdot.norm2()) << what;
            std::vector<Real> sum, mag;
            momentum_sums(xdot[im], n, sum, mag);
            for (std::size_t k = 0; k < nn; ++k) EXPECT_LT(std::abs(sum[k]), 1e-12 * mag[k]) << what;

            const auto ids = cell_ids(sys, c);
            const auto rg = gather(x[ir]), sg = gather(x[is]), drg = gather(xdot[ir]), dsg = gather(xdot[is]);
            const std::size_t N = rg.size();
            std::vector<Real> rho(N), s(N), dr(N), ds(N);
            for (std::size_t k = 0; k < N; ++k) {
                rho[ids[k]] = rg[k];
                s[ids[k]] = sg[k];
                dr[ids[k]] = drg[k];
                ds[ids[k]] = dsg[k];
            }
            const Real dt = h / (2 * n * lam);
            Real worst = 1, minrho = 1e300;
            for (std::size_t k = 0; k < N; ++k) {
                Real smin = s[k] / rho[k];
                std::size_t stride = 1;
                for (int a = 0; a < n; ++a) {
                    const std::size_t i = (k / stride) % static_cast<std::size_t>(nx);
                    for (const std::size_t j : {(i + 1) % nx, (i + static_cast<std::size_t>(nx) - 1) % nx}) {
                        const std::size_t l = k + (j - i) * stride;
                        smin = std::min(smin, s[l] / rho[l]);
                    }
                    stride *= static_cast<std::size_t>(nx);
                }
                const Real r1 = rho[k] + dt * dr[k], s1 = s[k] + dt * ds[k];
                minrho = std::min(minrho, r1);
                worst = std::min(worst, (s1 - smin * r1) / (std::abs(s1) + std::abs(smin * r1)));
            }
            const auto& reg = regularization(sys);
            if (limited) {
                EXPECT_EQ(reg.low_order_violations(), 0) << what;
                EXPECT_GT(minrho, 0) << what;
                EXPECT_GE(worst, -1e-12) << what;
                EXPECT_LT(reg.min_theta(), 0.9) << what;
                EXPECT_GT(reg.mean_theta(), 0.5) << what;
            } else {
                EXPECT_LT(worst, -1e-3) << what;
            }
        }
}

TEST_F(CompressibleEuler, OpenBoundariesAccountForTheBoundaryFluxes)
{
    // With transmissive and inflow faces the energy and mass budgets close on the boundary term.
    for (const char* bc : {"{default: transmissive}", "{x-low: inflow, x-high: transmissive}"}) {
        Config c = Config::load_string(kSod);
        c.set("mesh.boundaries", bc);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const State x = random_state(sys, 13, cell_volume(c));
        State xdot = vars.make_state(), beta = vars.make_state();
        Gradient g = vars.make_gradient();
        sys.rhs(0, x, xdot);
        ASSERT_TRUE(sys.boundary_term(x, beta));
        sys.energy_gradient(x, g);
        const Real scale = xdot.norm2() * g.norm2();
        EXPECT_LT(std::abs(sys.pair(xdot, g) - sys.pair(beta, g)), 1e-13 * scale) << bc;
        EXPECT_GT(std::abs(sys.pair(beta, g)), 1e-6 * scale) << bc;
        for (const char* name : {"rho", "s"}) {
            PetscScalar r, b;
            VecSum(xdot[vars.index(name)].global_vec(), &r);
            VecSum(beta[vars.index(name)].global_vec(), &b);
            if (std::string(name) == "rho") EXPECT_NEAR(PetscRealPart(r), PetscRealPart(b), 1e-13 * xdot.norm2()) << bc;
        }
    }
}

TEST_F(CompressibleEuler, UniformFlowIsSteadyWithOpenBoundaries)
{
    // A uniform flow through transmissive and inflow faces stays exactly uniform.
    for (const char* bc : {"{default: transmissive}", "{x-low: inflow, x-high: transmissive}",
                           "{x-low: transmissive, x-high: inflow}"})
        for (const char* u : {"0.5", "-0.7"}) {
            Config c = Config::load_string(kSod);
            c.set("mesh.boundaries", bc);
            c.set("initial-conditions.params",
                  std::string("{left: {rho: 1.3, u: ") + u + ", p: 0.8}, right: {rho: 1.3, u: " + u + ", p: 0.8}}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State xdot = vars.make_state();
            sys.rhs(0, sim.state(), xdot);
            EXPECT_LT(xdot.norm2(), 1e-12 * sim.state().norm2()) << bc << " u " << u;
        }
}

namespace {

const char* kChannel = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: false}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: viscous-regularization}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions: {name: uniform, params: {rho: 1.2, u: 0.6, v: 0.0, p: 0.9}}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 2}
)";

/// ||(a - b) restricted to the cells whose centre satisfies @p in|| / ||a restricted||, over every variable.
Real masked_difference(const State& a, const State& b, const std::function<bool(std::span<const Real>)>& in)
{
    Real num = 0, den = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        declib::Form w = a[i].space().from_function([&in](std::span<const Real> x, std::span<Scalar> v) {
            for (auto& c : v) c = in(x) ? 1 : 0;
        });
        PetscReal mx;
        VecMax(w.global_vec(), nullptr, &mx);
        if (mx > 0) VecScale(w.global_vec(), 1 / mx);
        declib::Form d = a[i].copy();
        VecAXPY(d.global_vec(), -1.0, b[i].global_vec()); // b may come from another run (same layout)
        VecPointwiseMult(d.global_vec(), d.global_vec(), w.global_vec());
        declib::Form r = a[i].copy();
        VecPointwiseMult(r.global_vec(), r.global_vec(), w.global_vec());
        num += std::pow(d.norm2(), 2);
        den += std::pow(r.norm2(), 2);
    }
    return den > 0 ? std::sqrt(num / den) : std::sqrt(num);
}

/// The norm of @p a on the cells and faces where @p in holds.
Real masked_norm(const State& a, const std::function<bool(std::span<const Real>)>& in)
{
    Real sum = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        declib::Form r = a[i].space().from_function([&in](std::span<const Real> x, std::span<Scalar> v) {
            for (auto& c : v) c = in(x) ? 1 : 0;
        });
        VecPointwiseMult(r.global_vec(), r.global_vec(), a[i].global_vec());
        sum += std::pow(r.norm2(), 2);
    }
    return std::sqrt(sum);
}

} // namespace

TEST_F(CompressibleEuler, UniformFlowIsSteadyWithSegmentedFaces)
{
    // Inflow on part of the inlet, transmissive on the rest, and an outlet window in a wall.
    Config c = Config::load_string(kChannel);
    c.set("mesh.boundaries", "{x-low: [{type: inflow, y: [0.0, 0.5]}, {type: transmissive}], x-high: transmissive, "
                             "y-low: [{type: transmissive, x: [0.25, 0.75]}]}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& ctx = sim.context();
    EXPECT_EQ(ctx.boundary(0, 0), BoundaryType::Mixed);
    EXPECT_EQ(ctx.boundary(0, 1), BoundaryType::Transmissive);
    EXPECT_EQ(ctx.boundary(1, 0), BoundaryType::Mixed);
    EXPECT_EQ(ctx.boundary(1, 1), BoundaryType::SlipWall);
    EXPECT_EQ(ctx.segments(0, 0).size(), 2u);
    const auto& sys = metriplectic(sim);
    State xdot = sys.variables().make_state();
    sys.rhs(0, sim.state(), xdot);
    EXPECT_LT(xdot.norm2(), 1e-12 * sim.state().norm2());
}

TEST_F(CompressibleEuler, SegmentedFacesSplitTheBoundaryTerm)
{
    // On each segment the right-hand side is that of a face entirely of the segment's type, and the
    // energy budget closes on the boundary term.
    auto rhs = [](const std::string& bc, bool budget) {
        Config c = Config::load_string(kChannel);
        c.set("mesh.boundaries", bc);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        State x = random_state(sys, 21, cell_volume(c));
        State xdot = vars.make_state();
        sys.rhs(0, x, xdot);
        if (budget) {
            State beta = vars.make_state();
            Gradient g = vars.make_gradient();
            EXPECT_TRUE(sys.boundary_term(x, beta));
            sys.energy_gradient(x, g);
            EXPECT_LT(std::abs(sys.pair(xdot, g) - sys.pair(beta, g)), 1e-13 * xdot.norm2() * g.norm2()) << bc;
        }
        return xdot;
    };
    const State seg = rhs("{x-low: [{type: inflow, y: [0.0, 0.5]}, {type: transmissive}]}", true);
    const State in = rhs("{x-low: inflow}", false);
    const State tr = rhs("{x-low: transmissive}", false);
    const State wall = rhs("{x-low: slip-wall}", false);
    const State window = rhs("{x-low: [{type: transmissive, y: [0.5, 1.0]}]}", true);
    auto low = [](std::span<const Real> x) { return x[1] < 0.5; };
    auto high = [](std::span<const Real> x) { return x[1] > 0.5; };
    EXPECT_LT(masked_difference(seg, in, low), 1e-13);
    EXPECT_LT(masked_difference(seg, tr, high), 1e-13);
    EXPECT_GT(masked_difference(seg, tr, low), 1e-6); // the two halves differ
    EXPECT_LT(masked_difference(window, wall, low), 1e-13);
    EXPECT_LT(masked_difference(window, tr, high), 1e-13);
    // First match wins: a later segment does not take faces from an earlier one.
    const State first =
        rhs("{x-low: [{type: inflow, y: [0.0, 0.5]}, {type: slip-wall, y: [0.0, 1.0]}, {type: transmissive}]}", false);
    EXPECT_LT(masked_difference(first, in, low), 1e-13);
    EXPECT_LT(masked_difference(first, wall, high), 1e-13);
}

TEST_F(CompressibleEuler, MovingInflowFollowsTheStageTime)
{
    // Gas at rest in a closed box, the top face fed by an oblique shock that reaches it at
    // t > 0: a fixed exterior state keeps the box at rest, a moving one drives the top cells
    // that the shock has passed.
    for (bool moving : {false, true}) {
        Config c = Config::load_string(kChannel);
        c.set("initial-conditions", "{name: uniform, params: {rho: 1.4, p: 1.0}}");
        c.set("mesh.boundaries", std::string("{y-high: {type: inflow, moving: ") + (moving ? "true" : "false") +
                                     ", state: {name: oblique-shock, params: {point: [-0.5, 1.0]}}}}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        State xdot = sys.variables().make_state();
        sys.rhs(0, sim.state(), xdot);
        EXPECT_LT(xdot.norm2(), 1e-12 * sim.state().norm2()) << moving;
        const Real t1 = 0.06; // the shock has passed x < 0.21 on the top face
        sys.rhs(t1, sim.state(), xdot);
        if (!moving) {
            EXPECT_LT(xdot.norm2(), 1e-12 * sim.state().norm2());
            continue;
        }
        EXPECT_GT(xdot.norm2(), 1e-3 * sim.state().norm2());
        // Elsewhere round-off only (the Gibbs-Duhem face means of the graph leave 1e-17 there).
        auto untouched = [](std::span<const Real> x) { return x[1] < 1 - 1.0 / 16 || x[0] > 0.3; };
        EXPECT_LT(masked_norm(xdot, untouched), 1e-12 * xdot.norm2());
        // Back to t = 0: the exterior state follows the time, not the call history.
        sys.rhs(0, sim.state(), xdot);
        EXPECT_LT(xdot.norm2(), 1e-12 * sim.state().norm2());
    }
}

TEST_F(CompressibleEuler, NohAndObliqueShockFields)
{
    auto ctx = DecContext::create(PETSC_COMM_WORLD, Config::load_string("{dim: 2, cells: [8, 8], periodic: false}"));
    auto field = [](const InitialCondition& ic, const std::string& name, Real t, std::array<Real, 2> x) {
        InitialCondition::ScalarFunction f;
        EXPECT_TRUE(ic.scalar_at(name, t, f)) << name;
        return f ? f(std::span<const Real>(x.data(), 2)) : 0.0;
    };
    auto velocity = [](const InitialCondition& ic, Real t, std::array<Real, 2> x) {
        InitialCondition::VectorFunction f;
        std::array<Scalar, 2> v{0, 0};
        EXPECT_TRUE(ic.vector_field("u", t, f));
        if (f) f(std::span<const Real>(x.data(), 2), v);
        return v;
    };
    {
        auto noh = InitialConditionRegistry::instance().create("noh", "ic", ctx, Config::load_string("{}"));
        EXPECT_TRUE(noh->has_exact_solution());
        // Cylindrical Noh, gamma 5/3: shock at t / 3, rho 16 and p 16 / 3 behind it, (1 + t / r) ahead.
        EXPECT_NEAR(field(*noh, "rho", 0.6, {0.1, 0.1}), 16.0, 1e-12);
        EXPECT_NEAR(field(*noh, "p", 0.6, {0.1, 0.1}), 16.0 / 3.0, 1e-12);
        EXPECT_NEAR(field(*noh, "rho", 0.6, {0.3, 0.4}), 1.0 + 0.6 / 0.5, 1e-12);
        const auto v = velocity(*noh, 0.6, {0.3, 0.4});
        EXPECT_NEAR(PetscRealPart(v[0]), -0.6, 1e-12);
        EXPECT_NEAR(PetscRealPart(v[1]), -0.8, 1e-12);
        EXPECT_NEAR(field(*noh, "rho", 0.0, {0.3, 0.4}), 1.0, 1e-12);
    }
    {
        // Woodward and Colella's double Mach reflection: Mach 10 at 60 degrees into (1.4, 1).
        auto shock = InitialConditionRegistry::instance().create(
            "oblique-shock", "ic", ctx, Config::load_string("{point: [0.16666666666666666, 0.0]}"));
        EXPECT_FALSE(shock->has_exact_solution());
        EXPECT_NEAR(field(*shock, "rho", 0, {0.1, 0.5}), 8.0, 1e-12);
        EXPECT_NEAR(field(*shock, "p", 0, {0.1, 0.5}), 116.5, 1e-11);
        const auto v = velocity(*shock, 0, {0.1, 0.5});
        EXPECT_NEAR(PetscRealPart(v[0]), 8.25 * std::cos(std::numbers::pi / 6), 1e-12);
        EXPECT_NEAR(PetscRealPart(v[1]), -8.25 * std::sin(std::numbers::pi / 6), 1e-12);
        EXPECT_NEAR(field(*shock, "rho", 0, {0.9, 0.5}), 1.4, 1e-12);
        // The shock crosses the top y = 1 at x = 1/6 + (1 + 20 t) / sqrt(3).
        const Real t = 0.1, xs = 1.0 / 6 + (1 + 20 * t) / std::sqrt(3.0);
        EXPECT_NEAR(field(*shock, "rho", t, {xs - 1e-6, 1.0}), 8.0, 1e-12);
        EXPECT_NEAR(field(*shock, "rho", t, {xs + 1e-6, 1.0}), 1.4, 1e-12);
    }
}

TEST_F(CompressibleEuler, BoundarySegmentErrors)
{
    auto fails = [](const std::string& bc, const std::string& ic = "") {
        Config c = Config::load_string(kChannel);
        c.set("mesh.boundaries", bc);
        if (!ic.empty()) c.set("initial-conditions", ic);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << bc;
    };
    fails("{x-low: [{type: inflow, x: [0.0, 0.5]}]}");               // range along the normal
    fails("{x-low: [{type: inflow, y: [0.5, 0.2]}]}");               // lo > hi
    fails("{x-low: [{type: inflow, y: [0.5]}]}");                    // not [lo, hi]
    fails("{x-low: [{type: inflow, z: [0.0, 1.0]}]}");               // no z in 2D
    fails("{x-low: []}");                                            // no segments
    fails("{x-low: [inflow]}");                                      // a list of names
    fails("{x-low: {type: transmissive, moving: true}}");            // state on a non-inflow segment
    fails("{x-low: {type: slip-wall, state: {name: uniform, params: {rho: 1, p: 1}}}}");
    fails("{x-low: {type: inflow, state: {params: {rho: 1, p: 1}}}}"); // no name
    fails("{x-low: {type: inflow, state: {name: bogus}}}");
    fails("{x-low: {type: inflow, bogus: 1}}");
    fails("{default: [{type: inflow}]}");
    // A moving inflow whose state has no fields at later times.
    fails("{x-low: {type: inflow, moving: true}}",
          "{name: riemann-2d, params: {ne: {rho: 1, p: 1}, nw: {rho: 1, p: 1}, sw: {rho: 1, p: 1}, se: {rho: 1, p: 1}}}");
}

TEST_F(CompressibleEuler, WallsReflectAndEntropyNeverDecreases)
{
    // Sod in a closed tube: mass is conserved to round-off and the entropy grows at every step.
    Config c = Config::load_string(kSod);
    c.set("mesh.boundaries", "{default: slip-wall}");
    c.set("timestepping.final_time", "0.4");
    c.set("output.stats_every", "1");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    PetscScalar m0;
    VecSum(sim.state()[vars.index("rho")].global_vec(), &m0);
    sim.run();
    const auto& h = sim.history();
    ASSERT_GT(h.size(), 10u);
    for (std::size_t i = 1; i < h.size(); ++i)
        EXPECT_GE(h[i].get("entropy"), h[i - 1].get("entropy") - 1e-14 * std::abs(h[i - 1].get("entropy"))) << "row " << i;
    EXPECT_GT(h.back().get("entropy"), h.front().get("entropy"));
    PetscScalar m1;
    VecSum(sim.state()[vars.index("rho")].global_vec(), &m1);
    EXPECT_NEAR(PetscRealPart(m1), PetscRealPart(m0), 1e-13);
}

TEST_F(CompressibleEuler, EnergyConservingIntegratorConservesEnergyAndProducesEntropy)
{
    Config c = Config::load_string(kSod);
    c.set("mesh.boundaries", "{default: slip-wall}");
    c.set("mesh.cells", "[32]");
    c.set("timestepping", "{method: energy-conserving, energy-conserving: {quadrature_points: 6, rtol: 1.0e-14, atol: 1.0e-14}, "
                          "dt: 0.002, num_steps: 10}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const Real H0 = sys.energy(sim.state()), S0 = sys.entropy(sim.state());
    sim.run();
    EXPECT_LT(std::abs(sys.energy(sim.state()) - H0), 1e-10 * H0);
    EXPECT_GT(sys.entropy(sim.state()), S0);
}

TEST_F(CompressibleEuler, EnergyBalanceGivesEveryCellTheEnergyOfItsTendency)
{
    // Hamiltonian::restore_local_energy(): for a start state x0, a gradient g and a candidate x, the entropy of
    // every cell becomes the one with H_c(x) = H_c(x0) + <g, x - x0>_c; rho and m are not touched. With g = 0
    // every cell keeps its energy (checked cell by cell), with a random g the total changes by the pairing, also
    // from a candidate whose entropy is far too high, for every equation of state. A candidate with more kinetic
    // energy than the cell may hold has no such state.
    const std::vector<std::string> eos = {
        "{type: ideal-gas, gamma: 1.4}",
        "{type: stiffened-gas, gamma: 4.4, p_inf: 1.0}",
        "{type: noble-abel-stiffened-gas, gamma: 1.4, p_inf: 0.5, b: 0.2, q: 0.3}",
        "{type: van-der-waals, a: 0.1, b: 0.075, gamma: 1.4}",
        "{type: jwl, A: 1.0, B: -1.0, R1: 2.0, R2: 1.0, omega: 1.0, rho0: 1.0}"};
    for (const auto& block : eos) {
        Config c = Config::load_string(kSod);
        c.set("mesh.periodic", "true");
        c.set("model.hamiltonian", "{type: compressible-euler, eos: " + block + "}");
        c.set("model.poisson_brackets", kGibbsDuhem);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const auto& fluid = dynamic_cast<const FluidHamiltonian&>(sys.hamiltonian());
        ASSERT_TRUE(sys.has_local_energy());
        const Real vol = cell_volume(c);
        const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
        const State x0 = random_state(sys, 31, vol);
        State d = vars.make_state();
        randomize(d, 32);
        d.scale(0.05 * vol);
        State x = x0.copy();
        x.axpy(1, d);
        Gradient g = vars.make_gradient();
        CellThermodynamics th0, th1;
        fluid.thermodynamics(x0, th0);
        for (const bool hot : {false, true})
            for (const bool zero : {true, false}) {
                State y = x.copy();
                if (hot) VecShift(y[is].global_vec(), 200 * vol);
                if (zero) g.fill(0);
                else sys.energy_gradient(x0, g);
                State dy = y.copy();
                dy.axpy(-1, x0);
                const Real work = sys.pair(dy, g);
                sys.restore_local_energy(x0, g, y);
                const std::string what = block + (hot ? " hot" : "") + (zero ? " g = 0" : "");
                State same = y.copy();
                same.axpy(-1, x);
                EXPECT_EQ(same[ir].norm2(), 0) << what;
                EXPECT_EQ(same[im].norm2(), 0) << what;
                EXPECT_LT(std::abs(sys.energy(y) - sys.energy(x0) - work), 1e-12 * std::abs(sys.energy(x0))) << what;
                if (zero) {
                    fluid.thermodynamics(y, th1);
                    Real worst = 0;
                    for (std::size_t k = 0; k < th0.energy.size(); ++k)
                        worst = std::max(worst, std::abs(th1.energy[k] - th0.energy[k]) / std::abs(th0.energy[k]));
                    MPI_Allreduce(MPI_IN_PLACE, &worst, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
                    EXPECT_LT(worst, 1e-12) << what;
                }
            }
        if (block.find("ideal-gas") != std::string::npos) {
            State y = x0.copy();
            VecScale(y[im].global_vec(), 100.0);
            g.fill(0);
            EXPECT_THROW(sys.restore_local_energy(x0, g, y), Error);
        }
    }
}

namespace {

/// The smallest specific entropy s / rho and the smallest rho / |cell| of @p x.
std::array<Real, 2> entropy_and_density_floor(const MetriplecticSystem& sys, const State& x, Real volume)
{
    const auto& vars = sys.variables();
    const auto r = gather(x[vars.index("rho")]), s = gather(x[vars.index("s")]);
    Real sig = 1e300, rho = 1e300;
    for (std::size_t k = 0; k < r.size(); ++k) {
        sig = std::min(sig, s[k] / r[k]);
        rho = std::min(rho, r[k] / volume);
    }
    return {sig, rho};
}

const char* kLimited = "[{type: viscous-regularization, stress: full, target: guermond-popov, convex_limiter: true, "
                       "coefficient: {type: wavespeed, limiter: second-difference}}]";

} // namespace

TEST_F(CompressibleEuler, SweepsSolverRunsAStrongShockTubeThatExplicitStepsCannot)
{
    // A shock tube with a pressure ratio of 10^5 between walls (Toro's third problem): the explicit step in
    // (rho, m, s) overshoots the entropy of the cold cells next to the hot gas and fails. energy-conserving
    // with solver: sweeps takes the entropy of every cell from its energy balance and limits inside the step:
    // it runs, conserves energy and mass to round-off, produces entropy, keeps rho > 0 and the specific entropy
    // above its initial minimum, converged and with a fixed number of sweeps.
    Config base = Config::load_string(kSod);
    base.set("mesh.boundaries", "{default: slip-wall}");
    base.set("model.poisson_brackets", kGibbsDuhem);
    base.set("model.metric_brackets", kLimited);
    base.set("initial-conditions.params", "{left: {rho: 1.0, u: 0.0, p: 1000.0}, right: {rho: 1.0, u: 0.0, p: 0.01}}");
    PetscMPIInt ranks;
    MPI_Comm_size(PETSC_COMM_WORLD, &ranks);
    if (ranks == 1) { // the explicit step fails on the rank that holds the cell only
        Config c = base.clone();
        c.set("timestepping", "{method: ssprk3, cfl: 0.3, num_steps: 30}");
        Simulation sim(PETSC_COMM_WORLD, c);
        EXPECT_THROW(sim.run(), Error);
    }
    for (const char* sweeps : {"converged", "3", "1"}) {
        Config c = base.clone();
        c.set("timestepping", std::string("{method: energy-conserving, energy-conserving: {solver: sweeps, quadrature_points: 5, "
                                          "sweeps: ") + sweeps + "}, cfl: 0.3, num_steps: 30}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const Real vol = cell_volume(c);
        const Real H0 = sys.energy(sim.state()), S0 = sys.entropy(sim.state());
        const auto floor0 = entropy_and_density_floor(sys, sim.state(), vol);
        PetscScalar m0, m1;
        VecSum(sim.state()[vars.index("rho")].global_vec(), &m0);
        sim.run();
        VecSum(sim.state()[vars.index("rho")].global_vec(), &m1);
        const auto floor1 = entropy_and_density_floor(sys, sim.state(), vol);
        EXPECT_LT(std::abs(sys.energy(sim.state()) - H0), 1e-12 * H0) << sweeps;
        EXPECT_LT(std::abs(PetscRealPart(m1 - m0)), 1e-13 * std::abs(PetscRealPart(m0))) << sweeps;
        EXPECT_GT(sys.entropy(sim.state()), S0) << sweeps;
        EXPECT_GT(floor1[1], 0.1) << sweeps;
        EXPECT_GT(floor1[0], floor0[0] - 1e-9) << sweeps;
        EXPECT_EQ(regularization(sys).low_order_violations(), 0) << sweeps;
        const auto& last = sim.history().back();
        EXPECT_EQ(last.get("solver_unconverged"), 0) << sweeps;
        if (std::string(sweeps) == "converged") EXPECT_GT(last.get("solver_iterations"), 3);
        else EXPECT_EQ(last.get("solver_iterations"), std::stod(sweeps));
    }
}

TEST_F(CompressibleEuler, LimiterInsideTheStepKeepsTheLocalBoundsInEverySweep)
{
    // One energy-conserving step with solver: sweeps on rough periodic data (density and pressure over a factor
    // 9, |u| up to 1) at 0.9 of the low-order scheme's limit, dt = 0.9 h / (2 n max(|u| + c)), with the
    // entropy-conservative flux as the high-order target (c_E = 0). After one sweep and after the iteration, the
    // step keeps rho > 0 and s >= sigma_min rho (sigma_min over the cell and its face neighbours at the start
    // of the step) with the convex limiter and leaves the set without it. Energy and mass are conserved in
    // every case.
    for (const char* cfg : {kSod, kBox2D})
        for (const bool limited : {false, true})
            for (const char* sweeps : {"1", "converged"}) {
                Config c = Config::load_string(cfg);
                c.set("mesh.periodic", "true");
                c.set("model.poisson_brackets", kGibbsDuhem);
                c.set("model.metric_brackets", std::string("[{type: viscous-regularization, stress: full, target: guermond-popov, "
                                                           "convex_limiter: ") +
                                                   (limited ? "true" : "false") + ", coefficient: {type: entropy-viscosity, c_E: 0}}]");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const Real vol = cell_volume(c);
                const int n = c.child("mesh").get<int>("dim");
                const long nx = c.child("mesh").child("cells").at(0).as<long>();
                const Real h = c.child("mesh").child("lengths").at(0).as<Real>() / static_cast<Real>(nx);
                State x = vars.make_state();
                randomize(x, 51);
                const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
                Real lam = 0;
                {
                    PetscScalar *ra, *sa, *ma;
                    PetscInt nl;
                    VecGetLocalSize(x[ir].global_vec(), &nl);
                    VecGetArray(x[ir].global_vec(), &ra);
                    VecGetArray(x[is].global_vec(), &sa);
                    VecGetArray(x[im].global_vec(), &ma);
                    for (PetscInt k = 0; k < nl; ++k) {
                        const Real rho = std::pow(3.0, PetscRealPart(ra[k])), p = std::pow(3.0, PetscRealPart(sa[k]));
                        ra[k] = rho * vol;
                        sa[k] = rho * 2.5 * std::log(p / std::pow(rho, 1.4)) * vol;
                        Real u2 = 0;
                        for (int a = 0; a < n; ++a) {
                            u2 += PetscRealPart(ma[k * n + a] * ma[k * n + a]) / n;
                            ma[k * n + a] *= rho * vol / std::sqrt(static_cast<Real>(n));
                        }
                        lam = std::max(lam, std::sqrt(u2) + std::sqrt(1.4 * p / rho));
                    }
                    VecRestoreArray(x[ir].global_vec(), &ra);
                    VecRestoreArray(x[is].global_vec(), &sa);
                    VecRestoreArray(x[im].global_vec(), &ma);
                }
                MPI_Allreduce(MPI_IN_PLACE, &lam, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
                const State x0 = x.copy();
                const Real dt = 0.9 * h / (2 * n * lam);
                const auto integrator = make_energy_conserving(Config::load_string(
                    std::string("{solver: sweeps, quadrature_points: 5, sweeps: ") + sweeps + "}"));
                integrator->step(sys, x, 0, dt);
                const std::string what = std::string(n == 1 ? "1D" : "2D") + (limited ? " limited " : " ") + sweeps;
                EXPECT_LT(std::abs(sys.energy(x) - sys.energy(x0)), 1e-13 * std::abs(sys.energy(x0))) << what;
                PetscScalar m0, m1;
                VecSum(x0[ir].global_vec(), &m0);
                VecSum(x[ir].global_vec(), &m1);
                EXPECT_LT(std::abs(PetscRealPart(m1 - m0)), 1e-13 * std::abs(PetscRealPart(m0))) << what;

                const auto ids = cell_ids(sys, c);
                const auto rg0 = gather(x0[ir]), sg0 = gather(x0[is]), rg1 = gather(x[ir]), sg1 = gather(x[is]);
                const std::size_t N = rg0.size();
                std::vector<Real> sig0(N), rho1(N), s1(N);
                for (std::size_t k = 0; k < N; ++k) {
                    sig0[ids[k]] = sg0[k] / rg0[k];
                    rho1[ids[k]] = rg1[k];
                    s1[ids[k]] = sg1[k];
                }
                Real worst = 1, minrho = 1e300;
                for (std::size_t k = 0; k < N; ++k) {
                    Real smin = sig0[k];
                    std::size_t stride = 1;
                    for (int a = 0; a < n; ++a) {
                        const std::size_t i = (k / stride) % static_cast<std::size_t>(nx);
                        for (const std::size_t j : {(i + 1) % nx, (i + static_cast<std::size_t>(nx) - 1) % nx})
                            smin = std::min(smin, sig0[k + (j - i) * stride]);
                        stride *= static_cast<std::size_t>(nx);
                    }
                    minrho = std::min(minrho, rho1[k]);
                    worst = std::min(worst, (s1[k] - smin * rho1[k]) / (std::abs(s1[k]) + std::abs(smin * rho1[k])));
                }
                const auto& reg = regularization(sys);
                if (limited) {
                    EXPECT_EQ(reg.low_order_violations(), 0) << what;
                    EXPECT_GT(minrho, 0) << what;
                    EXPECT_GE(worst, -1e-11) << what;
                    EXPECT_LT(reg.min_theta(), 0.9) << what;
                } else {
                    EXPECT_LT(worst, -1e-3) << what;
                }
            }
}

TEST_F(CompressibleEuler, SubcycledLowOrderUpdateKeepsTheBoundsAboveTheLowOrderLimit)
{
    // One energy-conserving step with solver: sweeps on rough periodic data (as in the test above) at 1.7 and
    // 2.5 times the low-order scheme's limit, dt = 1.7 h / (2 n max(|u| + c)). With low_order_substeps the
    // low-order update is taken in K >= 2 substeps, and the step keeps rho > 0 and s >= sigma_min rho with
    // sigma_min over the cells within K face neighbours, conserving energy and mass; with the single low-order
    // step at 2.5 times the limit cells leave the set in one dimension. At 0.9 times the limit the key changes
    // nothing.
    for (const char* cfg : {kSod, kBox2D})
        for (const Real factor : {1.7, 2.5, 0.9}) {
            std::vector<std::vector<Real>> results;
            for (const int substeps : {1, 8})
                for (const char* sweeps : {"3", "converged"}) {
                    Config c = Config::load_string(cfg);
                    c.set("mesh.periodic", "true");
                    c.set("model.poisson_brackets", kGibbsDuhem);
                    c.set("model.metric_brackets",
                          "[{type: viscous-regularization, stress: full, target: guermond-popov, convex_limiter: true, "
                          "low_order_substeps: " + std::to_string(substeps) + ", coefficient: {type: entropy-viscosity, c_E: 0}}]");
                    Simulation sim(PETSC_COMM_WORLD, c);
                    const auto& sys = metriplectic(sim);
                    const auto& vars = sys.variables();
                    const Real vol = cell_volume(c);
                    const int n = c.child("mesh").get<int>("dim");
                    const long nx = c.child("mesh").child("cells").at(0).as<long>();
                    const Real h = c.child("mesh").child("lengths").at(0).as<Real>() / static_cast<Real>(nx);
                    State x = vars.make_state();
                    randomize(x, 51);
                    const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
                    Real lam = 0;
                    {
                        PetscScalar *ra, *sa, *ma;
                        PetscInt nl;
                        VecGetLocalSize(x[ir].global_vec(), &nl);
                        VecGetArray(x[ir].global_vec(), &ra);
                        VecGetArray(x[is].global_vec(), &sa);
                        VecGetArray(x[im].global_vec(), &ma);
                        for (PetscInt k = 0; k < nl; ++k) {
                            const Real rho = std::pow(3.0, PetscRealPart(ra[k])), p = std::pow(3.0, PetscRealPart(sa[k]));
                            ra[k] = rho * vol;
                            sa[k] = rho * 2.5 * std::log(p / std::pow(rho, 1.4)) * vol;
                            Real u2 = 0;
                            for (int a = 0; a < n; ++a) {
                                u2 += PetscRealPart(ma[k * n + a] * ma[k * n + a]) / n;
                                ma[k * n + a] *= rho * vol / std::sqrt(static_cast<Real>(n));
                            }
                            lam = std::max(lam, std::sqrt(u2) + std::sqrt(1.4 * p / rho));
                        }
                        VecRestoreArray(x[ir].global_vec(), &ra);
                        VecRestoreArray(x[is].global_vec(), &sa);
                        VecRestoreArray(x[im].global_vec(), &ma);
                    }
                    MPI_Allreduce(MPI_IN_PLACE, &lam, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
                    const State x0 = x.copy();
                    const Real dt = factor * h / (2 * n * lam);
                    const auto integrator = make_energy_conserving(Config::load_string(
                        std::string("{solver: sweeps, quadrature_points: 5, sweeps: ") + sweeps + "}"));
                    integrator->step(sys, x, 0, dt);
                    const std::string what = std::string(n == 1 ? "1D " : "2D ") + std::to_string(substeps) + " substeps, " +
                                             sweeps + ", factor " + std::to_string(factor);
                    EXPECT_LT(std::abs(sys.energy(x) - sys.energy(x0)), 1e-13 * std::abs(sys.energy(x0))) << what;
                    PetscScalar m0, m1;
                    VecSum(x0[ir].global_vec(), &m0);
                    VecSum(x[ir].global_vec(), &m1);
                    EXPECT_LT(std::abs(PetscRealPart(m1 - m0)), 1e-13 * std::abs(PetscRealPart(m0))) << what;
                    const auto& reg = regularization(sys);
                    if (factor < 1) {
                        // Within the limit: one substep, and the same step with and without the key.
                        EXPECT_EQ(reg.low_order_substeps(), 1) << what;
                        EXPECT_EQ(reg.low_order_violations(), 0) << what;
                        std::vector<Real> all;
                        for (const std::size_t v : {ir, im, is}) {
                            const auto part = gather(x[v]);
                            all.insert(all.end(), part.begin(), part.end());
                        }
                        results.push_back(all);
                        continue;
                    }
                    if (substeps == 1) {
                        // The single low-order step is a local Lax-Friedrichs step beyond its limit: at 2.5 times
                        // the limit (a CFL number of 1.25 in one dimension) it takes cells out of the set.
                        if (factor > 2 && n == 1) EXPECT_GT(reg.low_order_violations(), 0) << what;
                        continue;
                    }
                    const int K = reg.low_order_substeps();
                    EXPECT_GE(K, 2) << what;
                    EXPECT_LE(K, substeps) << what;
                    EXPECT_EQ(reg.low_order_violations(), 0) << what;

                    const auto ids = cell_ids(sys, c);
                    const auto rg0 = gather(x0[ir]), sg0 = gather(x0[is]), rg1 = gather(x[ir]), sg1 = gather(x[is]);
                    const std::size_t N = rg0.size();
                    std::vector<Real> smin(N), rho1(N), s1(N);
                    for (std::size_t k = 0; k < N; ++k) {
                        smin[ids[k]] = sg0[k] / rg0[k];
                        rho1[ids[k]] = rg1[k];
                        s1[ids[k]] = sg1[k];
                    }
                    for (int j = 0; j < K; ++j) {
                        const std::vector<Real> prev = smin;
                        for (std::size_t k = 0; k < N; ++k) {
                            std::size_t stride = 1;
                            for (int a = 0; a < n; ++a) {
                                const std::size_t i = (k / stride) % static_cast<std::size_t>(nx);
                                for (const std::size_t q : {(i + 1) % nx, (i + static_cast<std::size_t>(nx) - 1) % nx})
                                    smin[k] = std::min(smin[k], prev[k + (q - i) * stride]);
                                stride *= static_cast<std::size_t>(nx);
                            }
                        }
                    }
                    Real worst = 1, minrho = 1e300;
                    for (std::size_t k = 0; k < N; ++k) {
                        minrho = std::min(minrho, rho1[k]);
                        worst = std::min(worst, (s1[k] - smin[k] * rho1[k]) / (std::abs(s1[k]) + std::abs(smin[k] * rho1[k])));
                    }
                    EXPECT_GT(minrho, 0) << what;
                    EXPECT_GE(worst, -1e-11) << what;
                }
            if (factor < 1) {
                ASSERT_EQ(results.size(), 4u);
                for (std::size_t v = 0; v < 2; ++v) EXPECT_EQ(results[v + 2], results[v]) << cfg << " " << v;
            }
        }
}

TEST_F(CompressibleEuler, AdaptiveStepFollowsTheWaveSpeedsAndEndsAtTheFinalTime)
{
    // timestepping.adaptive takes dt from cfl and the wave speeds of the current state. On Sod's tube the
    // largest speed grows from the sound speed of the gas at rest to that of the moving gas, so the run takes
    // more and shorter steps than with the step of the initial state, and ends exactly at final_time.
    Config c = Config::load_string(kSod);
    c.set("timestepping", "{method: ssprk3, cfl: 0.3, final_time: 0.05}");
    Simulation fixed(PETSC_COMM_WORLD, c);
    fixed.run();
    c.set("timestepping.adaptive", "true");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const Real h = 1.0 / 64;
    Real t = 0;
    sim.run();
    EXPECT_EQ(sim.time(), 0.05);
    EXPECT_GT(sim.num_steps(), fixed.num_steps());
    const auto& hist = sim.history();
    ASSERT_EQ(static_cast<long>(hist.size()), sim.num_steps() + 1);
    EXPECT_EQ(hist.back().get("step"), static_cast<double>(sim.num_steps()));
    EXPECT_EQ(hist.back().get("time"), 0.05);
    Real first = 0, last = 0;
    for (std::size_t k = 1; k < hist.size(); ++k) {
        const Real dt = hist[k].get("time") - t;
        EXPECT_GT(dt, 0);
        if (k == 1) first = dt;
        last = dt;
        t = hist[k].get("time");
    }
    EXPECT_NEAR(first, fixed.dt(), 1e-12 * fixed.dt()); // the first step is that of the initial state
    EXPECT_LT(last, 0.75 * first);
    // The last step is within the budget of the final state up to the growth of the speed in one step.
    EXPECT_LT(last * sys.max_wavespeed(sim.time(), sim.state()) / h, 0.3 * 1.05);

    // The energy-conserving sweeps at an actual CFL number of 0.8 with the subcycled low-order update: Toro's
    // third problem between walls conserves energy and mass, keeps rho > 0 and the smallest specific entropy.
    Config e = Config::load_string(kSod);
    e.set("mesh.boundaries", "{default: slip-wall}");
    e.set("model.poisson_brackets", kGibbsDuhem);
    e.set("model.metric_brackets",
          "[{type: viscous-regularization, stress: full, target: guermond-popov, convex_limiter: true, low_order_substeps: 4, "
          "coefficient: {type: wavespeed, limiter: second-difference}}]");
    e.set("initial-conditions.params", "{left: {rho: 1.0, u: 0.0, p: 1000.0}, right: {rho: 1.0, u: 0.0, p: 0.01}}");
    e.set("timestepping", "{method: energy-conserving, energy-conserving: {solver: sweeps, quadrature_points: 5, sweeps: 3}, "
                          "cfl: 0.8, final_time: 0.004, adaptive: true}");
    Simulation ec(PETSC_COMM_WORLD, e);
    const auto& esys = metriplectic(ec);
    const Real vol = cell_volume(e);
    const Real H0 = esys.energy(ec.state());
    const auto floor0 = entropy_and_density_floor(esys, ec.state(), vol);
    PetscScalar m0, m1;
    VecSum(ec.state()[esys.variables().index("rho")].global_vec(), &m0);
    ec.run();
    VecSum(ec.state()[esys.variables().index("rho")].global_vec(), &m1);
    const auto floor1 = entropy_and_density_floor(esys, ec.state(), vol);
    EXPECT_EQ(ec.time(), 0.004);
    EXPECT_LT(std::abs(esys.energy(ec.state()) - H0), 1e-12 * H0);
    EXPECT_LT(std::abs(PetscRealPart(m1 - m0)), 1e-13 * std::abs(PetscRealPart(m0)));
    EXPECT_GT(floor1[1], 0.1);
    EXPECT_GT(floor1[0], floor0[0] - 1e-9);
    Real most = 0, violations = 0;
    for (const auto& row : ec.history()) {
        most = std::max(most, row.get("low_order_substeps"));
        violations += row.get("low_order_violations");
    }
    EXPECT_GE(most, 2);
    EXPECT_EQ(violations, 0);
}

TEST_F(CompressibleEuler, AdmissibleStatesAndStateWeights)
{
    // The hooks of an accelerated iteration: a state is admissible when every density is positive and every
    // entry finite, for all ranks together; the weights are 1 / q^2 with q = rho, sqrt(2 rho E) and U / T per
    // cell (for an ideal gas U / T = rho c_v).
    for (const char* cfg : {kSod, kBox2D}) {
        Config c = Config::load_string(cfg);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const Real vol = cell_volume(c);
        const int n = c.child("mesh").get<int>("dim");
        const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
        const State x = random_state(sys, 17, vol);
        EXPECT_TRUE(sys.admissible(x)) << cfg;
        for (const std::size_t v : {ir, is}) {
            // One bad entry, in the first cell of the last rank.
            State y = x.copy();
            PetscMPIInt rank, size;
            MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
            MPI_Comm_size(PETSC_COMM_WORLD, &size);
            if (rank == size - 1) {
                PetscScalar* a;
                VecGetArray(y[v].global_vec(), &a);
                a[0] = v == ir ? -a[0] : std::numeric_limits<Real>::quiet_NaN();
                VecRestoreArray(y[v].global_vec(), &a);
            }
            EXPECT_FALSE(sys.admissible(y)) << cfg << " " << v;
        }
        State w = vars.make_state();
        sys.state_weights(x, w);
        CellThermodynamics th;
        dynamic_cast<const FluidHamiltonian&>(sys.hamiltonian()).thermodynamics(x, th);
        const PetscScalar *wr, *wm, *ws, *xr, *xm;
        PetscInt nl;
        VecGetLocalSize(x[ir].global_vec(), &nl);
        VecGetArrayRead(w[ir].global_vec(), &wr);
        VecGetArrayRead(w[im].global_vec(), &wm);
        VecGetArrayRead(w[is].global_vec(), &ws);
        VecGetArrayRead(x[ir].global_vec(), &xr);
        VecGetArrayRead(x[im].global_vec(), &xm);
        Real worst = 0;
        for (PetscInt k = 0; k < nl; ++k) {
            const Real rho = PetscRealPart(xr[k]), E = th.energy[k] * vol;
            const Real cv = rho / 0.4; // rho c_v with R = 1, gamma = 1.4
            worst = std::max(worst, std::abs(PetscRealPart(wr[k]) * rho * rho - 1));
            worst = std::max(worst, std::abs(PetscRealPart(ws[k]) * cv * cv - 1));
            for (int a = 0; a < n; ++a) worst = std::max(worst, std::abs(PetscRealPart(wm[k * n + a]) * 2 * rho * E - 1));
            (void)xm;
        }
        VecRestoreArrayRead(w[ir].global_vec(), &wr);
        VecRestoreArrayRead(w[im].global_vec(), &wm);
        VecRestoreArrayRead(w[is].global_vec(), &ws);
        VecRestoreArrayRead(x[ir].global_vec(), &xr);
        VecRestoreArrayRead(x[im].global_vec(), &xm);
        MPI_Allreduce(MPI_IN_PLACE, &worst, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD);
        EXPECT_LT(worst, 1e-12) << cfg;
    }
}

TEST_F(CompressibleEuler, AndersonAccelerationKeepsTheSweepsPropertiesWithFewerSweeps)
{
    auto total_sweeps = [](const Simulation& sim) {
        Real n = 0;
        for (const auto& row : sim.history()) n += row.get("solver_iterations");
        return n;
    };
    // Without a limiter the accelerated sweeps converge to the step of the plain sweeps, in fewer sweeps.
    {
        std::vector<std::vector<Real>> ref;
        Real plain = 0;
        for (const int depth : {0, 1, 3}) {
            Config c = Config::load_string(kSod);
            c.set("mesh.boundaries", "{default: slip-wall}");
            c.set("mesh.cells", "[32]");
            c.set("timestepping", "{method: energy-conserving, energy-conserving: {solver: sweeps, anderson: " + std::to_string(depth) +
                                      ", quadrature_points: 8, rtol: 1.0e-13, atol: 1.0e-14}, dt: 0.002, num_steps: 10}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const Real H0 = sys.energy(sim.state());
            sim.run();
            EXPECT_LT(std::abs(sys.energy(sim.state()) - H0), 1e-12 * H0) << depth;
            EXPECT_EQ(sim.history().back().get("solver_unconverged"), 0) << depth;
            std::vector<std::vector<Real>> x;
            for (const char* name : {"rho", "m", "s"}) x.push_back(gather(sim.state()[sys.variables().index(name)]));
            if (depth == 0) {
                ref = x;
                plain = total_sweeps(sim);
                continue;
            }
            EXPECT_EQ(sim.history().back().get("solver_fallbacks"), 0) << depth;
            EXPECT_LT(total_sweeps(sim), plain) << depth;
            for (std::size_t v = 0; v < x.size(); ++v) {
                Real diff = 0, size = 0;
                for (std::size_t k = 0; k < x[v].size(); ++k) {
                    diff = std::max(diff, std::abs(x[v][k] - ref[v][k]));
                    size = std::max(size, std::abs(ref[v][k]));
                }
                EXPECT_LT(diff, 1e-9 * size) << depth << " " << v;
            }
        }
    }
    // With the limiter inside the step (Toro's third problem between walls) every accelerated step still ends
    // with the output of a sweep: energy and mass are conserved to round-off, rho > 0 and the smallest specific
    // entropy are kept, and the steps converge in fewer sweeps.
    Real plain = 0;
    for (const int depth : {0, 3}) {
        Config c = Config::load_string(kSod);
        c.set("mesh.boundaries", "{default: slip-wall}");
        c.set("model.poisson_brackets", kGibbsDuhem);
        c.set("model.metric_brackets", kLimited);
        c.set("initial-conditions.params", "{left: {rho: 1.0, u: 0.0, p: 1000.0}, right: {rho: 1.0, u: 0.0, p: 0.01}}");
        c.set("timestepping", "{method: energy-conserving, energy-conserving: {solver: sweeps, quadrature_points: 5, anderson: " +
                                  std::to_string(depth) + "}, cfl: 0.3, num_steps: 30}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const Real vol = cell_volume(c);
        const Real H0 = sys.energy(sim.state()), S0 = sys.entropy(sim.state());
        const auto floor0 = entropy_and_density_floor(sys, sim.state(), vol);
        PetscScalar m0, m1;
        VecSum(sim.state()[vars.index("rho")].global_vec(), &m0);
        sim.run();
        VecSum(sim.state()[vars.index("rho")].global_vec(), &m1);
        const auto floor1 = entropy_and_density_floor(sys, sim.state(), vol);
        EXPECT_LT(std::abs(sys.energy(sim.state()) - H0), 1e-12 * H0) << depth;
        EXPECT_LT(std::abs(PetscRealPart(m1 - m0)), 1e-13 * std::abs(PetscRealPart(m0))) << depth;
        EXPECT_GT(sys.entropy(sim.state()), S0) << depth;
        EXPECT_GT(floor1[1], 0.1) << depth;
        EXPECT_GT(floor1[0], floor0[0] - 1e-9) << depth;
        EXPECT_EQ(regularization(sys).low_order_violations(), 0) << depth;
        EXPECT_EQ(sim.history().back().get("solver_unconverged"), 0) << depth;
        if (depth == 0) plain = total_sweeps(sim);
        else EXPECT_LT(total_sweeps(sim), plain);
    }
}

TEST_F(CompressibleEuler, SweepsSolverHasTheFixedPointOfTheEnergyConservingStep)
{
    // Without a limiter that reads the step, solver: sweeps iterates to the same step as the Newton solver: the
    // energy balance of a cell holds at that fixed point, so restoring it changes nothing there.
    std::vector<std::vector<Real>> ref;
    for (const char* solver : {"newton", "sweeps"}) {
        Config c = Config::load_string(kSod);
        c.set("mesh.boundaries", "{default: slip-wall}");
        c.set("mesh.cells", "[32]");
        c.set("timestepping", std::string("{method: energy-conserving, energy-conserving: {solver: ") + solver +
                                  ", quadrature_points: 8, rtol: 1.0e-13, atol: 1.0e-14}, dt: 0.002, num_steps: 10}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const Real H0 = sys.energy(sim.state());
        sim.run();
        EXPECT_LT(std::abs(sys.energy(sim.state()) - H0), 1e-10 * H0) << solver;
        std::vector<std::vector<Real>> x;
        for (const char* name : {"rho", "m", "s"}) x.push_back(gather(sim.state()[sys.variables().index(name)]));
        if (ref.empty()) {
            ref = x;
            continue;
        }
        for (std::size_t v = 0; v < x.size(); ++v) {
            Real diff = 0, size = 0;
            for (std::size_t k = 0; k < x[v].size(); ++k) {
                diff = std::max(diff, std::abs(x[v][k] - ref[v][k]));
                size = std::max(size, std::abs(ref[v][k]));
            }
            EXPECT_LT(diff, 1e-8 * size) << v;
        }
    }
}

TEST_F(CompressibleEuler, MixingRatioTransportCarriesTheSpecificEntropy)
{
    // s transported as s/rho by the mass flux (bounded WENO5): J stays skew,
    // so dH/dt = 0 exactly, and a uniform specific entropy is carried exactly.
    const std::string lp = "[{type: lie-poisson, transport: {reconstruction: weno5, bound: positive, ratio_bounds: "
                           "relaxed}, mixing_ratios: {s: {carrier: rho, lower: -10.0, upper: 10.0}}}]";
    for (const char* cfg : {kSod, kBox2D})
        for (bool walls : {false, true}) {
            Config c = Config::load_string(cfg);
            c.set("mesh.periodic", walls ? "false" : "true");
            if (walls) c.set("mesh.boundaries", "{default: slip-wall}");
            c.set("model.poisson_brackets", lp);
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            State x = random_state(sys, 9, cell_volume(c));
            State xdot = vars.make_state();
            Gradient g = vars.make_gradient();
            sys.rhs(0, x, xdot);
            sys.energy_gradient(x, g);
            EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-13 * xdot.norm2() * g.norm2()) << cfg << " walls " << walls;
            // s = -0.3 rho: the transport of s is -0.3 times that of rho.
            const std::size_t ir = vars.index("rho"), is = vars.index("s"), im = vars.index("m");
            VecCopy(x[ir].global_vec(), x[is].global_vec());
            VecScale(x[is].global_vec(), -0.3);
            sys.energy_gradient(x, g);
            const auto& br = dynamic_cast<const LiePoissonBracket&>(*sys.poisson_brackets().at(0));
            br.prepare(x, g);
            declib::Form tr = vars.space("rho")->zeros(), ts = vars.space("s")->zeros();
            br.transport(ir, g[im], tr);
            br.transport(is, g[im], ts);
            ts.axpy(0.3, tr);
            EXPECT_LT(ts.norm_max(), 1e-13 * tr.norm_max()) << cfg << " walls " << walls;
        }
}

TEST_F(CompressibleEuler, MixingRatioKeepsTheSpecificEntropyInItsRangeOnLeBlanc)
{
    // Inviscid LeBlanc shock tube: plain WENO5 transport of s takes s/rho
    // outside its initial range; carried by rho with local bounds it stays
    // inside to round-off (the minimum and maximum entropy principle of the
    // transport).
    auto run = [](bool limited) {
        Config c = Config::load_string(R"(
mesh: {dim: 1, cells: [100], lengths: [9.0], origin: [0.0], periodic: false, boundaries: {default: transmissive}}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: weno5}}]
  hamiltonian: {type: compressible-euler, gamma: 1.6666666666666667}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann
  params: {x0: 3.0, left: {rho: 1.0, u: 0.0, p: 0.06666666666666667}, right: {rho: 0.001, u: 0.0, p: 6.666666666666667e-11}}
timestepping: {method: ssprk3, cfl: 0.2, final_time: 3.0}
)");
        if (limited)
            c.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: weno5, bound: positive}, "
                                            "mixing_ratios: {s: {carrier: rho}}}]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& vars = metriplectic(sim).variables();
        auto range = [&](const State& x) {
            declib::Form r = x[vars.index("s")].copy();
            VecPointwiseDivide(r.global_vec(), r.global_vec(), x[vars.index("rho")].global_vec());
            Real lo, hi;
            VecMin(r.global_vec(), nullptr, &lo);
            VecMax(r.global_vec(), nullptr, &hi);
            return std::make_pair(lo, hi);
        };
        const auto r0 = range(sim.state());
        sim.run();
        const auto r1 = range(sim.state());
        return std::make_pair(r1.first - r0.first, r0.second - r1.second); // >= 0 inside the range
    };
    const auto plain = run(false), limited = run(true);
    EXPECT_LT(std::min(plain.first, plain.second), -1e-3);
    EXPECT_GE(limited.first, -1e-12);
    EXPECT_GE(limited.second, -1e-12);
}

TEST_F(CompressibleEuler, ConfigurationErrors)
{
    auto fails = [](const std::string& key, const std::string& value) {
        Config c = Config::load_string(kSod);
        c.set(key, value);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << key << " = " << value;
    };
    fails("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: weno5, bound: bogus}}]");
    fails("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: weno5, ratio_bounds: bogus}}]");
    fails("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered, bound: positive}}]");
    fails("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: weno5}, mixing_ratios: {s: {}}}]");
    fails("model.poisson_brackets",
          "[{type: lie-poisson, transport: {reconstruction: weno5}, mixing_ratios: {s: {carrier: bogus}}}]");
    fails("model.poisson_brackets",
          "[{type: lie-poisson, transport: {reconstruction: weno5}, mixing_ratios: {s: {carrier: s}}}]");
    fails("model.poisson_brackets",
          "[{type: lie-poisson, transport: {reconstruction: weno5}, mixing_ratios: {s: {carrier: rho, lower: 1, upper: 0}}}]");
    fails("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered}, "
                                    "mixing_ratios: {s: {carrier: rho}}}]");
    fails("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: weno5}, per_variable: "
                                    "{s: {reconstruction: weno3}}, mixing_ratios: {s: {carrier: rho}}}]");
    fails("timestepping", "{method: energy-conserving, energy-conserving: {solver: sweeps, stages: 2, quadrature_points: 5}, "
                          "dt: 0.001, num_steps: 1}");
    fails("timestepping", "{method: energy-conserving, energy-conserving: {solver: sweeps, sweeps: 0, quadrature_points: 5}, "
                          "dt: 0.001, num_steps: 1}");
    fails("timestepping", "{method: energy-conserving, energy-conserving: {solver: newton, sweeps: 3, quadrature_points: 5}, "
                          "dt: 0.001, num_steps: 1}");
    fails("timestepping", "{method: energy-conserving, energy-conserving: {solver: newton, anderson: 3, quadrature_points: 5}, "
                          "dt: 0.001, num_steps: 1}");
    fails("timestepping", "{method: energy-conserving, energy-conserving: {solver: sweeps, anderson: -1, quadrature_points: 5}, "
                          "dt: 0.001, num_steps: 1}");
    // adaptive needs cfl and final_time.
    fails("timestepping", "{method: ssprk3, dt: 0.001, final_time: 0.05, adaptive: true}");
    fails("timestepping", "{method: ssprk3, cfl: 0.3, num_steps: 10, adaptive: true}");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: bogus}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: constant}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, mass: 1}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, form: guermond-popov}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, stress: bogus}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, stress: velocity-jump}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, stress: full, stress_factor: 2.0}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, stress_factor: -1}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, heat_flux: {type: bogus}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, heat_flux: {type: constant}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, heat_flux: {type: prandtl, prandtl: 1.5}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, heat_flux: {type: scaled, bogus: 1}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {limiter: minbee, limiter_variable: channel}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {limiter: bogus}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {limiter: minbee, limiter_variable: bogus}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, stress: symmetric-gradient}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {face: bogus}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: entropy-viscosity, residual: bogus}}]");
    fails("model.metric_brackets",
          "[{type: viscous-regularization, coefficient: {type: entropy-viscosity, residual: [energy, bogus]}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: entropy-viscosity, residual: []}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {limiter: jameson, switch_scale: -1}}]");
    fails("model.metric_brackets",
          "[{type: viscous-regularization, coefficient: {limiter: compression, compression_threshold: -1}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, coefficient: {limiter: second-difference, limiter_variable: density}}]");
    for (const char* c : {"speed: bogus", "derivatives: bogus", "type: constant, value: 0.1, speed: relative",
                          "type: entropy-viscosity, derivatives: exact", "limiter: minbee, derivatives: exact"})
        fails("model.metric_brackets", std::string("[{type: viscous-regularization, coefficient: {") + c + "}}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, target: bogus}]");
    fails("model.metric_brackets", "[{type: viscous-regularization, convex_limiter: true}]");
    // target: guermond-popov needs the Gibbs-Duhem fluxes, stress: full and a wave-speed viscosity.
    fails("model.metric_brackets", "[{type: viscous-regularization, stress: full, target: guermond-popov}]");
    {
        auto fails_gd = [](const std::string& value) {
            Config c = Config::load_string(kSod);
            c.set("model.poisson_brackets", kGibbsDuhem);
            c.set("model.metric_brackets", value);
            EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << value;
        };
        fails_gd("[{type: viscous-regularization, target: guermond-popov}]");
        fails_gd("[{type: viscous-regularization, stress: full, target: guermond-popov, heat_flux: {type: scaled}}]");
        fails_gd("[{type: viscous-regularization, stress: full, target: guermond-popov, coefficient: {type: constant, value: 1}}]");
        fails_gd("[{type: viscous-regularization, stress: full, target: guermond-popov, coefficient: {face: mean}}]");
        // low_order_substeps is a positive number of substeps of the convex limiter's low-order update.
        fails_gd("[{type: viscous-regularization, stress: full, target: guermond-popov, convex_limiter: true, low_order_substeps: 0}]");
        fails_gd("[{type: viscous-regularization, stress: full, target: guermond-popov, low_order_substeps: 2}]");
    }
    fails("model.hamiltonian", "{type: compressible-euler, gamma: 1.0}");
    fails("model.poisson_brackets", "[{type: lie-poisson, face_means: bogus}]");
    fails("model.metric_brackets", "[{type: entropy-dissipation, reconstruction: centered}]");
    fails("model.metric_brackets", "[{type: entropy-dissipation, coefficient: -1}]");
    fails("model.poisson_brackets", "[{type: lie-poisson, face_means: gibbs-duhem}]"); // upwind transport
    // expanding_faces needs the Gibbs-Duhem face means, an upwind-biased scheme with the sign switch, and
    // the adjoint fiber term.
    fails("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered}, expanding_faces: {}}]");
    for (const char* block : {"{bogus: 1}", "{width: -1}", "{switch_width: -0.1}", "{defect_bound: -1}",
                              "{transport: {reconstruction: centered}}",
                              "{transport: {reconstruction: weno5, upwind_switch: tanh, switch_width: 0.1}}",
                              "{transport: {reconstruction: weno5, velocity_order: 4}}", "{transport: {bogus: 1}}"})
        fails("model.poisson_brackets", expanding_bracket(block));
    fails("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered}, face_means: gibbs-duhem, "
                                    "momentum_advection: velocity-gradient, expanding_faces: {}}]");
    fails("model.poisson_brackets",
          "[{type: lie-poisson, transport: {reconstruction: centered}, per_variable: {s: {reconstruction: weno3}}, "
          "face_means: gibbs-duhem}]");
    fails("mesh.boundaries", "{x-low: outflow}");
    fails("mesh.boundaries", "{y-low: inflow}");
    fails("initial-conditions.params.left", "{rho: -1, u: 0, p: 1}");
    Config c = Config::load_string(kSod);
    c.set("mesh.periodic", "true");
    c.set("mesh.boundaries", "{x-low: transmissive}");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError); // boundaries on a periodic axis
}

namespace {

const char* kAnnulus = R"(
mesh:
  dim: 2
  cells: [12, 16]
  periodic: false
  geometry: {type: annulus, radii: [0.5, 1.5], angles: [0, 90]}
  boundaries: {default: slip-wall}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: viscous-regularization}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions: {name: uniform, params: {rho: 1.2, u: 0.6, v: -0.3, p: 0.9}}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 2}
)";

const char* kPerturbed = R"(
mesh:
  dim: 2
  cells: [16, 16]
  lengths: [1.0, 1.0]
  periodic: false
  geometry: {type: perturbed-line, axis: 1, position: 0.5, amplitude: 0.2}
  boundaries: {default: slip-wall}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: viscous-regularization}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions: {name: uniform, params: {rho: 1.2, u: 0.6, v: -0.3, p: 0.9}}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 2}
)";

/// The metric brackets checked on mapped meshes: the viscous regularization (with the Gibbs-Duhem
/// transport where it needs it) and the entropy-variable dissipation.
std::vector<std::pair<std::string, bool>> mapped_metric_variants()
{
    return {{"[{type: viscous-regularization}]", false},
            {"[{type: viscous-regularization, stress: full, heat_flux: {type: prandtl, prandtl: 0.7}}]", false},
            {"[{type: viscous-regularization, coefficient: {type: entropy-viscosity}}]", true},
            {"[{type: viscous-regularization, stress: full, target: guermond-popov, convex_limiter: true, "
             "coefficient: {limiter: second-difference}}]", true},
            {"[{type: entropy-dissipation, reconstruction: jump}]", false},
            {"[{type: entropy-dissipation, reconstruction: weno3, linearization: path}]", false}};
}

/// A random state of random_state() per unit volume, scaled by each cell's volume (mapped meshes).
State random_mapped_state(const MetriplecticSystem& sys, const DecContext& ctx, unsigned seed)
{
    const auto& vars = sys.variables();
    State x = random_state(sys, seed, 1.0);
    const int n = ctx.dim();
    const PetscScalar* v;
    VecGetArrayRead(ctx.cell_volumes().global_vec(), &v);
    for (const char* name : {"rho", "s", "m"}) {
        const int per = std::string(name) == "m" ? n : 1;
        PetscScalar* a;
        VecGetArray(x[vars.index(name)].global_vec(), &a);
        PetscInt len;
        VecGetLocalSize(x[vars.index(name)].global_vec(), &len);
        for (PetscInt i = 0; i < len; ++i) a[i] *= v[i / per];
        VecRestoreArray(x[vars.index(name)].global_vec(), &a);
    }
    VecRestoreArrayRead(ctx.cell_volumes().global_vec(), &v);
    return x;
}

} // namespace

TEST_F(CompressibleEuler, MappedMeshesKeepTheMetriplecticStructure)
{
    // On the annulus and the perturbed grid line, with slip walls: every metric bracket is symmetric,
    // positive and degenerate on dH, and the right-hand side conserves energy and mass and produces
    // entropy.
    for (const char* cfg : {kAnnulus, kPerturbed})
        for (const auto& [metric, gd] : mapped_metric_variants()) {
            Config c = Config::load_string(cfg);
            c.set("model.metric_brackets", metric);
            if (gd) c.set("model.poisson_brackets", kGibbsDuhem);
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            ASSERT_TRUE(sim.context().mapped());
            const State x = random_mapped_state(sys, sim.context(), 5);
            Gradient a = vars.make_gradient(), b = vars.make_gradient(), dH = vars.make_gradient();
            randomize(a, 6);
            randomize(b, 7);
            sys.energy_gradient(x, dH);
            const std::string what = std::string(cfg == kAnnulus ? "annulus " : "perturbed ") + metric;
            const Real ab = sys.metric_bilinear(x, a, b), ba = sys.metric_bilinear(x, b, a);
            const Real aa = sys.metric_bilinear(x, a, a), bb = sys.metric_bilinear(x, b, b);
            EXPECT_LT(std::abs(ab - ba), 1e-12 * (std::abs(aa) + std::abs(bb))) << what;
            EXPECT_GT(aa, 0) << what;
            EXPECT_LE(ab * ab, aa * bb * (1 + 1e-12)) << what;
            const Real ah = sys.metric_bilinear(x, a, dH), hh = sys.metric_bilinear(x, dH, dH);
            EXPECT_LT(std::abs(ah), 1e-12 * std::sqrt(aa * aa + aa * std::abs(hh)) + 1e-300) << what;
            EXPECT_LT(std::abs(hh), 1e-12 * aa) << what;

            State xdot = vars.make_state();
            Gradient gs = vars.make_gradient();
            sys.rhs(0, x, xdot);
            sys.entropy_gradient(x, gs);
            EXPECT_LT(std::abs(sys.pair(xdot, dH)), 1e-12 * xdot.norm2() * dH.norm2()) << what;
            EXPECT_GT(sys.pair(xdot, gs), 0) << what;
            PetscScalar mass_rate;
            VecSum(xdot[vars.index("rho")].global_vec(), &mass_rate);
            EXPECT_LT(std::abs(PetscRealPart(mass_rate)), 1e-13 * xdot.norm2()) << what;
        }
}

TEST_F(CompressibleEuler, MappedFreeStreamError)
{
    // A uniform flow with inflow of the same state on every face: the tendency is the free-stream
    // error of the curved grid. On the annulus (a smooth map) its relative 2-norm falls at order
    // 1.55 (the free-stream error of a run converges at order 2). On
    // the perturbed grid line the map is piecewise bilinear and its Jacobian jumps by O(amplitude)
    // across the moved plane: the error does not fall with the cells (the grid is self-similar) and
    // is proportional to the amplitude.
    auto residual = [](const char* cfg, const char* metric, int k, const std::string& geometry) {
        Config c = Config::load_string(cfg);
        c.set("mesh.boundaries", "{default: inflow}");
        c.set("model.metric_brackets", metric);
        if (!geometry.empty()) c.set("mesh.geometry", geometry);
        const int nx = c.child("mesh").child("cells").at(0).as<int>(), ny = c.child("mesh").child("cells").at(1).as<int>();
        c.set("mesh.cells", "[" + std::to_string(nx * k) + ", " + std::to_string(ny * k) + "]");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        State xdot = sys.variables().make_state();
        sys.rhs(0, sim.state(), xdot);
        return xdot.norm2() / sim.state().norm2();
    };
    for (const char* metric : {"[{type: viscous-regularization}]", "[{type: entropy-dissipation, reconstruction: jump}]"}) {
        const Real a1 = residual(kAnnulus, metric, 1, ""), a2 = residual(kAnnulus, metric, 2, ""),
                   a4 = residual(kAnnulus, metric, 4, "");
        EXPECT_GT(a1, 1e-6) << metric; // not exact: a real check of the curved terms
        EXPECT_GT(a1 / a2, 2.6) << metric;
        EXPECT_GT(a2 / a4, 2.6) << metric;
        const auto line = [](Real amplitude) {
            return "{type: perturbed-line, axis: 1, position: 0.5, amplitude: " + std::to_string(amplitude) + "}";
        };
        const Real p1 = residual(kPerturbed, metric, 1, line(0.2)), p2 = residual(kPerturbed, metric, 2, line(0.2)),
                   ph = residual(kPerturbed, metric, 1, line(0.1)), p0 = residual(kPerturbed, metric, 1, line(0.0));
        EXPECT_GT(p1, 1e-6) << metric;
        EXPECT_NEAR(p2 / p1, 1.0, 1e-6) << metric;
        EXPECT_NEAR(p1 / ph, 2.0, 0.2) << metric;
        EXPECT_LT(p0, 1e-13) << metric; // no perturbation: the rectilinear grid, free stream exact
    }
}

TEST_F(CompressibleEuler, PolarNohIsRotationEquivariant)
{
    // Noh's implosion on two quarter annuli that differ by a rotation of 30 degrees (moving exact
    // inflow on the circles, slip walls on the rays): after two steps the densities and entropies
    // agree to round-off and the momenta differ by the rotation. (Not with the entropy-viscosity
    // coefficient: Noh's initial energy is uniform, so its residual normalization max |E - mean E|
    // is round-off and the coefficient is round-off amplified; see TODO.md.)
    const char* centered = "[{type: lie-poisson, transport: {reconstruction: centered}}]";
    const std::vector<std::pair<const char*, const char*>> models = {
        {centered, "[{type: viscous-regularization}]"},
        {centered, "[{type: viscous-regularization, stress: full}]"},
        {centered, "[{type: entropy-dissipation, reconstruction: jump}]"},
        {"[{type: lie-poisson, transport: {reconstruction: centered}, momentum_advection: velocity-gradient}]",
         "[{type: viscous-regularization}]"}};
    for (const auto& [poisson, metric] : models) {
        std::vector<std::vector<Real>> rho, s, m;
        for (const char* angles : {"[0, 90]", "[30, 120]"}) {
            Config c = Config::load_string(kAnnulus);
            c.set("mesh.geometry", std::string("{type: annulus, radii: [0.2, 1.0], angles: ") + angles + "}");
            c.set("mesh.boundaries", "{x-low: {type: inflow, moving: true}, x-high: {type: inflow, moving: true}, "
                                     "y-low: slip-wall, y-high: slip-wall}");
            c.set("model.poisson_brackets", poisson);
            c.set("model.metric_brackets", metric);
            c.set("model.hamiltonian", "{type: compressible-euler, gamma: 1.6666666666666667}");
            c.set("initial-conditions", "{name: noh, params: {gamma: 1.6666666666666667, p0: 0.01}}");
            c.set("timestepping", "{method: ssprk3, dt: 0.002, num_steps: 2}");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            const auto& vars = metriplectic(sim).variables();
            rho.push_back(gather(sim.state()[vars.index("rho")]));
            s.push_back(gather(sim.state()[vars.index("s")]));
            m.push_back(gather(sim.state()[vars.index("m")]));
        }
        const Real c30 = std::cos(std::numbers::pi / 6), s30 = std::sin(std::numbers::pi / 6);
        Real drho = 0, ds = 0, dm = 0, mmax = 0;
        for (std::size_t i = 0; i < rho[0].size(); ++i) {
            drho = std::max(drho, std::abs(rho[0][i] - rho[1][i]) / std::abs(rho[0][i]));
            ds = std::max(ds, std::abs(s[0][i] - s[1][i]) / std::abs(s[0][i]));
            const Real mx = m[0][2 * i], my = m[0][2 * i + 1];
            dm = std::max({dm, std::abs(c30 * mx - s30 * my - m[1][2 * i]), std::abs(s30 * mx + c30 * my - m[1][2 * i + 1])});
            mmax = std::max(mmax, std::hypot(mx, my));
        }
        EXPECT_LT(drho, 1e-12) << poisson << metric;
        EXPECT_LT(ds, 1e-12) << poisson << metric;
        EXPECT_LT(dm, 1e-12 * mmax) << poisson << metric;
    }
}

TEST_F(CompressibleEuler, MappedGeometryErrors)
{
    auto fails = [](const char* cfg, const std::string& key, const std::string& value) {
        Config c = Config::load_string(cfg);
        c.set(key, value);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << key << " = " << value;
    };
    fails(kAnnulus, "mesh.geometry", "{type: bogus}");
    fails(kAnnulus, "mesh.geometry", "annulus");
    fails(kAnnulus, "mesh.geometry", "{type: annulus, radii: [0.0, 1.0], angles: [0, 90]}");
    fails(kAnnulus, "mesh.geometry", "{type: annulus, radii: [1.0, 0.5], angles: [0, 90]}");
    fails(kAnnulus, "mesh.geometry", "{type: annulus, radii: [0.5, 1.0], angles: [90, 0]}");
    fails(kAnnulus, "mesh.geometry", "{type: annulus, radii: [0.5, 1.0], angles: [0, 360]}"); // not periodic
    fails(kAnnulus, "mesh.geometry", "{type: annulus, radii: [0.5, 1.0], angles: [0, 90], bogus: 1}");
    fails(kPerturbed, "mesh.geometry", "{type: perturbed-line, amplitude: 0.5}");
    fails(kPerturbed, "mesh.geometry", "{type: perturbed-line, axis: 2, amplitude: 0.1}");
    fails(kPerturbed, "mesh.geometry", "{type: perturbed-line, position: 0.51, amplitude: 0.1}");
    fails(kPerturbed, "mesh.geometry", "{type: perturbed-line, position: 1.0, amplitude: 0.1}");
    fails(kPerturbed, "mesh.geometry", "{type: perturbed-line}");
    {
        Config c = Config::load_string(kSod);
        c.set("mesh.geometry", "{type: annulus, radii: [0.5, 1.0], angles: [0, 90]}");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError); // dim 1
    }
    {
        Config c = Config::load_string(kAnnulus);
        c.set("mesh.periodic", "[true, false]");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError); // periodic radius
    }
}

TEST_F(CompressibleEuler, SedovBlastHoldsItsShareOfTheEnergy)
{
    // The blast's energy in the quarter annulus around a hole: a quarter of the energy times the
    // share of the disc outside the hole (to the quadrature error at the disc's edge), plus the
    // ambient internal energy.
    Config c = Config::load_string(kAnnulus);
    c.set("mesh.cells", "[48, 32]");
    c.set("mesh.geometry", "{type: annulus, radii: [0.05, 1.25], angles: [0, 90]}");
    c.set("initial-conditions", "{name: sedov, params: {energy: 1.0, radius: 0.1, p0: 0.01}}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const Real pi = std::numbers::pi, area = pi / 4 * (1.25 * 1.25 - 0.05 * 0.05);
    const Real expected = 0.25 * (1 - 0.25) + 0.01 / 0.4 * area;
    EXPECT_NEAR(sys.energy(sim.state()), expected, 1e-3 * expected);
    Config bad = Config::load_string(kAnnulus);
    bad.set("initial-conditions", "{name: sedov, params: {energy: -1.0}}");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, bad), ConfigError);
}

TEST_F(CompressibleEuler, ViscousRegularizationGraphAssemblesItsJacobianOnMappedMeshes)
{
    // The symmetric face gradient of the stress with the normals and center-to-center directions of mapped faces, and
    // the full stress.
    for (const char* cfg : {kAnnulus, kPerturbed})
        for (const char* metric : {"[{type: viscous-regularization}]",
                                   "[{type: viscous-regularization, stress_factor: 2.0, heat_flux: {type: scaled, "
                                   "coefficient: 0.5}}]",
                                   "[{type: viscous-regularization, stress: full, heat_flux: {type: prandtl, prandtl: 0.7}}]",
                                   "[{type: viscous-regularization, coefficient: {type: constant, value: 0.01}, "
                                   "heat_flux: {type: prandtl, prandtl: 0.7}}]",
                                   "[{type: viscous-regularization, stress: full, target: guermond-popov, convex_limiter: true, "
                                   "coefficient: {limiter: second-difference}}]"}) {
            Config c = Config::load_string(cfg);
            c.set("model.metric_brackets", metric);
            if (std::string(metric).find("guermond-popov") != std::string::npos) c.set("model.poisson_brackets", kGibbsDuhem);
            expect_metric_graph_assembles(c, std::string(cfg == kAnnulus ? "annulus " : "perturbed ") + metric);
        }
}

TEST_F(CompressibleEuler, EntropyDissipationGraphAssemblesItsJacobian)
{
    // The approximate Jacobian (the frozen coefficients held), assembled and matrix-free: plain and WENO3 jumps,
    // mean-state and path weights, general equations of state, slip walls; 1D, 2D and mapped grids.
    const std::vector<std::string> variants = {
        "[{type: entropy-dissipation}]",
        "[{type: entropy-dissipation, reconstruction: jump, coefficient: 0.5}]",
        "[{type: entropy-dissipation, linearization: path}]",
        "[{type: entropy-dissipation, reconstruction: jump, linearization: path, point_jacobians: on-the-fly}]"};
    for (const char* cfg : {kSod, kBox2D})
        for (const bool walls : {false, true})
            for (const auto& metric : variants) {
                if (walls && cfg == kSod) continue;
                Config c = Config::load_string(cfg);
                if (cfg == kBox2D) c.set("mesh.cells", "[8, 8]");
                if (walls) {
                    c.set("mesh.periodic", "false");
                    c.set("mesh.boundaries", "{default: slip-wall}");
                }
                c.set("model.metric_brackets", metric);
                expect_metric_graph_assembles(c, std::string(cfg == kSod ? "1D " : walls ? "2D walls " : "2D ") + metric);
            }
    for (const char* eos : {"{type: stiffened-gas, gamma: 4.4, p_inf: 1.0}",
                            "{type: noble-abel-stiffened-gas, gamma: 1.4, p_inf: 0.5, b: 0.2, q: 0.3}"})
        for (const char* metric : {"[{type: entropy-dissipation}]", "[{type: entropy-dissipation, reconstruction: jump}]"})
            for (const char* cfg : {kSod, kBox2D}) {
                Config c = Config::load_string(cfg);
                if (cfg == kBox2D) {
                    c.set("mesh.cells", "[8, 8]");
                    c.set("mesh.periodic", "false");
                    c.set("mesh.boundaries", "{default: slip-wall}");
                }
                c.set("model.hamiltonian", std::string("{type: compressible-euler, eos: ") + eos + "}");
                c.set("model.metric_brackets", metric);
                expect_metric_graph_assembles(c, std::string(cfg == kSod ? "1D " : "2D walls ") + eos + " " + metric);
            }
    for (const char* cfg : {kAnnulus, kPerturbed})
        for (const char* metric : {"[{type: entropy-dissipation, reconstruction: jump}]",
                                   "[{type: entropy-dissipation, reconstruction: weno3, linearization: path}]"}) {
            Config c = Config::load_string(cfg);
            c.set("model.metric_brackets", metric);
            expect_metric_graph_assembles(c, std::string(cfg == kAnnulus ? "annulus " : "perturbed ") + metric);
        }
}

TEST_F(CompressibleEuler, EntropyDissipationKeepsItsFingerprints)
{
    // M(x; dH) dS at generic states, recorded from the hand-written loops that the graph replaced
    // (tests/fingerprints.hpp): plain and WENO3 jumps, mean-state and path weights, general equations of state,
    // slip walls; 1D, 2D and mapped grids.
    const test::NodeByNode node_by_node;
    test::Fingerprints fp("entropy-dissipation");
    const auto check = [&fp](const Config& c, const std::string& key) {
        SCOPED_TRACE(key);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const auto& br = *sys.metric_brackets().at(0);
        State x = sim.state().copy(), zero = vars.make_state(), y = vars.make_state();
        test::perturb_generic(x, 7, 0.05);
        Gradient dH = vars.make_gradient(), dS = vars.make_gradient();
        sys.energy_gradient(x, dH);
        for (std::size_t i = 0; i < dS.size(); ++i)
            VecCopy(test::generic_form(dS[i].space(), 11 + 7 * static_cast<unsigned>(i)).global_vec(), dS[i].global_vec());
        zero.fill(0);
        y.fill(0);
        test::apply_metric(br, vars, x, dH, dS, zero, y);
        fp.state(key, y, vars);
    };
    const char* walls = "{default: slip-wall}";
    for (const char* cfg : {kSod, kBox2D})
        for (const bool wall : {false, true})
            for (const char* metric :
                 {"[{type: entropy-dissipation}]", "[{type: entropy-dissipation, reconstruction: jump, coefficient: 0.5}]",
                  "[{type: entropy-dissipation, linearization: path}]"}) {
                Config c = Config::load_string(cfg);
                if (cfg == kBox2D) c.set("mesh.cells", "[8, 8]");
                if (wall) {
                    c.set("mesh.periodic", "false");
                    c.set("mesh.boundaries", walls);
                }
                c.set("model.metric_brackets", metric);
                check(c, std::string(cfg == kSod ? "1D " : "2D ") + (wall ? "walls " : "") + metric);
            }
    for (const char* cfg : {kSod, kBox2D}) {
        Config c = Config::load_string(cfg);
        if (cfg == kBox2D) {
            c.set("mesh.cells", "[8, 8]");
            c.set("mesh.periodic", "false");
            c.set("mesh.boundaries", walls);
        }
        c.set("model.hamiltonian", "{type: compressible-euler, eos: {type: stiffened-gas, gamma: 4.4, p_inf: 1.0}}");
        c.set("model.metric_brackets", "[{type: entropy-dissipation}]");
        check(c, std::string(cfg == kSod ? "1D " : "2D walls ") + "stiffened gas");
    }
    for (const char* cfg : {kAnnulus, kPerturbed}) {
        Config c = Config::load_string(cfg);
        c.set("model.metric_brackets", "[{type: entropy-dissipation, reconstruction: weno3, linearization: path}]");
        check(c, std::string(cfg == kAnnulus ? "annulus " : "perturbed ") + "path");
    }
}

TEST_F(CompressibleEuler, ViscousRegularizationKeepsItsFingerprints)
{
    // M(x; dH) dS at generic states, its viscosity and limiter statistics, recorded from the hand-written loops
    // that graphs replaced (tests/fingerprints.hpp): every coefficient, residual, limiter, stress, heat flux and
    // target; 1D, 2D, walls and mapped grids; and, for the Guermond-Popov target, two sweeps of a step with the
    // convex limiter and low-order substeps.
    const test::NodeByNode node_by_node;
    test::Fingerprints fp("viscous-regularization");
    const auto check = [&fp](const Config& c, const std::string& key, Real dt) {
        SCOPED_TRACE(key);
        // Two coefficients hang on rounding: the convex limiter's factor is where a state just meets its entropy bound,
        // and the entropy viscosity is a small residual between large terms. Changing these states by 1e-16 to 1e-14
        // moves the results by up to 3e-8 of their size; the others keep 1e-10.
        const bool rounding = key.find("convex_limiter: true") != std::string::npos || key.find("entropy-viscosity") != std::string::npos;
        const Real rel = rounding ? 1e-7 : 1e-10;
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const auto& br = *sys.metric_brackets().at(0);
        Gradient dS = vars.make_gradient();
        for (std::size_t i = 0; i < dS.size(); ++i)
            VecCopy(test::generic_form(dS[i].space(), 11 + 7 * static_cast<unsigned>(i)).global_vec(), dS[i].global_vec());
        const auto tendency = [&](const State& x, const std::string& name) {
            Gradient dH = vars.make_gradient();
            sys.energy_gradient(x, dH);
            State poisson = vars.make_state(), y = vars.make_state();
            poisson.fill(0);
            y.fill(0);
            for (const auto& p : sys.poisson_brackets()) test::apply_poisson(*p, vars, x, dH, dH, poisson);
            test::apply_metric(br, vars, x, dH, dS, poisson, y);
            fp.state(name, y, vars, nullptr, rel);
            StatsRow row;
            br.statistics(x, row);
            for (const auto& [k, v] : row.entries()) fp.numbers(name + "/" + k, {v}, {rel * (std::abs(v) + 1e-3)});
        };
        State x = sim.state().copy();
        test::perturb_generic(x, 7, 0.05);
        if (dt == 0) return tendency(x, key);
        br.step_sweep(0, dt);
        tendency(x, key + " sweep 0");
        test::perturb_generic(x, 8, 0.01);
        br.step_sweep(1, dt);
        tendency(x, key + " sweep 1");
        br.step_sweep(-1, 0);
    };
    const auto config = [](const char* cfg, bool wall, const std::string& metric) {
        Config c = Config::load_string(cfg);
        if (cfg == kBox2D) c.set("mesh.cells", "[8, 8]");
        if (wall) {
            c.set("mesh.periodic", "false");
            c.set("mesh.boundaries", "{default: slip-wall}");
        }
        c.set("model.metric_brackets", metric);
        if (metric.find("guermond-popov") != std::string::npos) c.set("model.poisson_brackets", kGibbsDuhem);
        return c;
    };
    const auto name = [](const char* cfg, bool wall) { return std::string(cfg == kSod ? "1D " : "2D ") + (wall ? "walls " : ""); };
    for (const char* cfg : {kSod, kBox2D})
        for (const bool wall : {false, true}) {
            for (const auto& metric : metric_variants())
                if (metric.rfind("[{type: viscous-regularization", 0) == 0) check(config(cfg, wall, metric), name(cfg, wall) + metric, 0);
            // Steps of three times what one low-order step allows.
            for (const char* extra : {"", ", low_order_substeps: 6"}) {
                const std::string metric = std::string("[{type: viscous-regularization, stress: full, target: guermond-popov, "
                                                       "convex_limiter: true") + extra + "}]";
                check(config(cfg, wall, metric), name(cfg, wall) + "step " + metric, cfg == kSod ? 0.02 : 0.08);
            }
        }
    for (const char* cfg : {kAnnulus, kPerturbed})
        for (const auto& [metric, gd] : mapped_metric_variants()) {
            if (std::string(metric).rfind("[{type: viscous-regularization", 0) != 0) continue;
            Config c = Config::load_string(cfg);
            c.set("model.metric_brackets", metric);
            if (gd) c.set("model.poisson_brackets", kGibbsDuhem);
            check(c, std::string(cfg == kAnnulus ? "annulus " : "perturbed ") + metric, 0);
        }
}

TEST_F(CompressibleEuler, LiePoissonBracketKeepsItsFingerprints)
{
    // The bracket at generic states, its Gibbs-Duhem face fluxes, compression indicator and open-boundary term,
    // recorded from the hand-written loops that graphs replaced (tests/fingerprints.hpp): with and without
    // expanding faces; 1D, 2D and mapped grids; walls, transmissive, inflow and segmented faces.
    const test::NodeByNode node_by_node;
    test::Fingerprints fp("lie-poisson");
    const auto on_faces = [&fp](const std::string& key, const declib::Form& f, unsigned seed) {
        const auto d = declib::ExteriorDerivative::create(f.space_ptr());
        declib::Form div = d->range()->zeros();
        d->apply(f, div);
        fp.scalar(key, f.norm2(), 1e-10);
        fp.form(key + " divergence", div, seed, 1e-10 * f.norm2(), 1e-10);
    };
    const auto check = [&fp, &on_faces](Config c, const std::string& key, const std::string& bracket) {
        SCOPED_TRACE(key);
        c.set("model.poisson_brackets", bracket);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        const auto& lp = dynamic_cast<const LiePoissonBracket&>(*sys.poisson_brackets().front());
        State x = sim.state().copy(), y = vars.make_state(), open = vars.make_state();
        test::perturb_generic(x, 7, 0.05);
        // A velocity that expands and compresses, whatever the initial condition.
        const std::size_t im = vars.index("m");
        x[im].axpy(0.5 * x[vars.index("rho")].norm_max(), test::generic_form(x[im].space(), 5));
        sys.rhs(0, x, y); // sets the inflow states
        fp.state(key + " rhs", y, vars, nullptr, 1e-10);
        Gradient dH = vars.make_gradient();
        sys.energy_gradient(x, dH);
        y.fill(0);
        test::apply_poisson(lp, vars, x, dH, dH, y);
        fp.state(key + " J dH", y, vars, nullptr, 1e-10);
        open.fill(0);
        if (lp.open_boundary(x, dH, open)) fp.state(key + " open", open, vars, nullptr, 1e-10);
        std::vector<declib::Form> flux;
        if (lp.conservative_fluxes(x, dH, flux))
            for (std::size_t i = 0; i < flux.size(); ++i)
                on_faces(key + " flux " + std::to_string(i), flux[i], 41 + static_cast<unsigned>(i));
        if (const auto* chi = lp.compression_indicator()) on_faces(key + " chi", *chi, 51);
        StatsRow row;
        lp.statistics(x, row);
        for (const auto& [k, v] : row.entries()) fp.numbers(key + "/" + k, {v}, {1e-10 * (std::abs(v) + 1e-3)});
    };
    const std::vector<std::pair<std::string, std::string>> brackets = {
        {"gibbs-duhem", kGibbsDuhem},
        {"expanding", expanding_bracket("{}")},
        {"expanding sharp", expanding_bracket("{width: 0, defect_bound: 1e300}")},
        {"expanding weno3", expanding_bracket("{width: 1.0, switch_width: 0, transport: {reconstruction: weno3}}")},
        {"expanding upwind", expanding_bracket("{transport: {reconstruction: upwind}}")}};
    for (const auto& [name, bracket] : brackets) {
        for (const char* cfg : {kSod, kBox2D})
            for (const char* bc : {"", "{default: slip-wall}", "{default: transmissive}", "{x-low: inflow, x-high: transmissive}"}) {
                Config c = Config::load_string(cfg);
                if (cfg == kBox2D) c.set("mesh.cells", "[8, 8]");
                c.set("mesh.periodic", *bc ? "false" : "true");
                if (*bc) c.set("mesh.boundaries", bc);
                check(c, std::string(cfg == kSod ? "1D " : "2D ") + bc + " " + name, bracket);
            }
        for (const char* cfg : {kAnnulus, kPerturbed})
            check(Config::load_string(cfg), std::string(cfg == kAnnulus ? "annulus " : "perturbed ") + name, bracket);
    }
    // Open faces of the plain bracket: segments, and every face an inflow.
    for (const char* bc : {"{x-low: [{type: inflow, y: [0.0, 0.5]}, {type: transmissive}], x-high: transmissive, "
                           "y-low: [{type: transmissive, x: [0.25, 0.75]}]}",
                           "{default: inflow}"}) {
        Config c = Config::load_string(kChannel);
        c.set("mesh.boundaries", bc);
        check(c, std::string("channel ") + bc, "[{type: lie-poisson, transport: {reconstruction: weno3}}]");
        check(c, std::string("channel ") + bc + " gibbs-duhem", kGibbsDuhem);
    }
}

TEST_F(CompressibleEuler, EntropyDissipationGraphHasExactDerivativesWithFrozenCoefficients)
{
    // With the scale, the WENO3 weights and the wall weights held, the graph has the first and second derivatives
    // of the face weights (mean state, path quadrature, general equation of state) and of the cell values.
    for (const char* cfg : {kSod, kBox2D})
        for (const char* metric :
             {"[{type: entropy-dissipation}]", "[{type: entropy-dissipation, reconstruction: jump, point_jacobians: on-the-fly}]",
              "[{type: entropy-dissipation, linearization: path}]", "general"}) {
            Config c = Config::load_string(cfg);
            if (cfg == kBox2D) {
                c.set("mesh.cells", "[8, 8]");
                c.set("mesh.periodic", "false");
                c.set("mesh.boundaries", "{default: slip-wall}");
            }
            const bool general = std::string(metric) == "general";
            if (general) c.set("model.hamiltonian", "{type: compressible-euler, eos: {type: stiffened-gas, gamma: 4.4, p_inf: 1.0}}");
            c.set("model.metric_brackets", general ? "[{type: entropy-dissipation}]" : metric);
            expect_metric_graph_derivatives(c, std::string(cfg == kSod ? "1D " : "2D walls ") + metric,
                                            declib::DerivativeQuality::Approximate, declib::Linearization::Approximate);
        }
}
