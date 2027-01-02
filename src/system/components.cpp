#include "gemina/system/components.hpp"

#include <sstream>

#include "gemina/brackets/born_infeld.hpp"
#include "gemina/brackets/dissipative_em.hpp"
#include "gemina/brackets/entropy_dissipation.hpp"
#include "gemina/forcings/current.hpp"
#include "gemina/brackets/curl_form.hpp"
#include "gemina/brackets/fourth_order_regularization.hpp"
#include "gemina/brackets/lie_poisson.hpp"
#include "gemina/brackets/moist_diffusion.hpp"
#include "gemina/brackets/phase_change.hpp"
#include "gemina/brackets/shallow_water_viscosity.hpp"
#include "gemina/brackets/viscous_regularization.hpp"
#include "gemina/functionals/compressible_euler.hpp"
#include "gemina/forcings/rain_formation.hpp"
#include "gemina/functionals/shallow_water.hpp"
#include "gemina/functionals/shallow_water_entropy.hpp"
#include "gemina/functionals/maxwell.hpp"
#include "gemina/functionals/moist_shallow_water.hpp"
#include "gemina/ic/euler_fields.hpp"
#include "gemina/ic/form_fields.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/ic/maxwell_fields.hpp"
#include "gemina/ic/shallow_water_fields.hpp"
#include "gemina/models/prescribed_advection.hpp"
#include "gemina/models/velocity_fields.hpp"
#include "gemina/system/forcing.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/system.hpp"
#include "gemina/time/integrator.hpp"
#include "gemina/models/hodge_laplacian.hpp"
#include "gemina/ic/hodge_manufactured.hpp"

namespace gemina {

void register_builtin_components()
{
    static bool done = false;
    if (done) return;
    done = true;
    SystemRegistry::instance().add(
        "hodge-laplacian",
        [](std::shared_ptr<const DecContext> ctx, const Config& model) {
            return std::make_unique<HodgeLaplacian>(std::move(ctx), model);
        },
        "the heat flow u_t = -(L u - f) of a 0-form, with steady (Poisson) and eigen runs; essential and natural faces");
    InitialConditionRegistry::instance().add(
        "hodge-manufactured",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<HodgeManufactured>(std::move(ctx), params);
        },
        "a product of cosines u with the source -Laplacian(u) and grad_u; params modes, phases, amplitude");
    SystemRegistry::instance().add(
        "prescribed-advection",
        [](std::shared_ptr<const DecContext> ctx, const Config& model) {
            return std::make_unique<PrescribedAdvection>(std::move(ctx), model);
        },
        "forms of any degree and bundle advected by a prescribed velocity (L_X as a DecLib++ expression)");
    SystemRegistry::instance().add(
        "metriplectic",
        [](std::shared_ptr<const DecContext> ctx, const Config& model) {
            return std::make_unique<MetriplecticSystem>(std::move(ctx), model);
        },
        "brackets, Hamiltonian and entropy from the model block (the default when model.type is omitted)");
    PoissonBracketRegistry::instance().add(
        "born-infeld",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<BornInfeldBracket>(std::move(ctx), b);
        },
        "Maxwell bracket in D and B (3D): D_t = d H, B_t = -d E");
    MetricBracketRegistry::instance().add(
        "dissipative-em",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<DissipativeEM>(std::move(ctx), b);
        },
        "dissipative electrodynamics (Ottinger form): Ohmic and heat conduction, thermoelectric, magnetization and polarization relaxation");
    HamiltonianRegistry::instance().add(
        "maxwell",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<MaxwellHamiltonian>(std::move(ctx), b);
        },
        "linear media: 1/2 <D, star_(1/eps) D> + 1/2 <B, star_(1/mu) B>, perfectly conducting walls, optional internal energy U(s)");
    InitialConditionRegistry::instance().add(
        "tracer-fields",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<TracerFields>(std::move(ctx), params);
        },
        "one scalar profile per field; params maps field names (or 'default') to profiles");
    InitialConditionRegistry::instance().add(
        "form-fields",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<FormFields>(std::move(ctx), params);
        },
        "k-forms of any degree and bundle: a profile times coefficients on the basis k-forms, per fiber component");
    InitialConditionRegistry::instance().add(
        "plane-wave",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<PlaneWave>(std::move(ctx), params);
        },
        "electromagnetic plane wave in a periodic 3D box (exact solution)");
    InitialConditionRegistry::instance().add(
        "cavity-mode",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<CavityMode>(std::move(ctx), params);
        },
        "standing wave in a 3D box with perfectly conducting walls (exact solution; optionally damped and driven by a current of its shape)");
    InitialConditionRegistry::instance().add(
        "electrostatic",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<Electrostatic>(std::move(ctx), params);
        },
        "static field of a sinusoidal charge from its potential, relaxing in a conductor (exact solution)");
    InitialConditionRegistry::instance().add(
        "current-driven",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<CurrentDriven>(std::move(ctx), params);
        },
        "fields driven from rest by a current varying along one axis, vacuum or conductor (exact solution)");
    InitialConditionRegistry::instance().add(
        "matched-pulse",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<MatchedPulse>(std::move(ctx), params);
        },
        "pulse crossing an impedance-matched medium eps = mu = n(x) without reflection (exact solution)");
    InitialConditionRegistry::instance().add(
        "layered-pulse",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<LayeredPulse>(std::move(ctx), params);
        },
        "pulse in a periodic two-layer dielectric, every reflection summed (exact solution)");
    InitialConditionRegistry::instance().add(
        "layered-cavity",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<LayeredCavity>(std::move(ctx), params);
        },
        "standing wave in a conducting box half filled with a dielectric (exact solution)");
    InitialConditionRegistry::instance().add(
        "annulus-mode",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<AnnulusMode>(std::move(ctx), params);
        },
        "standing wave between conducting cylinders, on an annulus (exact solution)");
    PoissonBracketRegistry::instance().add(
        "lie-poisson",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<LiePoissonBracket>(std::move(ctx), b);
        },
        "momentum density m with every advected scalar form, optional Coriolis force (skew for every reconstruction)");
    PoissonBracketRegistry::instance().add(
        "curl-form",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<CurlFormBracket>(std::move(ctx), b);
        },
        "velocity v and densities on DecLib++'s TRiSK operators: energy-conserving PV flux, optional Coriolis force (2D, periodic)");
    HamiltonianRegistry::instance().add(
        "thermal-shallow-water",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<ThermalShallowWaterHamiltonian>(std::move(ctx), b, false);
        },
        "|m|^2/(2h) + hS/2 + S b in h and S (1D or 2D with lie-poisson, h|v|^2/2 in 2D with curl-form)");
    HamiltonianRegistry::instance().add(
        "moist-thermal-shallow-water",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<ThermalShallowWaterHamiltonian>(std::move(ctx), b, true);
        },
        "thermal-shallow-water plus the water densities Qv, Qc, Qr and the latent energy -L sum Qv");
    HamiltonianRegistry::instance().add(
        "compressible-euler",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<CompressibleEulerHamiltonian>(std::move(ctx), b);
        },
        "ideal gas |m|^2/(2 rho) + p/(gamma - 1) in rho and the entropy density s (with lie-poisson)");
    EntropyRegistry::instance().add(
        "total-entropy",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) { return std::make_unique<TotalEntropy>(std::move(ctx), b); },
        "S = integral s, the total of an entropy density");
    EntropyRegistry::instance().add(
        "moist-shallow-water",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<MoistShallowWaterEntropy>(std::move(ctx), b);
        },
        "entropy of moist thermal shallow water, largest on the saturation curve of Zerroukat and Allen");
    EntropyRegistry::instance().add(
        "shallow-water",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) { return std::make_unique<ShallowWaterEntropy>(std::move(ctx), b); },
        "S_tot = integral h eta(S / h), a concave function of the buoyancy, for thermal shallow water");
    MetricBracketRegistry::instance().add(
        "phase-change",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<PhaseChangeBracket>(std::move(ctx), b);
        },
        "condensation and evaporation of cloud and rain with latent heating of S (moist shallow water)");
    MetricBracketRegistry::instance().add(
        "shallow-water-viscosity",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<ShallowWaterViscosity>(std::move(ctx), b);
        },
        "shear and bulk viscosity of thermal shallow water with its heating of S, for curl-form and lie-poisson");
    MetricBracketRegistry::instance().add(
        "moist-diffusion",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<MoistDiffusionBracket>(std::move(ctx), b);
        },
        "heat conduction and diffusion of vapour in moist shallow water, for curl-form and lie-poisson");
    MetricBracketRegistry::instance().add(
        "viscous-regularization",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<ViscousRegularization>(std::move(ctx), b);
        },
        "Abgrall-Busto-Dumbser / Svärd viscous regularization: common diffusion of (rho, m, E) with a symmetric or full stress and optional heat flux (symmetric, positive, degenerate)");
    MetricBracketRegistry::instance().add(
        "second-order-regularization",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<FourthOrderRegularization>(std::move(ctx), b, 2);
        },
        "The same as fourth-order-regularization on first differences: diffusion with the heating that keeps the energy");
    MetricBracketRegistry::instance().add(
        "fourth-order-regularization",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<FourthOrderRegularization>(std::move(ctx), b);
        },
        "Hyperdiffusion of (rho, m, s), or of (h, m, S) and the water in shallow water, with the heating that keeps the energy, a rank-one mobility on second differences (symmetric, positive, degenerate; rectilinear meshes)");
    MetricBracketRegistry::instance().add(
        "entropy-dissipation",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<EntropyDissipation>(std::move(ctx), b);
        },
        "Rusanov dissipation in entropy variables on WENO-reconstructed jumps (conservative, degenerate)");
    ForcingRegistry::instance().add(
        "current",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<CurrentForcing>(std::move(ctx), b);
        },
        "external current density J of Ampere's law: D_t += -J, J = amplitude g(t) profile(x) direction");
    ForcingRegistry::instance().add(
        "rain-formation",
        [](std::shared_ptr<const DecContext> ctx, const Config& b) {
            return std::make_unique<RainFormation>(std::move(ctx), b);
        },
        "cloud above a threshold turns into rain at a fixed rate (conserves water, energy and entropy)");
    InitialConditionRegistry::instance().add(
        "double-vortex",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<DoubleVortex>(std::move(ctx), params);
        },
        "two balanced vortices in a doubly periodic box, with moist fields (2D shallow water)");
    InitialConditionRegistry::instance().add(
        "density-wave",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<DensityWave>(std::move(ctx), params);
        },
        "balanced density wave in a doubly periodic box (2D shallow water)");
    InitialConditionRegistry::instance().add(
        "shallow-water-gaussian",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<ShallowWaterGaussian>(std::move(ctx), params);
        },
        "fluid at rest with a Gaussian bump in depth and buoyancy (1D or 2D shallow water)");
    InitialConditionRegistry::instance().add(
        "zonal-flow",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<ZonalFlow>(std::move(ctx), params);
        },
        "zonal or diagonal jet in thermal geostrophic balance, f- or beta-plane (planar Williamson 2/5, Galewsky)");
    InitialConditionRegistry::instance().add(
        "lake-at-rest",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<LakeAtRest>(std::move(ctx), params);
        },
        "thermal-moist fluid at rest over topography, three exact steady variants (shallow water)");
    InitialConditionRegistry::instance().add(
        "geostrophic-adjustment",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<GeostrophicAdjustment>(std::move(ctx), params);
        },
        "Gaussian height anomaly released from rest on an f-plane, exact linear solution (2D shallow water)");
    InitialConditionRegistry::instance().add(
        "kelvin-wave",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<KelvinWave>(std::move(ctx), params);
        },
        "coastal Kelvin wave at a wall of a channel, exact linear solution (2D shallow water)");
    InitialConditionRegistry::instance().add(
        "geostrophic-gyre",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<GeostrophicGyre>(std::move(ctx), params);
        },
        "steady gyre in geostrophic balance in a basin with walls, exact linear solution (2D shallow water)");
    InitialConditionRegistry::instance().add(
        "buoyancy-patch",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<BuoyancyPatch>(std::move(ctx), params);
        },
        "disc of other buoyancy carried by a uniform flow at uniform pressure, exact solution (1D/2D shallow water)");
    InitialConditionRegistry::instance().add(
        "thermal-vortex",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<ThermalVortex>(std::move(ctx), params);
        },
        "round vortex at uniform depth held by its buoyancy, steady or moving, or perturbed and unstable (2D shallow water)");
    InitialConditionRegistry::instance().add(
        "riemann",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<RiemannProblem>(std::move(ctx), params);
        },
        "planar Riemann problem: left and right states {rho, u, p} split at x0 (compressible Euler)");
    InitialConditionRegistry::instance().add(
        "riemann-2d",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<RiemannProblem2D>(std::move(ctx), params);
        },
        "four constant quadrants ne, nw, sw, se {rho, u, v, p}: the Lax-Liu configurations (compressible Euler, 2D)");
    InitialConditionRegistry::instance().add(
        "entropy-wave",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<EntropyWave>(std::move(ctx), params);
        },
        "density wave advected at constant pressure and velocity (compressible Euler, exact solution)");
    InitialConditionRegistry::instance().add(
        "acoustic-wave",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<AcousticWave>(std::move(ctx), params);
        },
        "small right-going sound wave (compressible Euler, linear solution)");
    InitialConditionRegistry::instance().add(
        "isentropic-vortex",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<IsentropicVortex>(std::move(ctx), params);
        },
        "translating isentropic vortex in a doubly periodic box (compressible Euler, 2D, exact solution)");
    InitialConditionRegistry::instance().add(
        "piecewise",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<PiecewiseProblem>(std::move(ctx), params);
        },
        "planar piecewise-constant states {rho, u, p} with optional density waves (compressible Euler)");
    InitialConditionRegistry::instance().add(
        "simple-wave",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<SimpleWave>(std::move(ctx), params);
        },
        "right-moving isentropic simple wave of an ideal gas (compressible Euler, exact before it steepens)");
    InitialConditionRegistry::instance().add(
        "uniform",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<UniformState>(std::move(ctx), params);
        },
        "one constant state {rho, u, v, w, p} everywhere (compressible Euler, exact solution)");
    InitialConditionRegistry::instance().add(
        "oblique-shock",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<ObliqueShock>(std::move(ctx), params);
        },
        "planar ideal-gas shock at an angle to the x axis, defined at every time (double Mach reflection, 2D/3D)");
    InitialConditionRegistry::instance().add(
        "noh",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<NohProblem>(std::move(ctx), params);
        },
        "Noh's implosion, planar/cylindrical/spherical by dimension (compressible Euler, exact solution)");
    InitialConditionRegistry::instance().add(
        "sedov",
        [](std::shared_ptr<const DecContext> ctx, const Config& params) {
            return std::make_unique<SedovBlast>(std::move(ctx), params);
        },
        "Sedov's point blast as a hot ball in gas at rest (compressible Euler)");
    register_builtin_integrators();
}

std::string describe_components()
{
    std::ostringstream out;
    auto section = [&out](const char* title, const auto& entries) {
        out << title << ":\n";
        for (const auto& [name, e] : entries) out << "  " << name << ": " << e.description << "\n";
    };
    section("model.type", SystemRegistry::instance().entries());
    section("model.poisson_brackets[].type", PoissonBracketRegistry::instance().entries());
    section("model.metric_brackets[].type", MetricBracketRegistry::instance().entries());
    section("model.hamiltonian.type", HamiltonianRegistry::instance().entries());
    section("model.entropy.type", EntropyRegistry::instance().entries());
    section("model.forcings[].type", ForcingRegistry::instance().entries());
    section("initial-conditions.name", InitialConditionRegistry::instance().entries());
    section("timestepping.method", IntegratorRegistry::instance().entries());
    out << "scalar profile shapes:\n";
    for (const auto& s : scalar_field_shapes()) out << "  " << s << "\n";
    out << "prescribed-advection velocities (model.velocity.type):\n";
    for (const auto& s : velocity_field_names()) out << "  " << s << "\n";
    return out.str();
}

} // namespace gemina
