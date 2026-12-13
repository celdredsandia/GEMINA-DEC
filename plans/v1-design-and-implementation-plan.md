# GEMINA-DEC v1 design and implementation plan

Dec 4, 2026 · Chris Eldred · exported from the [Claude Doc](https://claude.ai/artifact/NPbkEoyr91eUtHxEpB9Xrw) on 2026-12-11

GEMINA-DEC v1 is a C++20 application layer on DecLib++ that assembles metriplectic models from YAML-selected Poisson brackets, metric brackets, variable sets, Hamiltonians and entropies, following DIMSWE's object model but with every operator built from DEC primitives so that antisymmetry, symmetry and degeneracy hold exactly at the discrete level. Differentiability and neural augmentation are out of scope for v1, but the interfaces leave room for them.

## What we build on

GEMINA-DEC keeps DIMSWE's object model almost unchanged and swaps the Firedrake/UFL discretization layer for DecLib++. The DecLib referred to here is [celdredsandia/DecLib](https://github.com/celdredsandia/DecLib) (DecLib++, C++20 on PETSc DMStag and Kokkos). The older Python [sandialabs/DecLib](https://github.com/sandialabs/DecLib) and its `AdvDen` prototype (1D CF/LP advected densities with WENO reconstructions) are reference material only.

### DIMSWE ideas we keep

| DIMSWE concept | Where it lives | GEMINA-DEC counterpart |
| --- | --- | --- |
| `OperatorBase` with `BracketBase`, `FunctionalBase`, `ForcingBase` | `dimswe/operators.py` | Same three roles as abstract C++ classes |
| `FormVariable` (name, form type, role momentum/active/inactive, `dfdx_name`, `dsdx_name`) and `FormVariableSet` | `dimswe/variables.py` | `StateVariable` and `VariableSet`, with a DecLib++ `FormType` instead of an FE space |
| CF and LP brackets sharing an `AdvectedQuantitiesBracket` base (transport + diamond terms per advected quantity) | `dimswe/poisson_brackets.py` | Same split, written with DecLib++ interior products and their pairing adjoints |
| Hamiltonian computes functional derivatives as auxiliary variables (`F`, `u`, `B_h`, ...) | `dimswe/hamiltonians.py` | `Hamiltonian::gradient` fills a `MultiForm` of derivatives in the dual spaces |
| `MetriplecticDynamics`: lists of Poisson brackets, metric brackets, one Hamiltonian, one entropy, forcings; RHS = sum of bracket RHS | `dimswe/dynamics.py` | `MetriplecticSystem` with the same lists |
| Pluggable thermodynamics (`idealgas-entropy`, `idealgas-pottemp`) | `dimswe/hamiltonians.py` | `Thermodynamics` strategy objects |
| `GeneralRK` from a Butcher tableau, `LieSplit` composition by term groups | `dimswe/timestepping.py` | `ButcherRK` and `SplitIntegrator` |
| YAML sections `mesh`, `model`, `spatial-discretization`, `timestepping`, `initial-conditions`, `output` | `*.cfg` | Same sections, with `model` reorganized (see the schema section) |
| `generate_cfgs.py` (grid, tied sets, random specs, `refinement_scaling`), `run_batch.py` (manifest, MPI-aware, provenance) | `workflows/` | Ported nearly verbatim as Python tooling |

### DIMSWE pain points we fix up front

- Model assembly is a hand-written `if/elif` over `poisson_bracket` x `hamiltonian` in `MetriplecticModel.__init__`. GEMINA-DEC uses registries and declarative compatibility checks instead.
- Metric brackets, entropies, Maxwell, compressible Euler and MHD exist only as stubs or commented code. They are first-class here.
- The Coriolis term is hard-wired to 2D. Here it is a rotation 2-form valid in 2D and 3D.
- Brackets read the global parameter dict. Here each component receives only its own typed config block.

### DecLib++ capabilities we rely on

- Straight and twisted forms of every degree in 1D, 2D and 3D on DMStag, either `GridMapping`, periodic or bounded.
- Exterior derivative, diagonal Hodge star, topological pairing, pairing adjoints, codifferential, mass, Hodge Laplacian, essential BCs, boundary spaces and boundary pairings (exact summation by parts).
- Cotangent- and tangent-valued forms with a trivial connection, so d acts componentwise.
- The extrusion interior product (centered, upwind, WENO3, WENO5, with sign or smooth upwind switches), its exact pairing adjoint, and Cartan Lie derivatives with `LieOptions`: the adjoint fiber term for momentum (`LieFiber::Adjoint`), the density-weighted velocity `F / rho_bar` (`DensityWeightedVelocity`, face density of order 2 or 4), and the advected density. `VelocityGradient` on periodic and bounded grids. `SkewLieDerivative`, the energy-conserving split form with SAT or strong inflow.
- Functionals with gradients in the dual space; composed operators (`Expr`, `ComposedOperator`) with exact or approximate Jacobians and adjoints by reverse sweeps; pointwise algebra (`PointwiseMap`, `declib::pointwise`); `MultiFormSpace`, `MultiForm` and `MultiOperator`; `LinearProblem`/`LinearSolver` on KSP and `NonlinearProblem`/`NonlinearSolver` on SNES.
- HDF5 checkpoints, XDMF, and Python post-processing (`declib.post`).
- Material Hodge stars (`Material`, `MaterialSet`): diagonal stars weighted by a positive scalar or diagonal-tensor coefficient, with the weighted codifferential, Hodge Laplacian and mass.
- Inflow data on bounded grids: exterior values (`set_exterior_values`) read on the upwind side of faces, for forms hosted on either complex.

As of DecLib++ main `e844797` (2026-12-05) only two things the plan touches are missing: the PV and KE wedge products, which CF needs, and rectilinear geometry, which no v1 model needs. Both are in later DecLib++ pushes; see the DecLib++ section near the end.

## Architecture

GEMINA-DEC is a C++20 library plus one driver executable, layered on DecLib++, with Python workflow tooling on top. The [GEMINA-DEC repository](https://github.com/celdredsandia/GEMINA-DEC) holds only an initial commit with a C++/CMake `.gitignore`, so the layout below is greenfield.

*(Diagram not exported: GEMINA-DEC layers · 7 levels, the model layer is the new work; see the [Claude Doc](https://claude.ai/artifact/NPbkEoyr91eUtHxEpB9Xrw).)*

The shaded bottom layers are existing dependencies; everything from the discrete layer up is built in this project.

### Repository layout

```
GEMINA-DEC/
  CMakeLists.txt            find_package(DecLib) -> DecLib::declib (brings PETSc, Kokkos, MPI); yaml-cpp
  include/gemina/
    core/                   config, registry, logging, errors
    discrete/               DecContext, MultiForm adapters, averaging and pointwise kernels, transport
    variables/              StateVariable, VariableSet, builders
    brackets/               poisson/{curl_form, lie_poisson, born_infeld}.hpp, metric/{onsager, viscous_regularization}.hpp
    functionals/            hamiltonians/{maxwell, thermal_shallow_water, compressible_euler, mhd}.hpp, entropies, thermodynamics
    system/                 MetriplecticSystem, ModelBuilder, Forcing, forcings/three_way_physics
    time/                   ButcherRK, tableaux, Leapfrog, StormerVerlet, Composition, StaggeredAB, ModifiedEquationLeapfrog, EnergyConserving, Split
    ic/                     InitialCondition and catalogue, exact solutions
    io/                     output writers, statistics, diagnostics
  src/                      implementations mirroring include/
  apps/gemina-run.cpp       driver
  tests/                    GoogleTest unit and integration suites, CTest on 1, 2, 4 ranks
  configs/                  example YAML per system and IC
  workflows/                Python: sweeps, batch runs, convergence, comparison, plotting
  docs/                     Sphinx + Breathe (theory, user guide, API), as in DecLib++
  AGENTS.md, TODO.md        same conventions as DecLib++
```

The existing `.gitignore` ignores every file named `Makefile`, which would also hide a Sphinx `docs/Makefile`; that line should become `/build*/Makefile` or similar when the docs land.

## Core classes

A model is the tuple (variable set, Poisson brackets, metric brackets, Hamiltonian, entropy), as in DIMSWE. The semi-discrete system is always

```latex
\dot x = \sum_i J_i(x)\,\frac{\delta H}{\delta x} + \sum_j M_j\!\left(x; \frac{\delta H}{\delta x}\right)\frac{\delta S}{\delta x}, \qquad J_i\,\frac{\delta S}{\delta x} = 0, \quad M_j\,\frac{\delta H}{\delta x} = 0
```

Every bracket is built only from DecLib++ primitives (d, diagonal star, pairing, interior product and their pairing adjoints) plus pointwise products of collocated values, and for CF the PV and KE wedge products DecLib++ will add. That makes antisymmetry, symmetry, positivity and degeneracy hold to round-off, independent of resolution.

### Design rules

1. Functional derivatives live in dual spaces (`FormSpace::dual_space()`), so a bracket is a pairing of two dual-space forms and needs no mass matrix. With diagonal stars every tendency is explicit: no linear solves in an RK stage.
2. Every upwinded or WENO operator inside a bracket is applied as a bilinear form whose stencil weights are frozen from the state (the transporting velocity, the advected field), never from the test arguments. Antisymmetry then holds exactly, as with DIMSWE's `TransportVelocity.from_field(test, upwind=u)`.
3. Diamond terms are computed as the exact pairing adjoint of the same discrete Lie derivative that transports the quantity. This is what gives exact energy conservation for arbitrary advected forms.
4. Metric brackets degenerate on H algebraically (the thermodynamic force of H is identically zero), not through discrete calculus identities. This keeps degeneracy exact on any grid and makes the metriplectic energy-conserving integrator straightforward.
5. Components never read the global config. Each factory receives its own YAML block and a `ModelContext`.
6. Bracket actions are written as DecLib++ composed operators (`Expr` graphs) wherever possible, so Jacobians, Jacobian-vector products and adjoints for the energy-conserving integrator's Newton solve and for the tests come from DecLib++'s capability contract, not hand-written code.

### Interfaces (sketch, C++20)

```cpp
namespace gemina {

enum class Role { Momentum, Active, Inactive, Field };   // Field = Maxwell D, B

struct StateVariable {
  std::string name;            // "v", "m", "h", "S", "B", "D"
  declib::FormType type;       // degree, orientation, bundle
  Role role;
  std::string dH_name;         // "F", "u", "B_h", "E"  (empty for inactive)
  std::string dS_name;         // optional
};

// Ordered collection of named Forms backed by one PETSc Vec (VecNest or DMComposite),
// so integrators and SNES see a single vector.
using State = declib::MultiForm;     // primal spaces (DecLib++ MultiForm)
using Gradient = declib::MultiForm;  // dual spaces of the state

class VariableSet {
 public:
  const StateVariable& momentum() const;
  std::span<const StateVariable> active() const, inactive() const;
  declib::SpacePtr space(std::string_view name) const;
  declib::SpacePtr dual_space(std::string_view name) const;
  virtual void total_density(const State&, declib::Form& rho) const;   // h for SW, rho for CE
  State make_state() const; Gradient make_gradient() const;
};

class Functional {                 // Hamiltonians and entropies
 public:
  virtual Real value(const State&) const = 0;
  virtual void gradient(const State&, Gradient& g) const = 0;
  virtual void discrete_gradient(const State& x0, const State& x1, Gradient& g) const; // s = 1 hook, AVF default
  virtual int polynomial_degree() const { return -1; }   // -1 = not polynomial; drives quadrature_points: auto
  virtual std::vector<std::string> required_variables() const = 0;
};
class Hamiltonian : public Functional { virtual Real max_wavespeed(const State&) const; };
class Entropy     : public Functional {};

class Bracket {
 public:
  virtual std::vector<VariableRequirement> requirements() const = 0; // checked at build
  virtual void prepare(const State& x, const Gradient& dH) {}        // aux fields: q, rho_bar, weights
  virtual Real bilinear(const State& x, const Gradient& a, const Gradient& b) const = 0;
};
class PoissonBracket : public Bracket {
  virtual void apply(const State& x, const Gradient& dH, State& xdot) const = 0;    // xdot += J dH
};
class MetricBracket : public Bracket {
  virtual void apply(const State& x, const Gradient& dH, const Gradient& dS,
                     State& xdot) const = 0;                                         // xdot += M(dH) dS
};

class MetriplecticSystem {          // DIMSWE MetriplecticDynamics
 public:
  void rhs(Real t, const State& x, State& xdot, TermSet terms = TermSet::all()) const;
  void rhs_frozen(const State& xbar, const Gradient& dHbar, const Gradient& dSbar, State& xdot) const; // for EC
  Real energy(const State&) const; Real entropy(const State&) const;
  const VariableSet& variables() const;
 private:
  std::shared_ptr<VariableSet> vars_;
  std::vector<std::shared_ptr<PoissonBracket>> poisson_;
  std::vector<std::shared_ptr<MetricBracket>> metric_;
  std::shared_ptr<Hamiltonian> H_; std::shared_ptr<Entropy> S_;
  std::vector<std::shared_ptr<Forcing>> forcings_;   // outside the bracket structure (ThreeWayPhysics in v1)
};
}
```

### Model assembly

`ModelBuilder` replaces DIMSWE's `if/elif` chain with registries keyed by the YAML `type` strings.

1. Build the `DecContext`: topology, geometry, grid mapping, and an operator cache so each d, star or interior product is built once.
2. Ask the first Poisson bracket for its momentum variable (CF gives `v`, LP gives `m`, Born-Infeld gives `D` and `B`).
3. Ask the Hamiltonian for its active quantities (TSWE: `h`, `S`; CE: `rho`, `s`; MHD adds `B`), and add YAML tracers as inactive quantities with their own degree and orientation.
4. Check every component's `requirements()` against the assembled `VariableSet` and fail with a message naming the mismatch, for example "born-infeld needs dim 3, mesh has dim 2".
5. Build `MetriplecticSystem`, the initial condition, the integrator and the output writers.

### Forcings outside the bracket structure

Physics that is not metriplectic adds to the right-hand side through `Forcing` classes, as in DIMSWE's `ForcingBase`. v1 ships one, `ThreeWayPhysics` for moist thermal shallow water, ported from DIMSWE's `physics.py` (condensation, evaporation and precipitation exchanging `q_v`, `q_c`, `q_r` and coupling to `h` and `S`, with parameters `gamma_r`, `qprecip`, `L`).

```cpp
class Forcing {
 public:
  virtual std::string name() const = 0;                 // key used in term groups, e.g. "threewayphysics"
  virtual std::vector<std::string> required_variables() const = 0;
  virtual void apply(Real t, const State& x, const Gradient& dH, State& xdot) const = 0;  // xdot += f(x)
  virtual void statistics(const State& x, StatsRow& row) const {}  // e.g. water conservation, latent heating
};
```

- Forcings are listed under `model.forcings` in YAML and selected by name in term groups, so `rhs(t, x, xdot, terms)` can evaluate the brackets only, a forcing only, or everything.
- They break the bracket guarantees by design: the statistics writer reports the forcing's contribution to energy and entropy separately, so the bracket part can still be checked for exact conservation.
- With the energy-conserving integrator, forcings are combined by splitting (`SplitIntegrator`, below), mirroring DIMSWE's `LieSplit` with `termlist` and `subcycle_list`.

## DEC placement of variables

Fluids use DecLib++'s `twisted_on_primal()` mapping: mass sits on primal cells and fluxes on primal faces, the C-grid/TRiSK layout, so walls are primal faces and mass fluxes through them are explicit. Maxwell defaults to `straight_on_primal()`, which reproduces the Yee layout. Chris confirmed both choices on 2026-12-04; they stay selectable per run (`mesh.grid_mapping`).

| Variable | Bracket | DEC type | Storage under default mapping | Dual (derivative) type | Derivative |
| --- | --- | --- | --- | --- | --- |
| Velocity `v` | CF | straight scalar 1-form | dual edges, crossing primal faces | twisted (n-1)-form | mass flux `F` |
| Momentum `m` | LP | twisted cotangent-valued n-form | primal cells | straight tangent-valued 0-form | velocity `u` (collocated with `m`) |
| Densities `h`, `rho`, `S`, `s`, moisture | CF, LP | twisted scalar n-form | primal cells | straight 0-form | Bernoulli-type `B_a` |
| Scalar tracer (mixing ratio) | CF, LP | straight 0-form | dual vertices (primal cell centres) | twisted n-form | `B_a` |
| Magnetic field `B` (MHD) | CF, LP | straight 2-form | dual faces (primal edges in 3D) | twisted (n-2)-form | `H_B` |
| Coriolis `f` | CF, LP | straight 2-form (2 Omega) | dual faces | fixed field | none |
| Electric displacement `D` | Born-Infeld | twisted 2-form | primal faces | straight 1-form | `E` (dual edges, collocated with `D`) |
| Magnetic flux `B` (Maxwell) | Born-Infeld | straight 2-form | dual faces | twisted 1-form | `H` (primal edges, collocated with `B`) |

Consequences worth noting:

- In CF, `v` and `F` share storage edge by edge, so `F = star(rho_bar v)` is a diagonal operation once `rho` is averaged to faces.
- In LP, `m`, `u`, `rho` and the Coriolis vector are collocated at cell centres, so `u = m / rho` and the Coriolis term `rho (2 Omega x u)` are pointwise and exactly antisymmetric. The coupling between cells comes only from the transport and diamond terms.
- Mass is a twisted n-form updated by `d` of a flux, so total mass of every density is conserved to round-off in both brackets.
- In MHD, `B` evolves by `d i_u B`, so `dB = 0` holds to round-off whenever it holds initially.

## Brackets

Four brackets ship in v1 (Navier-Stokes-Fourier is deferred). CF and LP share an `AdvectedQuantitiesBracket` base that loops over the variable set's advected quantities, exactly as DIMSWE does, so any form degree and orientation can be advected without new bracket code.

| Bracket | YAML `type` | Kind | Dimensions | Coriolis | Exactness guaranteed |
| --- | --- | --- | --- | --- | --- |
| Curl form | `curl-form` | Poisson | 1D, 2D, 3D | 2D, 3D | antisymmetry, mass, energy (with EC integrator) |
| Lie-Poisson | `lie-poisson` | Poisson | 1D, 2D, 3D | 2D, 3D | antisymmetry, mass, energy (with EC integrator) |
| Born-Infeld | `born-infeld` | Poisson | 3D | none | antisymmetry, div D and div B |
| Thermodynamically compatible viscous regularization (Guermond-Popov style) | `viscous-regularization` | metric | 1D, 2D, 3D | none | symmetry, positivity, degeneracy, entropy growth |
| Navier-Stokes-Fourier | `navier-stokes-fourier` | metric | deferred after v1 | none | reuses the metric template and symmetric gradient |

### Shared transport and diamond terms (CF and LP)

For every advected quantity `a` with transporting vector field `X`:

- Transport: `a_t += -L_X a`, with `L_X = d i_X + i_X d` from DecLib++ (`lie_derivative` or `LieDerivative` for WENO). For a top form this is `-d i_X a`, a flux divergence.
- Diamond (active quantities only): the momentum tendency is the pairing adjoint of the map `W -> L_W a` evaluated on `B_a`, with the reconstruction weights frozen at the current `(X, a)`. Pairing it with `X` reproduces `<B_a, L_X a>` exactly, so the transport and diamond contributions to dH/dt cancel to round-off.
- Schemes are per quantity in YAML (`centered`, `upwind`, `weno3`, `weno5`, velocity order 2/4/6), fixing DIMSWE's single global `alpha_s`.

### 1. Curl form (CF)

- State `(v, a_1, ...)`. `F = dH/dv` is a twisted (n-1)-form flux; the transport velocity is `X = F / rho_bar`, from DecLib++'s `DensityWeightedVelocity` (`LieOptions::density`, face density of order 2 or 4). Densities are transported with `LieOptions::advected_density`, so the centered scheme gives exactly `dF` for rho, and the Jacobians differentiate through `rho_bar`.
- Vorticity term (2D, 3D): `v_t += -Q(omega + f) X`, with `omega = d v` a straight 2-form and `f` the Coriolis 2-form. `Q(q)` is the antisymmetrised interior product `1/2 (K_q - K_q^dagger)`, where `K_q` is the linear map `X -> i_X q`. It is antisymmetric for any `q`, so energy conservation does not depend on how `q` is reconstructed (centered, APVM-like upwind, WENO).
- An optional potential-vorticity variant solves `rho_v q = omega + f` at vertices (diagonal, no solve), mirroring DIMSWE's `upwind_v: false`. It needs the PV wedge from DecLib++'s later push.
- 1D has no vorticity term; CF reduces to transport plus diamond terms.
- Coriolis: 2D takes `f(x, y)` (f-plane, beta-plane, function); 3D takes a constant rotation vector Omega, giving `f = 2 Omega` as a straight 2-form. Walls: `F . n = 0` and `v . n` as essential conditions through DecLib++ `with_essential`.

CF depends on two products DecLib++ does not have yet: the KE wedge in K = 1/2 \<v, star(rho\_bar v)> (rho with v and star v) and the PV wedge (q with F). They come with the joint wedge design in a later DecLib++ push, so CF moves to the last model phase of the roadmap, after compressible Euler and MHD on LP. Until the wedges land, the absolute-vorticity form i\_X(omega + f) with X = F / rho\_bar and the face-density kinetic energy need no wedge and serve as the reference for CF property tests.

### 2. Lie-Poisson (LP)

- State `(m, a_1, ...)`. `u = dH/dm` is a straight tangent-valued 0-form collocated with `m` at primal cell centres under the default mapping.
- Momentum self-advection splits the Lie derivative of the covector-valued volume form into the componentwise transport `T_u m = d i_u m` (DecLib++ interior product on the cotangent-valued n-form space, any reconstruction) and a fiber term built as its adjoint: `<a, F_b m> = -<b, T_a m>`. Then `<a, L_b m> = <a, T_b m> - <b, T_a m>` is skew by construction, so `<u, L_u m> = 0` exactly, with no separate skew-symmetrization and no `VelocityGradient`.
- DecLib++ now ships this term as LieDerivative with LieOptions::fiber = LieFiber::Adjoint, on periodic grids and on bounded grids for primal-hosted forms with second-order velocity interpolation, which covers m under twisted\_on\_primal. `F_u` is the pairing adjoint of the map `a -> d i_a m`, linear in the vector field with reconstruction weights frozen at the state. It is the same frozen-weight vector-field linearization the diamond terms need, so the momentum term is effectively the diamond term of `m` with itself.
- Densities use the vector representation of `u` directly in `InteriorProduct`; the diamond term lands in the cotangent-valued n-form space with no extra interpolation.
- Coriolis: `m_t += -rho (2 Omega x u)` pointwise at cell centres in 3D, `-rho f u_perp` in 2D, exactly antisymmetric.
- Both momentum-advection options are provided, selected by `momentum_advection` in the bracket's YAML block:
  - `adjoint-fiber` (default): the construction above. Skew by construction, no `VelocityGradient`, and DecLib++ supports it on bounded grids (velocity\_order 2 there).
  - `velocity-gradient`: DecLib++'s `LieDerivative` on cotangent bundles (fiber term `+G^T m` from `VelocityGradient`), applied as the antisymmetrised bilinear form `1/2 (K_m - K_m^dagger)` so energy is still conserved exactly. `VelocityGradient` now has one-sided stencils at non-periodic boundaries, so this option also runs on open domains (second-order fiber term).
  - The two should agree to the scheme's order on periodic grids, which gives a cross-check test, and a sweep `variant` compares them.

### 3. Born-Infeld

- State `(D, B)` with `E = dH/dD` (straight 1-form) and `H = dH/dB` (twisted 1-form). The bracket is `{A, G} = <dA/dD, d (dG/dB)> - <dG/dD, d (dA/dB)>`, giving `D_t = d H` and `B_t = -d E`.
- It is Hamiltonian-agnostic: linear Maxwell, a linear medium with `epsilon(x)`, `mu(x)`, or nonlinear Born-Infeld electrodynamics all use the same bracket.
- `d d = 0` keeps `dD` (charge) and `dB` fixed to round-off. Walls are perfect electric conductors via essential conditions on the tangential `E`.
- 3D only in v1; 1D and 2D TE/TM reductions are a small add-on if wanted.

### 4. Thermodynamically compatible viscous regularization (Guermond-Popov style)

The regularization follows Guermond and Popov's viscous regularization of the Euler equations, rewritten for the prognostic variables mass density, momentum (or velocity) and entropy density instead of total energy density. It is written as a metric bracket in Onsager form, a sum of dissipative channels, each a thermodynamic force `Phi_k(A)` and a positive coefficient operator `L_k(x)`:

```latex
(A, G) = \sum_k \big\langle \Phi_k(A),\, L_k(x)\, \Phi_k(G) \big\rangle, \qquad \Phi_k(H) \equiv 0
```

- Mass channel (Guermond-Popov's mass diffusion `kappa grad rho`): `Phi(A) = d(a_rho) - avg(a_s / T) d(B_rho)`, with `L = kappa / T` through a DecLib++ Material Hodge star. It also yields the `kappa grad rho (x) u` momentum flux of Guermond-Popov through the kinetic part of `B_rho`.
- Momentum channel (Guermond-Popov's `rho nu grad^s u`): `Phi(A) = grad^s(w_A) - avg(a_s / T) grad^s(u)`, where `w_A` is the velocity-like part of `dA` (`u_A` for LP, the cell proxy of `F_A / rho_bar` for CF) and `grad^s` is the symmetric velocity gradient, `L = rho nu / T`.
- Entropy channel (div(epsilon grad s)): Phi(A) = T d(a\_s / T), which is zero for A = H. The coefficient is L = epsilon T (ds/dT)\_rho = epsilon rho c\_v > 0, so the induced entropy flux is epsilon (ds/dT)\_rho grad T. That equals epsilon grad s up to the (ds/drho) grad rho part, which the mass channel carries. A literal flux epsilon grad s is not guaranteed to produce entropy (its production is proportional to grad T . grad s), so the compatible form is the default; a plain epsilon grad s option can be added for comparison.
- Entropy density is the receiver: the dissipated kinetic and chemical energy appears as `T`-weighted entropy production, so total energy is conserved exactly and `(S, S) >= 0` whenever `T > 0`.
- Degeneracy is algebraic: for `A = H`, `a_s / T = 1` pointwise, so every force vanishes whatever averaging is used. This carries over to the metriplectic energy-conserving integrator.
- Symmetric gradient: `grad^s u = 1/2 (G + G^T)` with `G` from DecLib++'s `VelocityGradient` at cell centres, which has one-sided stencils at non-periodic boundaries. For CF the velocity is first reconstructed to cell centres (`ProxyReconstruction`).

Coefficients, selected per run:

| `coefficient.type` | `nu`, `kappa` | Notes |
| --- | --- | --- |
| `wavespeed` | `c_max h lambda_max` per cell, `lambda_max` from `Hamiltonian::max_wavespeed` | first-order, robust |
| `entropy-viscosity` | `min(c_max h lambda_max, c_E h^2 R_E / n_E)`; the residual `R_E` and normalization `n_E` are a pluggable strategy, form to be decided | high-order in smooth regions; `R_E` from the previous step or stage, frozen while the bracket is applied |
| `constant` | user value | for tests |

The same coefficient type sets kappa, nu and epsilon, each with its own multiplier. Coefficients are frozen during a bracket application, so symmetry, positivity and degeneracy hold regardless of how they are computed. The bracket applies to CE, MHD and TSWE (with `S` as entropy).

### Navier-Stokes-Fourier (deferred)

Dropped from v1. When it returns, it is the same template with physical `mu`, `zeta` and a Fourier heat channel `Phi(A) = T d(a_s / T)`, reusing the symmetric gradient built for item 4.

### Boundary conditions

v1 supports four boundary types per face (`mesh.boundaries`), built on DecLib++ essential conditions and boundary spaces:

| Type | Imposed | Bracket structure kept |
| --- | --- | --- |
| `periodic` | topology | everything |
| `slip-wall` | `F . n = 0` (CF), zero normal momentum flux (LP), PEC for Maxwell | antisymmetry and energy conservation, exact |
| `transmissive` (outflow) | exterior values set each stage to the zero-gradient extrapolation of the interior state; DecLib++ reconstructs outflow faces from inside, and where the flow reverses the extrapolated state acts as inflow data | conservation up to boundary fluxes, which statistics record |
| `inflow` | boundary state supplied by the initial condition (`InitialCondition::boundary_state(x, t)`, time-dependent or fixed per problem), written into DecLib++ exterior values; upwind fluxes enter the domain | conservation up to boundary fluxes |

Open boundaries enter as natural boundary terms in the transport and diamond operators (DIMSWE's `boundary_state` and `wall_terms` pattern), so the interior operators are unchanged. The energy budget becomes `dH/dt = boundary flux`, checked to round-off against the recorded boundary fluxes, as DIMSWE's advection statistics do.

Accuracy at open boundaries depends on where a form lives. Under twisted\_on\_primal the densities and LP's m and u are primal-hosted and keep the scheme's boundary closure. Straight forms (CF's v and vorticity, mixing-ratio tracers, MHD's B) are dual-hosted, and DecLib++ closes their cut boundary cells with first-order boundary fluxes. That is one more reason Riemann problems run on LP first.

## Systems: Hamiltonians and variable sets

Each Hamiltonian declares its active quantities and works with whichever momentum variable the bracket supplies, so one Hamiltonian class serves CF and LP. Kinetic energy is the only part that differs: `K = 1/2 <v, star(rho_bar v)>` for CF (built on DecLib++'s KE wedge once it lands) and `K = 1/2 <m, m / rho>` (pointwise, no wedge) for LP. Thermodynamics is a strategy object (`ideal-gas` with entropy density, `ideal-gas-pottemp`, `stiffened-gas` later), as in DIMSWE's `IdealGasThermo_*`.

| System | YAML `hamiltonian.type` | Brackets | Active variables (beyond momentum) | Energy | Key derivatives | Entropy |
| --- | --- | --- | --- | --- | --- | --- |
| Maxwell | `maxwell` (`born-infeld-nonlinear` optional) | born-infeld | `D`, `B` | `1/2 <D, eps^-1 D> + 1/2 <B, mu^-1 B>` | `E = eps^-1 star D`, `H = mu^-1 star B` | none |
| Thermal shallow water | `thermal-shallow-water` | CF, LP | `h`, `S` (buoyancy density `S = h b`) | `K + <S, h/2 + b_topo>` | `B_h = v.v/2 + S/2` (CF), `B_S = h/2 + b_topo` | `S` acts as entropy for metric brackets |
| Moist thermal shallow water | `moist-thermal-shallow-water` | CF, LP | `h`, `S`; `q_v`, `q_c`, `q_r` inactive (DIMSWE convention) | same as TSWE | same as TSWE | as TSWE |
| Compressible Euler | `compressible-euler` | CF, LP | `rho`, `s` (entropy density) | `K + <rho, U(rho, s/rho)> + <rho, Phi_geo>` | `B_rho = mu_chem + Phi_geo` (+ `v.v/2` in CF), `T = dU/ds` | `S = <1, s>` |
| Ideal MHD | `mhd` | CF, LP | `rho`, `s`, `B` (straight 2-form) | Euler energy `+ 1/(2 mu0) <B, star B>` | Euler derivatives `+ H_B = star B / mu0` | `S = <1, s>` |

### Notes per system

- Maxwell: `eps` and `mu` may be fields (linear media), built as DecLib++ Material Hodge stars with scalar or diagonal-tensor coefficients. Leapfrog and Stormer-Verlet require a separable Hamiltonian `H(D) + H(B)`, which linear Maxwell satisfies; the config validator enforces this.
- TSWE: bottom topography is a straight 0-form field owned by the Hamiltonian, as in DIMSWE. The exact energy expression is ported from `ThermalShallowWater_Hamiltonian_CF/_LP`.
- Moist TSWE: v1 follows DIMSWE, moisture as passive densities with the TSWE Hamiltonian. Coupling comes from the \`ThreeWayPhysics\` forcing (see Core classes), not from the Hamiltonian.
- Compressible Euler: pointwise thermodynamics (`exp`, `pow`) on cell values uses DecLib++'s pointwise algebra (PointwiseMap, declib::pointwise), whose exact diagonal Jacobians feed Newton in the energy-conserving integrator. Positivity of `rho` and `T` is checked as a diagnostic, not enforced.
- MHD: `B` enters the advected-quantities loop as an active straight 2-form, so the Lorentz force is the diamond term `H_B diamond B` with no MHD-specific bracket. Hall or resistive terms are outside v1 (resistivity would be another metric channel).
- Charged-fluid coupling (Euler-Maxwell) needs a coupling bracket between LP and Born-Infeld; the multi-bracket list supports it, but it is not planned for v1.

### Diagnostics each system registers

| System | Statistics written every `stats_every` steps |
| --- | --- |
| Maxwell | energy, \`max |
| (Moist) TSWE | energy, mass of each density, total vorticity, potential enstrophy (CF), min/max `h` |
| Compressible Euler | energy, mass, momentum, total entropy, min `rho`, min `T` |
| MHD | Euler set plus magnetic energy, \`max |

## Model YAML schema

The top-level sections match DIMSWE so existing habits and workflow tooling carry over. The `model` section changes: brackets are lists of typed blocks, each component carries its own parameters, and tracers declare their form type. `gemina-run --print-schema` emits the full schema (generated from the registries) and `--validate` checks a file without running it.

| Section | Purpose | Main keys |
| --- | --- | --- |
| `mesh` | DecLib++ topology, geometry, mapping | `dim`, `cells`, `lengths`, `origin`, `periodic`, `boundaries`, `grid_mapping` |
| `model` | the metriplectic model | `poisson_brackets`, `metric_brackets`, `hamiltonian`, `entropy`, `variables` |
| `initial-conditions` | IC name and parameters | `name`, `params` |
| `timestepping` | integrator and step control | `method`, method block, `dt` or `cfl`, `final_time` or `num_steps` |
| `output` | files and diagnostics | `directory`, `fields_every`, `stats_every`, `fields`, `statistics`, `log_level` |
| `petsc` | raw PETSc options for solvers | `options` |

### Example: thermal shallow water double vortex, curl form

```yaml
mesh:
  dim: 2
  cells: [128, 128]
  lengths: [5.0e6, 5.0e6]
  periodic: [true, true]
  grid_mapping: twisted-on-primal

model:
  poisson_brackets:
    - type: curl-form
      coriolis: {type: f-plane, f0: 6.147e-5}
      vorticity: {form: antisymmetric, reconstruction: centered}
      transport:
        default: {reconstruction: weno5, velocity_order: 4}
        S: {reconstruction: weno3}          # per-quantity override
  metric_brackets: []
  hamiltonian:
    type: thermal-shallow-water
    g: 9.80616
    bottom_topography: {type: none}
  entropy: {type: none}
  variables:
    tracers:
      - {name: T1, degree: 2, orientation: twisted}   # passive density
      - {name: phi, degree: 0, orientation: straight} # passive mixing ratio

initial-conditions:
  name: double-vortex
  params: {ox: 0.1, oy: 0.1}

timestepping:
  method: energy-conserving
  energy-conserving: {stages: 2, nodes: gauss, quadrature_points: auto, solver: newton, rtol: 1.0e-12}
  dt: 200.0
  num_steps: 2000

output:
  directory: runs/tswe-dv-cf
  fields_every: 100
  stats_every: 1
  statistics: [energy, mass, potential_enstrophy]
```

### Example: compressible Euler Riemann problem with Guermond-Popov regularization, curl form

```yaml
mesh:
  dim: 1
  cells: [800]
  lengths: [1.0]
  periodic: [false]
  boundaries: {x-: transmissive, x+: transmissive}   # or inflow: {state: from-ic}
model:
  poisson_brackets:
    - type: curl-form
      transport: {default: {reconstruction: weno5}}
  metric_brackets:
    - type: viscous-regularization
      coefficient: {type: entropy-viscosity, c_max: 0.5, c_E: 1.0}   # or {type: wavespeed, c_max: 0.5}
  hamiltonian:
    type: compressible-euler
    thermodynamics: {type: ideal-gas, gamma: 1.4, cv: 717.5}
  entropy: {type: total-entropy}
initial-conditions: {name: riemann-1d, params: {problem: sod}}
timestepping: {method: ssprk3, cfl: 0.4, final_time: 0.2}
```

### Example: moist thermal shallow water with ThreeWayPhysics (model block)

```yaml
model:
  poisson_brackets: [{type: curl-form, coriolis: {type: f-plane, f0: 6.147e-5}}]
  hamiltonian: {type: moist-thermal-shallow-water, g: 9.80616}
  forcings:
    - {type: threewayphysics, gamma_r: 1.0e-3, qprecip: 1.0e-4, L: 10.0}
initial-conditions: {name: double-vortex-moist}
```

### Example: MHD and Maxwell (model blocks only)

```yaml
# Orszag-Tang, curl form with shock-capturing regularization
model:
  poisson_brackets: [{type: curl-form}]
  metric_brackets:
    - {type: viscous-regularization, coefficient: {type: wavespeed, c_max: 0.5}}
  hamiltonian: {type: mhd, mu0: 1.0, thermodynamics: {type: ideal-gas, gamma: 1.6666667}}
  entropy: {type: total-entropy}
---
# 3D plane wave in vacuum
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian: {type: maxwell, epsilon: 1.0, mu: 1.0}
timestepping: {method: stormer-verlet, cfl: 0.5, num_steps: 400}
```

Build-time validation includes: `born-infeld` needs `dim: 3`; `coriolis` needs `dim >= 2`; metric brackets need an entropy and an active entropy variable; `leapfrog` and `stormer-verlet` need `born-infeld` with a separable Hamiltonian; tracer names are unique with degree between 0 and `dim`.

## Time integrators

All integrators act on `MetriplecticSystem` through one interface, `step(State& x, Real t, Real dt)`, and report energy and entropy changes per step to the statistics writer. Explicit methods need no linear solves because DEC tendencies are explicit with diagonal stars. Time integration lives in GEMINA-DEC, since DecLib++ decided not to wrap `TS`; the state is a DecLib++ `MultiForm` and nonlinear solves use its `NonlinearProblem`/`NonlinearSolver`, both now in DecLib++.

| `timestepping.method` | Class | Systems | Order | Conserves energy | Notes |
| --- | --- | --- | --- | --- | --- |
| `ssprk2`, `ssprk3`, `ssprk43`, `ssprk104` | `ButcherRK` | all | 2, 3, 3, 4 | no (drift at the method's order) | Shu-Osher SSP methods; low-storage form where available |
| `kinnmark-gray` | `ButcherRK` | all | 2 or 3 | no | stages and order chosen in YAML (`stages: 3..5`, `order: 2, 3`), the DIMSWE `kgrk2_name` family; large imaginary-axis stability for wave problems |
| `rk4`, `euler` | `ButcherRK` | all | 4, 1 | no | for testing |
| `leapfrog` | `Leapfrog` | Maxwell | 2 | bounded oscillation | staggered in time (Yee): `B` at half steps, `D` at whole steps |
| `stormer-verlet` | `StormerVerlet` | Maxwell | 2 | symplectic, bounded | `B` half step, `D` full step, `B` half step; separable H only |
| `composition` | `Composition` | Maxwell (separable H); any system with base: energy-conserving | 4, 6, 8 | symplectic, bounded; exact with the energy-conserving base | symmetric compositions of Stormer-Verlet (Yoshida, Suzuki, Kahan-Li, Blanes-Moan tables); stays staggered |
| `staggered-ab3`, `staggered-ab4` | `StaggeredAB` | Maxwell | 3, 4 | no (weak dissipation) | Ghrist-Fornberg-Driscoll staggered Adams-Bashforth; one operator application per field per step |
| `leapfrog-me4` | `ModifiedEquationLeapfrog` | Maxwell, linear media | 4 | bounded (modified energy) | Taylor-corrected Yee update, two extra operator applications per field per step |
| `energy-conserving` | `EnergyConserving` | all | 2s with Gauss nodes (s = 1 by default) | yes, to solver and quadrature tolerance | Cohen-Hairer energy-preserving collocation with s stages; s = 1 is the AVF midpoint method; metriplectic extension |

### Explicit RK

`ButcherRK` stores `(A, b, c)` and runs stages as `rhs` calls plus `axpy` on `MultiForm`. Tableaux live in one table file so new ones are a data change. A Shu-Osher form is supported for SSP methods so that stage positivity properties carry over.

### Higher-order staggered (Yee) integrators

Maxwell is `D_t = dH`, `B_t = -dE` with `E = dH/dD` and `H = dH/dB`. Leapfrog and Stormer-Verlet keep the Yee staggering in time (B at half steps, D at whole steps) and are second order. Three families raise the order while keeping the staggering. All of them update B only by `-d(...)` and D only by `d(...)`, so `dB = 0` and `dD = rho_free` hold to round-off for every method and stage.

- `Composition`: symmetric compositions `Phi = SV(a_1 dt) o ... o SV(a_m dt)` of Stormer-Verlet steps. These are symplectic, time-reversible and explicit for separable `H = H_D(D) + H_B(B)`, which covers linear and material-weighted media through `MaterialSet` stars. Coefficient tables are data files, like the Butcher tableaux. v1 ships `yoshida4` (3 stages), `suzuki4` (5 stages, smaller error constant), `yoshida6` (7), `kahan-li6` (9), `kahan-li8` (15), and the Blanes-Moan optimized `blanes-moan-prk4` and `blanes-moan-prk6`. For linear media, where H\_B is quadratic, `blanes-moan-rkn4` and `blanes-moan-rkn6` are also valid and cheaper. Negative substeps (Yoshida) shrink the stable dt, so the CFL check uses each table's stored stability limit per force evaluation.
- `Composition` with `base: energy-conserving`: the same symmetric tables applied to the s = 1 energy-conserving step. Every substep conserves H exactly, so the composition does too, and symmetry of the base gives order 4, 6 or 8. This is the high-order staggered-in-spirit option for Born-Infeld, whose H is not separable, and for any other system. It sits beside the Cohen-Hairer family below; which one is cheaper for BI is something to measure in P1.
- `StaggeredAB`: the explicit staggered Adams-Bashforth methods of Ghrist, Fornberg and Driscoll, `B^{n+1/2} = B^{n-1/2} - dt sum_k beta_k dE^{n-k}` and the same for D. Orders 3 and 4 cost one operator application per field per step, the cheapest high order available, and the staggered versions keep stability on the imaginary axis where unstaggered AB does not. They are weakly dissipative and not symplectic, keep a history of past fields, and start with a `Composition` step of matching order.
- `ModifiedEquationLeapfrog`: for linear media, the Taylor-corrected Yee update `B^{n+1/2} = B^{n-1/2} + dt A_BD (I + dt^2/24 A_DB A_BD) D^n`, and the same for D, where `A_BD D = -d E(D)` and `A_DB B = d H(B)`. It is fourth order for two extra operator applications per field per step, needs no extra storage, and conserves a modified discrete energy.

```yaml
timestepping:
  method: composition
  composition:
    base: stormer-verlet      # stormer-verlet (separable H) | energy-conserving (any H)
    coefficients: suzuki4     # yoshida4 | suzuki4 | yoshida6 | kahan-li6 | kahan-li8 | blanes-moan-prk4 | blanes-moan-prk6 | blanes-moan-rkn4 | blanes-moan-rkn6
```

`Composition` reuses the `StormerVerlet` sub-flows (B half step, D full step, B half step) and `PartitionedSystem` split, so adding a table is a data change. All three families land in P1 with Maxwell.

### Energy-conserving Poisson integrators (Cohen-Hairer family)

`EnergyConserving` implements the energy-preserving collocation methods for Poisson systems of Cohen and Hairer (BIT 2011, see Sources), extended to metriplectic systems. With `stages: s`, nodes `c_1..c_s`, Lagrange basis `l_j` and weights `b_j = int_0^1 l_j`, the step builds a polynomial `u(tau)` of degree s with `u(0) = x^n` and solves for the stage slopes `K_i`:

```latex
K_i = J(Y_i)\, g_i + M(Y_i; g_i)\, \sigma_i, \qquad
g_i = \frac{1}{b_i}\int_0^1 \ell_i(\tau)\, \nabla H\big(u(\tau)\big)\, d\tau, \qquad
\sigma_i = \frac{1}{b_i}\int_0^1 \ell_i(\tau)\, \nabla S\big(u(\tau)\big)\, d\tau,
\\
u(\tau) = x^n + \Delta t \sum_{j=1}^{s} \Big(\int_0^{\tau} \ell_j\Big) K_j, \qquad Y_i = u(c_i), \qquad x^{n+1} = u(1) = x^n + \Delta t \sum_{j=1}^{s} b_j K_j .
```

The order is `p = min(r, 2r - 2s + 2)`, where r is the order of the quadrature on the nodes `c_i`. Gauss nodes (r = 2s) give order 2s and a symmetric method; Lobatto nodes give order 2s - 2 with a cheaper first stage. The current design is the s = 1 member (c = 1/2): u is linear, `g_1` is the AVF discrete gradient and J is evaluated at the midpoint, so `stages: 1` reproduces it exactly and stays the default.

- Energy: u' has degree s - 1, so `H(x^{n+1}) - H(x^n) = dt sum_i b_i <g_i, K_i>`, and each `<g_i, J(Y_i) g_i>` vanishes for any skew J. The Jacobi identity is not needed, so every bracket, including frozen-weight upwind and WENO transport and the antisymmetrised vorticity operator, conserves energy exactly as long as the `g_i` integrals are exact.
- Quadrature: the tau integrals use Gauss-Legendre with `quadrature_points` q, independent of the nodes. For a Hamiltonian of polynomial degree P the integrand `l_i grad H(u)` has degree `P s - 1`, so q >= P s / 2 makes it exact (Maxwell is quadratic; TSWE and the curl-form kinetic energy are cubic). `quadrature_points: auto` picks `ceil(P s / 2)` from `Functional::polynomial_degree()`. Non-polynomial H (ideal-gas internal energy, LP kinetic energy `m.m/(2 rho)`) takes a user q and leaves an energy error at quadrature order. The two-point `Functional::discrete_gradient` override (Itoh-Abe or Gonzalez-type, later) applies only to s = 1.
- Invariants: linear invariants (mass, tracer totals, dD and dB, total vorticity) are preserved exactly. Quadratic Casimirs are preserved with Gauss nodes; general Casimirs such as potential enstrophy are not, as in the paper.
- Stages: `rhs_frozen(Y_i, g_i, sigma_i)` evaluates J, M and every bracket auxiliary (q, rho\_bar, upwind and WENO weights) at the stage value `Y_i`, so each stage is one frozen bracket application.
- Metriplectic: algebraic degeneracy gives `M(Y_i; g_i) g_i = 0`, so energy is still conserved. The entropies used with metric brackets (CE, MHD) are linear in the state (`S = int s`), so `sigma_i = grad S` exactly and `J(Y_i) sigma_i = 0` holds discretely. The entropy change is then `dt sum_i b_i <sigma_i, M sigma_i> >= 0`, because Gauss and Lobatto weights are positive.
- Nonlinear solve: the unknowns are the s slopes `K_1..K_s`, held as an s-block `declib::MultiForm` and posed as a DecLib++ `NonlinearProblem`. Each residual costs q gradient evaluations and s frozen bracket applications, about the cost of an s-stage implicit RK. Smooth upwind switches (UpwindSwitch::Tanh or Algebraic) make the frozen-weight brackets smooth in the state, which helps Newton converge with upwind or WENO transport. Solvers are `picard` (fixed point on K, DIMSWE's fixedpoint), `newton` with a block frozen-bracket approximate Jacobian built on the collocation matrix `A_ij = int_0^{c_i} l_j`, or JFNK via `-snes_mf_operator`, all set through `petsc.options`. The initial guess extrapolates the previous step's collocation polynomial.

```yaml
timestepping:
  method: energy-conserving
  energy-conserving:
    stages: 2                 # s; order 2s with Gauss nodes; 1 = AVF midpoint (default)
    nodes: gauss              # gauss | lobatto
    quadrature_points: auto   # ceil(P s / 2) from the Hamiltonian's polynomial degree, or an integer
    solver: picard            # picard | newton | jfnk
    rtol: 1.0e-12
```

The whole family lands in P1 with Maxwell; the P1 tests check observed orders 2, 4 and 6 for s = 1, 2 and 3.

### Splitting with forcings

`SplitIntegrator` (`method: split`) composes sub-integrators over term groups, Lie or Strang, with per-group subcycling, as DIMSWE's `LieSplit` does (`termlist`, `timestepper_list`, `subcycle_list`). The typical moist run is `[[model], [threewayphysics]]` with `[energy-conserving, euler]`: the bracket part keeps its exact energy conservation and the physics is a separate, reported step.

```yaml
timestepping:
  method: split
  split: {scheme: strang, termlist: [[model], [threewayphysics]],
          timestepper_list: [energy-conserving, euler], subcycle_list: [1, 1]}
```

### Later, not v1

- Error-controlled adaptive `dt` (v1 has only CFL-based `dt` from `Hamiltonian::max_wavespeed`).

## Initial conditions

An `InitialCondition` returns pointwise physical fields (`rho`, `p`, velocity, `h`, `b`, `E`, `B`, ...) and, where known, an exact solution at time `t`. The variable set converts them to its prognostic forms (for example `s = rho eta(rho, p)`, `m = rho u`, `v` from `u` by tangential line integrals) through DecLib++'s de Rham maps `from_function` and `from_vector_field`. Exact solutions feed the error statistics and convergence workflows.

| System | IC (`initial-conditions.name`) | Dim | Domain and boundaries | Purpose |
| --- | --- | --- | --- | --- |
| Maxwell | `plane-wave` (axis-aligned or oblique, polarization set in YAML) | 3D | periodic box | exact solution, convergence, energy |
| Maxwell | `cavity-mode` | 3D | PEC walls | exact standing wave, wall BCs |
| TSWE | `double-vortex` (DIMSWE parameters) | 2D | periodic | flagship test, energy and PV behaviour |
| TSWE | `density-wave`, `gaussian` | 1D, 2D | periodic | transport and diamond terms |
| TSWE | `gravity-wave` (linear) | 1D, 2D | periodic | exact linear solution, convergence |
| Moist TSWE | `double-vortex-moist` (vortex plus `q_v`, `q_c`, `q_r` profiles) | 2D | periodic | moisture transport, positivity |
| Compressible Euler | `riemann-1d`: Sod, Lax, modified Sod, Toro 1-5, LeBlanc, slow shock, stationary contact (DIMSWE list) | 1D | walls or long domain | shocks, contacts, rarefactions vs exact Riemann solver |
| Compressible Euler | `riemann-2d`: Lax-Liu configurations 1-19 | 2D | walls or outflow | multidimensional shock interaction |
| Compressible Euler | `acoustic-wave`, `entropy-wave`, `isentropic-vortex` | 1D, 2D | periodic | exact solutions, convergence |
| MHD | `riemann-1d`: Brio-Wu, Dai-Woodward, Ryu-Jones | 1D | walls or long domain | MHD waves vs published references |
| MHD | `riemann-2d`, `orszag-tang`, `rotor` | 2D | periodic or walls | multidimensional MHD, `dB = 0` |
| MHD | `alfven-wave` (circularly polarized) | 1D, 2D, 3D | periodic | exact solution, convergence |

Riemann problems use `transmissive` boundaries on the ends (and `inflow` where a configuration has a supersonic inflow), as described under Boundary conditions.

## Workflow tooling and parameter sweeps

The workflow layer is Python that writes YAML and launches `gemina-run`, ported from DIMSWE's `workflows/` with the Firedrake parts removed. It reads outputs with `declib.post` (h5py and NumPy only), so post-processing needs no PETSc.

| Script | Does | Carried over from DIMSWE |
| --- | --- | --- |
| `generate_sweep.py` | expands a sweep spec into concrete YAML files plus `manifest.yaml` | `generate_cfgs.py`, `common.py` (dotted paths, grids, tied sets, value specs, `refinement_scaling`) |
| `run_batch.py` | runs a manifest or a list of YAML files; `--dry-run`, `--skip-existing`, `--fail-fast`; writes `run.yaml` and `run-metadata.yaml` (git hashes of GEMINA-DEC and DecLib++, host, ranks, timings) | `run_batch.py` |
| executors | `local` (sequential `mpiexec -n N`), `local-parallel` (several runs at once), `slurm` (one job array per manifest) | new |
| `convergence.py` | refinement sweep at fixed CFL, error norms vs exact solution, observed rates table and plot | `advection_convergence.py` |
| `conservation_report.py` | energy, mass, entropy, Casimir drift per run and across a sweep | new |
| `compare_runs.py` | multipanel field plots, statistics overlays, movies | `compare_runs.py` |
| `collect.py` | gathers statistics and metadata of a manifest into one CSV/Parquet table | new |

### Sweep spec

Same keys as DIMSWE (`template`, `parameters`, `tied_parameter_sets`, `refinement_scaling`, `fixed`, `run_name_template`, value specs `{linspace}`, `{logspace}`, `{random}`), plus `variants` for switching whole model components, which a dotted-path grid cannot express cleanly.

```yaml
template: ../configs/tswe/double-vortex-cf.yaml
sweep_name: tswe-dv-bracket-scheme-refinement
output_root: runs
run_name_template: "{variant}__{model.poisson_brackets.0.transport.default.reconstruction}__nx-{mesh.cells.0}"

variants:                       # one axis of named overrides
  cf: {}
  lp:
    model.poisson_brackets: [{type: lie-poisson, transport: {default: {reconstruction: weno5}}}]

parameters:
  model.poisson_brackets.0.transport.default.reconstruction: [centered, upwind, weno5]
  timestepping.method: [ssprk3, energy-conserving]

tied_parameter_sets:
  - {mesh.cells: [64, 64]}
  - {mesh.cells: [128, 128]}
  - {mesh.cells: [256, 256]}

refinement_scaling:
  refinement_keys: [mesh.cells]
  reference_overrides: {mesh.cells: [64, 64], timestepping.dt: 400.0,
                        timestepping.num_steps: 1000, output.fields_every: 50}

fixed:
  output.stats_every: 1

exclude:                        # drop invalid combinations before writing files
  - {variant: lp, model.poisson_brackets.0.transport.default.reconstruction: centered}
```

Every generated file is validated with `gemina-run --validate` before the manifest is written, so a bad combination fails at generation time, not hours into a batch.

### Run directory

```
runs/<sweep>/<run>/
  run.yaml               resolved config actually used
  run-metadata.yaml      provenance
  fields.h5 + fields.xmf  DecLib++ CheckpointFile time series, ParaView/VisIt ready
  statistics.csv         one row per stats step
  log.txt
```

## Theory documentation outline

The docs use Sphinx with MyST and Breathe, matching DecLib++ (`docs/`, Doxygen for the API) and DIMSWE's theory pages. Each theory page states the continuous system, then the DEC discretization, then the discrete properties with short proofs, and names the code that implements it, so docs and code stay in step.

1. Geometric mechanics background
   1. Poisson brackets, Casimirs, Lie-Poisson reduction
   2. Advected quantities, Lie derivatives, the diamond operator
   3. Metric brackets, degeneracy, metriplectic and Onsager structure, single-generator form
2. Continuous brackets
   1. Curl form, with Coriolis as a rotation 2-form in 2D and 3D
   2. Lie-Poisson, with Coriolis
   3. Born-Infeld (Maxwell in D and B)
   4. Thermodynamically compatible viscous regularization
   5. Forcings outside the bracket structure (ThreeWayPhysics) and open boundaries
3. Continuous systems: variables, Hamiltonian, functional derivatives, conservation laws
   1. Maxwell (linear media and nonlinear Born-Infeld)
   2. Thermal and moist thermal shallow water
   3. Compressible Euler and thermodynamic potentials
   4. Ideal MHD
4. DEC primer (pointing to DecLib++ docs for detail)
   1. Primal and dual complexes, straight and twisted forms, grid mappings
   2. d, diagonal Hodge star, topological pairing, pairing adjoints
   3. Extrusion interior product and reconstructions, Lie derivative
   4. Bundle-valued forms and the trivial connection
5. Discrete brackets
   1. Variable placement and functional derivatives in dual spaces
   2. Frozen-weight upwinding and why it keeps antisymmetry
   3. CF: transport, diamond, antisymmetrised vorticity operator, PV variant
   4. LP: discrete Jacobi-Lie bracket and `ad*`, collocated Coriolis
   5. Born-Infeld and the discrete divergence constraints
   6. Onsager metric bracket template, algebraic degeneracy, entropy production
   7. Boundary conditions and what each preserves
6. Time integration
   1. SSPRK and Kinnmark-Gray tableaux and stability regions
   2. Leapfrog, Stormer-Verlet and higher-order staggered methods for Maxwell: symmetric compositions, staggered Adams-Bashforth, modified-equation leapfrog, and why each keeps dB = 0
   3. Discrete gradients, AVF and the Cohen-Hairer energy-preserving collocation family: order 2s, energy proof for any skew bracket, Casimirs, metriplectic extension
7. Initial conditions and exact solutions (one subsection per IC family)
8. Verification results, generated by the workflows and rebuilt in CI

A user guide (building, configuration reference generated from the schema, workflows) and a developer guide (adding a bracket, Hamiltonian or IC) sit beside the theory pages.

## Testing and verification

Tests check structure first (exact identities at round-off on small random states), then accuracy (convergence rates), then behaviour (benchmarks against references). GoogleTest and CTest for C++, pytest for workflows, run on 1, 2 and 4 MPI ranks as DecLib++ does.

| Level | What is checked | Pass criterion |
| --- | --- | --- |
| Functional derivatives | Taylor test `H(x + e d) - H(x) - e <d, grad H>` for every Hamiltonian and entropy | second-order decay over 4 halvings of `e` |
| Poisson brackets | antisymmetry `{A,B} + {B,A}` on random dual forms; Casimirs `J grad C = 0` (masses, entropy) | relative 1e-13 |
| Metric brackets | symmetry, positivity `(A,A) >= 0`, degeneracy `M(grad H) grad H = 0` | relative 1e-13, exact sign |
| Diamond-transport pairing | `<X, diamond> = <B_a, L_X a>` for each reconstruction | relative 1e-13 |
| Discrete gradients | `<grad H_bar, x1 - x0> = H(x1) - H(x0)` | 1e-13 for polynomial H, quadrature order otherwise |
| Integrators | tableau order on ODE tests; observed order 2, 4, 6 for energy-conserving with s = 1, 2, 3 (Gauss); every staggered Maxwell table at its nominal order (3 to 8) on the plane wave, with dB = 0 to round-off; energy drift with `energy-conserving` | drift at solver tolerance over 1000 steps for s = 1, 2, 3 |
| Conservation in full runs | mass of every density, `dD`, `dB`, total entropy monotone with metric brackets | round-off; entropy never decreases |
| Convergence | Maxwell plane wave, TSWE gravity wave, CE acoustic and isentropic vortex, MHD Alfven wave, in 1D/2D/3D, both mappings | observed rate within 0.1 of design (2 for centered, scheme order for WENO transport limited by the rest) |
| Benchmarks | Riemann problems vs exact solver (CE) or published reference data (MHD); double vortex vs DIMSWE runs | L1 error below a stored baseline; qualitative match documented |
| Parallel | identical statistics on 1, 2, 4 ranks | relative 1e-12 |
| Config and workflows | schema validation, invalid combinations rejected with clear messages, sweep expansion, manifest runs (dry run) | pytest |
| Regression | statistics of a small set of short runs vs committed baselines | per-quantity tolerance |

CI follows DecLib++'s GitHub Actions setup with a cached PETSc + Kokkos build. Long convergence and benchmark suites are marked `slow` and run nightly or on demand.

## DecLib++ features GEMINA-DEC needs (status at main e844797, 2026-12-05)

Every DecLib++ feature the plan needs has landed on main except two, both planned for later DecLib++ pushes: the PV and KE wedge products, which only CF needs, and rectilinear geometry, which makes the models more widely applicable but is not needed to build or verify any of them. The ComposedOperators plan is finished, so P0 to P4 no longer wait on DecLib++. CF, the one model that does, moves to P5.

| Need | Used by | DecLib++ | Phase |
| --- | --- | --- | --- |
| Multi-field state | every system, all integrators | landed: `MultiFormSpace`, `MultiForm`, `MultiOperator`, block Jacobians | P0 |
| Pointwise algebra and special functions | Hamiltonians, thermodynamics, `u = m / rho`, coefficients | landed: `PointwiseMap`, `PointwiseBinaryMap`, `declib::pointwise`, exact diagonal Jacobians | P0 |
| Linear and nonlinear solves | energy-conserving integrators | landed: `LinearProblem`/`LinearSolver` (KSP), `NonlinearProblem`/`NonlinearSolver` (SNES) with exact, matrix-free, JFNK or Picard Jacobians and field splits | P1 |
| Material Hodge stars | Maxwell linear media, metric bracket coefficients | landed: `Material`, `MaterialSet` (no material boundary star yet, which v1 does not need) | P1, P3 |
| Frozen-weight linearization in the vector field, and its adjoint | diamond terms | landed: `ComposedOperator` Jacobians with reverse sweeps, interior-product approximate Jacobians, the capability contract | P2 |
| Covector-valued momentum Lie derivative | LP momentum advection | landed: `LieDerivative` with `LieFiber::Adjoint` (default) or `LieFiber::Gradient` | P2 |
| Smooth upwind switches | Newton in the energy-conserving integrator with upwind or WENO transport | landed: `UpwindSwitch::Tanh`, `Algebraic` | P2 |
| `VelocityGradient` on bounded grids | symmetric gradient for Guermond-Popov on open domains; LP `velocity-gradient` option | landed: one-sided stencils at non-periodic boundaries | P3 |
| Inflow and outflow data | Riemann problems | landed: `set_exterior_values` on both complexes; first-order closure on dual-hosted cut cells | P3 |
| Scaled transport velocity `X = F / rho_bar`, consistent with transporting rho | CF transport | landed: `DensityWeightedVelocity`, `LieOptions::density`, `advected_density` (uniform geometry) | P5 |
| PV and KE wedge products (twisted with straight forms) | CF kinetic energy and potential-vorticity term | later DecLib++ push, with the joint wedge design | P5 |
| Rectilinear geometry | stretched grids for Riemann problems and boundary layers | later DecLib++ push; not needed to build or verify any v1 model | after v1 |

Also used as they are: d, diagonal star, pairings and adjoints, bundle-valued forms with d-nabla, the extrusion interior product with WENO, essential BCs and boundary spaces, `CheckpointFile`, `ProxyReconstruction` and XDMF. `SkewLieDerivative` is available for periodic passive tracers if a non-dissipative split form is wanted. Two DecLib++ limits shape the plan: the adjoint fiber term on bounded grids needs second-order velocity interpolation, and the fourth-order face density and `VelocityGradient` need uniform geometry until rectilinear geometry lands.

## Roadmap

Maxwell comes first because it exercises the whole stack (config, state, integrators, energy-conserving solver, output) with the simplest bracket and an exact solution. The fluids are then built on LP, which needs nothing DecLib++ lacks: its momentum Lie derivative and adjoint fiber term are in DecLib++, its kinetic energy is pointwise, and all its fields are primal-hosted, which gives the better closure at open boundaries. Compressible Euler and MHD therefore come before CF. CF comes last, once DecLib++'s PV and KE wedges land, and brings the CF versions of TSWE, compressible Euler and MHD with it. Theory pages, example configs and workflow features are written inside the phase that introduces each component, not saved for the end. No calendar dates are set yet.

*(Diagram not exported: v1 roadmap · 7 phases, each with an exit gate; see the [Claude Doc](https://claude.ai/artifact/NPbkEoyr91eUtHxEpB9Xrw).)*

P1 and P2 can overlap once P0's state and integrator interfaces are fixed. Nothing before P5 waits on DecLib++; P5 starts when the wedges land, and can run beside P3 and P4 if they land early.

## Decisions and remaining questions

Chris settled the first round of questions on 2026-12-04 and the roadmap order on 2026-12-05; the plan above reflects them.

| Topic | Decision |
| --- | --- |
| Grid mapping | C-grid (`twisted_on_primal`) for fluids, Yee (`straight_on_primal`) for Maxwell |
| Born-Infeld bracket | the Maxwell bracket in `(D, B)` |
| Viscous regularization | Guermond-Popov style, adapted to mass, momentum and entropy density; both `h` times wave speed and entropy viscosity |
| Navier-Stokes-Fourier | dropped from v1; the symmetric gradient is still built, for Guermond-Popov |
| Moist TSWE | passive moisture, coupled through a `ThreeWayPhysics` forcing; adds `Forcing` classes outside the brackets |
| Riemann boundaries | transmissive/outflow and inflow boundaries are required |
| LP momentum advection | DecLib++'s `LieDerivative` with `LieFiber::Adjoint` (default) or `LieFiber::Gradient` |
| DecLib++ additions | all landed on main `e844797` (2026-12-05) except the PV and KE wedges and rectilinear geometry, both in later DecLib++ pushes |
| Energy-conserving integrator | Cohen-Hairer energy-preserving collocation, s stages at Gauss nodes (order 2s); s = 1 is AVF with Gauss quadrature |
| Execution | local MPI only; no Slurm executor in v1 |
| Python bindings for GEMINA-DEC | none; workflows call `gemina-run` |
| ThreeWayPhysics | port DIMSWE's formulation unchanged |
| Entropy viscosity residual | specific form decided later; the coefficient is a pluggable strategy until then |
| Inflow data | supplied by the initial condition, time-dependent or fixed depending on the problem |
| Roadmap order | decided 2026-12-05: CE (P3) and MHD (P4) on LP move ahead of CF; CF goes to P5 on DecLib++'s PV and KE wedges |

No questions remain open; the entropy-viscosity residual is deferred by design.

## Sources

- [AMDIS-SNL/DIMSWE](https://github.com/AMDIS-SNL/DIMSWE): `dimswe/operators.py`, `variables.py`, `poisson_brackets.py`, `metric_brackets.py`, `hamiltonians.py`, `dynamics.py`, `models.py`, `timestepping.py`, `docs/sphinx/theory/`, `workflows/`, example `.cfg` files
- [celdredsandia/DecLib](https://github.com/celdredsandia/DecLib) (DecLib++) at main `e844797` (2026-12-05): `README.md`, `TODO.md`, `include/declib/` headers (`operators/derived.hpp`, `operators/skew.hpp`, `solvers/`), `examples/advection.cpp`
- [sandialabs/DecLib](https://github.com/sandialabs/DecLib): older Python DecLib and the `AdvDen` prototype
- [celdredsandia/GEMINA-DEC](https://github.com/celdredsandia/GEMINA-DEC): initial commit with `.gitignore` only
- [DecLib++ ComposedOperators plan](https://github.com/celdredsandia/DecLib/blob/claude/plan-operators-solvers/TODO-operators-solvers.md) (finished and merged): `MultiForm`, pointwise algebra, `NonlinearProblem`, the capability contract, and Chris's decisions on them
- D. Cohen and E. Hairer, Linear energy-preserving integrators for Poisson systems, BIT Numerical Mathematics 51 (2011); preprint https://www.unige.ch/\~hairer/preprints/ch-poisson.pdf
- M. Ghrist, B. Fornberg and T. Driscoll, Staggered time integrators for wave equations, SIAM J. Numer. Anal. 38 (2000), https://epubs.siam.org/doi/10.1137/S0036142999351777
- H. Yoshida, Construction of higher order symplectic integrators, Phys. Lett. A 150 (1990); M. Suzuki, Phys. Lett. A 146 (1990); W. Kahan and R.-C. Li, Math. Comp. 66 (1997)
- S. Blanes and P. C. Moan, Practical symplectic partitioned Runge-Kutta and Runge-Kutta-Nystrom methods, J. Comput. Appl. Math. 142 (2002)
- W. Sha, Z. Huang et al., high-order symplectic FDTD for Maxwell, https://hpc.hku.hk/wp-content/uploads/community.grid.hku.hk/hpc/node/67.html
