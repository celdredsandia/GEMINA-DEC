# Plans

Planning and design documents for GEMINA-DEC: the v1 plan and the design
memos written while building it. They record what was decided and why at the
time, so numbers, PR references and open items in them can be out of date.
The code, `docs/` and `TODO.md` describe the current state.

This folder is outside the Sphinx source (`docs/`), so the docs build and the
verification report never read it. Changes that touch only `plans/` do not
start the CI or Docs workflows.

Most files are Markdown exports of Claude Docs; the first lines of each give
its date and a link to the original, which may have changed since. Diagrams
did not export: the two in the v1 plan are marked where they stood.

| File | Date | What it plans |
|---|---|---|
| [v1-design-and-implementation-plan.md](v1-design-and-implementation-plan.md) | 2026-12-04 | Architecture, model layer, roadmap and exit gates for v1 |
| [bound-preserving-limiters.md](bound-preserving-limiters.md) | 2026-12-07 | Limiters for LieDerivative face values that keep positivity and entropy bounds |
| [euler-test-problems.md](euler-test-problems.md) | 2026-12-08 | Survey of 1D, 2D, 3D and non-ideal EOS Euler test problems to add |
| [mtswe-maxwell-test-problems-memo.md](mtswe-maxwell-test-problems-memo.md) | 2026-12-08 | Moist thermal shallow water M1-M5 and Maxwell X1-X14 test problems (first memo) |
| [mtswe-maxwell-test-problems.md](mtswe-maxwell-test-problems.md) | 2026-12-09 | The same plan as implemented, with X15-X19 and the choices made (was `docs/developer/test-problems-plan.md`) |
| [unified-lp-scheme.md](unified-lp-scheme.md) | 2026-12-08 | One Lie–Poisson scheme for general Euler: which choices are compatible, candidates A and B |
| [bound-preserving-energy-conserving-stepping.md](bound-preserving-energy-conserving-stepping.md) | 2026-12-10 | Bound-preserving energy-conserving time stepping for the unified scheme; since 2026-12-11 also other solvers (Anderson, Newton) and steps above CFL 1/2, and the C++ version of the subcycled low-order update and Anderson acceleration |
| [advection-and-hodge-laplacian-models.md](advection-and-hodge-laplacian-models.md) | 2026-12-11 | Moving the AdvectionModelDEC and HodgeLaplacianDEC solvers into GEMINA-DEC as models: implicit integrators, `steady` and `eigen` runs, HDF5 statistics, a DecLib++ `EigenSolver`, CI on DecLib++ `main`; revised 2026-12-12 with the review's decisions |
| [hodge-laplacian-study.md](hodge-laplacian-study.md) | 2026-12-24 | A study of the `hodge-laplacian` model: low- and high-order Hodge stars for $k$-forms on rectilinear and mapped grids, with and without walls, constant and variable coefficients, source and eigenvalue problems; one mixed formulation for every star, a probe of it, seven studies, ten steps; finished on 2026-12-31, results in `reports/hodge-laplacian/` |
| [hodge-laplacian-prerequisites.md](hodge-laplacian-prerequisites.md) | 2026-12-24 | What the Hodge Laplacian study needs first: a choice of Hodge star in the model, wall data, new grids, measures, eigen runs and coefficients, as eight pull requests; with a test of wall data for every star |
| [TODO-curl-form-thermal-shallow-water.md](TODO-curl-form-thermal-shallow-water.md) | 2026-12-12, revised 2026-12-22 | The curl-form bracket (the first roadmap's phase 3, now P5): thermal shallow water in 2D on DecLib++'s TRiSK operators, with Lie derivative options, on both grid mappings; semi-discrete equations written out, built as an expression graph. Also the irreversible processes of the curl-form and Lie–Poisson models as metric brackets. Steps 1 (periodic grids), 2 (walls), 3 (edge values and Lie options), 4 (kinetic energies and comparison studies), 6 (moist entropy and phase changes, which replaced `three-way-physics`), 7 (viscosity, conduction and diffusion), 8 (cross effects), 9 (bounded energy-conserving stepping) and 5 (open boundaries): all done, kept as a record |
| [differentiable-metric-brackets.md](differentiable-metric-brackets.md) | 2026-12-16 | `viscous-regularization` and `entropy-dissipation` as expression graphs with exact derivatives in the state and $dH$, viscosity coefficients frozen: point nodes with jets, thermodynamic cell node, five steps (finished 2026-12-17) |
| [non-dimensional-models.md](non-dimensional-models.md) | 2026-12-23 | Running Maxwell, thermal shallow water and compressible Euler in scaled variables: a `scales` block, one number per Hamiltonian (Froude, Euler/Mach, $c_0/U$), the Coriolis factor $1/\mathrm{Ro}$, scaled initial conditions and output; five steps, all done (frame and dry shallow water; moist shallow water; compressible Euler; Maxwell; study of solver iterations) |
| [bounded-transport-with-sources.md](bounded-transport-with-sources.md) | 2026-12-24 | Bounds for transport, diffusion, phase changes and rain formation in one unsplit step, explicit SSP and energy conserving, for moist thermal shallow water; sources that stop at their equilibrium; differentiable limiter nodes in DecLib++'s stencil language, optional bounds for sums of tracers such as total water (all nine steps done, kept as a record) |
| [fourth-order-dissipative-bracket.md](fourth-order-dissipative-bracket.md) | 2026-12-24 | A metriplectic bracket on second-order operators (hyperdiffusion of (ρ, m, E) or (ρ, m, s)) with a limiter inside the bracket: derivation, Galilean invariants, 1D and 2D prototype; design memo |
| [fourth-order-regularization.md](fourth-order-regularization.md) | 2026-12-25 | Adding that bracket to the Lie–Poisson Euler model as DecLib++ stencil operators with nothing frozen in its derivatives, and exact derivatives of the local viscosities of `viscous-regularization`; decided, all five steps done; extended to thermal shallow water (Lie–Poisson form) on 2027-01-01 |
| [advection-study.md](advection-study.md) | 2026-12-24 | A detailed study of the advection model: reconstructions and limiters for $k$-forms of every degree, on rectilinear and mapped grids, with and without boundaries; what a limiter means for each degree, first measurements, six stages and eight steps; all six stages are done (sections M to R) |
| [advection-prerequisites.md](advection-prerequisites.md) | 2026-12-24 | What the advection study needs first: inflow walls and stage-consistent data, mapped grids at full speed, keys for schemes and bounds, measures; tests of the uncertain parts, nine pull requests and four optional ones, none started |
| [maxwell-study.md](maxwell-study.md) | 2026-12-24 | A detailed study of the Maxwell model: Hodge star pairs and time integrators on rectilinear and mapped grids, periodic and with conducting walls, and the discretization of the dissipative metric bracket (weights, force placement, stiff time stepping); seven stages, eight steps, steps 1 to 6 and 8 done, step 7 waits for DecLib++ |
| [thermal-shallow-water-study.md](thermal-shallow-water-study.md) | 2026-12-23, revised 2026-12-26 | A comparison of the curl form and the Lie–Poisson form of thermal shallow water: reconstructions, limiters, Hodge stars and energies, SSP and energy-conserving integrators, on rectilinear and mapped grids with and without boundaries; the Hollingsworth instability beyond uniform flows; five stages and seven steps, a TeX report and Beamer slides. Stages 1 (what is conserved, section M) and 2 (stability on uniform grids, section N) done |
| [TODO-bounds-from-declib.md](TODO-bounds-from-declib.md) | 2027-01-02 | The bounds of DecLib++ that GEMINA-DEC does not use yet: a cap of the Coriolis term in thin layers and a thickness bound for the curl form, ratio bounds from the initial state, 0-forms within a step; what changes by itself; six pull requests, decided 2027-01-02, none started |

`docs/theory/unified-scheme.md` is the published description of the unified
scheme and stays in the docs; `unified-lp-scheme.md` here is the memo that led
to it.

New plans go here as Markdown, one file per plan, with a row in the table.
A plan is kept when its work is finished: it is marked finished at its top
and in its row, and is not deleted.
