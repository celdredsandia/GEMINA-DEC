# Time integration

`timestepping.method` names an integrator; its options go in a block of the
same name. Explicit Runge–Kutta methods step in Shu–Osher form when they have
one (so each stage is a convex combination of forward-Euler steps) and in
Butcher form otherwise.

| Method | Stages | Order | Notes |
|---|---|---|---|
| `euler` | 1 | 1 | testing only |
| `ssprk2` | 2 | 2 | Heun, SSP coefficient 1 |
| `ssprk3` | 3 | 3 | Shu–Osher, SSP coefficient 1, imaginary axis to $\sqrt 3$ |
| `ssprk43` | 4 | 3 | Kraaijevanger, SSP coefficient 2 |
| `ssprk104` | 10 | 4 | Ketcheson, SSP coefficient 6, low storage |
| `rk4` | 4 | 4 | classical, imaginary axis to $2\sqrt 2$ |
| `kinnmark-gray-sS-pP` | S = 3–5 | 2 (linear P) | low-storage, maximal imaginary-axis stability |

`kinnmark-gray` with the block `{stages: S, order: P}` selects the same
tableaux. The Kinnmark–Gray form
$Y_k = y^n + \beta_{k-1}\,\Delta t\, f(Y_{k-1})$, $y^{n+1} = y^n + \Delta t\, f(Y_s)$
has the stability polynomial
$R(z) = 1 + z + \beta_{s-1} z^2 + \beta_{s-1}\beta_{s-2} z^3 + \dots$.
Its order is 2 for nonlinear problems; P is the order for linear ones. The
free coefficients maximize the stable interval $[0, y_{\max}]$ of the
imaginary axis:

| S | P | $y_{\max}$ |
|---|---|---|
| 3 | 2 | 2 |
| 3 | 3 | $\sqrt 3$ |
| 4 | 2, 3 | $2\sqrt 2$ (the RK4 polynomial) |
| 5 | 2 | 4 |
| 5 | 3 | 3.913 |

`tools/kinnmark_gray.py` checks these values, and with `--optimize`
recomputes them.

With `cfl: C`, the step is $C\, h_{\min} / s$ where $s$ is the model's maximum
wave speed (for advection, $\sum_a |u_a|$).
