# Models

## `prescribed-advection`

Tracers advected by a prescribed velocity $u$: $\partial_t q + \mathcal{L}_X q = 0$,
where the flux $X$ is the twisted $(n-1)$-form of $u$ and $\mathcal{L}_X$ is
DecLib++'s `LieDerivative` with the extrusion interior product.

```yaml
model:
  type: prescribed-advection
  velocity: {type: uniform, value: [1.0, 0.5]}     # or {type: solid-body, angular_velocity, center} in 2D
  transport:
    reconstruction: weno5      # centered | upwind | weno3 | weno5 (default upwind)
    velocity_order: 2          # 2 | 4 | 6
    upwind_switch: sign        # sign | tanh | algebraic (smooth switches need switch_width > 0)
    switch_width: 0.0
  variables:
    tracers:
      - {name: q}              # degree n (a twisted density) by default; degree 0 is a scalar
```

For a density ($n$-form) $\mathcal{L}_X q = d\, i_X q$ is a flux divergence,
so on periodic grids the total $\sum q$ is conserved to round-off for every
reconstruction and rank count. With a uniform velocity on a fully periodic
grid the exact solution is the translated profile, and the statistics include
the relative $\ell^2$ error `error_<name>`.

Measured convergence for the translated `sine` profile (RK4, CFL 0.2, $t = 1$):

| Reconstruction | Observed order |
|---|---|
| `upwind` | 1 |
| `centered` | 2 |
| `weno3` | ≈ 2.7 |
| `weno5` | 5 |

Statistics: `mass_<q>` (densities only), `min_<q>`, `max_<q>`, `norm2_<q>`.
