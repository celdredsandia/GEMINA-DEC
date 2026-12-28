"""The Hodge stars and the grids of the Maxwell study, stages 1 and 2, as blocks of gemina-run configurations."""

# name: (the `hodge_star` block, smallest number of cells on an axis, kind). Kinds: "orthogonal" needs an orthogonal
# grid, "uniform" one with equal cells, "any" takes every grid.
STARS = {
    "diagonal": ("{scheme: diagonal}", 2, "orthogonal"),
    "whitney": ("{scheme: galerkin}", 3, "any"),
    "whitney dual": ("{scheme: galerkin, sparse_side: dual}", 3, "any"),
    "geometric": ("{scheme: discrete-geometric}", 3, "any"),
    "geometric dual": ("{scheme: discrete-geometric, sparse_side: dual}", 3, "any"),
    "averaged primal": ("{scheme: metric-averaged, sparse_side: primal}", 3, "any"),
    "averaged": ("{scheme: metric-averaged}", 3, "any"),
    "averaged + whitney": ("{electric: {scheme: metric-averaged}, magnetic: {scheme: galerkin}}", 3, "any"),
    "pam4": ("{scheme: high-order, variant: pam, order: 4}", 8, "uniform"),
    "full4": ("{scheme: high-order, variant: full, order: 4}", 8, "uniform"),
    "full4 primal": ("{scheme: high-order, variant: full, order: 4, sparse_side: primal}", 8, "uniform"),
    "full6": ("{scheme: high-order, variant: full, order: 6}", 12, "uniform"),
    "sbp4": ("{scheme: high-order, variant: sbp, order: 4}", 8, "orthogonal"),
    "sbp6": ("{scheme: high-order, variant: sbp, order: 6}", 12, "orthogonal"),
    "collocation4": ("{scheme: collocation, order: 4}", 8, "any"),
    "collocation4 dual": ("{scheme: collocation, order: 4, sparse_side: dual}", 8, "any"),
    "collocation4 split": ("{scheme: collocation, order: 4, metric_stencil: split}", 8, "any"),
    "collocation4 collocated": ("{scheme: collocation, order: 4, metric_stencil: collocated}", 8, "any"),
    "collocation6": ("{scheme: collocation, order: 6}", 12, "any"),
    "mgd4": ("{scheme: galerkin, order: 4}", 5, "any"),
    "mgd4 dual": ("{scheme: galerkin, order: 4, sparse_side: dual}", 5, "any"),
    "mgd6": ("{scheme: galerkin, order: 6}", 7, "any"),
    "averaged + collocation4": ("{electric: {scheme: metric-averaged}, magnetic: {scheme: collocation}}", 8, "any"),
    "collocation4 + mgd4": ("{electric: {scheme: collocation}, magnetic: {scheme: galerkin, order: 4}}", 8, "any"),
    "diagonal + collocation4": ("{electric: {scheme: diagonal}, magnetic: {scheme: collocation}}", 8, "orthogonal"),
}

# name: (periodic axes, geometry block, kind).
SECTOR = "{type: annulus, radii: [1.0, 2.0], angles: [0.0, 90.0]}"
RING = "{type: annulus, radii: [1.0, 2.0], angles: [0.0, 360.0]}"
GRIDS = {
    "box periodic": ([True] * 3, None, "uniform"),
    "box walls": ([False] * 3, None, "uniform"),
    "box one wall axis": ([False, True, True], None, "uniform"),
    "stretched periodic": ([True] * 3, "{type: stretched, amplitude: 0.1}", "orthogonal"),
    "stretched walls": ([False] * 3, "{type: stretched, amplitude: 0.1}", "orthogonal"),
    "wavy periodic": ([True] * 3, "{type: wavy, amplitude: 0.04}", "any"),
    "strongly wavy periodic": ([True] * 3, "{type: wavy, amplitude: 0.08}", "any"),
    "wavy walls": ([False] * 3, "{type: wavy, amplitude: 0.04}", "any"),
    "strongly wavy walls": ([False] * 3, "{type: wavy, amplitude: 0.08}", "any"),
    "sector": ([False] * 3, SECTOR, "orthogonal"),
    "ring": ([False, True, True], RING, "orthogonal"),
}
KINDS = {"uniform": 0, "orthogonal": 1, "any": 2}


def exists(star, grid):
    """Whether the star is made for the grid."""
    return KINDS[STARS[star][2]] >= KINDS[GRIDS[grid][2]]


def config(star, grid, cells, lengths, initial, time, periodic=None):
    """The text of a gemina-run configuration; `periodic` replaces the axes of the grid."""
    axes, geometry, _ = GRIDS[grid]
    periodic = periodic or axes
    flags = "[" + ", ".join("true" if p else "false" for p in periodic) + "]"
    width = {2: 3, 3: 3, 5: 4, 7: 6, 8: 4, 12: 6}[STARS[star][1]]
    star_key = "" if star == "diagonal" else f", hodge_star: {STARS[star][0]}"
    return f"""mesh:
  dim: 3
  cells: {list(cells)}
  lengths: {[float(x) for x in lengths]}
  periodic: {flags}
  grid_mapping: straight-on-primal
  stencil_width: {width}
{f'  geometry: {geometry}' if geometry else ''}
model:
  poisson_brackets: [{{type: born-infeld}}]
  hamiltonian: {{type: maxwell{star_key}}}
initial-conditions: {initial}
timestepping: {time}
"""
