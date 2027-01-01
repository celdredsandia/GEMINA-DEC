# The Hodge Laplacian

The `hodge-laplacian` model solves source problems, eigenproblems and the
heat flow of the Hodge Laplacian on $k$-forms in a box, $0 \le k \le n$,
straight or twisted, with constant or variable material coefficients. The keys
are in [Models](../user-guide/models.md#hodge-laplacian); this page describes
the problem, its boundary conditions, the discretization and the coefficients.

## Forms and boundary conditions

On a $k$-form $u$ the Hodge Laplacian is

$$
L u = d \delta u + \delta d u, \qquad \delta = (-1)^{k} \star^{-1} d \star ,
$$

which is $-\nabla^2$ on every Cartesian component. It is the gradient of the
energy $\tfrac12 (du, du) + \tfrac12 (\delta u, \delta u)$ in the $L^2$ inner
product, so $L$ is symmetric and non-negative. Each face of the box takes one
of two kinds of condition:

- **essential**: $\mathrm{tr}\, u$ and $\mathrm{tr}\, \delta u$ prescribed;
- **natural**: $\mathrm{tr} \star u$ and $\mathrm{tr} \star du$ prescribed.

The Hodge star swaps them: $\star$ commutes with $L$, so $v = \star u$ solves
the problem of an $(n-k)$-form of the opposite orientation with every face's
type swapped. With vector proxies in 3D, a 0-form $u$ has $u$ (essential) or
$\partial_n u$ (natural), a 1-form $\mathbf u$ has $\mathbf n \times \mathbf u$
and $\nabla\cdot\mathbf u$ (essential) or $\mathbf n\cdot\mathbf u$ and
$\mathbf n \times \nabla\times\mathbf u$ (natural), and a 2-form and a 3-form
are the star conjugates of those. In 1D the trace of a 1-form on a point
vanishes, so the essential condition of $f\,dx$ is $f' = 0$ and the natural
one $f = 0$.

**Harmonic forms.** The kernel of $L$ with the conditions is the forms with
$du = 0$ and $\delta u = 0$ that satisfy them. In a box they are the constant
forms $dx^A$ that the faces allow: per axis a factor $1 + t$ (periodic), $1$
(natural on both faces), $t$ (essential on both) or $0$ (one of each) of the
Poincaré polynomial, whose $t^k$ coefficient counts them. A source problem is
solvable when $f$ is orthogonal to them; the solution is then unique up to a
harmonic part, which the model sets to the manufactured solution's.

## Discretization

A discrete $k$-form is a cochain of DecLib++, hosted on the primal or the dual
complex as `mesh.grid_mapping` places it. With the exterior derivatives $D_j$
(exact on cochains) and the diagonal weights $W_j$ of the $L^2$ inner product
(the pairing signs times the diagonal Hodge star),

$$
K = W_k L = W_k D_{k-1} W_{k-1}^{-1} D_{k-1}^T W_k + D_k^T W_{k+1} D_k ,
$$

symmetric and positive semidefinite, and the eigenproblem is the pencil
$K v = \lambda W_k v$. How the conditions enter depends on the host:

| Host | `essential` | `natural` |
|---|---|---|
| primal | constrained boundary values, $\mathrm{tr}\,\delta u$ through the zeroed rows of $\delta u$ | implicit: the integrals of $W_i \wedge \star u$ and $W_i \wedge \star du$ over the face, with the basis $W_i$ of the Hodge star |
| dual | values on the extended dual boundary cells | none directly: solve for $\star u$ on the primal complex |

The last cell is the Hodge-dual route: the model solves for `star_u`. The
mixed formulation adds $\sigma = \delta u$ as an unknown; its Schur complement
is $K$ exactly, so both formulations give the same discrete solution.

**Accuracy.** $u$, $du$ and $\delta u$ converge at second order in the
weighted norms for every degree, orientation and boundary set, with two
boundary-cell exceptions when the data are nonzero. A dual-hosted form with
essential faces converges at 3/2 in $L^2$ and first order in the largest
value, because its data sit on half cells; so it does with the other
second-order stars. High-order stars keep there the order that they have on the
primal complex, since their mass matrices, taken with the metric on the dual
complex, read the values of every form at the walls. A primal-hosted $k$-form ($k \ge 1$)
with natural faces on two or more axes has a first-order largest error at the
corners, where the cells are quarter cells; its $L^2$ error stays second order.
Eigenvalues converge at second order.

## The heat flow

With a time-stepping run the model integrates $u_t = -(L u - f)$, the
gradient flow of the energy, with the boundary data held fixed: the solution
relaxes to the steady solution plus the harmonic part of the initial state.
In semi-discrete form $W_k u_t = -(K u - W_k f)$ is linear and stiff (the
largest eigenvalue grows like $h^{-2}$), so the diagonally implicit methods
are the ones to use; the linearization is exact. A box eigenform $u_0$ with
homogeneous traces and no source decays as $e^{-\lambda t} u_0$ (with
constant coefficients, its exact and coexact parts at the two scaled rates
below). On a uniform grid the projected eigenform is also an eigenvector of
the discrete operator, with a discrete eigenvalue $\lambda_h$ that is a
second-order approximation of $\lambda$, so $e^{-\lambda_h t} v$ is the
exact semi-discrete solution: the tests measure the temporal order of each
implicit method against it, free of spatial error.

## Material coefficients

A coefficient problem weights the inner product of $j$-forms by a positive
function $w_j$ (or a tensor on 1-forms and $(n-1)$-forms, see below):

$$
(\alpha, \beta)_{w_j} = \int_\Omega w_j\, \alpha \wedge \star \beta
                      = \int_\Omega \alpha \wedge \star_{w_j} \beta,
\qquad \star_w = w \star .
$$

The adjoint of $d$ in these inner products is the weighted codifferential
$\delta_w = w_{k-1}^{-1} \delta\, w_k$ on $k$-forms, and the weighted Hodge
Laplacian is

$$
L_w u = d \delta_w u + \delta_w d u
      = w_k^{-1} \delta (w_{k+1}\, du) + d\big(w_{k-1}^{-1} \delta (w_k u)\big).
$$

Only three weights enter a $k$-form problem: the *lower* weight $w_{k-1}$, the
*mass* weight $w_k$ and the *upper* weight $w_{k+1}$. $L_w$ is self-adjoint in
$(\cdot,\cdot)_{w_k}$, so its eigenvalues are real and non-negative with
$w_k$-orthogonal eigenforms, and $K = W_k L_w$, with the material weights
$W_j$ in place of the unit ones, is symmetric. With constant weights the two
halves scale separately,

$$
L_w = \frac{w_{k+1}}{w_k}\, \delta d + \frac{w_k}{w_{k-1}}\, d \delta ,
$$

which gives exact reference spectra: each eigenspace of $L$ at
$\lambda > 0$ splits into its exact part, an eigenspace of $L_w$ at
$\lambda w_k / w_{k-1}$, and its coexact part, at $\lambda w_{k+1}/w_k$. The
Hodge star conjugates a weighted $k$-form problem into an $(n-k)$-form problem
with the reciprocal weights in reverse order:
$\star_{w_k} L_w = \pm L_{w'} \star_{w_k}$ with
$w' = (1/w_{k+1}, 1/w_k, 1/w_{k-1})$ on degrees $(n-k-1, n-k, n-k+1)$.

**Weighted harmonic forms.** The kernel of $L_w$ still has the dimension of
the Betti number, but its forms depend on the mass weight. For $k = 0$ they
are the constants. For $k = n$ they are $w_n^{-1}$ times the unweighted ones.
For $0 < k < n$ with a variable mass weight the model corrects each constant
form $h_0$ to $h_0 + D\varphi$ with $P D^T W_k (h_0 + D\varphi) = 0$
(MINRES with Jacobi, options prefix `hodge_harmonic_`; the system is singular
but consistent) and orthonormalizes them in the weighted inner product.

### Physical names

The coefficients are named physically, never by slot. The `physics` and the
degree $k_s$ of the *straight* form of the problem decide which slot each name
fills and whether it enters inverted:

| `physics` | straight $k_s$ | lower $w_{k_s-1}$ | mass $w_{k_s}$ | upper $w_{k_s+1}$ |
|---|---|---|---|---|
| diffusion | 0 (temperature $T$) | | `density` $\rho c$ | `conductivity` $\kappa$ |
| diffusion | $n-1$ (flux $q$, $n \ge 2$) | `gauge` | 1/`conductivity` | 1/`density` |
| diffusion | $n$ (a density) | 1/`conductivity` | 1/`density` | |
| electromagnetics | 1 ($E$) | `gauge` | `permittivity` $\varepsilon$ | 1/`permeability` $\mu$ |
| electromagnetics | 2 ($B$, $n = 3$) | `gauge` | 1/`permeability` | |
| electromagnetics | 0 (potential $\phi$) | | | `permittivity` |
| electromagnetics | $n$ (charge density) | 1/`permittivity` | | |

So $k_s = 0$ diffusion is $(\rho c)^{-1}\,(-\nabla\cdot \kappa \nabla T)$, and
$k_s = 1$ electromagnetics in 3D is
$\varepsilon^{-1} \nabla\times(\mu^{-1}\nabla\times E)$ plus a gauge-weighted
gradient of the divergence. Diffusion has no proxy for straight 1-forms in 3D;
use electromagnetics. A twisted $k$-form problem uses the names of its star
conjugate, the straight $(n-k)$-form problem, with the reciprocal weights in
reverse order, so a twisted 0-form diffusion problem takes `density` and
`conductivity` in the same roles as the straight one. A name the problem has
no slot for is a configuration error; a slot without a name has weight 1.

**Diagonal tensors.** `conductivity`, `permittivity` and `permeability` may be
diagonal tensors $\mathrm{diag}(K_1, \dots, K_n)$ where their slot weights
1-forms or $(n-1)$-forms. The tensor acts on the vector proxy: on a field
intensity (gradient, $E$), a 1-form, component $i$ is the one tangent to the
edge; on a flux ($q$, $D$, $B$), an $(n-1)$-form, it is the one normal to the
face. In 2D both are degree 1, so the reading follows the proxy: the gradient
of $k_s = 0$ diffusion and $E$ read 1-forms, the diffusive flux and $D$ read
fluxes. `permeability` is a tensor only in 3D ($B$ is a 2-form, a scalar, in
2D). `gauge` and `density` are always scalars.

**Full tensors.** A symmetric positive definite $K$ with off-diagonal entries
acts on the same proxies. On the basis components of the solved form the weight
is the matrix $s_A s_B K_{ab}$, or $s_A s_B (K^{-1})_{ab}$ where the coefficient
enters inverted, with $a$ the axis of the proxy of $dx^A$ (tangent to an
intensity, normal to a flux) and $s_A$ the sign that $\star$ gives $dx^A$ on
the way. A manufactured source takes the derivatives of this matrix, of the
inverse too. The matrix is not diagonal, so the diagonal star has no weights
$\bar w_\sigma$ for it. The Galerkin, collocation, discrete geometric and
metric-averaged stars integrate it as they do the metric of a mapped mesh.

A map and a tensor are the same thing. With $x = X(\xi)$ and $J = \partial X / \partial \xi$, the
unweighted problem on the mapped grid is the problem on the box of $\xi$ with
the weights $\det J$ on functions, $\det J\, J^{-1} J^{-T}$ on 1-forms and
$1/\det J$ on $n$-forms.

### The material Hodge star

DecLib++'s material star multiplies the diagonal star by one averaged
coefficient per primal–dual pair $(\sigma, \star\sigma)$,

$$
(\star_w)_{\sigma\sigma} = \bar w_\sigma \frac{|\star\sigma|}{|\sigma|},
$$

with the same $\bar w_\sigma$ on the star of the opposite complex, so
$\star_{1/w} \star_w = \pm 1$ exactly when $1/w$ is the reciprocal of the same
material (`Material::reciprocal()`). The average (`coefficients.average`) is
taken over the *diamond* of the pair, the region spanned by $\sigma$ and
$\star\sigma$:

- `point`: $w$ at the pair centre;
- `arithmetic` and `harmonic`: the means over the diamond;
- `layered` (the default): harmonic along the member of the pair that carries
  the field intensity, of the arithmetic mean across the member that carries
  the flux ("in series along the integration cell, in parallel across the flux
  cell", as in the finite integration technique). It is exact for layered
  media whose interfaces lie on primal grid planes.

Which member carries the intensity depends on how the coefficient enters. A
coefficient with power 1 maps the straight form (an intensity, such as $E$) to
the twisted one (a flux, $D = \varepsilon E$), so its layered average is
harmonic along the straight member. A coefficient that enters inverted maps a
straight flux to a twisted intensity ($H = B/\mu$, or the twisted gradient of
$k_s = n$ diffusion), so its layered average is harmonic along the *twisted*
member. The model chooses the side from the table above; with the wrong side a
1D two-layer eigenproblem converges erratically. All averages are second order
for smooth coefficients, first order on the half diamonds at a physical
boundary, which does not lower the observed rates. Natural data reach the
operators through $\star(w_k u)$ and $\star(w_{k+1} du)$ in the integrals over
the walls, and essential data carry $\mathrm{tr}\, \delta_w u$.

### Exact spectra of layers and tensors

The nonzero eigenvalues of $L_w$ on $k$-forms are those of the coexact family $C_k$, of
$w_k^{-1} \delta w_{k+1} d$, and of $C_{k-1}$, whose derivatives are the exact eigenforms. The zeros are the
harmonic forms, which the weights do not change in number.

**Layers.** Let diagonal weights depend on one coordinate $z$ only. Each family separates into problems across the layers,

$$
-(p\, u')' + q\, u = \lambda\, r\, u ,
$$

one for each wave vector $\kappa$ of the box along the layers, with the conditions of a function (*primal*) or the swapped ones
(*dual*):

| Family | $p$ | $q$ | $r$ | Conditions |
|---|---|---|---|---|
| $C_0$, functions | $w_1^z$ | $\sum_a w_1^a \kappa_a^2$ | $w_0$ | primal |
| $C_{n-1}$, $u = \star(w_n\, dv)$ | $1/w_{n-1}^{\hat z}$ | $\sum_a \kappa_a^2 / w_{n-1}^{\hat a}$ | $1/w_n$ | dual |
| $C_1$ in 3D, $u(z)$ times a coexact or harmonic 1-form along the layers | $w_2^{zx}$ | $\kappa^2 w_2^{xy}$ | $w_1^x$ | primal |
| $C_1$ in 3D, $u(z)\, dz \wedge d\varphi = w_2\, dv$ | $1/w_1^x$ | $\kappa^2 / w_1^z$ | $1/w_2^{zx}$ | dual |

Here $\hat a$ is the component without $dx^a$. The last two are the two polarizations of a layered medium, and need weights that are
equal along $x$ and $y$. In a layer the solution is a sine or an exponential, so $(u, p u')$ crosses it
by a $2 \times 2$ matrix. The angle $\theta$ of that vector, $\tan\theta = u / (p u')$, grows with $\lambda$ and passes one multiple of
$\pi$ per zero of $u$. Between walls the $j$-th eigenvalue is where $\theta$ reaches its $j$-th target, found by bisection, so none is
missed. On a periodic axis the matrix $T$ of one period turns every start vector by an angle between $\psi - \alpha$ and
$\psi + \alpha$, with $\psi$ the angle of its rotation and $\sin\alpha = (s_1 - s_2)/(s_1 + s_2)$ from its singular values. The pair of eigenvalues
$2m-1$ and $2m$ is where the largest and the smallest angle reach $2\pi m$. These are simple roots when the two coincide,
where the usual condition $\mathrm{tr}\, T = 2$ has a double root and loses half the digits.

**Constant tensors.** On a periodic box the eigenforms are plane waves. For each wave vector $q$ the
eigenvalues are those of a symmetric pencil of the size of the number of components,

$$
D_q^T W_{k+1} D_q + W_k D_q' W_{k-1}^{-1} D_q'^T W_k \quad\text{against}\quad W_k,
\qquad D_q = q \wedge \cdot\ \text{on } k\text{-forms},\quad D_q' = q \wedge \cdot\ \text{on } (k-1)\text{-forms}.
$$

### Manufactured solutions and verification

A manufactured source needs derivatives of the coefficients, so source
problems take smooth coefficients (numbers and `sine` or `constant` profiles);
`layers`, `step`, `checkerboard` and checkpoint coefficients are for eigenproblems and
`source: none`. The forcing $L_w u$ and the traces are evaluated pointwise
from the value, gradient and Hessian of $u$ and of each coefficient (product
and chain rules).

The tests (`tests/test_hodge_coefficients.cpp`) check these jets against
finite differences, and check that unit weights given explicitly reproduce
the unweighted problem. They check that DecLib++'s weighted
`hodge_laplacian` equals the operator composed from $D_j$ and the material
weights, symmetric, with the weighted harmonic forms in its kernel. Source
problems with a different `sine` coefficient in every slot, and diagonal
tensors where allowed, converge at second order in $u$, $du$ and
$\delta_w u$, primal and mixed, except the half-cell class above. With
weights its data are larger and its asymptotic rate appears later, so it is
measured from 64 cells. Constant weights reproduce the split spectrum at
second order. For variable weights each level is
compared with the next (self-convergence: for order $p$ and refinement
factor 2,
$|\lambda_j - \lambda_{j+1}| = (1 - 2^{-p}) C h_j^p + \dots$). Smooth and
layered media converge at second order once near-degenerate eigenvalues
have separated, between 32, 64 and 128 cells in 2D. The layered ones converge to the exact spectrum above.

`tests/test_hodge_tensors.cpp` checks the exact spectra against each other (constant weights given as layers, as plane waves and as
scaled box modes, and a shear as a tensor), and the discrete ones against them for every degree and
orientation with five stars. The wavy grid without weights and the uniform grid with the wavy
map's tensor both converge to the spectrum of the box.

**Limitations.** DecLib++'s boundary Hodge stars have no material version,
which matters only for problems that use them directly; the model's natural
data go through the weighted stars above. The exact spectrum of a layered 1D
medium (a transcendental equation) is not used as a reference.
