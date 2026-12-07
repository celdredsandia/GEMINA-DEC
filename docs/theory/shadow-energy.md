# Shadow energies of the staggered methods

A symplectic method does not conserve the energy $H$ of a linear Hamiltonian
system, but it conserves a nearby quadratic form exactly. For Störmer–Verlet
this form mixes time levels, like the classical discrete energy of the Yee
scheme. This page derives the conserved form of every staggered method in
GEMINA-DEC. The integrators report it as the statistic `shadow_energy` (and
`shadow_energy_change`, relative to the initial state), and the
[verification report](../verification/generated/maxwell-conservation.md)
checks that it stays at round-off.

## Setting

The state splits into two groups, $x_0$ and $x_1$, with linear tendencies
$x_0' = f_0(x_1)$ and $x_1' = f_1(x_0)$. For Maxwell, $x_0 = B$ and
$x_1 = D$, with $f_0(D) = -dE$, $f_1(B) = d\mathsf H$,
$E = P\star_{1/\epsilon}D$ and $\mathsf H = \star_{1/\mu}B$ ($P$ zeroes $E$
on the conducting walls). The Hamiltonian is quadratic and separable:

$$
H(x) = \tfrac12\langle x_0, x_0\rangle_H + \tfrac12\langle x_1, x_1\rangle_H ,
\qquad \langle u, v\rangle_H = \langle u, \nabla H(v)\rangle ,
$$

where $\langle\cdot,\cdot\rangle$ is the topological pairing of a form with
its gradient. For Maxwell,
$\langle B_1, B_2\rangle_H = \langle B_1, \star_{1/\mu}B_2\rangle$ and
$\langle D_1, D_2\rangle_H = \langle D_1, P\star_{1/\epsilon}D_2\rangle$.
Both are symmetric, because the material Hodge stars are diagonal.

The semi-discrete system conserves $H$ for every state:
$0 = \tfrac{d}{dt}H = \langle x_0, f_0(x_1)\rangle_H + \langle x_1, f_1(x_0)\rangle_H$.
Since $x_0$ and $x_1$ are independent, this gives the adjoint relation

$$
\langle u_0, f_0(v_1)\rangle_H = -\langle f_1(u_0), v_1\rangle_H
\quad\text{for all } u_0, v_1 .
\tag{1}
$$

So $L_1 = -f_1 f_0$ (on group 1) and $L_0 = -f_0 f_1$ (on group 0) are
self-adjoint and positive semi-definite in $\langle\cdot,\cdot\rangle_H$,
because $\langle u, L_1 v\rangle_H = \langle f_0 u, f_0 v\rangle_H$. For
Maxwell, $L_1$ is the discrete curl-curl operator acting on $D$, and its
eigenvalues $\omega^2$ are the squared frequencies of the cavity modes.

## Störmer–Verlet: a mixed-time-level energy

Störmer–Verlet (half kick, drift, half kick) is the leapfrog scheme with
$x_0$ at half-integer times. The run's synchronized $x_0^n$ is the average
of $x_0^{n\pm 1/2}$:

$$
x_0^{n+1/2} = x_0^{n-1/2} + \Delta t\,f_0(x_1^n),\qquad
x_1^{n+1} = x_1^n + \Delta t\,f_1(x_0^{n+1/2}),\qquad
x_0^{n\pm1/2} = x_0^n \pm \tfrac{\Delta t}{2} f_0(x_1^n).
$$

**Claim.** The leapfrog conserves

$$
\tilde H^n = \tfrac12\langle x_1^n, x_1^n\rangle_H
 + \tfrac12\langle x_0^{n+1/2}, x_0^{n-1/2}\rangle_H .
$$

**Proof.** Write $\Sigma = x_1^{n+1} + x_1^n$. The two kicks give
$x_0^{n+3/2} - x_0^{n-1/2} = \Delta t\,f_0(\Sigma)$, so

$$
\tilde H^{n+1} - \tilde H^n
= \tfrac12\langle x_1^{n+1} - x_1^n, \Sigma\rangle_H
 + \tfrac12\langle x_0^{n+1/2}, x_0^{n+3/2} - x_0^{n-1/2}\rangle_H
= \tfrac{\Delta t}{2}\Big(\langle f_1(x_0^{n+1/2}), \Sigma\rangle_H
 + \langle x_0^{n+1/2}, f_0(\Sigma)\rangle_H\Big) = 0
$$

by (1). $\square$

For Maxwell this is

$$
\tilde H^n = \tfrac12\langle D^n, P\star_{1/\epsilon}D^n\rangle
 + \tfrac12\langle B^{n+1/2}, \star_{1/\mu}B^{n-1/2}\rangle .
$$

Substituting $x_0^{n\pm1/2}$ gives the same form in terms of the
synchronized state:

$$
\tilde H^n = H(x^n) - \frac{\Delta t^2}{8}\,\langle f_0(x_1^n), f_0(x_1^n)\rangle_H
= H(x^n) - \frac{\Delta t^2}{8}\,\langle dE^n, \star_{1/\mu}\,dE^n\rangle .
$$

On a mode of frequency $\omega$ this is
$\tfrac12|p|^2 + \tfrac12\big(1 - \tfrac{(\omega\Delta t)^2}{4}\big)|q|^2$.
It is positive definite exactly when $\omega\Delta t < 2$, the stability limit
of the method. So the invariant also proves stability.

With `half_steps: D` the groups exchange roles (drift-kick-drift: half steps
of $D$), and the conserved form is the other mixed one,
$\tfrac12\langle B^n, \star_{1/\mu}B^n\rangle + \tfrac12\langle D^{n+1/2}, P\star_{1/\epsilon}D^{n-1/2}\rangle
= H(x^n) - \tfrac{\Delta t^2}{8}\langle d\mathsf H^n, P\star_{1/\epsilon}\,d\mathsf H^n\rangle$.

## The Yee scheme

`yee` is the same leapfrog without the synchronization: the run's state holds
$x_1^n$ and $x_0^{n+1/2}$ (or $x_0^n$ and $x_1^{n+1/2}$ with
`half_steps: D`), as in classical FDTD codes. It differs from Störmer–Verlet
only in what it stores: from the same synchronized start, its half-step
group after $n$ steps is Störmer–Verlet's $x_0^n + \tfrac{\Delta t}{2}f_0(x_1^n)$,
and the other group is identical. Its shadow energy is therefore the
mixed-time-level form above, with $x_0^{n-1/2} = x_0^{n+1/2} - \Delta t\,f_0(x_1^n)$
computed from the stored state. Its plain `energy` statistic mixes the two
time levels and is not meaningful, and errors against an exact solution at
the run's time are first order in the half-step group, which is
$\Delta t/2$ ahead.

## Modified-equation leapfrog

`leapfrog-me4` is leapfrog with corrected tendencies:

$$
x_1^{n+1} = x_1^n + \Delta t\,W_1 f_1(x_0^{n+1/2}),\qquad
x_0^{n+3/2} = x_0^{n+1/2} + \Delta t\,W_0 f_0(x_1^{n+1}),
$$

with $W_g = 1 - \tfrac{\Delta t^2}{24}L_g$. Because $f_1 L_0 = L_1 f_1$, the
drift is also $x_1^{n+1} = x_1^n + \Delta t\,f_1(W_0x_0^{n+1/2})$. $W_0$ is
self-adjoint in $\langle\cdot,\cdot\rangle_H$, so the proof above goes
through with $W_0$ moved across the pairing:

$$
\langle f_1(W_0 x_0^{n+1/2}), \Sigma\rangle_H
 + \langle x_0^{n+1/2}, W_0 f_0(\Sigma)\rangle_H
= -\langle W_0 x_0^{n+1/2}, f_0(\Sigma)\rangle_H + \langle W_0 x_0^{n+1/2}, f_0(\Sigma)\rangle_H = 0 .
$$

So `leapfrog-me4` conserves the same mixed-time-level form
$\tilde H^n = \tfrac12\langle x_1^n, x_1^n\rangle_H + \tfrac12\langle x_0^{n+1/2}, x_0^{n-1/2}\rangle_H$.
The method keeps $x_0^{n+1/2}$ internally, and
$x_0^{n-1/2} = x_0^{n+1/2} - \Delta t\,W_0 f_0(x_1^n)$. At the first step the
diagnostic uses the half-step state that the method starts from, the
Taylor series in the equation's derivatives.

## Symmetric splittings and compositions

The compositions of Störmer–Verlet (Yoshida, Suzuki, Kahan–Li) and the
Blanes–Moan splittings are sequences of kicks and drifts. There is no
natural pair of half-step levels, but the step map still conserves a
quadratic form that is a polynomial in $\Delta t^2 L_g$.

**Modes.** Let $q$ be an eigenvector of $L_1$ with $L_1 q = \omega^2 q$ and
$\omega > 0$, and let $p = f_0(q)/\omega$. Then $f_0(q) = \omega p$ and
$f_1(p) = -\omega q$, so a kick by $c\,\Delta t$ and a drift by
$c\,\Delta t$ act on the coefficients of $(q, p)$ as they act on the
harmonic oscillator $q' = \omega p$, $p' = -\omega q$. The modes with
$\omega = 0$ are fixed by every step, and so are the vectors of group 0 that
are $\langle\cdot,\cdot\rangle_H$-orthogonal to $f_0$ of group 1. By (1),
these subspaces are orthogonal, so the state decomposes into
independent oscillators and fixed parts.

**Invariant of one oscillator.** With $h = \omega\Delta t$, a kick-drift
sequence maps $(q, p)$ by a matrix $\begin{pmatrix} a & b\\ c & d\end{pmatrix}$
whose entries are polynomials in $h$, with $\det = 1$. The entries $a$ and $d$
are even and $b$ and $c$ are odd. For a palindromic sequence (every scheme
here), time reversibility gives $a = d$. Then

$$
Q(q, p) = \beta(h^2)\,p^2 + \gamma(h^2)\,q^2,\qquad
\beta = \frac{b(h)}{h},\quad \gamma = -\frac{c(h)}{h},
$$

is invariant. To check this, write $M^{\mathsf T} \operatorname{diag}(\gamma, \beta)\,M$.
The off-diagonal entry is $a b\gamma + c d\beta = \tfrac{ab}{h}(-c) + \tfrac{cd}{h} b = 0$
because $a = d$. The diagonal entries are $a^2\gamma + c^2\beta = \tfrac{-c}{h}(a^2 - bc) = \gamma$
and $b^2\gamma + d^2\beta = \tfrac{b}{h}(d^2 - bc) = \beta$, by $ad - bc = 1$. Both
polynomials start with 1, because the drift and kick coefficients each sum
to 1.

**Lifting to the system.** Replacing $h^2$ by $\Delta t^2L_g$ gives

$$
\tilde H = \tfrac12\big\langle x_0, \beta(\Delta t^2 L_0)\,x_0\big\rangle_H
 + \tfrac12\big\langle x_1, \gamma(\Delta t^2 L_1)\,x_1\big\rangle_H ,
$$

which restricts to $\tfrac12 Q$ on each mode (using $L_0 p = \omega^2 p$) and
to $H$ on the fixed parts. So $\tilde H$ is conserved exactly. Each power of
$L_g$ costs one evaluation of each tendency. For Störmer–Verlet,
$\beta = 1$ and $\gamma = 1 - h^2/4$, which is the mixed-time-level form above.
`shadow_polynomials()` builds $\beta$ and $\gamma$ from a scheme's kicks and
drifts, and the integrator evaluates $\tilde H$ by Horner's rule.

**How close it is to $H$.** For a method of order $p$, $b = \sin h + O(h^{p+1})$
and $c = -\sin h + O(h^{p+1})$, so $\beta$ and $\gamma$ both equal
$\sin h/h + O(h^p)$. Then

$$
\tilde H = \underbrace{\tfrac12\langle x_0, s(\Delta t^2L_0) x_0\rangle_H
 + \tfrac12\langle x_1, s(\Delta t^2L_1) x_1\rangle_H}_{\text{an invariant of the exact flow}}
 + O(\Delta t^p),\qquad s(h^2) = \frac{\sin h}{h} .
$$

The first part differs from $H$ by $O(\Delta t^2)$ for every method, so
$\tilde H - H$ is $O(\Delta t^2)$ even for the eighth-order composition.
That is the price of a polynomial form. (The invariant is unique only up to a
factor on each mode, and the form that matches $H$ to $O(\Delta t^p)$,
$\tfrac12|x_0|_H^2 + \tfrac12\langle x_1, (\gamma/\beta)(\Delta t^2L_1)x_1\rangle_H$,
would need a linear solve.) What matters for verification is that
$\tilde H$ is conserved to round-off: its change measures how exactly the
implementation realizes the scheme, while the change of $H$ mixes in the
truncation error.

## Methods without a shadow energy

- **`staggered-ab`** has characteristic roots $(z-1)^2 + h^2 z\beta(z)^2 = 0$
  strictly inside the unit circle for $h > 0$: at $h = 0.5$ the principal
  roots have modulus 0.9975 (order 3) and 0.9994 (order 4). The method damps
  every mode, so it conserves no quadratic form.
- **Runge–Kutta methods** damp or amplify the modes too.
- **`energy-conserving`** conserves $H$ itself (to the Newton tolerance), so
  it needs no shadow energy.

These integrators report no `shadow_energy` column. Neither do models that
are not linear and partitioned.
