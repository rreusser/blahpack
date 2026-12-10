`dggev` solves the generalized eigenproblem $Av = \lambda Bv$ for a pair of square real matrices $(A, B)$. Neither matrix needs to be symmetric, and $B$ may be singular. Each eigenvalue comes back as a pair $(\alpha, \beta)$ with $\lambda = \alpha / \beta$. When $\beta = 0$, the eigenvalue is infinite, and you get that information instead of a division by zero.

**Example: a damped oscillator.** The equation $m\ddot{x} + c\dot{x} + kx = 0$ has solutions $x = e^{\lambda t}$ wherever $m\lambda^2 + c\lambda + k = 0$. With the state $(x, \dot{x})$, this quadratic becomes a 2×2 generalized eigenproblem:

$$
\underbrace{\begin{bmatrix} 0 & 1 \\ -k & -c \end{bmatrix}}_{A}
\begin{bmatrix} x \\ \dot{x} \end{bmatrix}
= \lambda
\underbrace{\begin{bmatrix} 1 & 0 \\ 0 & m \end{bmatrix}}_{B}
\begin{bmatrix} x \\ \dot{x} \end{bmatrix}
$$

With $m = 2$, $c = 4$ and $k = 10$, the roots are $\lambda = -1 \pm 2i$: the motion oscillates at angular frequency 2 and decays like $e^{-t}$.

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dggev from '@rreusser/blahpack/lapack/dggev/ndarray';

const A = array( [ [ 0, 1 ], [ -10, -4 ] ] );
const B = array( [ [ 1, 0 ], [ 0, 2 ] ] );

const { info, ALPHAR, ALPHAI, BETA, VR } = dggev( 'no-vectors', 'compute-vectors', A, B );
// info => 0

// λ = (ALPHAR + i·ALPHAI) / BETA:
const re = ALPHAR.get( 0 ) / BETA.get( 0 );
// returns -1
const im = ALPHAI.get( 0 ) / BETA.get( 0 );
// returns 2
```

`ALPHAR`, `ALPHAI` and `BETA` are not the eigenvalues themselves. They are scaled so that each one is comparable in size to the norm of $A$ or $B$. Divide only once you know that $\beta \ne 0$.

A complex-conjugate pair occupies two adjacent slots: entry $j$ has a positive `ALPHAI` and entry $j+1$ holds its conjugate. `VR` stores the pair's eigenvectors in the same packed form: $v_j = \mathrm{VR}_{:,j} + i\,\mathrm{VR}_{:,j+1}$ and $v_{j+1} = \overline{v_j}$.

```js
ndarray2array( VR );
// returns [ [ -0.2, -0.4 ], [ 1, 0 ] ]
```

So $v = (-0.2 - 0.4i,\ 1)$: the velocity is $\lambda x$, as it should be. Each eigenvector is scaled so that its largest component has $|\mathrm{Re}| + |\mathrm{Im}| = 1$.

**The massless limit.** If you set $m = 0$, the equation drops to first order, $c\dot{x} + kx = 0$, and has a single finite root, $\lambda = -k/c = -2.5$. Now $B$ is singular. A standard eigensolver applied to $B^{-1}A$ would fail, but `dggev` returns the second eigenvalue as infinite:

```js
const A0 = array( [ [ 0, 1 ], [ -10, -4 ] ] );
const B0 = array( [ [ 1, 0 ], [ 0, 0 ] ] );

const out = dggev( 'no-vectors', 'no-vectors', A0, B0 );
const finite = out.ALPHAR.get( 0 ) / out.BETA.get( 0 );
// returns -2.5
const beta = out.BETA.get( 1 );
// returns 0
```

When $B$ is symmetric positive definite, as a mass matrix usually is, use [`dsygv`](../dsygv) instead. It returns real eigenvalues directly and is faster.
