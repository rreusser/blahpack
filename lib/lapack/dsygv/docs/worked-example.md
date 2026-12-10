`dsygv` computes all eigenvalues $\lambda$, and optionally the eigenvectors $x$, of the generalized problem $Ax = \lambda Bx$, where $A$ is real symmetric and $B$ is symmetric positive definite.

**Example: vibration modes of two masses.** A mass $m_1 = 1$ and a mass $m_2 = 2$ sit in a line between two walls, joined by three springs: $k_1 = 1$ from the left wall to $m_1$, $k_2 = 2$ between the masses, and $k_3 = 2$ from $m_2$ to the right wall. The equations of motion are $M\ddot{x} + Kx = 0$, with the stiffness and mass matrices

$$
K = \begin{bmatrix} k_1 + k_2 & -k_2 \\ -k_2 & k_2 + k_3 \end{bmatrix} = \begin{bmatrix} 3 & -2 \\ -2 & 4 \end{bmatrix},
\qquad
M = \begin{bmatrix} 1 & 0 \\ 0 & 2 \end{bmatrix}.
$$

A normal mode $x(t) = x \cos \omega t$ solves $Kx = \omega^2 Mx$. Here $\det(K - \lambda M) = 2\lambda^2 - 10\lambda + 8 = 2(\lambda - 1)(\lambda - 4)$, so $\omega^2 = 1$ and $4$: the modes vibrate at angular frequencies 1 and 2. In the slow mode the masses move together, $x \propto (1, 1)$; in the fast mode they move apart, $x \propto (2, -1)$.

The code below uses [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) to build the inputs and [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array) to read the results. `itype = 1` selects the form $Ax = \lambda Bx$.

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dsygv from '@rreusser/blahpack/lapack/dsygv/ndarray';

const K = array( [ [ 3, -2 ], [ -2, 4 ] ] );
const M = array( [ [ 1, 0 ], [ 0, 2 ] ] );

const { info, w } = dsygv( 1, 'compute-vectors', 'upper', K, M );
// info => 0

// The eigenvalues ω², in ascending order:
ndarray2array( w );
// returns [ 1, 4 ]

// The modes overwrite `K`, one per column:
ndarray2array( K );
// returns [ [ ~-0.57735, ~-0.8165 ], [ ~-0.57735, ~0.40825 ] ]
```

The columns are $-(1, 1)/\sqrt{3}$ and $-(2, -1)/\sqrt{6}$. Each mode is determined only up to sign, so these negations are just as valid. They are normalized against the mass matrix, not to unit length: $x^\mathsf{T} M x = 1$ for each column, and $x_1^\mathsf{T} M x_2 = 0$ between them. `M` is overwritten by its Cholesky factor, here $\operatorname{diag}(1, \sqrt{2})$. With `'upper'`, only the upper triangles of `K` and `M` are read. A positive `info` of at most $N$ means the eigensolver failed to converge; a larger one, $N + i$, means `M` is not positive definite (its leading $i \times i$ minor is not positive).

If you need only some of the eigenvalues, use [`dsygvx`](../dsygvx). If $B$ is not symmetric positive definite, or $A$ is not symmetric, use [`dggev`](../dggev), which handles general pencils.
