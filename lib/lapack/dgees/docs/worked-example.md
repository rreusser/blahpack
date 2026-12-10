`dgees` computes the real Schur form $A = QTQ^\mathsf{T}$ of a real square matrix $A$: $Q$ is orthogonal and $T$ is quasi-upper-triangular, with a 1×1 diagonal block for each real eigenvalue and a 2×2 block for each complex-conjugate pair. Optionally it reorders $T$ so that chosen eigenvalues come first.

**Example: the stable part of a linear system.** The equation $y''' - y'' + 3y' + 5y = 0$ has solutions $e^{\lambda t}$ wherever $\lambda^3 - \lambda^2 + 3\lambda + 5 = (\lambda + 1)(\lambda^2 - 2\lambda + 5) = 0$, that is, at $\lambda = -1$ and $\lambda = 1 \pm 2i$. As a first-order system $x' = Ax$, with $x = (y'', y', y)$, the matrix is the companion matrix

$$
A = \begin{bmatrix} 1 & -3 & -5 \\ 1 & 0 & 0 \\ 0 & 1 & 0 \end{bmatrix}
$$

Only the mode with $\lambda = -1$ decays. With `sort = 'sort'`, `dgees` moves the eigenvalues that `select( wr, wi )` accepts to the top left of $T$ and returns their count as `sdim`. The first `sdim` columns of $Q$ are then an orthonormal basis for the stable subspace: initial conditions in it decay to zero.

The code below uses [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) to build the input and [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array) to read the results.

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgees from '@rreusser/blahpack/lapack/dgees/ndarray';

const A = array( [ [ 1, -3, -5 ], [ 1, 0, 0 ], [ 0, 1, 0 ] ] );

// Select the eigenvalues with negative real part:
const isStable = ( wr ) => wr < 0;

const { info, sdim, WR, WI, VS } = dgees( 'compute-vectors', 'sort', isStable, A );
// info => 0
// sdim => 1

// The eigenvalues, in the order they appear on the diagonal of T:
ndarray2array( WR );
// returns [ ~-1, ~1, ~1 ]
ndarray2array( WI );
// returns [ 0, 2, -2 ]

// T overwrites A. Its first column holds the 1×1 block for λ = -1:
A.get( 0, 0 );
// returns ~-1
A.get( 1, 0 );
// returns 0
A.get( 2, 0 );
// returns 0

// The 2×2 block [ a, b; c, a ] has eigenvalues a ± i·sqrt( -b·c ):
A.get( 1, 1 );
// returns ~1
A.get( 1, 2 ) * A.get( 2, 1 );
// returns ~-4

// The first Schur vector spans the stable subspace, ±( 1, -1, 1 )/√3:
VS.get( 1, 0 ) / VS.get( 0, 0 );
// returns ~-1
VS.get( 2, 0 ) / VS.get( 0, 0 );
// returns ~1
```

The first column of $Q$ is the eigenvector $(\lambda^2, \lambda, 1)$ at $\lambda = -1$, normalized; its sign is arbitrary. The other two columns span the invariant subspace of the pair $1 \pm 2i$. They are not eigenvectors and they are not unique, but together with the first column they form an orthogonal matrix. That is why Schur vectors are often preferred to eigenvectors: they always exist, they are perfectly conditioned, and a basis for an invariant subspace stays accurate even when the eigenvectors inside it are nearly parallel. A complex pair is selected if `select` accepts either of its eigenvalues. A positive `info` up to $N$ means the QR algorithm failed; $N+1$ and $N+2$ report problems with the reordering. With `sort = 'none'`, `select` is not called and `sdim` is 0.

To reorder an existing Schur form, use [`dtrsen`](../dtrsen) or [`dtrexc`](../dtrexc). For the eigenvectors themselves, use [`dgeev`](../dgeev).
