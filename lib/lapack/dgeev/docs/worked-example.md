`dgeev` computes all eigenvalues $\lambda$ of a real nonsymmetric square matrix $A$ and, optionally, the right eigenvectors $Av = \lambda v$ and the left eigenvectors $u^\mathsf{H} A = \lambda u^\mathsf{H}$.

**Example: the stationary distribution of a Markov chain.** A walker moves among three states. From an end state it stays with probability 0.8 and steps to the middle with probability 0.2. From the middle it stays with probability 0.8 and steps to either end with probability 0.1. Let $P_{ij}$ be the probability of moving from state $j$ to state $i$, so that each column of $P$ sums to 1:

$$
P = \begin{bmatrix} 0.8 & 0.1 & 0 \\ 0.2 & 0.8 & 0.2 \\ 0 & 0.1 & 0.8 \end{bmatrix}
$$

A probability vector $p$ evolves as $p \mapsto Pp$, so the long-run distribution $\pi$ satisfies $P\pi = \pi$: it is the right eigenvector for $\lambda = 1$. (With the row-stochastic convention, $P^\mathsf{T}$, it would be the left eigenvector, which `dgeev` returns in `VL`.) Balancing the flows between neighbors, $0.2\,\pi_1 = 0.1\,\pi_2$ and $0.1\,\pi_2 = 0.2\,\pi_3$, gives $\pi = (1/4,\ 1/2,\ 1/4)$.

The code below uses [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) to build the input and [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array) to read the results.

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgeev from '@rreusser/blahpack/lapack/dgeev/ndarray';

const P = array( [ [ 0.8, 0.1, 0 ], [ 0.2, 0.8, 0.2 ], [ 0, 0.1, 0.8 ] ] );

const { info, WR, WI, VR } = dgeev( 'no-vectors', 'compute-vectors', P );
// info => 0

// The eigenvalues are real (WI is zero) and come back in no particular order:
ndarray2array( WR );
// returns [ ~0.6, ~0.8, ~1 ]
ndarray2array( WI );
// returns [ 0, 0, 0 ]

// Find the eigenvalue 1 and rescale its eigenvector to sum to 1:
let j = 0;
for ( let i = 1; i < 3; i++ ) {
	if ( WR.get( i ) > WR.get( j ) ) {
		j = i;
	}
}
const s = VR.get( 0, j ) + VR.get( 1, j ) + VR.get( 2, j );
const pi = [ VR.get( 0, j ) / s, VR.get( 1, j ) / s, VR.get( 2, j ) / s ];
// pi => [ 0.25, 0.5, 0.25 ]
```

Each column of `VR` is an eigenvector of unit length, with an arbitrary sign. Dividing by the sum removes both the scale and the sign. The other eigenvalues, 0.8 and 0.6, have $|\lambda| < 1$, so their components decay like $0.8^k$ after $k$ steps and every starting distribution approaches $\pi$. `P` is overwritten. A positive `info` means the QR algorithm failed to converge.

**Complex eigenvalues.** A real matrix can have complex eigenvalues, which come in conjugate pairs. A rotation by 90° has $\lambda = \pm i$:

```js
const R = array( [ [ 0, -1 ], [ 1, 0 ] ] );

const rot = dgeev( 'no-vectors', 'compute-vectors', R );
ndarray2array( rot.WR );
// returns [ 0, 0 ]
ndarray2array( rot.WI );
// returns [ 1, -1 ]
ndarray2array( rot.VR );
// returns [ [ ~0.70711, 0 ], [ 0, ~-0.70711 ] ]
```

The pair fills two adjacent slots, the one with positive `WI` first. Its eigenvectors are packed into two real columns: $v_j = \mathrm{VR}_{:,j} + i\,\mathrm{VR}_{:,j+1}$ and $v_{j+1} = \overline{v_j}$. Here $v = (1, -i)/\sqrt{2}$, and indeed $Rv = iv$. [`dggev`](../dggev) explains the same packing in more detail.

For a symmetric matrix, use [`dsyev`](../dsyev), which is faster and returns orthonormal eigenvectors. For condition numbers of the eigenvalues and eigenvectors, use [`dgeevx`](../dgeevx); for complex matrices, [`zgeev`](../zgeev). If you only need an orthonormal basis for an invariant subspace, the Schur form from [`dgees`](../dgees) is better conditioned than the eigenvectors.
