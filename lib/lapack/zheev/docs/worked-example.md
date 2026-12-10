`zheev` computes all eigenvalues $\lambda$, and optionally the eigenvectors $z$, of a complex Hermitian matrix $A$ ($A = A^\mathsf{H}$), so that $Az = \lambda z$.

**Example: a spin in a magnetic field.** The energy of a spin-½ particle in a magnetic field $\mathbf{b}$ is given by the Hamiltonian $H = b_x \sigma_x + b_y \sigma_y + b_z \sigma_z$, built from the Pauli matrices. With $\mathbf{b} = (2, 2, 1)$:

$$
H = \begin{bmatrix} b_z & b_x - i b_y \\ b_x + i b_y & -b_z \end{bmatrix}
= \begin{bmatrix} 1 & 2 - 2i \\ 2 + 2i & -1 \end{bmatrix}
$$

$H$ is complex, but it is Hermitian, so its eigenvalues are real. They are the two allowed energies, $\pm |\mathbf{b}| = \pm\sqrt{2^2 + 2^2 + 1^2} = \pm 3$. The eigenvectors are the corresponding states.

The code below uses [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) to build the input from a [`@stdlib/array-complex128`](https://www.npmjs.com/package/@stdlib/array-complex128) array, and [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array) to read the results. Each complex number takes two slots, real part then imaginary part, row by row.

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import Complex128Array from '@stdlib/array-complex128';
import zheev from '@rreusser/blahpack/lapack/zheev/ndarray';

// [    1, 2-2i ]
// [ 2+2i,   -1 ]
const H = array( new Complex128Array( [ 1, 0, 2, -2, 2, 2, -1, 0 ] ), { 'shape': [ 2, 2 ] } );

const { info, w } = zheev( 'compute-vectors', 'upper', H );
// info => 0

// The energies, in ascending order:
ndarray2array( w );
// returns [ -3, 3 ]

// The eigenvectors overwrite `H`, one per column:
ndarray2array( H );
// returns [ [ ~-0.40825+0.40825i, ~0.57735-0.57735i ], [ ~0.81650+0i, ~0.57735+0i ] ]

// The probability that the ground state is measured spin-up:
const z = H.get( 0, 0 );
( z.re * z.re ) + ( z.im * z.im );
// returns ~0.33333
```

The eigenvalues in `w` are real and in ascending order, so the first column of `H` is the ground state, $(-1 + i, 2)/\sqrt{6}$, and the second is $(1 - i, 1)/\sqrt{3}$. Each column has unit length, and the two are orthogonal. An eigenvector is determined only up to a complex phase: multiplying it by any $e^{i\theta}$ gives an equally valid one. Quantities such as $|z_k|^2$ do not depend on the phase. Here they are the probabilities of measuring spin up or down: $1/3$ and $2/3$ in the ground state. With `'upper'`, only the upper triangle of the input is read, and the imaginary parts of its diagonal are taken as zero. A positive `info` means the QR iteration failed to converge.

For the real symmetric case, see [`dsyev`](../dsyev) and its worked example. If you need only some of the eigenvalues, use [`zheevx`](../zheevx). For the generalized problem $Az = \lambda Bz$ with $B$ positive definite, use [`zhegv`](../zhegv).
