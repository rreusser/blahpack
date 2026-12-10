`dstev` computes all eigenvalues, and optionally the eigenvectors, of a real symmetric tridiagonal matrix $T$. You pass the matrix as two vectors: its diagonal `d` and its off-diagonal `e`.

**Example: vibration modes of a string.** Picture a string with both ends fixed, carrying $N$ equal beads at equal spacing. Each bead is pulled only by its two neighbours. The equations of motion are $\ddot{u} = -Tu$, where $T$ is the discrete Laplacian:

$$
T = \begin{bmatrix}
 2 & -1 &        &        \\
-1 &  2 & \ddots &        \\
   & \ddots & \ddots & -1 \\
   &        &   -1   &  2
\end{bmatrix}
$$

An eigenpair $Tz = \lambda z$ is a normal mode: the beads follow the shape $z$ and oscillate at frequency $\omega = \sqrt{\lambda}$. For this matrix the eigenvalues are known exactly,

$$
\lambda_k = 2 - 2\cos\frac{k\pi}{N + 1}, \qquad k = 1, \dots, N,
$$

and the modes are sampled sines, $z_j \propto \sin\frac{jk\pi}{N + 1}$, so you can check the output against them. The code below uses $N = 5$.

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dstev from '@rreusser/blahpack/lapack/dstev/ndarray';

const d = array( [ 2, 2, 2, 2, 2 ] ); // diagonal
const e = array( [ -1, -1, -1, -1 ] ); // off-diagonal

const { info, Z } = dstev( 'compute-vectors', d, e );
// info => 0

// The eigenvalues overwrite `d`, in ascending order:
ndarray2array( d );
// returns [ ~0.26795, 1, 2, 3, ~3.73205 ]

// Column k of `Z` is the k-th mode. The lowest mode is half a sine wave:
const mode = [ Z.get( 0, 0 ), Z.get( 1, 0 ), Z.get( 2, 0 ), Z.get( 3, 0 ), Z.get( 4, 0 ) ];
// mode => [ ~-0.28868, ~-0.5, ~-0.57735, ~-0.5, ~-0.28868 ]
```

The eigenvalues are $2 \mp \sqrt{3}$, $1$, $2$ and $3$, which match the formula. The columns of `Z` have unit length and are orthogonal to each other. Each one is determined only up to sign: here the lowest mode came out negative, $-\tfrac{1}{\sqrt{3}}\left(\tfrac12, \tfrac{\sqrt3}{2}, 1, \tfrac{\sqrt3}{2}, \tfrac12\right)$, and its negation is just as valid. `e` is overwritten.

If you need only the eigenvalues, pass `'no-vectors'`, which skips forming `Z` and is faster. If you need only some of the eigenvalues, use [`dstevx`](../dstevx). For a dense symmetric matrix, use [`dsyev`](../dsyev), which first reduces the matrix to this tridiagonal form.
