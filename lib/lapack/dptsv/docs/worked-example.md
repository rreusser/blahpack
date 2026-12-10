`dptsv` solves a linear system $AX = B$ where $A$ is a symmetric positive definite tridiagonal matrix. You pass $A$ as two vectors: its diagonal `d` and its off-diagonal `e`. It factors $A = LDL^\mathsf{T}$ without pivoting, then solves using the factors.

**Example: a natural cubic spline.** Fit a natural cubic spline through the points $(0, 0)$, $(1, 0)$, $(2, 1)$, $(3, 0)$ and $(4, 0)$, a single bump. On each interval the spline is a cubic, and it is fixed by its second derivatives $M_i = s''(x_i)$ at the knots. A natural spline has $M_0 = M_4 = 0$. Matching first derivatives at each interior knot gives, for equal spacing $h = 1$,

$$
M_{i-1} + 4M_i + M_{i+1} = \frac{6}{h^2}\left(y_{i-1} - 2y_i + y_{i+1}\right),
$$

which for the three interior knots is

$$
\begin{bmatrix} 4 & 1 & \\ 1 & 4 & 1 \\ & 1 & 4 \end{bmatrix}
\begin{bmatrix} M_1 \\ M_2 \\ M_3 \end{bmatrix}
=
\begin{bmatrix} 6 \\ -12 \\ 6 \end{bmatrix}
$$

The matrix is strictly diagonally dominant with a positive diagonal, so it is symmetric positive definite. By symmetry $M_1 = M_3$, and solving by hand gives $M_1 = M_3 = \tfrac{18}{7}$ and $M_2 = -\tfrac{30}{7}$.

The example builds its inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dptsv from '@rreusser/blahpack/lapack/dptsv/ndarray';

const d = array( [ 4, 4, 4 ] ); // diagonal
const e = array( [ 1, 1 ] ); // off-diagonal
const B = array( [ [ 6 ], [ -12 ], [ 6 ] ] );

const { info } = dptsv( d, e, B );
// info => 0

// The second derivatives at the interior knots:
ndarray2array( B );
// returns [ [ ~2.57143 ], [ ~-4.28571 ], [ ~2.57143 ] ]

// `d` now holds the diagonal of D in A = L D L^T:
ndarray2array( d );
// returns [ 4, 3.75, ~3.73333 ]
```

The solution overwrites `B`. The spline bends down at the peak ($M_2 < 0$) and up on either side of it. `d` is overwritten by the diagonal of $D$, here $4$, $\tfrac{15}{4}$ and $\tfrac{56}{15}$, and `e` by the off-diagonal of the unit bidiagonal $L$. A positive `info` equal to $k$ means that the leading $k \times k$ block of $A$ is not positive definite, so the factorization stopped and `B` holds no solution.

To factor once and solve many times, use [`dpttrf`](../dpttrf) and then [`dpttrs`](../dpttrs). For a tridiagonal matrix that is not symmetric, or not positive definite, use [`dgtsv`](../dgtsv).
