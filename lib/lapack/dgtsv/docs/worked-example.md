`dgtsv` solves a linear system $AX = B$ where $A$ is a general tridiagonal matrix. You pass $A$ as three vectors: its sub-diagonal `DL`, diagonal `d` and super-diagonal `DU`. It uses Gaussian elimination with partial pivoting, so $A$ need not be symmetric.

**Example: steady advection–diffusion.** Find $u(x)$ on $[0, 1]$ with

$$
-u'' + c\,u' = f, \qquad u(0) = u(1) = 0,
$$

for a flow speed $c = 5$ and the source $f(x) = 2 + 5(1 - 2x)$. The exact solution is $u = x(1 - x)$. Take the grid $x_j = jh$ with $h = \tfrac15$, and replace the derivatives with central differences at the four interior points:

$$
\frac{-u_{j-1} + 2u_j - u_{j+1}}{h^2} + c\,\frac{u_{j+1} - u_{j-1}}{2h} = f(x_j).
$$

Multiplied by $h^2$, row $j$ has $-1 - \tfrac{ch}{2} = -1.5$ below the diagonal, $2$ on it and $-1 + \tfrac{ch}{2} = -0.5$ above it. The advection term makes $A$ nonsymmetric:

$$
\begin{bmatrix}
 2 & -0.5 &      &      \\
-1.5 & 2 & -0.5 &      \\
     & -1.5 & 2 & -0.5 \\
     &      & -1.5 & 2
\end{bmatrix}
\begin{bmatrix} u_1 \\ u_2 \\ u_3 \\ u_4 \end{bmatrix}
=
h^2 \begin{bmatrix} f(0.2) \\ f(0.4) \\ f(0.6) \\ f(0.8) \end{bmatrix}
=
\begin{bmatrix} 0.2 \\ 0.12 \\ 0.04 \\ -0.04 \end{bmatrix}
$$

Central differences are exact for a quadratic, so the discrete solution equals $u(x_j) = x_j(1 - x_j)$ exactly.

The example builds its inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and reads results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dgtsv from '@rreusser/blahpack/lapack/dgtsv/ndarray';

const DL = array( [ -1.5, -1.5, -1.5 ] ); // sub-diagonal
const d = array( [ 2, 2, 2, 2 ] ); // diagonal
const DU = array( [ -0.5, -0.5, -0.5 ] ); // super-diagonal
const B = array( [ [ 0.2 ], [ 0.12 ], [ 0.04 ], [ -0.04 ] ] );

const { info } = dgtsv( DL, d, DU, B );
// info => 0

ndarray2array( B );
// returns [ [ 0.16 ], [ 0.24 ], [ 0.24 ], [ 0.16 ] ]
```

The solution overwrites `B`: $0.2 \cdot 0.8 = 0.16$ and $0.4 \cdot 0.6 = 0.24$, as expected. Each column of `B` is a separate right-hand side. `DL`, `d` and `DU` are overwritten by the $U$ factor of the elimination, and the row swaps are not kept, so they cannot be reused to solve again. A positive `info` means that $U_{ii}$ is exactly zero, so $A$ is singular and `B` holds no solution.

To factor once and solve many times, use [`dgttrf`](../dgttrf) and then [`dgttrs`](../dgttrs). If $A$ is symmetric positive definite, as in the diffusion-only case $c = 0$, use [`dptsv`](../dptsv), which needs no pivoting and stores only two vectors.
