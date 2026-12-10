`dposv` solves a linear system $AX = B$ whose matrix $A$ is symmetric positive definite (SPD). It factors $A = LL^\mathsf{T}$ (Cholesky), then solves using the factor. This takes about half the work of [`dgesv`](../dgesv) and needs no pivoting.

**Example: a chain of springs.** Three masses hang in a row between two fixed walls, joined by four springs of unit stiffness. A unit force pushes on each mass. Spring $i$ stretches by $u_i - u_{i-1}$, with $u_0 = u_4 = 0$ at the walls, so the balance of forces on each mass gives $Ku = f$:

$$
\begin{bmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{bmatrix}
\begin{bmatrix} u_1 \\ u_2 \\ u_3 \end{bmatrix}
=
\begin{bmatrix} 1 \\ 1 \\ 1 \end{bmatrix}
$$

A stiffness matrix with fixed ends is SPD: the stored energy $\tfrac12 u^\mathsf{T} K u$ is positive for any nonzero displacement.

The examples build their inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and read results with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dposv from '@rreusser/blahpack/lapack/dposv/ndarray';

const K = array( [
	[ 2, -1, 0 ],
	[ -1, 2, -1 ],
	[ 0, -1, 2 ]
] );
const f = array( [ [ 1 ], [ 1 ], [ 1 ] ] );

const { info } = dposv( 'lower', K, f );
// info => 0

ndarray2array( f );
// returns [ [ 1.5 ], [ 2 ], [ 1.5 ] ]

// The lower triangle of `K` now holds the Cholesky factor L:
K.get( 0, 0 );
// returns ~1.41421
```

The displacements overwrite `f`: the outer masses move $1.5$ and the middle one $2$. You can check the middle row by hand: $-1.5 + 2 \cdot 2 - 1.5 = 1$. With `'lower'`, only the lower triangle of `K` is read, and it is overwritten by $L$; its first entry is $\sqrt{2}$. The strictly upper triangle is left as it was. Each column of `f` is a separate load case, and they all share the one factorization.

A positive `info` $= i$ means the leading $i \times i$ block of $A$ is not positive definite, so the factorization stopped and `f` holds no solution. For the springs, that would happen if neither end were fixed, since the whole chain could then slide freely. To solve again with the same matrix, pass the factor to [`dpotrs`](../dpotrs). To estimate how well conditioned $A$ is, use [`dpocon`](../dpocon).
