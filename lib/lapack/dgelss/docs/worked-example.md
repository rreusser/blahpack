`dgelss` finds the minimum-norm solution of the least-squares problem $\min_x \lVert b - Ax \rVert_2$ using the SVD of $A$, and works when $A$ is rank-deficient. Singular values at or below `rcond` times the largest are treated as zero, which sets the effective rank. Here the third column of $A$ is the first plus twice the second, so every $x$ with $x_1 + x_3 = 1$ and $x_2 + 2x_3 = 2$ solves $Ax = b$ exactly. `dgelss` has no ndarray form; it takes the layout API with plain typed arrays, and returns the rank in a length-1 `Int32Array`:

```js
import dgelss from '@rreusser/blahpack/lapack/dgelss';

const A = new Float64Array( [ 1, 0, 1, 0, 1, 2, 1, 1, 3 ] ); // 3×3, row-major
const b = new Float64Array( [ 1, 2, 3 ] );
const S = new Float64Array( 3 );
const rank = new Int32Array( 1 );

const info = dgelss( 'row-major', 3, 3, 1, A, 3, b, 1, S, 1, -1.0, rank, null );
// info => 0

const r = rank[ 0 ];
// r => 2

const x = Array.from( b );
// x => [ ~0.16667, ~0.33333, ~0.83333 ]

S[ 2 ] < 1e-12 * S[ 0 ];
// returns true
```

The solutions form the line $(1, 2, 0) + t\,(1, 2, -1)$, and the shortest point on it is orthogonal to the null vector $(1, 2, -1)$: $t = -5/6$, giving $x = (1/6, 1/3, 5/6)$. `b` is overwritten by $x$, `S` by the singular values in decreasing order, and `A` by the right singular vectors. With `rcond < 0`, machine precision is the cutoff. For a full-rank problem [`dgels`](../dgels) is cheaper; [`dgeqp3`](../dgeqp3) reveals the rank with a pivoted QR, and [`dgesvd`](../dgesvd) returns the full SVD.
