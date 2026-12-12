`dsyevr` computes selected eigenvalues $\lambda$, and optionally eigenvectors $z$, of a real symmetric matrix, $Az = \lambda z$: all those in a half-open interval $(v_l, v_u]$ (`range = 'value'`) or the `il`-th through `iu`-th smallest (`range = 'index'`, counting from 0).

Selecting by value answers "which modes lie in this band?" without computing the others. Take the $5 \times 5$ discrete Laplacian $\mathrm{tridiag}(-1, 2, -1)$ from the [`dstev`](../dstev) example, whose eigenvalues are $\lambda_k = 2 - 2\cos(k\pi/6) = 2 - \sqrt{3}, 1, 2, 3, 2 + \sqrt{3}$, and ask for those in $(0.5, 3.5]$. `dsyevr` has no ndarray form, so the matrix goes in as a column-major `Float64Array`; `w` and `Z` must have room for up to $N$ eigenvalues, since the count is not known in advance:

```js
import dsyevr from '@rreusser/blahpack/lapack/dsyevr';

const N = 5;
const A = new Float64Array( [
	2, -1, 0, 0, 0,
	-1, 2, -1, 0, 0,
	0, -1, 2, -1, 0,
	0, 0, -1, 2, -1,
	0, 0, 0, -1, 2
] );
const m = new Int32Array( 1 );
const w = new Float64Array( N );
const Z = new Float64Array( N * N );
const ISUPPZ = new Int32Array( 2 * N );

dsyevr( 'column-major', 'no-vectors', 'value', 'lower', N, A, N, 0.5, 3.5, 0, 0, 0, m, w, 1, Z, N, ISUPPZ, 1, null, null );
// returns 0

m[ 0 ];
// returns 3

const found = Array.from( w.subarray( 0, m[ 0 ] ) );
// found => [ 1, 2, 3 ]
```

The count goes to `m[ 0 ]` and the eigenvalues to the first `m[ 0 ]` entries of `w`, in ascending order; the lower triangle of `A` is destroyed. With `'compute-vectors'` the first `m[ 0 ]` columns of `Z` hold the eigenvectors. `ISUPPZ` is meant for the rows where each eigenvector is nonzero, an output of the reference's MRRR solver; that solver is not yet translated (ticket 0105), so here selections go through bisection and inverse iteration, as in [`dsyevx`](../dsyevx), and `ISUPPZ` is left unset for $N > 1$. For every eigenvalue, use [`dsyev`](../dsyev).
