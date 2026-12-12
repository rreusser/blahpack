`dsyevx` computes selected eigenvalues $\lambda$, and optionally eigenvectors $z$, of a real symmetric matrix, $Az = \lambda z$: either the `il`-th through `iu`-th smallest (`range = 'index'`, counting from 0) or all those in a half-open interval $(v_l, v_u]$ (`range = 'value'`).

Often only the lowest few modes matter, and asking for them alone saves computing the rest. Take the $5 \times 5$ discrete Laplacian $\mathrm{tridiag}(-1, 2, -1)$ from the [`dstev`](../dstev) example, stored as a dense matrix; its eigenvalues are $\lambda_k = 2 - 2\cos(k\pi/6)$. Ask for the two smallest, $2 - \sqrt{3}$ and $1$. The input is built with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array) and read with [`@stdlib/ndarray-to-array`](https://www.npmjs.com/package/@stdlib/ndarray-to-array).

```js
import array from '@stdlib/ndarray-array';
import ndarray2array from '@stdlib/ndarray-to-array';
import dsyevx from '@rreusser/blahpack/lapack/dsyevx/ndarray';

const A = array( [
	[ 2, -1, 0, 0, 0 ],
	[ -1, 2, -1, 0, 0 ],
	[ 0, -1, 2, -1, 0 ],
	[ 0, 0, -1, 2, -1 ],
	[ 0, 0, 0, -1, 2 ]
] );

const { info, m, w, Z } = dsyevx( 'compute-vectors', 'index', 'lower', A, 0, 0, 0, 1, 0 );
// info => 0
// m => 2

ndarray2array( w ).slice( 0, m );
// returns [ ~0.26795, 1 ]

const mode = [ Z.get( 0, 0 ), Z.get( 1, 0 ), Z.get( 2, 0 ), Z.get( 3, 0 ), Z.get( 4, 0 ) ];
// mode => [ ~0.28868, ~0.5, ~0.57735, ~0.5, ~0.28868 ]
```

`m` eigenvalues are found, in ascending order in the first `m` entries of `w`, and the first `m` columns of `Z` hold their orthonormal eigenvectors (here the half sine wave $\sin(j\pi/6)/\sqrt{3}$); the lower triangle of `A` is destroyed. For every eigenvalue, use [`dsyev`](../dsyev); [`dsyevr`](../dsyevr) makes the same selections.
