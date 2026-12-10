`dasum` computes the sum of the absolute values of the entries, $\lVert x \rVert_1 = \sum_i \lvert x_i \rvert$. The example builds its input with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array).

```js
import array from '@stdlib/ndarray-array';
import dasum from '@rreusser/blahpack/blas/dasum/ndarray';

const x = array( [ 1, -2, 3, -4 ] );

dasum( x );
// returns 10
```

`dasum` sums magnitudes, not signed values: the entries of `x` sum to $-2$, but `dasum` returns $10$. It returns a number and leaves `x` unchanged. For the 2-norm, use [`dnrm2`](../dnrm2).
