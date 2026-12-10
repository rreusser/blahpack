`ddot` computes the dot product $x^\mathsf{T}y = \sum_i x_i y_i$ of two vectors. The example builds its inputs with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array).

```js
import array from '@stdlib/ndarray-array';
import ddot from '@rreusser/blahpack/blas/ddot/ndarray';

const x = array( [ 1, 2, 3 ] );
const y = array( [ 4, -5, 6 ] );

ddot( x, y );
// returns 12
```

Here $1 \cdot 4 + 2 \cdot (-5) + 3 \cdot 6 = 12$. `ddot` returns a number and leaves `x` and `y` unchanged. For the 2-norm $\sqrt{x^\mathsf{T}x}$, use [`dnrm2`](../dnrm2), which avoids the overflow and underflow that squaring the entries can cause.
