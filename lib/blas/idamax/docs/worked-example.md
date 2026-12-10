`idamax` returns the (0-based) index $k$ of the first entry with the largest magnitude, $|x_k| = \max_i |x_i|$.

It answers "where is the worst error?": given a residual $r = b - Ax$, $|r_k|$ is the infinity norm $\lVert r \rVert_\infty$ and $k$ says which equation is least satisfied. The same search picks the pivot row in Gaussian elimination. The example builds its input with [`@stdlib/ndarray-array`](https://www.npmjs.com/package/@stdlib/ndarray-array).

```js
import array from '@stdlib/ndarray-array';
import idamax from '@rreusser/blahpack/blas/idamax/ndarray';

const r = array( [ 0.1, -0.7, 0.3, 0.7 ] );

const k = idamax( r );
// k => 1
```

Signs are ignored, and of the tied entries $-0.7$ and $0.7$ the first one wins, so `k` is `1`, and $\lVert r \rVert_\infty = 0.7$. An empty vector returns `-1`. [`dgetrf`](../../lapack/dgetrf) uses this search for its partial pivoting.
