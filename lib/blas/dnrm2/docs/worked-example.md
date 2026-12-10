`dnrm2` computes the Euclidean norm $\lVert x \rVert_2 = \sqrt{\sum_i x_i^2}$ of a vector.

The obvious formula squares each entry first, so it overflows to `Infinity` once an entry passes about $10^{154}$, even when the norm itself is representable. `dnrm2` scales as it sums and stays finite. It has no ndarray form, so this example calls the layout API with a `Float64Array`:

```js
import dnrm2 from '@rreusser/blahpack/blas/dnrm2';

const x = new Float64Array( [ 3e200, 4e200 ] );

const naive = Math.sqrt( ( x[ 0 ] * x[ 0 ] ) + ( x[ 1 ] * x[ 1 ] ) );
// naive => Infinity

dnrm2( 2, x, 1 );
// returns 5e200
```

The norm is returned and `x` is left unchanged. Tiny entries are handled the same way: the naive sum of squares of $(3 \times 10^{-200}, 4 \times 10^{-200})$ underflows to `0`. For a vector norm of a different kind, see [`dasum`](../dasum) ($\lVert x \rVert_1$) and [`idamax`](../idamax) (the index behind $\lVert x \rVert_\infty$).
