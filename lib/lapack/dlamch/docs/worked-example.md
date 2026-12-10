`dlamch` returns parameters of IEEE double-precision arithmetic, such as the relative machine precision $\varepsilon$ and the safe minimum, the smallest positive number whose reciprocal does not overflow.

LAPACK uses these for tolerances and for scaling that avoids overflow and underflow. Its `'epsilon'` is the unit roundoff $\varepsilon = 2^{-53}$, the largest relative error of rounding to nearest; that is half of JavaScript's `Number.EPSILON` $= 2^{-52}$, the gap between $1$ and the next double, which `dlamch` returns as `'precision'`. It has no ndarray form:

```js
import dlamch from '@rreusser/blahpack/lapack/dlamch';

const eps = dlamch( 'epsilon' );
// eps => ~1.1102230246251565e-16

const isHalfEpsilon = ( eps === Number.EPSILON / 2 );
// isHalfEpsilon => true

dlamch( 'precision' ) === Number.EPSILON;
// returns true

const sfmin = dlamch( 'safe-minimum' );
// sfmin => ~2.2250738585072014e-308

const finite = Number.isFinite( 1 / sfmin );
// finite => true

dlamch( 'overflow' ) === Number.MAX_VALUE;
// returns true
```

The safe minimum here is $2^{-1022}$, the smallest normalized double, and `'overflow'` is the largest finite double, about $1.797693 \times 10^{308}$. The values are fixed constants looked up by name; nothing is measured at run time.
