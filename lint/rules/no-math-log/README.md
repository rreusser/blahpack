# `no-math-log`

Disallow `Math.log`, and stdlib's `ln`, in module code.

**Files:** every module source file

Fortran's `LOG` of a double precision value is libm's `log`. V8's `Math.log`
is not correctly rounded: it differs from gfortran's `LOG` in the last bit for
about 2% of arguments, including `log( 3 )` and 1,934 of the integers up to
200,000. Tolerances and iteration counts derived from a logarithm then drift
from the reference: dlarre's `RTOL = LOG( DBLE( IN ) )*4*EPS` gave error bounds
an ulp off for every block of order 3, and its tests had to loosen them
(ticket 0172).

Use `log( x )` from `lib/util.js`. It is correctly rounded (range reduction to
`m` within 1/256 of a table point, summed in double-double), so it agrees with
gfortran's `LOG` on every integer up to 9,169 and on all but 317 of two million
arguments across the whole range. Those 317 are near ties where macOS libm's
`log` is not correctly rounded itself; there `util.log` is the more accurate.
It costs about four times `Math.log`.

Aliasing (`const ln = Math.log`) and the computed form `Math[ 'log' ]` are
reported, as is an import of `@stdlib/math/base/special/ln`. `Math.log10`,
`Math.log2` and `Math.log1p` are not: the reference has no counterpart for them.
