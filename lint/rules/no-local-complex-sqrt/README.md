# `no-local-complex-sqrt`

Disallow writing a complex square root anywhere but `lib/cmplx.js`.

**Files:** every module source file except `lib/cmplx.js`, and zlaqr0 and
zlaqr4, whose one site is in a fallback branch no test reaches (ticket 0151)

Fortran's `SQRT( Z )` of a COMPLEX*16 value calls libm's `csqrt`.
`cmplx.sqrtTo( out, o, re, im )` in `lib/cmplx.js` reproduces it bit for bit,
checked against gfortran on 3,681 cases in `lib/cmplx.test.js` (random operands
across the whole exponent range, constructed rounding ties, signed zeros and the
C99 special values). It allocates nothing: pass a module-level
`new Float64Array( 2 )` for the result (ticket 0149).

The local copies it replaced were the textbook
`t = sqrt( ( |re| + |z| ) / 2 )` with an `im === 0` shortcut. They got three
things wrong:

- the sign of a zero imaginary part: `SQRT( (-4, -0) )` is `(0, -2)`, not
  `(0, 2)`;
- the branch for a real part of `-0`, which libm takes as negative;
- libm's rounding, which squares the real part with a fused multiply-add.

The rule reports `Math.sqrt( ( Math.abs( A ) + R ) / 2 )`, also written with
`* 0.5` or `0.5 * ( ... )` and in either order of the sum. Half of a magnitude
plus a modulus, under a square root, is the real-valued core of the textbook
complex square root. No real-valued reference formula has that shape.

**Not covered:** a complex square root computed in some other way, such as
the polar form `sqrt( r ) * ( cos( θ/2 ), sin( θ/2 ) )`.
