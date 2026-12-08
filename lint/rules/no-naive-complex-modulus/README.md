# `no-naive-complex-modulus`

Disallow computing the modulus of a complex number as `Math.sqrt( re*re + im*im )`.

**Files:** every module source file

Fortran's `ABS( Z )` of a COMPLEX value is a scaled modulus (gfortran calls
libm's `cabs`). Squaring first returns 0 when both parts are below about
1e-154 and Infinity when either is above about 1e154, where the reference
returns the modulus. A routine that divides by it then produces Infinity or
NaN, often with `info = 0`: zlahqr's `RTEMP = ABS( H(I,I-1) )` made zgees
return NaN for every input of norm below 1e-139 (tickets 0026, 0142;
`test/harness/LEARNINGS.md`, 2026-12-04). Use `hypot( re, im )` from
`lib/util.js`. It matches gfortran's `ABS` bit for bit: `sqrt( fma( b, b, a*a
) )` with `a` the larger part, the fused multiply-add emulated, rescaled by an
exact power of two outside `[2^-450, 2^500]` (ticket 0150). It costs about 4 ns
per call, about four times the naive form; the naive form differs from the
reference in the last bit for about 5% of ordinary inputs. LAPACK's `DLAPY2` is
a different formula: translate its calls with the `dlapy2` module.

The rule matches only when the two squared operands are the real and imaginary
parts of one complex value, recognized by shape:

- `re` and `im`, or two names that differ only in a trailing `r`/`i` or
  `R`/`I` (`xr`/`xi`, `pivR`/`pivI`, `tempr`/`tempi`);
- `v[ k ]` and `v[ k + 1 ]` (or consecutive literal indices) on the same array:
  the two halves of an element of an interleaved `Float64Array` view.

A real `SQRT( A*A + B*B )` that the reference itself writes (dlaic1's
`SQRT( S1*S1+S2*S2 )`, dorbdb1's `SQRT( DNRM2(...)**2 + DNRM2(...)**2 )`) is a
faithful translation and does not match, nor does a sum of more than two
squares or a quadratic-formula root.

The rule also rejects a two-argument `Math.hypot( re, im )`: it differs from
the reference's ABS in the last bit for about 38% of ordinary inputs (ticket
0146), and costs about twice as much as `util.hypot`.

The rule also rejects importing `@stdlib/math/base/special/cabs`: it is not
libm's `cabs` and differs from the reference's ABS in the last bit (it made
`zlacn2`'s norm estimates, and so the `rcond`/`ferr` of every complex expert
driver, differ from the Fortran; ticket 0161).

**Not covered:** a squared modulus stored in a variable and passed to
`Math.sqrt` on a later line. Complex division written as
`( a*c + b*d ) / ( c*c + d*d )` is the rule `no-naive-complex-division`'s
(ticket 0143).

Examples of accepted and rejected code are in [`fixtures/pass`](fixtures/pass) and
[`fixtures/fail`](fixtures/fail). Run `node --test lint/rules/no-naive-complex-modulus/test.cjs`.
