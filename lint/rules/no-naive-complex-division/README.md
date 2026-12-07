# `no-naive-complex-division`

Disallow writing a complex division anywhere but `lib/cmplx.js`.

**Files:** every module source file except `lib/cmplx.js` and the `dladiv` and
`zladiv` modules

Fortran's `A / B` of two COMPLEX*16 values compiles, under gfortran, to
Smith's method in a fixed order of operations (`-fcx-fortran-rules`). `A / D`
with `D` real is the same division with divisor `(D, +0)`. `cmplx.divTo( out,
o, ar, ai, br, bi )` in `lib/cmplx.js` reproduces both bit for bit, checked
against 3000 gfortran cases in `lib/cmplx.test.js`. It allocates nothing, and
V8 inlines it, so it costs what an inline copy costs (about 4.5 ns). Use it, or
`cmplx.divAt( out, oo, a, ia, b, ib )` on interleaved arrays, with a
module-level `const CDIV = new Float64Array( 2 )` for the result (ticket 0143).

The rule reports four forms:

- **`sumsq`**: `/` by a sum of two squares, written inline or through a
  variable assigned one. Squaring the divisor returns Infinity or NaN once its
  modulus falls below about 1e-154 or rises above about 1e154, where the
  reference returns the quotient.
- **`recip`**: multiplication by a variable assigned `x / ( a*a + b*b )`, the
  same naive division in reciprocal form.
- **`smith`**: a local copy of Smith's method, `if ( Math.abs( A ) <op>
  Math.abs( B ) )` whose consequent sets `r = A / B` (or `B / A`) and divides
  at least twice by a denominator built from `r`. A copy drifts from the
  reference's operation order and is one more place to fix.
- **`alloc`**: `cmplx.div( a, b )` and imports of stdlib's complex division.
  Each call allocates a Complex128, about a hundred times the cost.

LAPACK's ZLADIV and DLADIV are a different algorithm (Baudin and Smith's
robust division). The reference calls them by name, and their call sites use the
`zladiv` and `dladiv` modules. Real partial pivoting (`dgttrf`'s `FACT =
DL( I ) / D( I )` after comparing magnitudes) divides once per branch and does
not match, nor does a ratio of two sums of squares (zlargv's `G2 / F2`, the
reference's own squared moduli).

**Not covered:** a division whose parts are computed some other way, such as
a componentwise `ar / d, ai / d` for a real divisor, which differs from the
reference only in the sign of zero. `cmplx.divTo( out, o, ar, ai, d, 0.0 )`
matches the reference exactly.

Examples of accepted and rejected code are in [`fixtures/pass`](fixtures/pass) and
[`fixtures/fail`](fixtures/fail). Run `node --test lint/rules/no-naive-complex-division/test.cjs`.
