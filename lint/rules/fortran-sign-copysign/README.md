# `fortran-sign-copysign`

Require every Fortran `SIGN( A, B )` to be translated with `copysign` from
`lib/util.js`.

**Files:** every module source file (`lib/<package>/<routine>/lib/*.js`); the
count check applies to `base.js`

gfortran's `SIGN( A, B )` (and `DSIGN`) is C `copysign( |A|, B )`: it follows
the sign bit of `B`. So `SIGN( 2, -0D0 )` is -2, `SIGN( 2, +0D0 )` is 2 and
`SIGN( 0, -1 )` is -0. `copysign( a, b )` in `lib/util.js` matches gfortran on
every combination of signed zeros and infinities (`lib/util.test.js`, ticket
0153). A NaN `B` gives `|A|` whatever its sign bit, which JavaScript does not
keep stable (ticket 0160).

The forms it replaced each got a zero wrong:

- `( Math.sign( b ) || 1 ) * |a|`, `b >= 0 ? |a| : -|a|` and
  `b < 0 ? -|a| : |a|` take `-0` as positive;
- `b > 0 ? a : -a` takes `+0` as negative;
- `Math.sign( b ) * a` gives 0 when `b` is a zero.

The JS reproduces gfortran's signed zeros from complex division and square
roots, so a `-0` reaches these sites wherever it reaches them in the reference.

The rule reports:

- any `Math.sign( ... )`: every use in module code was a SIGN translation;
- a local function named `sign`, `dsign`, `fsign` or `copysign`;
- a `base.js` that calls `copysign` fewer times than its reference routine
  calls SIGN or DSIGN. The counts are in `data/fortran-sign-calls.json`,
  generated from the reference sources by `bin/gen-fortran-sign-calls.mjs`
  (the sources are not in the repository, so the rule reads the committed file).

The count check is what catches the ternary forms. The rule cannot reject the
shape `b >= 0 ? a : -a` itself, because it is also the faithful translation of a
Fortran `IF ( B.GE.ZERO )`, which does take `-0` as positive.

**Not covered:** a SIGN translated by hand in a routine whose base.js also calls
`copysign` enough times for other sites, or in a file other than base.js.

**Merged branches:** where a translation writes two reference loops as one
(the `la_*amv` routines repeat each loop for `INCX = 1` and `INCX != 1`; the JS
walks `x` with a stride either way), the rule's `MERGED` table holds the count
the module must reach instead.
