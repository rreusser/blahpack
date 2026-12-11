# Fortran evaluation order

A translation matches the reference bit for bit only if it evaluates each
expression in the order gfortran does (CONVENTIONS X1). Three shapes are easy
to get wrong, and ordinary tests rarely notice: the error is in the last bit,
and fixture inputs are often dyadic, where every grouping rounds the same.
Ticket 0161 found them in more than 40 routines.

`node bin/fortran-order.mjs --check` (CI step `ci:fortran-order`) lists every
statement of these shapes in the reference source of each module under
`lib/blas` and `lib/lapack`, and fails on any that has no verdict in
`test/fortran-order.reviewed.json`. A new translation, or a new reference
release, brings statements with no verdict. Read the JS for each, fix it if
it is wrong, and record what you found.

```bash
node bin/fortran-order.mjs zsymm          # the statements of one routine with no verdict
node bin/fortran-order.mjs --list zsymm   # all of them, with their verdicts
node bin/fortran-order.mjs --check        # the CI gate
```

## The shapes

### `accumulate`: `X = X ± A ± B ...`

gfortran adds left to right: `(X + A) + B`.

| Fortran | Right | Wrong |
|---|---|---|
| `Y = Y + A*X + B*Z` | `y = ( y + a*x ) + b*z` | `y += a*x + b*z` (that is `y + (a*x + b*z)`) |
| `W = W - TA - TB` | `w = ( w - ta ) - tb`, or two `-=` | `w -= ta + tb` |

Where the Fortran groups explicitly, follow it: zher2's diagonal
`DBLE(A) + DBLE(X*T1 + Y*T2)` really is `a + (p + q)`.

### `complex-term`: a complex product after the first term of a sum

gfortran forms each complex product whole, then adds it: the real part of
`Y + A*X` is `yr + ( ar*xr - ai*xi )`.

| Fortran | Right | Wrong |
|---|---|---|
| `Y = Y + A*X` | `yr += ar*xr - ai*xi` | `yr = yr + ar*xr - ai*xi` (that is `(yr + ar*xr) - ai*xi`) |
| `C = BETA*C + T*A` | `cr = ( br*cr0 - bi*ci0 ) + ( tr*ar - ti*ai )` | `cr = br*cr0 - bi*ci0 + tr*ar - ti*ai` |
| `T = A*X + Y` | `tr = ar*xr - ai*xi + yr` (the product is first) | |

A real scalar times a complex value (`DBLE(A)*X`, `S*X` with `S` real) is
componentwise: there is nothing to split. The checker flags a product when it
finds two complex factors. It reads the types from the declarations and the
intrinsics, so a factor that is real in practice is recorded `ok`.

### `power`: `A*X**k`, `A/X**k`, or a variable exponent

`**` binds tighter than `*` and `/`, and gfortran expands a small literal power
into multiplications: `A*X**2` is `A*(X*X)` and `A/X**2` is `A/(X*X)`. JS
`a * x * x` is `(a*x)*x`. `X**2` alone, or first in a product (`X**2*A`), is
the same either way.

`X**N` for an integer variable `N` is libgcc's `__powidf2`, repeated squaring.
That is not a correctly rounded pow, so `Math.pow( 10, 37 )` differs from
gfortran's `10.0D0**37`. Use `util.powi`. A real exponent is libm's `pow`,
which `Math.pow` matched in every case checked so far. Powers of 2 are exact
either way.

## Recording a verdict

`test/fortran-order.reviewed.json` maps routine to shape to statement to
verdict. The statement is the Fortran text as the checker prints it:
upper-case, with no blanks and no `IF (...)` guard. A verdict is one sentence
starting `ok:` (the JS already evaluates it in gfortran's order: say how) or
`fixed:` (it was wrong and was corrected: say where). Prove a fix with an
exact test against Fortran output that the old code fails (T1).

A verdict covers every JS site of the statement. `base.js` may unroll one
Fortran branch into several copies, and BLAS kernels have a
`bench/<r>-opt/variants/v0-reference.js` that the reference-exact mode runs.
A branch that keeps another order by design (CONVENTIONS X8, ticket 0133) is
`ok:` with that reason, provided `v0-reference.js` follows the Fortran.

The check cannot see a JS edit that breaks a statement already reviewed. The
exact fixture tests guard those lines. Every fixed site has one.

## What the checker does not cover

- Sums with three or more terms that do not start with the left-hand side
  (`X = A + B + C`). JS evaluates these left to right too, unless a translation
  adds temporaries or uses `+=`.
- Complex arithmetic inside a real statement other than through the intrinsics
  it knows (`DBLE`, `DIMAG`, `ABS`, ...).
- Division and libm calls. Complex division goes through `cmplx.divTo`, and
  complex `ABS` through `util.hypot` (tickets 0143, 0150). Elementary
  functions are not matched: see below.

## Elementary functions differ in the last bit

Fortran's `LOG`, `LOG10`, `SIN`, `COS`, `ATAN2`, `EXP` and `**` with a
real exponent call the platform's libm. The translations call JavaScript's
`Math.log`, `Math.sin`, ... instead, and do not try to reproduce libm. Neither
is correctly rounded, and neither is more accurate in any way that matters: the
two round differently in the last bit for a few percent of arguments. Measured
against gfortran on macOS (the platform that generates the fixtures), 200,000
arguments each: `Math.atan2` differs for 18%, `Math.cos` 4.8%, `Math.sin` 4.3%,
`Math.log` and `Math.log10` 2% (`log( 3 )` among them), `Math.pow` for none
(ticket 0172). Reproducing libm would buy bit-identical results and nothing
else, at the cost of a numerical library to maintain, so it is not done.

So a value derived from an elementary function can differ from the reference
in the last bits: dlarre's error bounds (`RTOL = LOG( DBLE( IN ) )*4*EPS`),
dorbdb's and zunbdb's angles (`ATAN2`), the normal deviates of dlarnv and
zlarnv (`LOG`, `COS`), dggbal's scaling exponents (`LOG10`). A test that
compares such a field with a fixture allows a few ulps there, and says why with
a reference to this section. Everything else is still compared bit for bit.

This is about elementary functions only. Arithmetic that gfortran expands
inline is matched: evaluation order (above), complex division and modulus,
`X**N` for an integer `N` (`util.powi`, libgcc's `__powidf2`), mixed
real/complex arithmetic (C6).
