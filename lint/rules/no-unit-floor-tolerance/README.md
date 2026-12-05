# `no-unit-floor-tolerance`

A test never divides an error by `max(|expected|, 1)` (CONVENTIONS T1;
ticket 0145).

**Files:** test files: any path with a `/test/` segment.

## Rule

```js
relErr = Math.abs( actual - expected ) / Math.max( Math.abs( expected ), 1.0 );
```

is relative only when `|expected| >= 1`. Below 1 it is absolute, so with a
tolerance of 1e-12 an output smaller than about 1e-12 passes whatever its value:
backward errors and error bounds (about 1e-17), an rcond near 0, small entries
of a vector. In 737 test files this hid, among others, a 40% change in
zla_gbrfsx_extended's componentwise error bound (ticket 0144).

Reported: `Math.max( Math.abs( x ), 1 )` and `Math.max( 1, Math.abs( x ) )`
(with `1` or `1.0`) anywhere in a test file.

Accepted:

```js
relErr = Math.abs( actual - expected ) / ( ( expected === 0.0 ) ? 1.0 : Math.abs( expected ) );
```

A different floor (`1e-14`, `1e-30`) and `Math.max` of sizes or of two
magnitudes are not reported.

Where an output is noise by nature (a backward error at rounding level over a
reordered kernel, ticket 0133), compare an invariant such as `berr <= c * eps`
and say why, rather than restoring the floor.
