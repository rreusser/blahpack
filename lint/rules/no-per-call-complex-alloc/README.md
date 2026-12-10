# `no-per-call-complex-alloc`

Disallow allocating a `Complex128` or a small `Complex128Array` on every call
of a `base.js` function (CONVENTIONS X11).

**Files:** `lib/<pkg>/<routine>/lib/base.js`

Building a scalar argument with `new Complex128( tauR, -tauI )`, or one-element
scratch with `new Complex128Array( 1 )`, is a heap allocation on every call,
and these sites often sit inside loops. Removing them (ticket 0170) made
`ztrevc3` about 24% faster and `zgees` and `zgeev` about 4% faster, with
bit-identical results. Use a module-level object instead and set its parts
just before the call that reads it:

```js
const SCALAR = { 're': 0.0, 'im': 0.0 }; // module level

SCALAR.re = tauR;
SCALAR.im = -tauI;
zscal( N, SCALAR, x, strideX, offsetX );
```

Scratch arrays move to module level too; where the code relies on the fresh
array's zeros, zero it where it used to be allocated
(`reinterpret( TAU, 0 ).fill( 0.0 )`). A `zdotc`/`zdotu` result comes from
`zdotcAssign`/`zdotuAssign`, which write the two parts to an output array.

This is safe because no call re-enters a module while one of its objects holds
a value, and every routine that takes a `Complex128` only reads its parts.
`node bin/check-complex-scalars.mjs` checks both (CI).
`bin/codemod-complex-scalars.mjs` and `bin/codemod-zdot-assign.mjs` perform the
rewrites.

The rule reports, inside any function in `base.js`:

- `new Complex128( … )`, unless it is returned (a public result the caller
  keeps) or passed to one of the function's parameters (a caller's callback,
  such as `zgees`'s `select`, which may keep it);
- `new Complex128Array( n )` with a literal `n <= 4`, or with an array literal.

Problem-sized arrays are `no-internal-workspace-alloc`'s business. Module-level
allocations are fine: they happen once.
