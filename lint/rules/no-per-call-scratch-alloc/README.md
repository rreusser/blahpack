# `no-per-call-scratch-alloc`

Disallow allocating a small `Float64Array` or `Int32Array` on every call of a
`base.js` function (CONVENTIONS X12).

**Files:** `lib/<pkg>/<routine>/lib/base.js`

One-element out-parameters (`const cs = new Float64Array( 1 )` for `dlartg`,
`scale` and `xnorm` for `dlaln2`) and small fixed scratch are heap allocations
on every call, and many of these routines are called inside loops: `dtrevc3`
calls `dlaln2` once per eigenvector element. Moving them to module level
(ticket 0171) made `dgeev` 12% faster at N = 8 and 7% at N = 100, with
bit-identical results. Use a module-level array instead:

```js
const CS = new Float64Array( 1 ); // module level

dlartg( f, g, CS, SN, R );
c = CS[ 0 ];
```

Where the code could read an element before writing it, zero the array where
it used to be allocated (`CS[ 0 ] = 0.0;`, `X.fill( 0.0 );`), so every call
still starts from zeros. `bin/codemod-real-scratch.mjs` does the rewrite and
leaves the zeroing out only where a definite-assignment pass proves every
element is written before it is read.

This is safe because no call re-enters a module while one of its arrays is
live: the module import graph has no cycles, no function that uses such an
array is on a call cycle within its module, and no routine stores an array
parameter past the call. `node bin/check-complex-scalars.mjs` checks all three
(CI).

The rule reports, inside any function in `base.js`, `new Float64Array( n )` or
`new Int32Array( n )` with a literal `1 <= n <= 8`, or with an array literal of
up to 8 elements, unless:

- the module takes a callback (`@param {Function}`): user code could call back
  into it while its arrays are live;
- the array is stored on an object (`state.rnorm = new Float64Array( 1 )`),
  which outlives the call, or returned.

Problem-sized arrays are `no-internal-workspace-alloc`'s business. Module-level
allocations are fine: they happen once.
