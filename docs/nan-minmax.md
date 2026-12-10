# MAX and MIN with NaN

The rule is CONVENTIONS X9: a floating-point MAX or MIN is `maxnum`/`minnum`
from `lib/util.js`, which return the other argument when one is NaN. This page
says why, and how the rule is checked. Ticket 0058.

## What the reference does

The Fortran standard leaves MAX and MIN with a NaN argument to the processor.
gfortran leaves the choice to its optimizer. Its front end lowers
`MAX( A, B )` to GCC's `MAX_EXPR`, whose result with a NaN operand is
unspecified, so each target and each optimization picks:

- On arm64, where the fixtures are produced (`test/run_fortran.sh`,
  `-O2 -ffp-contract=off`), `MAX_EXPR` on doubles compiles to `fmaxnm` and
  `MIN_EXPR` to `fminnm`: IEEE 754 maxNum/minNum, which return the other
  operand when one is a quiet NaN.
- On x86-64, gfortran uses `maxsd`/`minsd`, which return the second operand
  when either is NaN, so the result depends on operand order.
- The optimizer may rewrite a `MAX_EXPR` before it reaches the target, since
  any NaN result is allowed. Ticket 0058 records `MAX( 0.0D0, ABS( X )+ABS( Y ) )`
  returning NaN at -O2: GCC drops a MAX it can prove has a non-negative operand.

A survey of the reference (December 2026) compiled every routine that has a
module here with the fixture flags and `-g -S`, and typed each MAX/MIN call
from the routine's declarations:

- 3,754 statements call MAX or MIN; 1,080 calls in 205 routines take
  floating-point arguments, the rest are integer (dimensions, indices,
  workspace sizes).
- For 924 of the 992 statements with floating-point calls, the arm64 code at
  that statement has at least one `fmaxnm`/`fminnm` per call.
- The other 68 statements have fewer. In `-fdump-tree-optimized-lineno`, 28
  still hold their `MAX_EXPR`/`MIN_EXPR` (vectorized loop reductions such as
  `S = MAX( S, ABS( WORK( N+I ) ) / WORK( I ) )` in the `*rfs` routines,
  which become `fmaxnm` too); in the other 40 the operation was moved, shared
  with an identical one (`dlag2` lines 289-290 reuse lines 286-287) or folded.

So "what the reference returns" for a NaN argument is not one answer. What it
returns on the fixtures' platform is, at nearly every site, the other argument.

## The rule

Every floating-point MAX or MIN in a `base.js` is `maxnum( a, b )` or
`minnum( a, b )`; a MAX or MIN with more arguments nests left to right,
`maxnum( maxnum( a, b ), c )`. `Math.max`/`Math.min` stay where every argument
is an integer.

- It matches the fixtures' platform at nearly every site, and is the IEEE 754
  and C (`fmax`/`fmin`) definition.
- It keeps a NaN in the input from poisoning a tolerance or a norm. With
  `Math.max`, `dbdsqr`'s threshold became NaN on D = [-1, 2, 3], E = [0, NaN],
  no off-diagonal entry ever tested negligible, and the routine looped forever;
  the reference returns INFO = 0 (ticket 0052).
- On inputs without NaN nothing changes: `maxnum` and `Math.max` give the same
  result, +0 for +0 and -0 included.
- At the few sites where gfortran's optimizer folded a MAX away, the rule
  still applies, so the library can differ from the arm64 build there on a NaN
  input. It never differs on inputs without NaN.

The one exception is a hot loop where the helper is measurably slower (X8 (a),
(b)): that site keeps `Math.max`/`Math.min`, is listed in
`test/minmax-builtin.json` with its benchmark, and the module's README notes
that NaN propagates there.

## Cost of the helpers

The helpers cost nothing once V8 inlines them: the NaN tests are never
taken, so they predict perfectly, and `Math.min`/`Math.max` compile to a
single branchless instruction. Measured 2026-12-09 (Node 24, arm64), helpers
against the builtins on the same input, results bit-identical: `dlatrs`
1.00–1.07×, `dstebz` 1.00–1.01× at N = 10, 100, 1000.

They are not always inlined. TurboFan always inlines a function of at most
27 bytes of bytecode (`--max-inlined-bytecode-size-small`); anything larger
draws on a budget of 920 bytes per optimized function
(`--max-inlined-bytecode-size-cumulative`), spent hottest call site first,
and small functions count against it too. `maxnum`/`minnum` are 54 bytes.
`dlasq5` read and wrote `Z` through 1-based accessor closures (`Z( k )`,
`setZ( k, v )`) at 80 call sites; inlining those used up the budget, and
`--trace-turbo-inlining` shows `minnum` considered at every sweep site and
inlined at none. `dlasq1`, N = 1000:

| `dlasq5` | `Math.min` | `minnum` |
| --- | --- | --- |
| accessor closures | 31.7 ms | 55.5 ms |
| accessor closures, cumulative budget raised to 20000 | 19.2 ms | 21.0 ms |
| direct indexing (`z[ oz + ( k * strideZ ) ]`) | 21.0 ms | 20.3 ms |

Rewriting the helper body does not help: `Number.isNaN` or `x !== x`,
nested ternaries, testing the arguments before or after `Math.min` all
measured within noise (all over 27 bytes). The only form under 27 bytes,
`( y < x || x !== x ) ? y : x`, is inlined but measured 44 ms, since its
data-dependent branch mispredicts in the sweep, and it returns +0 for
`minnum( +0, -0 )`. So the fix is in the caller: the dqds routines
(`dlasq2`–`dlasq6`) index `z` directly, and use the helpers at every site.
`dlasq1` then runs in 18.8 ms at N = 1000, against 39.1 ms before.

When a helper measures slower in a routine, check `--trace-turbo-inlining`
for the routine before reaching for the exception: in this corpus the cause
was budget spent on accessor closures.

## How it is checked

Which arguments are floating point is not visible in the JS, so
`bin/minmax-sites.mjs` watches it: it runs a module's tests with every
`Math.max(`/`Math.min(` in `lib/base.js` routed through a recorder
(`bin/minmax-sites-loader.mjs`), and reports each call site that ever received
an argument that is not an integer. CI runs it on the modules a PR changes
(`node bin/minmax-sites.mjs --changed --check`). A site no test reaches is not
reported; the coverage gate is what makes sites reached.

`bin/codemod-minmax.mjs` rewrites the sites the check reports:

```bash
node bin/minmax-sites.mjs <routine> --json > sites.json
node bin/codemod-minmax.mjs sites.json
```

The runtime check has two blind spots. It only sees calls that some test
reaches with a non-integer argument, so a float MAX/MIN that no test reaches
is never flagged; and it only sees `Math.max(`/`Math.min(` written as calls,
so a maximum written as a comparison (`if ( x > s ) { s = x; }`) is invisible
to it. (It does fail any other reference to them: an alias such as
`const max = Math.max;` hid 73 sites in 27 modules.)

`bin/minmax-static.mjs` closes both statically (ticket 0167). It counts the
floating-point MAX and MIN operations in each routine's reference Fortran
(types from the declarations; a call with k arguments counts k-1) and the
`maxnum(`/`minnum(` calls in its `lib/base.js`, and fails a routine whose JS
count is short of the Fortran's, MAX and MIN apart. CI runs it on every
routine (`node bin/minmax-static.mjs --check`). A count is a heuristic: one
JS helper or loop can stand for several Fortran statements, so a routine
whose shortfall has been checked site by site is listed in
`test/minmax-static.reviewed.json` with the counts it was checked at and the
reason; the entry goes stale when either count changes. The reverse also
holds: where the JS has more calls than the Fortran (an inlined statement
function, a helper), a comparison-form site could hide behind the extra, so
`--list <routine>` prints each Fortran site to check by hand when converting
a routine.
