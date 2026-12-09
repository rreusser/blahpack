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

Measured 2026-12-09 (Node 24, arm64), with the helpers against `Math.min`
and `Math.max` on the same input, results bit-identical:

| Routine | N = 10 | N = 100 | N = 1000 |
| --- | --- | --- | --- |
| `dlatrs` | 1.04× | 1.07× | 1.00× |
| `dstebz` | 1.00× | 1.00× | 1.01× |
| `dlasq1` (helpers in the `dlasq5` and `dlasq6` sweeps) | 1.17× | 1.57× | 1.77× |
| `dlasq1` (builtins in those sweeps, helpers elsewhere) | 1.07× | 1.07× | 1.03× |

Rewriting the helper (self-comparison, comparing first, selecting before
the builtin, fixing up after it) did not close the gap in `dlasq1`. The
per-element DMIN/EMIN updates in the `dlasq5` dqds sweep are therefore the
expected exception: they keep the builtins, listed in
`test/minmax-builtin.json`, with a note in the module README. That module is
converted with the rest of ticket 0058; the other `dlasq5` sites and every
other `dqds` routine use the helpers.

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
