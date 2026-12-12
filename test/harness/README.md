# Validation Harness

Rigorous, property-based validation for the translated BLAS/LAPACK routines.

Fixture tests answer "does this one hand-picked case match?" — they cannot answer
"is this routine correct?" The two bug classes that reached production (off-by-one
indexing and wrong large-matrix branches) are exactly what tame, small,
unit-stride, zero-offset fixtures cannot see. This harness attacks correctness
directly: it generates structured inputs across the sizes and layouts that
exercise a routine's branch structure, and validates outputs by their
**mathematical properties** against an **independent** oracle.

## Design: three orthogonal layers

The library's routines span a taxonomy of `(element type × structure × storage)`,
encoded in the BLAS name (`[d|z]` + `[ge|gb|sy|sb|sp|he|hb|hp|tr|tb|tp|po|pb|pp|…]`).
The harness mirrors that taxonomy with three independent seams so nothing is
special-cased:

| Layer | File | Responsibility |
|---|---|---|
| **Scalar trait** | `scalar.js` | the real↔complex seam: element storage, arithmetic, conjugation, exact-equality. Hermitian collapses to symmetric for real automatically. |
| **Logical matrix** | `logical.js` | storage-agnostic mathematical objects + structured constructors (general, symmetric, Hermitian, SPD/HPD, triangular, banded, SPD-banded). |
| **Storage scheme** | `schemes.js` | pluggable physical realization: `dense` (ge/sy/he/tr), `banded` (gb/sb/hb/tb/pb), `packed` (sp/hp/tp), and vectors. Each realizes a logical matrix into a **poisoned** buffer and yields the routine's `(stride…, offset)` arguments. |

Supporting: `reference.js` (independent naive math — the honest oracle),
`norms.js`, `checks.js` (the assertion vocabulary), `invariance.js` (layout-
invariance driver), `rng.js` (seeded, reproducible), `ledger.js` (validation-level
recording).

### Two mechanisms that make this bite

- **Poisoned storage.** Every unused backing slot — padding rows, gaps, the
  unreferenced triangle, an implicit unit diagonal, out-of-band entries — is
  pre-filled with `NaN`. If a routine reads a byte it shouldn't (the off-by-one
  class), the `NaN` propagates into the output and `assertFinite` fails loudly.
  Silent memory corruption becomes a guaranteed, visible failure. (This caught a
  bug in the harness's own packed indexing on day one — see `LEARNINGS.md`.)

- **Layout invariance = bit-exact.** Changing an operand's offset, stride, leading
  dimension, or storage order (column- vs row-major) changes *addressing*, never
  *arithmetic order* — so a correct routine must return a **bit-for-bit identical**
  result. `invariance.js` fixes the seed (identical values), re-runs under every
  layout the scheme allows, and asserts `Object.is`-equality. This is the highest-
  signal, cheapest test for the offset/stride bug class.

## Validation-level ladder

Each routine earns a level from checks that **actually ran and passed** — recorded
at runtime in the ledger, so empty assertions earn nothing:

| Level | Meaning |
|---|---|
| **L0** unvalidated | only export/structure checks |
| **L1** fixture | fixed reference-value tests |
| **L2** property | independent residual / reconstruction / structural / orthogonality |
| **L3** layout-fuzzed | L2 + bit-exact invariance across storage layouts |
| **L4** cross/diff | L2/3 + cross-validation vs trusted routines and/or differential vs reference Fortran |

```bash
node bin/validation-level.js            # per-routine level table
node bin/validation-level.js --badges   # shields.io badge markdown (for module pages)
node bin/validation-level.js --md       # markdown table (for the progress report)
```

## Writing a validation test

```js
// from lib/<pkg>/<routine>/test/ the repo root is five levels up:
import { RNG, scalar as S, logical, schemes, ref, check, SIZES_SMALL } from '../../../../../test/harness/index.js';
import { checked } from '../../../../../test/harness/ledger.js';
import dpotrf from './../lib/strided.js';

for ( const sc of [ S.real /*, S.complex for z-routines */ ] ) {
  for ( const uplo of [ 'upper', 'lower' ] ) {
    for ( const n of SIZES_SMALL ) {
      const rng = new RNG( 0x100 + n );          // reproducible; log this seed in LEARNINGS on failure
      const A = logical.positiveDefinite( sc, rng, n );
      const R = schemes.dense.realize( sc, A, { part: uplo }, schemes.dense.layouts()[0] );
      dpotrf( uplo, n, R.data, ...R.args );        // in-place factorization
      const F = /* read factor triangle back via R.read(i,j) */;
      const recon = ref.matmul( sc, F, F, uplo === 'upper' ? { transa: 'c' } : { transb: 'c' } );
      checked( 'dpotrf', 'reconstruct', () => check.assertReconstruct( sc, recon, A ) );
    }
  }
}
```

`checked(routine, kind, fn)` records the level only if `fn` (a real assertion)
passes. See `test.harness.js` for full working examples across all three schemes,
both scalars, and a layout-invariance fuzz.

## Reaching paths no input reaches

Some exits run only when an iteration limit is hit, and real inputs never hit
it. `importWithConstants( url, constants )` (`constants.js`) imports a module
with named `const` declarations replaced: for example `{ 'MAXIT': 0 }` makes
`dsterf` take its iteration-limit exit at once. Each name must appear exactly
once as `const NAME = …;`, or the import throws. The override is applied by a
module load hook to whatever source the next hook serves, so it composes with
`bin/break-mutants.mjs`: tests written this way kill mutants too. Assert what
the reference guarantees on that exit, e.g. `dlasq2`'s INFO = 2 output is a
restartable qd array.

## Index bases: `index-probe.js`

`node bin/index-probe.mjs` (CI on changed modules and specs; tickets 0173,
0098) checks that each routine reads its index arguments with the base its
spec declares (CONVENTIONS S12). It reuses the wrapper replay's recorded
`strided.js` calls (`replay-record.mjs`) and relocates every array into
storage with poison before and after it and in extra rows after each matrix
column (workspaces: before only, since a routine may size its blocking from
the workspace it gets). Each probe runs three times, with the poison NaN, 0
and 0.375: a read of the poison changes the result under at least one of them
(NaN alone hides a read that is only compared, `NaN > t` being as false as
`0 > t`).

- Scalar indices: both ends of the declared range must stay inside the
  storage; the value just past the end an index bounds (-1 below ILO, N above
  IHI) must leave it. Per-routine ranges, ends that need not leave the storage
  and exemptions are in `RANGES`, `NOT_TIGHT` and `EXEMPT`, each with its
  reason. The value just past the end must leave the storage on at least one
  recorded call, so this catches an index read with the wrong base, not a
  single use of it shifted by one (that is for the unit tests).
- IL and IU select eigenvalues by count: `range = 'index'` with `il = iu = 0`
  (and N-1) must find one eigenvalue, the one at that position with
  `range = 'all'`.
- DOL and DOU (dlarrv, zlarrv) select eigenvectors by number:
  `dol = dou = t` (t = 0 and M-1) must leave in column t of Z a unit vector
  parallel to eigenvector t of the call with `dol = 0, dou = M-1`, and none in
  columns t ± 1.
- Index arrays the routine writes (`base: 0`) must lie in their declared range
  (`ARRAY_RANGES`; ARPACK's `IPNTR` one range per entry), or be `none` or a
  `~p` block entry.
- Index arrays the routine reads must lie in their declared range as the tests
  pass them (only the entries the routine reads: `PASSED_COUNT`,
  `PASSED_SKIP`). Pivot arrays (`IPIV`, `JPIV`) are also probed like a scalar
  index, every entry at once: both ends must stay inside the storage, one past
  the end must leave it (`STRUCTURED` and `NOT_TIGHT` list the exceptions).
- The test's own call, moved into poisoned storage, must stay inside it: one
  that does not ignores an offset or stride.

## Offsets and strides: `layout-probe.js`

`node bin/layout-probe.mjs` (CI on changed modules; ticket 0005) checks that
each routine honors every offset and stride it declares (CONVENTIONS S13,
D5a). It replays the module's recorded `strided.js` calls, which the tests
almost always make at offset 0 and natural strides, in two more layouts, each
in storage poisoned with NaN, 0 and 0.375 (integers 0, 1, 2):

- `offset`: every array starts 7 elements in (a workspace too, with poison
  before it only). The results, mapped back, must equal the original call's
  bit for bit.
- `stride x2`: every matrix, vector and packed array is spread out, element
  `i` at `7 + 2i`, with both matrix strides and every vector stride doubled
  and poison between the elements. A reference BLAS kernel may sum in
  another order at unit stride (CONVENTIONS X8), so the results must agree
  up to rounding (`classifyDiff`, relative 1e-10), with integer outputs and
  the NaN pattern exact.
- `reversed`: every matrix, vector and packed array stored back to front,
  every stride negated and the offset moved to the same element, so the call
  reads and writes the same elements through negative strides (with the same
  tolerance as `stride x2`).
- `workspace stride x2`: the same for the workspaces only (a 2-D workspace
  too), skipped where `strided.js` rejects a non-unit workspace stride (D5b).

A run that reads the poison (the three poisons give different results) or
writes it is a finding. It found routines that ignored a stride (`zlaqr5`'s
`strideS`, packed `strideAP` in `zhpgst` and `ztprfs`), and routines that
shifted a negative stride's start a second time (`zla_geamv`), none of which a
test at offset 0 and unit stride can see (LEARNINGS.md, ticket 0005). Modules whose
`base.js` keeps Fortran SAVE state (`dlacon`, `zlacon`) are not probed.

## Reference cases the tests use: `fixture-record.mjs`

`node bin/fixture-use.mjs` (CI on changed modules; ticket 0048) checks that a
module's tests use every reference case generated for it. It runs the tests
with `fixture-record.mjs` preloaded, which records each fixture file opened
(a JSON import or require, or an `fs` read) and each case of the routine's
`test/fixtures/<routine>.jsonl` that a test reads a field of: `JSON.parse`
hands back each case as a proxy, so finding or filtering by `name` alone does
not count. A case is used through the JSONL or through a per-module copy
(`test/fixtures/*.json` in the module) that a test loads. It reports:

- an unused case: in the JSONL, read by no test;
- an unused file: a per-module file no test opens, whose case the JSONL lacks;
- a duplicate (`--verbose`, not a failure): a per-module file no test opens
  that copies a case the tests read from the JSONL.

A test that checks a case against literals copied from the fixture does not
count: the literal goes stale when the fixture is regenerated. `--check`
fails on any unused case, so a PR that changes a module must first make its
tests use every reference case it has. The modules no PR has changed since
the check was added are the backlog of ticket 0048 (828 cases in 379 modules
when it was added, about half of them quick returns such as `n_zero`;
`node bin/fixture-use.mjs --all` lists what is left).

## When a check fails: log it (mandatory)

**Every defect the harness surfaces gets an entry in `LEARNINGS.md` before/with the
fix** — bugs in a routine *and* bugs in the harness. Include the reproducing seed,
scalar type, storage scheme, flags, dimensions, root cause, bug class, and where
else the same mistake might hide. This log is what makes the harness actionable
rather than decorative. Do not fix silently.
```
