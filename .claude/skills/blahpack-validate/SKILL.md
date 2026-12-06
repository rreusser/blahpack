---
name: blahpack-validate
description: Rigorously validate a BLAS/LAPACK routine's correctness using the property-based harness. Repeatable process — classify the routine, pick generator/scheme/property from fixed tables, sweep sizes and flags, fuzz layouts, record the level. The argument is the routine name (e.g. `dpotrf`).
argument-hint: <routine>
---

# Validate a Routine

Validate `$ARGUMENTS` to a known, recorded **validation level** using the
property-based harness in `test/harness/` (read its `README.md` once). This is a
**fixed procedure** — do the steps in order, use the tables, don't improvise. The
point is that every routine is validated the same way, so coverage is consistent
and comparable across the library.

Correctness means: matches the mathematics, verified against an **independent**
oracle, across the sizes and layouts that exercise the routine's branch
structure. Fixture equality and coverage % are NOT correctness.

## Definition of done

- [ ] Property check passes across the full size sweep and **all** flag combos.
- [ ] **Layout-invariance** fuzz passes (bit-exact across storage layouts).
- [ ] If the routine has an `order`+`LDA`/`LDB` wrapper: **leading-dimension
      conformance** passes (Step 4b) — the wrapper enforces each operand's
      output-inclusive minimum LD.
- [ ] If the routine takes a `work` buffer: **workspace conformance** passes
      (Step 4c) — the advertised WORK minimum suffices on the blocked path.
- [ ] Level recorded via `ledger.checked(...)`; `node bin/validation-level.js`
      shows `$ARGUMENTS` at **L3 or higher**.
- [ ] Any bug found is logged in `test/harness/LEARNINGS.md` (before/with the fix; T8).
- [ ] Test lives at `lib/<pkg>/$ARGUMENTS/test/test.validate.js` and passes:
      `node --test lib/<pkg>/$ARGUMENTS/test/test.validate.js 2>&1 | tail -20`

**L3 is the definition of done (CONVENTIONS T7; not yet gated, ticket 0034).** Reach L4 when a trusted-routine or
Fortran oracle is available (see step 6).

---

## Step 0 — Classify the routine (this drives everything)

Parse the name `[d|z|s|c][type-code][op]`:

- **Scalar**: `d`/`s` → `S.real`; `z`/`c` → `S.complex`. If both a `d` and `z`
  form exist, validate **both** (same test, loop the scalar).
- **Type-code** → storage scheme + structured generator (Step 1).
- **Operation** → validation property (Step 2).

## Step 1 — Storage scheme + generator (from the type-code)

| Type-code | Scheme | `logical` generator | `spec` |
|---|---|---|---|
| `ge` general dense | `schemes.dense` | `general(sc,rng,m,n)` | `{part:'full'}` |
| `gb` general band | `schemes.banded` | `banded(sc,rng,m,n,kl,ku)` | `{kl,ku}` |
| `sy`/`he` dense | `schemes.dense` | `symmetric`/`hermitian(sc,rng,n)` | `{part:uplo}` |
| `sp`/`hp` packed | `schemes.packed` | `symmetric`/`hermitian(sc,rng,n)` | `{part:uplo}` |
| `sb`/`hb` band | `schemes.banded` | `hermitianBanded(sc,rng,n,k)` | `{part:uplo,k}` |
| `tr` triangular dense | `schemes.dense` | `triangular(sc,rng,n,{uplo,unit})` | `{part:uplo,unit}` |
| `tp` triangular packed | `schemes.packed` | `triangular(...)` | `{part:uplo,unit}` |
| `po` SPD dense | `schemes.dense` | `positiveDefinite(sc,rng,n)` | `{part:uplo}` |
| `pp` SPD packed | `schemes.packed` | `positiveDefinite(...)` | `{part:uplo}` |
| `pb` SPD band | `schemes.banded` | `positiveDefiniteBanded(sc,rng,n,k)` | `{part:uplo,k}` |

If the type-code has **no scheme or generator yet** (`tb` banded-triangular, RFP
`rf`, tridiagonal `gt`/`pt`, bidiagonal): extend the harness first (add the
generator to `logical.js` and/or the scheme to `schemes.js`), and record the gap
+ what you added as a `LEARNINGS.md` note. Do NOT hand-roll storage inline in the
test — that defeats the consistency the harness exists to enforce.

## Step 2 — Validation property (from the operation)

Pick the check by what the routine *does*. All use the independent oracle in
`ref` / `check`; none compares against the library under test.

| Operation class | Examples | Property check |
|---|---|---|
| Cholesky factorization | `potrf`,`pbtrf`,`pptrf` | reconstruct `A = UᴴU` (upper) / `LLᴴ` (lower): `check.assertReconstruct(sc, ref.matmul(sc,F,F,{transa:'c'}...), A)` |
| LU factorization | `getrf`,`gbtrf` | reconstruct `P·A = L·U` (apply IPIV; unit-lower `L`, upper `U`) |
| QR/LQ factorization | `geqrf`,`gelqf` | reconstruct `A = Q·R` **and** `check.assertOrthonormal(sc, Q)` |
| Triangular/SPD solve | `trsm`,`trsv`,`potrs`,`getrs`,`tpsv` | `check.assertResidual(sc, A, x, b, {trans})` per RHS column |
| Matrix–vector | `gemv`,`symv`,`hemv`,`spmv`,`gbmv` | compare output to `ref.matvec` (`y = αAx + βy₀`) via `assertScaled` |
| Matrix–matrix | `gemm`,`symm`,`trmm`,`syrk`,`syr2k` | compare output to `ref.matmul` (`C = αAB + βC₀`) |
| Inverse | `getri`,`potri`,`trtri`,`tptri` | reconstruct `A·A⁻¹ = I` via `ref.matmul` |
| Rank update | `ger`,`syr`,`her`,`spr` | compare to `ref` outer product added to `A₀` |
| Reduction (produces zeros) | `geqr2` subcol, `gehrd`, `getf2` pivots | `check.assertZeroBlock(...)` on the annihilated region + reconstruction |

If none fits, use **cross-validation** (Step 6) as the primary check.

## Step 3 — Sweep sizes and ALL flag combinations

Non-negotiable, this is where hidden branches live:

- Sizes: iterate `SIZES` (or `SIZES_SMALL` for O(n³)) — they straddle unrolled-
  remainder (`n%4≠0`) and block crossovers (NB=32/64).
- Flags: take the **full cross product** of every applicable string flag the
  routine accepts: `uplo∈{upper,lower}`, `trans∈{no-transpose,transpose,
  conjugate-transpose}`, `diag∈{unit,non-unit}`, `side∈{left,right}`. Each flag
  selects a distinct code path.
- Bandwidths (banded types): `k`/`(kl,ku) ∈ {0, 1, small, ≈n-1}`.
- Seed every case from a fixed formula (e.g. `new RNG(0x100 + n)`) so a failure
  reproduces exactly. **Log the seed** in any `LEARNINGS.md` entry.

## Step 4 — Layout-invariance fuzz (required for L3)

Same routine, same values (fix the seed), re-run under every layout the scheme
exposes; assert the output is **bit-for-bit** identical. This is the cheapest,
highest-signal test for offset/stride/row-vs-col-major bugs.

```js
// from lib/<pkg>/<routine>/test/ the repo root is five levels up:
import { layoutInvariant } from '../../../../../test/harness/invariance.js';
layoutInvariant( schemes.<scheme>.layouts(), ( layout, idx ) => {
  const rng = new RNG( FIXED_SEED );            // identical values every variant
  const A = logical.<gen>( sc, rng, ... );
  const R = schemes.<scheme>.realize( sc, A, spec, layout );
  const V = schemes.realizeVector( sc, vals, schemes.vectorLayouts()[ idx % 6 ] );
  routine( ...flags, dims, R.data, ...R.args, V.data, ...V.args );
  const out = /* read output back via R.read / V.read into a LogicalMatrix */;
  return check.flattenLogical( sc, out );       // canonical, layout-independent
}, { label: '$ARGUMENTS layout invariance' } );
```

Fuzz **every** operand's layout (the matrix scheme AND the vectors), including
negative strides and row-major, which `schemes.dense.layouts()` /
`vectorLayouts()` already include.

**Blocked-path caveat**: routines that reach an optimized `dgemv`/`dger`/`dgemm`
(via `dlarf`/`dlarfb` — `dgeqrf`, `dgels`, `dormqr`, large `dpotrf`, …) are NOT
bit-exact across the **col↔row storage-order flip**: the kernel legitimately
reorders its accumulation (~1e-16). They ARE bit-exact within one storage-order
family (offset/padding/stride-**sign** all preserved). So fuzz the col-major and
row-major layout families **separately** for bit-exactness, and verify cross-order
agreement with the correctness *property* (Step 2), not bit-equality. A real
row/col bug still fails the property. (See `LEARNINGS.md`, dgels.)

## Step 4b — Leading-dimension conformance (drives `<routine>.js`, not `strided.js`)

Steps 2–4 drive `strided.js` with buffers sized to each operand's full shape, so
they **never exercise the `order`+`LDA`/`LDB` wrapper** in `<routine>.js`, and
never stress a routine whose OUTPUT region exceeds its INPUT region in a shared
buffer (e.g. `dgels` `M<N`: `B` grows from `M` to `N` rows in place). A wrong `LD`
constraint there is a **silent out-of-bounds write** — the exact class that
escaped the harness once already. If the routine has an LD wrapper (an `order` +
`LDA`/`LDB` form), this step is **mandatory**.

The oracle is the **math, not the wrapper's code**: an operand's required leading
dimension is its *output-inclusive* extent — `col-major → rows`, `row-major →
cols`. For `dgels`'s `B` that is `max(M,N) × nrhs` (not `M`/`N`).

```js
import { realizeLD, requiredLD, assertLeadingDimGuard } from '../../../../../test/harness/leadingdim.js';
import wrap from './../lib/<routine>.js';   // the LDA/LDB wrapper, not strided

// For each order ∈ {column-major,row-major}, each flag combo, and shapes that
// make the output grow (e.g. M<N): the wrapper must REJECT required-1 and ACCEPT
// required. `call(ld)` drives the wrapper with the operand under test at `ld`,
// all other operands at valid dims.
assertLeadingDimGuard( ( ldb ) => {
  const A = realizeLD( order, M, N, M, N, requiredLD(order,M,N), aVal );
  const B = realizeLD( order, pRows, nrhs, Math.max(M,N), nrhs, ldb, bVal );
  wrap( order, ...flags, M, N, nrhs, A.data, A.ld, B.data, ldb, null );
}, requiredLD( order, Math.max(M,N), nrhs ), 'LDB guard' );
```

Also add one positive run **through the wrapper at the minimal valid LD** on the
output-growth shape, reading the full output back via `R.read` (OOB → `undefined`
→ caught by `assertFinite`) and checking the Step-2 property. Record as the same
property kind (this is `residual`/`structural` correctness, exercised via the real
wrapper). A row/col transpose or off-by-one in the order→stride mapping fails here.

## Step 4c — Workspace conformance (for any routine with a caller/auto-sized WORK)

Reference LAPACK negotiates `LWORK` at runtime and shrinks `NB` to fit whatever it
is handed, so an under-estimate only costs speed. **Our JS hardcodes `NB` and does
not adapt**, and several blocked routines store the block-reflector `T` in a
separate trailing block — so a copied reference `LWORK` formula UNDER-counts real
consumption and the routine reads past its own buffer → `undefined` → NaN. The
property layer misses this because it over-sizes WORK and its fixtures are
unblocked. **Mandatory for any routine with a `work` argument** (blocked
factorizations/drivers: `dgels`, `dgelss`, `dgeqrf`, `dgehrd`, `dgetri`, …).

Probe the minimum WORK length the wrapper advertises (its throw boundary — no
formula duplicated) and assert it actually suffices on the BLOCKED path, with a
poisoned buffer, across both factorization paths and a large `nrhs` (to stress the
application-workspace branch separately from factorization):

```js
import { assertWorkspaceSufficient, poisonedWork } from '../../../../../test/harness/workspace.js';

// run(workLen): build a poisoned WORK of that length, drive the strided form
// (must THROW when WORK is too small), and return the flat output components.
assertWorkspaceSufficient( ( workLen ) => {
  const R = schemes.dense.realize( sc, A, spec, layout );
  const work = poisonedWork( workLen );
  routine( ...flags, dims, R.data, ...R.args, /*B*/..., work, 1, 0 );
  return /* flat output components via R.read */;
}, {}, 'WORK sufficiency <flags> <M>x<N> nrhs=<k>' );
```

Run the LD-guard (4b) and WORK-sufficiency (4c) as plain assertions (not `checked`)
— they are robustness contracts, not correctness levels, so they gate CI without
inflating the recorded L-level.

## Step 5 — Record the level (honestly)

Wrap each real check so it only counts when it passes:

```js
import { checked } from '../../../../../test/harness/ledger.js';
checked( '$ARGUMENTS', 'reconstruct', () => check.assertReconstruct( sc, recon, A ) );
checked( '$ARGUMENTS', 'layout-invariance', () => layoutInvariant( ... ) );
```

Kinds → levels: `residual|reconstruct|structural|orthonormal` = L2,
`layout-invariance` = L3, `cross-validation|differential` = L4. Then:

```bash
node --test lib/<pkg>/$ARGUMENTS/test/test.validate.js 2>&1 | tail -20
node bin/validation-level.js            # confirm $ARGUMENTS is L3+
```

## Step 6 — (Optional, for L4) cross-validate / differential

- **Cross-validation**: express the routine via an already-trusted routine and
  compare. E.g. validate `symm`/`hemv`/packed forms against `gemm`/`gemv` on the
  densified logical matrix. Record kind `cross-validation`. Builds structural
  rigidity: trusted routines become oracles for others.
- **Differential vs Fortran**: compare against the reference Fortran fixture/
  program for identical generated inputs. Record kind `differential`. The Fortran
  is the correctness baseline.

## Step 7 — On ANY failure: log before you fix

**Mandatory (CONVENTIONS T8).** Add an entry to `test/harness/LEARNINGS.md` (newest first):
routine, reproducing **seed** + scalar + scheme + flags + dims, **root cause**,
**bug class** (`off-by-one`/`0-vs-1-index`/`wrong-branch`/`row-col-transpose`/
`stride-sign`/`uplo-trans-diag-handling`/`storage-mapping`/`tolerance`/
`convention`), and **generalization** (which sibling routines to check next).
Then fix. Never fix silently — the learning is the deliverable.

If the bug was in a routine (not the harness), the fix is user-facing: add a
`### Fixed` entry to `## [Unreleased]` in `CHANGELOG.md` (CONVENTIONS R1) that
says which arguments gave a wrong result and what it was, in a caller's terms:
no seed, harness or bug-class jargon there (R3). See `docs/changelog.md`.

---

## Consistency rules (apply to every routine, no exceptions)

1. Never allocate storage by hand in a test (T9) — always via a `schemes.*` realizer
   (poisoning + layout freedom come for free). Extend the harness if a scheme is
   missing.
2. Always validate against `ref`/`check` (independent oracle), never against the
   library under test — except the explicit `cross-validation` layer.
3. Always sweep the full size list and the full flag cross-product.
4. Always run the layout-invariance fuzz (bit-exact); L3 is done (T7).
5. Always record via `checked(...)` so the level is honest.
6. Validate `d` and `z` forms together when both exist.
7. If the routine has an LD wrapper, always run the leading-dimension conformance
   step (Step 4b) — LD constraints are validated from the operand's
   output-inclusive shape, never from the wrapper's own code.
8. If the routine takes a `work` buffer, always run workspace conformance (Step 4c)
   — the advertised WORK minimum must suffice on the blocked path (probe it; never
   trust a copied reference `LWORK` formula for our non-adaptive, separate-T deps).
9. Any failure → `LEARNINGS.md` entry first.

## Batch validation

To validate many routines, dispatch each to its own background agent (per the
batch workflow in `CLAUDE.md`) with a self-contained prompt embedding this
procedure and the routine's Step-0 classification. Do NOT validate in the main
context. After agents finish, run `node bin/validation-level.js` and
`bin/test-failures.sh 2>&1 | tail -30`.
