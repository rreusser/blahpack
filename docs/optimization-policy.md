# Optimization & Faithfulness Policy

What blahpack is allowed to change when it makes a routine faster, and what it
must never change. This is the strategic layer above
[performance-patterns.md](performance-patterns.md) (which is the tactical *how*
of writing fast loops). Read this before starting an optimization campaign,
adding a new reference package, or "improving" an algorithm.

## The one-sentence version

blahpack ships *faithful translations of reference implementations*, keyed to
the reference routine they translate; you may optimize **how** a routine
computes its result, but never **which algorithm** computes it, and a faithful
reference must always survive as the verification oracle.

## The unit of faithfulness

A reference routine is not defined by its interface. It is defined by its
documented algorithm **and the dependency tree that realizes it**. `dsbgvx`
*is* "split the pencil (`dsbgst`/`dpbstf`) → reduce band to tridiagonal
(`dsbtrd`) → `dstebz`/`dstein` → back-transform." That call graph is the
routine's identity, not an implementation detail of it.

So the unit we promise to be faithful to is **algorithm + dependency tree,
keyed to a reference routine**. Every node in the tree corresponds to a
reference routine and is independently verifiable against it. A deep tree
(an eigensolver calling ten routines for balancing, factoring, shifting, …)
is a *feature*: it is ten independent verification points. The dgbtrf/zgbtrf
blocked-path bug (2026-07) was caught precisely because that node was
individually checkable against its Fortran reference and its unblocked twin.

## What optimization may change

Optimization restructures the *realization* of a node (or subtree) while
preserving the mathematical meaning the reference documents:

- Reschedule memory and arithmetic: tiling, cache blocking, register
  accumulation, unit-stride specialization, loop unrolling.
- Fuse, inline, or specialize nodes — e.g. inline a `ddot` leaf into a matmul
  kernel — **as long as the subtree still computes the same reference result**
  to the required tolerance.
- Change the results' rounding (reorder a sum, use multiple accumulators,
  evaluate a quantity in a more accurate equivalent form) *only* as a
  considered divergence (CONVENTIONS X8, "Matching and diverging" below), and
  then gate it by backward error rather than bit-identity (see "Three
  verification tiers").

## What optimization may never do

- **Swap the algorithm.** Replacing a routine's call graph with a different
  mathematical method — e.g. an iterative Krylov shift-invert in place of a
  direct reduction — is not an optimization of that routine even if the outputs
  match. It is a *different routine wearing the same name*, realizing no
  reference, verifiable against nothing.
- **Shortcut the tree.** Collapsing N faithful reference routines into one
  clever hand-rolled routine trades N oracles for zero. Optimize the nodes;
  never delete the tree.
- **Author numerics with no reference.** Bespoke shift selection, convergence
  heuristics, cluster orthogonalization, etc. inside a routine slot have no
  Fortran to check number-for-number against. That is authoring, not
  translating, and it does not belong in a mirror-of-a-reference slot.
  Evaluating the reference's own quantity in a better order or a more accurate
  equivalent form is different: the reference still defines what is computed
  and stays the oracle. That is a realization choice, allowed under X8.
- **Change behavior.** Which branch runs, quick returns, zero skips, pivots and
  tie-breaks, `info`, workspace use, and how Inf, NaN and signed zeros
  propagate are the reference's, whatever the speed or accuracy argument.
  A difference there is a bug.

## Matching and diverging

Matching the reference bit for bit is the default, and it is worth a small
price: it keeps the Fortran a usable oracle, and it lets a reader trust that a
result is the reference's result. But the reference was written for Fortran
compilers and machines of its day, and not always for accuracy, so copying it
is not always the right call. The rule (CONVENTIONS X8) threads the needle:

- **Behavior always matches.** See "What optimization may never do".
- **Rounding matches unless a divergence earns its place.** It earns it with a
  gain that is measured or shown, not plausible: a benchmark at small and large
  sizes, or an error bound or test on hard inputs. And matching instead must
  cost more than a little: as a rough guide, more than a few percent at large
  sizes or about 25% at small ones.
- **A match that is needed and costly at large sizes is optimized first:**
  corner cases moved out of line, hot code inlined, call sites kept
  monomorphic. Give it up only once that fails.
- **Never make results worse just to match.** Adding a vector of numbers is
  the example. The reference may add left to right, which loses accuracy and
  runs one dependent chain. A JS kernel may use several accumulators or
  pairwise summation, for speed, accuracy or both. The opposite case also
  holds: when the reference's order is as fast and as accurate as the
  alternative, match it. Diverging there gains nothing and loses the oracle.
- **Every divergence is written down and checked.** The module's README (its
  `lib/index.js` `## Notes`, "Known divergence from the reference
  implementation") and `DIFFERENCES.md` say what differs, why, the gain, and
  which cases still match. A preserved reference (`bench/<r>-opt/variants/
  v0-reference.js`, or an exact test mode such as `npm run test:exact`) is
  the oracle that gates the divergent code.

Precedents:

- **Diverge.** The mixed real/complex tier (C6) costs 6 to 27% to match and
  buys no accuracy, so the shipped code is componentwise. The 20 reordered BLAS
  kernels (ticket 0133) tile or split their sums for speed.
- **Match at a small cost.** The reference BLAS's zero skips in dtrsm, ztrsm,
  dtrmm and ztrmm (ticket 0156) are behavior, so they match. The input scan
  that keeps them costs 7 to 35% at order 8 and 1.5 to 3% at order 128.
- **Match at no cost.** dznrm2's combine of its partial sums (ticket 0157) uses
  the reference's expression: neither form is faster or more accurate.

## The test to apply at any node

> **Does a reference routine faithfully realize this call graph?**

- **Yes** → you are translating/optimizing that routine. It lives in that
  reference's provenance slot and is verified against that reference.
- **No** (you combined ideas, exploited problem structure, hand-rolled a
  heuristic) → you have **authored**. Do not hide it inside a reference slot.
  Either it maps to a *different* reference package — then translate that
  faithfully in its own slot — or it is genuinely novel, in which case it does
  not belong in the reference-mirror library at all.

## Algorithm selection is a driver concern, not an internal one

"Same information out, different algorithm" (e.g. the lowest eigenpairs of a
banded symmetric pencil via ARPACK shift-invert instead of `dsbgvx`) is not a
paradox once you see that the two algorithms are **two different reference
routines**, and the choice between them lives *above* both:

- `lib/lapack/dsbgvx` — faithful, verified against LAPACK.
- `lib/arpack/dsaupd` / `dseupd` / `dsband` — faithful, verified against
  arpack-ng.

The **application** (a notebook's solver routing, or a higher-level driver)
picks which faithful routine to call. blahpack stays a clean set of mirrors;
composition happens at the layer that composes.

The same rule covers *structural* shortcuts, which are the tempting gray zone:

- "M is diagonal, so skip `dsbgst` and rescale by `D^{-1/2}`."
- "σ < 0, so `K − σM` is PD — use Cholesky (`dpbtrf`) not pivoted LU
  (`dgbtrf`)."

These are **not** internal rewrites of a routine. They are the driver choosing
a *different faithful routine* because it knows something about the problem.
Correct place (the driver), correct mechanism (select an existing faithful
routine), no bespoke numerics.

## Provenance = directory structure

Which upstream package (and version and license) a routine derives from
determines where it lives — orthogonal to whether its implementation is
faithful or optimized:

- `data/lapack-<version>` (LAPACK, with the reference BLAS under `BLAS/SRC`;
  the version is `data/reference.json`), `data/arpack-ng-*` — vendored
  reference sources.
- `lib/blas/*`, `lib/lapack/*`, `lib/arpack/*` — translations,
  mirroring the reference trees.

Never scatter one package's routines into another's namespace. A call graph
that faithfully realizes *no* reference routine (because it fuses ARPACK ideas
into a LAPACK slot, say) is the tell that a line has been crossed: nothing can
verify it and it misrepresents its provenance.

## Three verification tiers

Whatever the implementation, a **faithful reference must survive as the
oracle**. Three tiers, by how far the shipped code's results may move from the
reference's:

1. **Bit-identical.** When a variant only reschedules memory and never reorders
   dependent arithmetic (JS `+`/`*` are single IEEE-754 ops — no FMA
   contraction, no reassociation), it must reproduce the reference output
   bitwise. This is stricter than a tolerance and is the default gate for such
   variants (see the dsbtrd blocking plan).
2. **Value-identical.** The shipped code may differ from the reference only in
   the sign of a zero result and in giving Inf where the reference gives NaN,
   never in a nonzero finite value. This is how mixed real/complex arithmetic
   ships (CONVENTIONS C6, ticket 0152): gfortran converts a real operand of a
   COMPLEX*16 operation to `( r, +0 )` and evaluates the full complex
   operation, which for every nonzero result has the same bits as the
   componentwise `( r*x, r*y )` and `( x/d, y/d )` but costs 6 to 27% in
   rotation loops (zdrot, zlasr, zrot). That cost buys agreement in an
   artifact of type promotion, not accuracy, so `lib/mixed.js` is
   componentwise. The tier keeps the reference as the oracle: the whole suite
   also runs in the reference-exact mode (`npm run test:exact`, a CI job),
   where `lib/mixed-exact.js` reproduces gfortran bit for bit and tier 1
   applies unchanged. A signed zero can still reach a branch cut (a complex
   SQRT or division) and select another valid result, such as zhgeqz's
   conjugate Schur form; a test of that runs in the exact mode only
   (`EXACT_ONLY`, test/harness/exact.js). The published bundles are
   componentwise (an exact build: ticket 0155).
3. **Backward error.** When a considered divergence (X8) changes rounding
   (register tiling, multiple accumulators, a more accurate summation),
   bit-identity is impossible; gate against
   the reference at a documented backward-error tolerance instead (the
   `dgemm-opt` precedent, `TOL = 1e-9`). The divergence must not spread
   tolerances to its callers: the reference-exact mode gives every other
   module the kernel's `v0-reference.js` in place of its `base.js`
   (`bin/lib/exact-mode-hooks.mjs`, list `DIVERGENT`), so a caller's tests
   compare with its fixtures exactly there. A kernel joins that list when it
   keeps a divergence and leaves it when it stops diverging.

In both tiers the reference is preserved and checked, not discarded:

- Fortran-generated fixtures in `test/fixtures/` are compared **element-wise**
  (not via a loose derived property like a solve residual on a friendly
  matrix — that is exactly what hid the dgbtrf bug).
- When the shipped `lib/` code is optimized in place, keep the faithful
  reference kernel as a preserved variant (e.g. `bench/<routine>-opt/variants/
  v0-reference.js`) and gate every optimized variant against it.
- Document deviations from the reference in the module's `DIFFERENCES.md`.

## Checklist before optimizing or extending

- [ ] Is this optimizing an existing routine's realization, or introducing a
      new algorithm? (New algorithm → new reference, new slot, or driver-level
      selection — not an internal rewrite.)
- [ ] Does a reference routine faithfully realize the resulting call graph?
- [ ] Is a faithful reference preserved as the oracle (fixture + reference
      variant), and is the fixture compared element-wise?
- [ ] Does it change results? Then is it a considered divergence (X8): a
      measured gain, a cost of matching that is more than small, no change in
      behavior, and a README note and `DIFFERENCES.md` entry?
- [ ] Which tier gates it — bit-identical, value-identical or backward error — and is that the
      right one for whether arithmetic is reordered?
- [ ] Is the routine in the provenance slot of the package it derives from?
- [ ] Are deviations recorded in `DIFFERENCES.md`?
