# zlarf1l: Translation Learnings

## Translation pitfalls

- Unlike `zlarf1f`, the unit element is the LAST one (v(M) for `'left'`, v(N) for `'right'`) and `LASTV` is never trimmed: the scan moves `FIRSTV` forward over leading zeros, and the active block is rows/columns `firstv..lastv-1` of C plus row/column `lastv` (updated by the explicit conjugate/axpy loops).
- `lastc` still scans the full `1..lastv` rows (left) or columns (right) of C, including those before `firstv`; kept as in the reference.
- The reference's scan starts at `I = 1` and steps `I = I + INCV` whatever INCV's sign, so for `INCV < 0` it walks below V's first element. With stdlib offsets (`offsetV` is logical element 1) the same scan, started at `offsetV`, is correct for either sign (DIFFERENCES.md). No Fortran fixture is possible for `INCV < 0`; the tests compare a reversed vector with a negative stride against the positive-stride fixture.
- `firstv === lastv` (all of v but the unit element zero) takes the ZSCAL by `1 - tau` shortcut on row/column `lastv`, not row/column 1.

## Dependency interface surprises

- `ilazlc`/`ilazlr` return 0-based indices (-1 for none), so `lastc = ilazlc(...) + 1`.
- `bin/gen-benchmark.mjs` rejects JSDoc types `{Layout}`/`{OperationSide}`; benchmarks were generated with the types temporarily set to `{string}`, then restored.

## Missing automation

- See zlarf1f: gen-benchmark's flag-type support and a `--like <module>` scaffold option.

## Coverage gaps

- None in base.js (100% line and branch).

## Complex number handling

- Same inlined conjugations as zlarf1f, on row `lastv` instead of row 1: `w(j) += conj(C(lastv,j))`, `C(lastv,j) -= tau*conj(w(j))`. (The reference uses `CONJG` here and `DCONJG` in zlarf1f; same operation.)
