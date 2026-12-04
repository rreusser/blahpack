# dlarf1l: Translation Learnings

## Translation pitfalls

- Mirror image of `dlarf1f`: the implicit unit is `v(lastv)` with `lastv = M` (left) or `N` (right), and the scan trims LEADING zeros (`FIRSTV` advances) instead of trailing ones; `LASTV` is never trimmed.
- The scan leaves `I` at logical element `FIRSTV`, and that pointer (`ix` here) is the `V(I)` passed to `DGEMV`/`DGER`; the `C` submatrix starts at row/column `FIRSTV`, the two `DAXPY`s address row/column `LASTV`.
- Kept `FIRSTV`/`LASTV` 1-based, as in the reference, and wrote `(firstv-1)*stride` at each use; fewer off-by-ones than converting.
- Reference bug in 3.12.1: for `SIDE = 'R'` with `LASTV = FIRSTV` it scales `C(1:lastc, 1)` instead of `C(1:lastc, LASTV)` (`SLARF1L`/`ZLARF1L` are right). Confirmed by compiling the Fortran; the port scales column `LASTV` and documents it in `DIFFERENCES.md`. The Fortran fixture avoids the case (only `right_n1`, where both agree); a JS test checks it against `dlarf` with `v = e(N)`.
- With `INCV < 0` the reference starts at `V(1)`, which is the implicit element; stdlib offsets make the logical reading unconditional (`DIFFERENCES.md`).

## Dependency interface surprises

- `iladlc` / `iladlr` return 0-based indices (-1 for none); add 1 to get the reference's `LASTC`.
- `daxpy` / `dscal` along a row of C use `strideC2` as the vector stride.

## Missing automation

- `gen_test.py` emits CommonJS, while modules are ESM; the test was adapted from `dlarf1f`'s by hand.
- `bin/gen-benchmark.mjs` rejects `{OperationSide}` / `{Layout}` JSDoc types, which the spec-jsdoc rule requires.

## Coverage gaps

- N/A: every branch of `base.js` is covered.

## Complex number handling

- N/A (real routine).
