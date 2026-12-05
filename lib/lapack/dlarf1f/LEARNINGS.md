# dlarf1f: Translation Learnings

## Translation pitfalls

- The implicit `v(1) = 1` changes the scan floor: `LASTV` starts at 1 (not 0 as in `dlarf`) and the trailing-zero scan stops at `LASTV > 1`, so `v(1)` is never read. A garbage (NaN/999) first slot in every test case proves it.
- `V(1+INCV)` / `C(1+1,1)` / `C(1,1+1)` in the reference become `offsetV + strideV`, `offsetC + strideC1`, `offsetC + strideC2`: shift the base offset, keep the stride.
- The reference's `V(1+INCV)` and `I = 1` start are only right for `INCV > 0`; with stdlib offsets (logical element 1 at `offsetV` for either sign) the scan start is `offsetV + (lastv-1)*strideV` unconditionally. Recorded in `DIFFERENCES.md`.
- `LASTV = 1` (all explicit elements zero, or M/N = 1) takes a `DSCAL` branch of row 1 (left, stride `strideC2`) or column 1 (right, stride `strideC1`).
- `dlarf`'s layout wrapper computes `offsetV` from `M` for both sides; this module uses `( side === 'left' ) ? M : N`, and `test/test.dlarf1f.js` checks a right-side negative stride with `M != N`.

## Dependency interface surprises

- `iladlc` / `iladlr` return 0-based indices (-1 for none); add 1 to get the reference's `LASTC`.
- `daxpy` / `dscal` along a row of C use `strideC2` as the vector stride.

## Missing automation

- `gen_test.py` emits CommonJS (`require`, `var`), while modules are ESM; the test file was written by hand from a recent ESM test.
- `bin/gen-benchmark.mjs` rejects `{OperationSide}` / `{Layout}` JSDoc types ("unsupported param types"), though the spec-jsdoc lint rule requires them; generate benchmarks with `{string}` and switch back.

## Coverage gaps

- N/A: every branch of `base.js` is covered (left/right, `LASTV = 1`, `LASTC = 0`, `tau = 0`).

## Complex number handling

- N/A (real routine). `zlarf1f` is the complex counterpart.
