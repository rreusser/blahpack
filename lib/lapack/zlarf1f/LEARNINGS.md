# zlarf1f: Translation Learnings

## Translation pitfalls

- The reference's lastv scan starts at `I = 1 + (LASTV-1)*INCV` only for `INCV > 0` and at `I = 1` otherwise: the BLAS start-index rule. With stdlib offsets (`offsetV` is logical element 1 whatever the stride's sign) the start is always `offsetV + (lastv-1)*strideV`; copying the Fortran branch would scan from the wrong end for a negative stride (ticket 0078's bug class). `zlarf`'s base.js still has that branch.
- The reference's own `INCV < 0` path is broken: it passes `V(1+INCV)` to ZGEMV/ZGERC, below V's first element. The JS follows the stdlib meaning instead (DIFFERENCES.md); a Fortran fixture for `INCV < 0` cannot be made, so the tests check a reversed vector with a negative stride against the positive-stride fixture.
- `LASTV` starts at 1 (not 0 as in `zlarf`) and the scan stops at 2, so with `tau != 0` and `M, N >= 1` there is always at least the implicit unit element; `lastv = 1` takes the ZSCAL by `1 - tau` shortcut.
- The scan of C (`ilazlc`/`ilazlr`) still covers row/column 1 even though v(1) is not read.

## Dependency interface surprises

- `ilazlc`/`ilazlr` return 0-based indices (-1 for none), so `lastc = ilazlc(...) + 1`.
- `zscal` and `zaxpy` take a `Complex128` scalar; tau crosses as `tau, offsetTau` (Complex128Array element) to keep `zlarf`'s argument list, so `1 - tau` and `-tau` are built as `Complex128`s.
- `bin/gen-benchmark.mjs` rejects JSDoc types `{Layout}`/`{OperationSide}` (`unsupported param types`); it only knows `{string}` for flags. Generated the benchmarks with the types temporarily set to `{string}`, then restored.

## Missing automation

- gen-benchmark should map the semantic flag types (`Layout`, `OperationSide`, `TransposeOperation`, ...) to its `string` enum kind.
- Mirroring an existing sister module's API (zlarf → zlarf1f) was done by copying its lib/docs/test files and renaming; a `--like <module>` option on `init_routine.py` would do it.

## Coverage gaps

- None in base.js (100% line and branch). The `M = 0`/`N = 0` path with nonzero tau is reached only through base.js (strided.js returns first); the reference itself calls ZGEMV with a negative dimension there if C(1,N) happens to be nonzero.

## Complex number handling

- The two inlined loops are the conjugations: `w(i) += conj(C(1,i))` and `C(1,i) -= tau*conj(w(i))` (the "zaxpyc" the reference comments on). The right-side path needs no conjugation beyond ZGERC's.
