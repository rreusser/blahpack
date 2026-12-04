# dgemmtr: Translation Learnings

## Translation pitfalls

- New in reference BLAS 3.12.1 (was `xGEMMT` in some vendor BLAS). It is not a
  restricted `dgemm`: its quick return is only `N = 0`; there is no
  `(alpha = 0 or K = 0) and beta = 1` shortcut, so `alpha = 0, beta = 1` still
  sweeps the triangle (`C = beta*C`), and `K = 0` with `alpha != 0` goes through
  the main loops (the N/N and N/T branches scale the triangle; the T/x branches
  write `alpha*0 + beta*C`).
- In the `transa = 'transpose'` branches `beta = 0` assigns `alpha*temp` without
  reading `C` (NaN in C is overwritten), while `beta = 1` is NOT special-cased
  (`alpha*temp + 1*C`); the `transa = 'no-transpose'` branches skip scaling for
  `beta = 1`. Kept exactly as the reference does.
- `ISTART/ISTOP` per column (`1..J` upper, `J..N` lower) map to 0-based
  `0..j` / `j..N-1` with inclusive `<=` bounds.
- Only `beta = 0` paths write a triangle element without reading it; the
  opposite triangle is never read or written (tests fill it with a 999 sentinel
  in the fixture, NaN in the harness, and assert it survives).

## Dependency interface surprises

- N/A (no dependencies besides LSAME/XERBLA).

## Missing automation

- `bin/spec-gen/build.cjs` has no `COLS` entry for the `gemmtr` stem, so the
  spec could not establish A/B column counts (`KA`/`KB` doc pseudo-variables)
  and `bin/gen-ndarray.mjs` refused to generate the ndarray form. Worked around
  with `spec/overrides/dgemmtr.json`; adding `'gemmtr'` (same entries as
  `'gemm'` with `M` -> `N`) to `COLS` makes the override stale.
- `bin/gen-benchmark.mjs` treats only `string` JSDoc types as enums, so it
  fails on `Layout`/`MatrixTriangle`/`TransposeOperation` (it fails on
  `dsyrk` today too). Benchmarks here were generated with a temporary local
  copy that maps those named types to the enum kind.
- `bin/gen_repl_txt.js` took the `@license MIT` header as the routine
  description; the scaffolded `docs/types/index.d.ts` named the strided method
  `ndarray` and typed `uplo` as `string`. Both fixed by hand.

## Coverage gaps

- N/A: base.js, strided.js and the wrapper are 100% line/branch covered by the
  fixture cases (uplo x transa x transb, alpha = 0 with beta 0/1/other, beta
  0/1/other, K = 0, K > N, N = 1, N = 0).

## Complex number handling

- N/A (real routine; `zgemmtr` is the complex sibling).
