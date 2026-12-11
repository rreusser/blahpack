---
id: 0140
title: gen-benchmark.mjs rejects named JSDoc enum types (Layout, MatrixTriangle, TransposeOperation, OperationSide)
status: open
area: benchmarks
opened: 2026-12-04
---

## Problem

`bin/gen-benchmark.mjs` maps a JSDoc parameter type to benchmark inputs, and treats only `string` parameters as enums. The modules document their enum parameters with the named types (`Layout`, `MatrixTriangle`, `TransposeOperation`, `OperationSide`, ...), so the generator refuses every routine with one, and a new module (dgemmtr, zgemmtr, dlarf1f during the 3.12.1 migration, ticket 0137) gets no generated benchmark.

## Evidence

- `node bin/gen-benchmark.mjs lib/blas/dsyrk` prints `FAIL lib/blas/dsyrk wrapper: unsupported param types: order:Layout, uplo:MatrixTriangle, trans:TransposeOperation`, and the same for the strided kind.
- The 3.12.1 migration agents for dgemmtr, zgemmtr and dlarf1f wrote their benchmarks by hand for this reason.
- 2026-12-10 (ticket 0105 PR): the literal-union form `{('all'|'value'|'index')}` is rejected too. All five new MRRR modules (dlarre, dlarrv, zlarrv, dstemr, zstemr) needed their option and `Layout` tags temporarily rewritten as `{string}` to generate benchmarks, then restored; zlarrv's `benchmark.js` is hand-written.

## Reproduce

```bash
node bin/gen-benchmark.mjs lib/blas/dsyrk
```

## Direction

Map each named enum type to its value list (the same lists the wrapper validators use, e.g. `isMatrixTriangle`), and probe each value.
