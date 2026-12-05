# LEARNINGS — zlarft

## Translation Pitfalls
- Complex arrays use `reinterpret()` at function entry for Float64Array views; strides and offsets are multiplied by 2 for Float64 indexing.
- String parameters (`direct`, `storev`) use single-char Fortran convention in base.js; strided.js normalizes from stdlib full-word strings.
- Quick-return conditions must be preserved exactly as in Fortran reference to handle edge cases (N=0, alpha=0, etc.) correctly.

## Dependency Interface Surprises
- Dependencies: `reinterpret-complex128`, `zgemm`, `zgemv`, `ztrmv`. No unexpected interface issues encountered.

## Missing Automation
- N/A — translated via automated pipeline.

## Coverage Gaps
- Tests exist and validate against Fortran reference fixtures.
- All parameter combinations for `direct`, `storev` should be tested to ensure full branch coverage.

## Complex Number Handling
- Uses `reinterpret()` to obtain Float64Array views of Complex128Array inputs. Strides and offsets are doubled for Float64-level indexing.

## LAPACK 3.12.1 rewrite

- [x] 3.12.1 replaced the column-by-column GEMV/TRMV loop (with its lastv/prevlastv zero-skipping and TAU=0 special case) by a recursive split: L = floor(K/2), recurse on both halves, then build the off-diagonal block of T with a copy (loop or LACPY), TRMM, GEMM, TRMM(-1), TRMM. base.js recurses by calling itself with offset sub-blocks.
- [x] Base cases: N=0 or K=0 returns without touching T; N=1 or K=1 sets only T(1,1) = TAU(1) (even when K>1 and N=1).
- [x] The new code never reads the unit diagonal or the unused triangle of V (the recursive-split tests poison both with NaN). It reads all of V's rows/columns (no trailing-zero skip), so the operation order and ulp-level results of T changed for every caller.
- [x] The backward/rowwise branch passes 'No tranpose' (sic) to TRMM; LSAME only checks the first letter, so it is 'no-transpose'.
