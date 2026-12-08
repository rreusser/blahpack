# zgemm: Differences from the Reference Implementation

## [OPTIMIZATION] base.js — 2x2 complex register-tiled kernel

The reference (BLAS 3.12.1 `zgemm.f`) computes each of the nine op combinations
(`op(A)`, `op(B)` in {N, T, C}) with a separate hand-written loop nest: an
axpy form when `op(A) = A` (NN, NT, NC) and a dot-product form when
`op(A) = A**T` or `A**H`. Our `base.js` keeps those two forms and their
per-element order, and runs each as a 2x2 register-tiled kernel:

- **Axpy form (`op(A) = A`).** Each element of `C` starts as `beta*C` (zero
  when `beta = 0`, untouched when `beta = 1`), then gains `temp*A(i,l)` for
  `l = 1..K` in turn, with `temp = alpha*op(B)(l,j)`, as in the reference. A
  2x2 tile of `C` is held in registers; `temp` for the tile's two columns is
  computed once per K-strip into a fixed 1024-term buffer (module scope, not
  workspace) and reused by every row pair. Between strips `C` is stored and
  reloaded, which is exact.
- **Dot form (`op(A) = A**T`, `A**H`).** Each 2x2 tile sums
  `op(A)(l,i)*op(B)(l,j)` from zero over `l = 1..K`, then forms
  `alpha*temp` (when `beta = 0`) or `alpha*temp + beta*C`, the two complex
  products first and then their sum, as in the reference.
- The transpose is folded into effective row/column strides (`ar`, `ak`,
  `bk`, `bn`); conjugation is folded into a hoisted `+/-1` sign multiplier on
  the imaginary lane (`csa`, `csb`): one code path per form for all op
  combinations. Complex products use the four-multiply / two-add form.
- Row/column remainders (`M % 2`, `N % 2`) fall to scalar loops in the same
  order. The quick returns match the reference: empty `M`/`N`, and
  `(alpha = 0 or K = 0) and beta = (1,0)`, which leaves `C` untouched (the
  `K = 0` case was missing until ticket 0158, so an `(Inf, 2)` in `C` became
  `(Inf, NaN)` and `-0` became `+0`).

- **Verification tier**: bit-identical. Every op combination, `alpha`/`beta`
  class (zero, one, general; `K = 0`) and storage layout of `A`, `B` and `C`
  (column-major, row-major, negative and general strides) matches gfortran's
  `zgemm` (`-O2 -ffp-contract=off`) bit for bit, including K across the
  strip boundary and Inf/NaN inputs (ticket 0133;
  `bench/audit-0133/zgemm/conv/check.mjs`). Pinned in CI by the `refOrder_*`
  fixtures in `test/test.strided.js`, run in four layouts each.
- **Speedup**: about 1.5-1.8x over the reference loop nests at every size from
  8 up; the axpy form is about 10% faster than the earlier dot-form-only tile
  at large sizes (`bench/audit-0133/zgemm.md`, `bench/zgemm-opt/bench.mjs`).
- **Geometry**: the 2x2 tile was settled empirically against 4x2/2x4/3x2/2x3/
  1x4/4x1 tiles and a split re/im packing variant; 2x2 is the register-budget
  sweet spot for complex accumulators (two doubles each) — see
  `bench/zgemm-opt/GEOMETRY.md`.
- **Oracle preserved**: `bench/zgemm-opt/variants/v0-reference.js`.
