# zgemv: Differences from the Reference Implementation

## [OPTIMIZATION] base.js — layout-adaptive 4-wide register-blocked kernel

The reference (BLAS 3.12.1 `zgemv.f`) walks `op(A)` with a scalar inner loop:
one axpy column pass for the no-transpose op, one dot column pass for the
transpose/conjugate-transpose ops. Our `base.js` folds all three ops into a
single layout-adaptive kernel modeled on the shipped real `dgemv`
optimization:

- **Transpose folded into logical strides.** With `B = op(A)` (a
  `leny`-by-`lenx` logical matrix), the transpose is absorbed into a swap of
  the two logical strides `(sb1, sb2)`. The kernel walks B's smaller-stride
  dimension in the inner loop and register-blocks the other four wide, in
  one of four forms that all keep the reference's per-element order:
  no-transpose with unit-stride columns runs the **axpy form** (four
  `alpha*x[l]` multipliers, each term added into `y` in turn);
  no-transpose with unit-stride rows runs four rows per pass seeded from
  `y`, adding the same terms in the same order, with `alpha*x[l]`
  precomputed into a fixed 2048-element strip buffer (module scope, not
  workspace); the transposes with unit-stride rows (or fewer than 4096
  elements) run the **dot form** (four sums from zero, each scaled by
  `alpha` once); the transposes with unit-stride columns accumulate the same
  sums for a strip of up to 2048 outputs in the strip buffer, four columns
  per pass, then add `alpha` times each to `y`.
- **Conjugate folded into the accumulation, not a per-element multiply.** The
  `A**H` op flips the sign of the imaginary product terms. That sign is
  applied by branching on a hoisted `noConj` flag *once, outside* the inner
  loop, into a conjugated vs. non-conjugated inner loop body — never as a
  per-element `* (±1)` multiply (which measured ~25% slower on the hot
  conjugate-transpose path).
- **Beta and alpha handling preserved.** `beta*y` is applied first exactly as
  the reference (the `beta = 0`, `beta = 1`, and general complex cases), and
  the full complex `alpha` multiply and both quick returns
  (`alpha = 0 && beta = 1`; `alpha = 0` after beta) are retained verbatim. The
  interleaved real/imag storage means every logical stride is expressed in
  doubles (2x the complex stride).

- **Verification tier**: bit-identical. Every op and every layout of `A`
  (column-major, row-major, general and negative strides) matches gfortran's
  zgemv (`-O2 -ffp-contract=off`) bit for bit; pinned by the `refOrder_*`
  Fortran fixture cases (`test/fortran/test_zgemv.f90`, run in four layouts
  in `test/test.strided.js`) and bit-for-bit against the preserved reference
  kernel in `bench/zgemv-opt/check.mjs`. Ticket 0133's audit
  (`bench/audit-0133/zgemv.md`) found the reference order costs nothing
  measurable.
- **Why safe**: complex multiply remains the faithful 4-mul/2-add form (no
  Gauss/Karatsuba), and every per-element sum is formed in the reference's
  order; only the memory walk differs.
- **Measured ratios** (`bench/zgemv-opt/bench.mjs`, speedup vs. reference):
  1.46–2.01x across sizes and layouts; the workload-relevant
  conjugate-transpose (C) path is 1.50–1.84x. Row-major large shapes benefit
  most (~1.8–2.0x); column-major is ~1.5–1.6x.
- **Oracle preserved**: `bench/zgemv-opt/variants/v0-reference.js`.
