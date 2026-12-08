# Ticket 0133 audit: the reference's summation order in the reordered BLAS kernels

Audit of the 20 BLAS kernels that sum in a different order from the reference
BLAS (`DIFFERENCES.md` "Verification tier: backward error", plus dgemm). For
each kernel it records the reference's per-element order on every branch,
where the shipped `base.js` departs from it, whether the preserved oracle
(`bench/<kernel>-opt/variants/v0-reference.js`) really matches gfortran, and a
prototype that keeps the kernel's tiling but restores the reference order.
The prototypes are checked bit for bit against gfortran
(`-O2 -ffp-contract=off`, and on arm64 `-march=armv8-a`, as `test/run_fortran.sh`) over every branch, sizes
0..33 plus 64 and 129, several storage layouts with NaN-poisoned padding, and
special and random alpha/beta. Audited 2026-12-07. Nothing under `lib/` was
changed.

Each `<kernel>.md` is the full report. `<kernel>/` holds the prototype
(`proto.js` or `proto.mjs`), the Fortran driver, the bit-identity check
(`check.mjs`) and a bench (`node bench.mjs <current|proto|ref> <n> ...`, which
prints the median microseconds per call). Run the scripts from their own folder (some resolve data paths against the
current directory). The binary case files and compiled Fortran drivers are not
committed. The gemm, symm and hemm checks compile their drivers themselves; for
the others, compile the `.f90`/`.F90` driver in the kernel's folder (or its
`common/`) with `gfortran -O2 -ffp-contract=off` (on arm64 also `-march=armv8-a`: without it GCC may emit FCMLA, a fused complex multiply-add, and even the oracles mismatch) against
`data/lapack-3.12.1/BLAS/SRC/<kernel>.f`, under the binary name `check.mjs`
expects. The bench scripts need no Fortran. `retime.sh` and
`retime.out` are the quiet-machine re-timing of the cases that decide the
plan.

## Result

Every kernel can be made bit-identical to the reference without giving up its
tiling. The cost at large sizes, re-timed on a quiet machine
(proto/current, `retime.out`), or from the report when it was not re-timed:

| Kernel | Large-size cost | Verdict | Notes |
|---|---|---|---|
| dtrmv | none (0.97-1.03) | convert | 9 expressions and one loop direction |
| dtrsv | none (0.98-1.03) | convert | start each sum from b, reference direction |
| dgemv | none (0.93-1.03) | convert | form chosen by layout, not by trans; O(N) scratch for row-major transpose |
| zgemv | none (0.96-1.01) | convert | only row-major departs |
| dsymv | none to 2.6% | convert | row-major ran the other triangle's algorithm; v0 oracle wrong for upper |
| zhemv | 1.5% at 2048 | convert | 14 grouped lines; v0 oracle wrong for upper |
| dgemm | NN 1.5%, TT 5.0% at 512 | convert | TT cost is the dropped K-panels; fix in the report |
| zgemm | 9-13% faster (NN/NC) | convert | **bug: no K = 0 quick return** |
| dsymm | 1.0% at 512 (LU) | convert, generated code | 1-2 days |
| zhemm | 1.6% at 512 (LU) | convert, generated code | v0 oracle wrong on side R |
| dsyrk | faster (0.89-0.91 at 512) | convert | |
| dsyr2k | 9.8% at 128, parity at 512 | convert with a caveat | v0 oracle wrong for no-transpose |
| zherk | faster (0.90 at 512) | convert | **bug: missing zero skip (ticket 0156)** |
| zher2k | faster (0.90-0.95) | convert | association slip in "verbatim" code; v0 oracle wrong |
| dtrmm | 3.0% at 512 | convert | alpha placement; workspace for alpha*A on the right |
| ztrmm | 0.8% at 512 | convert | |
| dtrsm | 0-7% on six branches; **1.45-1.56x** on (L,T,L) and (R,N,L) | decide | the two branches sum outward from the diagonal: a row cannot start before the one below it is solved |
| ztrsm | 3.6-4.8% on the three outward branches | convert | |
| dnrm2 | **2.2x** at 4096 | decide | one chain of rounded adds; add latency is the floor. Shipped code also adds entries below 2^-511 unscaled |
| dznrm2 | **1.6x** at 4096 | decide | **bug: combine of small and medium sums**; v0 oracle has it too |

## Real bugs found

- **dznrm2**: with both small and medium components, computes
  `ymax*sqrt(1+r^2)` where the reference computes `sqrt(ymax^2*(1+r^2))`
  (`base.js` 158-178). Differs from gfortran in 74 of 185 cases of that class.
- **zgemm**: no `K = 0` quick return. With `K = 0` and `beta = 1`, `(Inf, 2)`
  in C becomes `(Inf, NaN)` and `-0` becomes `+0`.
- **zherk**: the reference skips a zero `A(J,L)` in no-transpose (zherk.f 302,
  326); the shipped kernel does not, so `A = [0; Inf]` gives NaN in C where
  the reference leaves it unchanged. Ticket 0156 is reopened for it.
- (The dnrm2 report also calls its handling of entries below `2^-511` a
  result difference. Checked 2026-12-08: with a medium entry present, a tiny
  entry's contribution is far below the last bit either way, and the
  shortest differing inputs contain no tiny entries, so it is rounding order.)

## Oracles that are not the reference

`v0-reference.js` of dsymv (upper), zhemv (upper), zgemm (combine and K = 0),
zhemm (side R), dsyr2k (no-transpose), zher2k and dznrm2 differ from gfortran.
Each report names the fix; `zgemm/ref-fixed.js` is a corrected zgemm oracle.

## Decision (2026-12-08)

No kernel is converted. The project's standard is that behavior matches the
reference and is correct (Inf/NaN propagation, zero skips, quick returns, no
translation slips); bit-identity is welcome where it comes cheaply, but a
rounding-order difference with a good reason (tiling, register blocking) is
kept and documented. So:

- each of the 20 kernels' README now has "Known divergence from the reference
  implementation" (module JSDoc Notes), saying which branches sum in another
  order and that Inf/NaN handling and zero skips match;
- the real bugs found here are fixed with reference tests (tickets 0156 for
  zherk, 0157 for dznrm2, 0158 for zgemm);
- the preserved oracles that did not match gfortran are fixed.

The prototypes stay here: if a caller's test ever needs a bit-exact kernel,
the work is already done and measured.

## Impact on tests

162 LAPACK test directories cite ticket 0133. Almost every one reaches
several reordered kernels, so tolerances drop only once all of a routine's
kernels are exact. With trsm/trmm alone: zhetrs2, zpotrs, zsytrs2, ztrtri.
With trsm/trmm and gemm: 14 more (dgbtrf, dgemqrt, dlarfb, dlarft, dtfsm,
zgbtrf, zgemlqt, zgesv, zhetri_3x, zsytri2, zsytri2x, zsytri_3x, ztpmqrt,
zunhr_col). With gemv alone: dlasyf_rk, dlasyf_rook, dorg2l, dspsvx,
dsytrf_rk, dtrevc, and zla_gerfsx_extended's one-ulp `Y`.
