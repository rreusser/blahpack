# Ticket 0133 audit: can each reordered BLAS kernel get the reference's summation order back cheaply?

Repo: . (branch `audit-0133`). **This is an audit: do NOT edit, add or delete any file in the repo.** No git commands that change state (no commit, stash, reset, checkout, branch). Work only in your scratch directory `bench/audit-0133/<kernel>/` (create it). Four other agents audit other kernels at the same time. Never run `npm test` / `npm run check`; pipe output through tail/grep.

## Background

Read `tickets/0133-*.md` and `docs/optimization-policy.md` ("Three verification tiers") first. The project's standard is now: **bit-identical to the reference BLAS (gfortran -O2 -ffp-contract=off) in all but a documented set of cases**; a modest slowdown on small problems is acceptable for that, but a penalty that persists for large problems means the implementation needs more work (inlining, moving corner cases into separate functions, keeping call sites monomorphic, etc.), not acceptance. Several kernels are "backward-error tier": they sum in a different order, so they and every LAPACK routine above them match the reference only to rounding.

Key observation to test per kernel: a register-tiled / cache-blocked kernel keeps the reference's *per-element* order as long as each output element's reduction runs over the shared index in the reference's order, with the same association (e.g. reference DGEMM NN computes `TEMP = ALPHA*B(L,J)` then `C(I,J) = C(I,J) + TEMP*A(I,L)` for L = 1..K in order, after scaling C by BETA first). Tiling over I and J, and blocking K **into consecutive chunks processed in order with C as the running accumulator**, preserves it. What breaks it: several partial accumulators over one reduction (split K, 4-way unrolled sums), accumulating in a register starting from 0 and adding C at the end (`C + (sum)` vs `((C + t1) + t2) + ...`), applying alpha after the sum instead of per term, a dot form where the reference uses an axpy form (or vice versa: the reference's order can differ by trans/uplo case — read each branch of the Fortran).

## Per kernel, do this

1. **Reference order.** Read `data/lapack-3.12.1/BLAS/SRC/<kernel>.f` (dnrm2/dznrm2 are `.f90`). For EVERY branch (trans, uplo, side, diag, and the BETA/ALPHA special cases), write down the exact per-element operation sequence (association, where alpha/beta apply, loop order of the reduction index).
2. **Current order.** Read `lib/blas/<kernel>/lib/base.js` and `lib/blas/<kernel>/DIFFERENCES.md`, and the preserved oracle `bench/<kernel>-opt/variants/v0-reference.js` (if present). For each branch, say whether the shipped code is already bit-identical to the reference, and if not, exactly where the order departs (cite base.js lines).
3. **Oracle check.** Confirm `v0-reference.js` (or write a straight translation in your scratch dir) is bit-identical to gfortran: build a small Fortran driver in your scratch dir against the reference source (`gfortran -O2 -ffp-contract=off`, same as test/run_fortran.sh), random inputs including odd sizes, every branch, print Z16.16 hex; compare bit for bit. Report any branch where even the oracle differs.
4. **Prototype.** In your scratch dir, write the cheapest variant of the current base.js that is bit-identical to the reference on every branch: keep the tiling/blocking, change only what breaks the order. Verify bit-identity against the oracle over a case matrix: every branch, sizes 0..33 plus a few larger (64, 129), M != N, col-major / row-major / negative / non-unit strides, alpha/beta in {0, 1, -1, 0.5, random}, and random data including values that make rounding order matter (mixed magnitudes, cancellation). Zero mismatching bits allowed. If the reference order cannot be had without giving up the fast structure (e.g. dnrm2's Blue algorithm, a dot-form reduction), say so and prototype the best exact version anyway.
5. **Indicative timing only.** Other agents are benchmarking at the same time, so timings are noisy: interleave processes, median of ≥5, sizes 8, 32, 128, 512 (and for level 2: 8, 64, 512, 2048). Report ratios prototype/current and current/v0-reference. The main session re-times everything on a quiet machine, so leave a runnable bench script: `node <scratch>/<kernel>/bench.mjs <variant> <n>` printing one number (median microseconds per call), where `<variant>` is `current`, `proto` or `ref`, importing the repo's base.js for `current` by absolute path.
6. **Impact.** Find LAPACK tests whose tolerances or workarounds exist because of this kernel's order: `grep -rln "0133\|reorder\|rounding order" lib/lapack/*/test/ lib/lapack/*/DIFFERENCES.md test/harness/LEARNINGS.md | head`, plus the kernel's main callers (`grep -rl "/<kernel>/lib/base.js" lib/lapack/*/lib/base.js | wc -l`). Don't edit them; list them.

## Report

Write `bench/audit-0133/<kernel>.md` with exactly these sections:

- **Reference order** (per branch, compact)
- **Where the shipped kernel departs** (per branch: identical / departs, with base.js lines and the cause)
- **Oracle** (v0 bit-identical to gfortran? per branch)
- **Prototype** (file path; what changed; bit-identity result over the case matrix, with case counts)
- **Indicative timing** (table; flag where the large-size cost is > 2%, and what you think causes it)
- **Recommendation** (convert / convert with caveats / keep backward-error tier and document; estimated effort)
- **Impact** (callers, tests that could drop tolerances)

Your final message: a 10-line summary per kernel (verdict, large-size cost, file path of the report).
