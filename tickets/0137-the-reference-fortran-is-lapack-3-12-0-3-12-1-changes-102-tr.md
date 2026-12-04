---
id: 0137
title: The reference Fortran is LAPACK 3.12.0; 3.12.1 changes 102 translated routines
status: resolved
area: general
opened: 2026-11-27
resolved: 2026-12-04
---

## Problem

Every translation, fixture and conformance check takes LAPACK 3.12.0 as the reference (`bin/fetch-reference.sh` pins `LAPACK_VERSION="3.12.0"`, and 66 tracked files name `lapack-3.12.0`). LAPACK 3.12.1 fixes real bugs in routines we have translated. While the reference stays at 3.12.0, those bugs stay in the JS, because the fixtures agree with the buggy Fortran.

## Evidence

The diff of `SRC/` between 3.12.0 and 3.12.1 changes 1,559 files. Of those, 1,130 only re-wrap lines: their code is the same once comments, whitespace and continuation lines are normalized away. 427 have real code changes, and 102 of those are routines in `lib/`. Grouped by kind:

- **Bug fixes to port (about 10):**
  - `zlarfgp`: when `xnorm` is small and `alpha` is complex (nonzero imaginary part), the routine now takes the general path.
  - `dgetc2`/`zgetc2`: the pivot-search loops are swapped (IP/JP), which changes which pivot wins a tie.
  - `dorhr_col`/`zunhr_col`: a loop bound becomes `MIN(NB,N)`, fixing an out-of-bounds access.
  - `dbdsqr`/`zbdsqr`: a `D(I)` that is negative zero is reset to `+0`.
  - `dsytri2`, `zhetri2`, `dsytri_3`, `zhetrd_he2hb`: N=0 and small-N workspace cases.
  - `dlanv2`: only adds parentheses, which guard against fused multiply-add (FMA). JS doesn't use FMA, so this is probably a no-op for us.
- **`DLARF` → new `DLARF1F`/`DLARF1L` (about 45):** e.g. `dgeqr2`, `dgelq2`, `dgeql2`, `dgerq2`, `dorm2r`, `dorg2r`, `dgebd2`, `dgehd2`, `dorbdb1-4`, `dopmtr` and their `z` versions. The old code set `A(i,i)=1`, called `dlarf` and restored `A(i,i)`. The new routines treat `v(1)=1` without writing to `A`. The math is the same.
- **New BLAS `xGEMMTR` (8):** `dlasyf`, `dlasyf_rook`, `dlasyf_rk`, `zlasyf`, `zlasyf_rook`, `zlasyf_rk`, `zlahef`, `zlahef_rk`. Their blocked GEMV/GEMM loops become a single call that updates one triangle.
- **`dlarft`/`zlarft` rewritten:** now `RECURSIVE`, using TRMM/GEMM. This changes the order of floating-point operations.
- **Workspace-size changes (about 40):** fixes for LWKMIN/LWKOPT and `WORK(1)` when N is small or zero, e.g. `dgehrd`, `dgelqf`, `dgebrd`, `dlatsqr`, `dlamtsqr`, `dsytrf_aa`, `dsyevr`, `zheevr`, `dlatrs3`, `dgetri`. Many may not matter after the caller-owns-WORK migration.
- **New routines:** `dlarf1f`, `dlarf1l`, `zlarf1f`, `zlarf1l` (LAPACK `SRC/`), and `dgemmtr`, `zgemmtr` (in `lapack-3.12.1/BLAS/SRC/`; our BLAS comes from the separate `data/BLAS-3.12.0`).

## Reproduce

```bash
cd data && curl -fsSL https://github.com/Reference-LAPACK/lapack/archive/refs/tags/v3.12.1.tar.gz | tar xz
diff -q lapack-3.12.0/SRC lapack-3.12.1/SRC | grep -v ^Only | wc -l   # 1559
diff lapack-3.12.0/SRC/zgetc2.f lapack-3.12.1/SRC/zgetc2.f            # pivot loop order
diff lapack-3.12.0/SRC/dorhr_col.f lapack-3.12.1/SRC/dorhr_col.f      # MIN(NB,N) bound
```

## Direction

- Bump `LAPACK_VERSION` in `bin/fetch-reference.sh`. Replace the hard-coded `lapack-3.12.0` paths with one shared constant, and add `data/lapack-3.12.1` to `.gitignore`.
- Port the bug fixes, each with a Fortran fixture that exercises the fixed path.
- Translate `dlarf1f`/`dlarf1l`/`zlarf1f`/`zlarf1l` and `dgemmtr`/`zgemmtr`. Then switch the callers. The `larf1` swap is mechanical enough to script.
- Rewrite `dlarft`/`zlarft` and regenerate the fixtures of their callers. Expect last-bit (ulp) differences there and in the `gemmtr` callers. Re-run the harness for layout invariance.
- Re-check the workspace-size changes against the current WORK guards (tickets 0096, 0107).

## Resolution

The reference is LAPACK 3.12.1 (branch lapack-3.12.1). `data/reference.json` holds the version; `bin/lib/reference.cjs` and `bin/reference.py` derive every source path from it, BLAS comes from `lapack-3.12.1/BLAS/SRC`, and `bin/fetch-reference.sh` fetches the one release. New modules: `dlarf1f`, `dlarf1l`, `zlarf1f`, `zlarf1l`, `dgemmtr`, `zgemmtr`. All 102 changed routines are ported: the xLARF callers use xLARF1F/xLARF1L, `dlarft`/`zlarft` are recursive, the xLASYF/xLAHEF family calls xGEMMTR, the workspace changes follow the regenerated specs and LWMIN/LWKOPT tables, and the bug fixes (dbdsqr, zbdsqr, dgetc2, zgetc2, dorhr_col, zunhr_col, zlarfgp) each have a Fortran case that 3.12.0 gets wrong. `dlanv2` needed no change. 209 fixtures were regenerated, built with `-ffp-contract=off` (ticket 0121), and the full suite passes. Deliberate differences from 3.12.1, each in the module's DIFFERENCES.md with a test: `dlarf1l` with `SIDE = 'R'` and `v(1:N-1) = 0` scales column N, where the reference (a typo in DLARF1L only) scales column 1; the xLARF1F/xLARF1L modules address the logical reflector for a negative `strideV` and return early for `M = 0` or `N = 0`. Tests changed by the port: zlaqr0, zlaqr4 and zhseqr accept one neighbour swap in the N = 100 eigenvalue order (the zgehd2 rounding change reorders a near-tied pair; the sets agree to 9e-15); dsyevr's N = 1 ISUPPZ is 0-based; dtgsy2's singular cases take the 3.12.1 pivot.
