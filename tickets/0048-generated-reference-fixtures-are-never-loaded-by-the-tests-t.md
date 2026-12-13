---
id: 0048
title: Generated reference fixtures are never loaded by the tests that should check against them
status: open
area: harness
opened: 2026-11-18
---

## Problem

Fixture files are generated from the reference Fortran for exactly the cases a routine's tests should check, but nothing verifies that the tests load them. When they don't, a whole code path can go untested while the fixture's existence suggests it is covered.

## Evidence

- `node bin/fixture-use.mjs` (2026-12-12) measures this exactly. It runs each module's tests with `test/harness/fixture-record.mjs` preloaded, and counts a case used only when a test reads one of its fields, through the routine's `.jsonl` or a per-module copy it loads (test/harness/README.md). Over the corpus: 828 unused cases in 379 modules, plus 735 per-module files that duplicate cases the tests read from the `.jsonl`.
- 462 of them are quick returns (`n_zero`, `m0`, ...), usually tested at N=0 with hardcoded expectations instead of the fixture. The other 368, in 112 modules, include the condition estimators (`dtbcon` had 14 of 16 unused, `ztbcon`, `zgecon`, `dgecon`, ...), the pivot-growth routines (`*la_*rpvgrw`), `ztrmm`, `dlaqr4`'s `30x30 partial ilo=5 ihi=25` and `zlatrs`'s careful-scaling cases.
- Many "unused" cases are tested against literals copied from the fixture (`ddot`'s `basic` asserts 70). The tool does not count those: the literal does not follow the fixture when it is regenerated.
- Tests now cover every case of `dtbcon`, `dtpcon`, `dtrcon`, `dtbsv`, `ztrmm`, `zhpcon`, `zspcon`, `dspcon` and `dppcon` (PR #161), and of `ztbcon`, `ztpcon`, `zppcon`, `dgecon`, `zlatrs`, `dla_gerpvgrw`, `zla_gerpvgrw`, `dla_gbrpvgrw`, `zla_gbrpvgrw` and `zla_porpvgrw` (PR #162), and of `dla_porpvgrw`, `dlasq5`, `dlasq6`, `dpocon`, `dtrmm`, `dgetri`, `dlacn2`, `dlar1v`, `dsyrfs` and `dsprfs` (PR #163), and of the BLAS kernels `dnrm2`, `ddot`, `dasum`, `dcopy` and `dscal` (PR #164), and of `zlacon`, `zlacn2`, `zgtcon`, `dgbcon` and `zsytrs` (PR #165), and of `dlaqr0`, `ztptrs`, `zgeevx`, `zungql` and `zgetri` (PR #166), and of `dgerqf`, `ztptri`, `zsytrf`, `zsysv` and `zpptrf` (PR #167), and of `dpptrf`, `dtrttf`, `zsyconvf`, `zstein` and `zptrfs`, whose tests had asserted literals copied from the fixture or used other inputs. All matched the reference; no bug turned up. `zlatrs`'s careful-scaling tests had asserted only `info` and `scale <= 1e-100`; they now check `scale` and `x`. `test_zsytrs.f90` never initializes B, so the fixture's `x` rows past N hold uninitialized memory (about 6.4e-314); the zsytrs tests compare rows 0..N-1 only. `dlaqr0`'s 80x80 cases match bit for bit only in the reference-exact mode (dnrm2's order, ticket 0133); the default mode compares the spectrum. `zgeevx`'s Fortran program prints VL/VR wrongly for N < NMAX (ticket 0177). `dgerqf`'s 40x40 and 40x35 inputs are numerically rank-deficient, so they match bit for bit only in the reference-exact mode (ticket 0133); the default mode checks R·Rᵀ. `zsyconvf`'s `upper_1x1_swap_*` cases never pivot (ticket 0178).
- The rest, 468 cases in 327 modules, is listed by `node bin/fixture-use.mjs --all`. CI (`fixture-use`) runs on the modules a PR changes and fails on any unused case, so a PR that touches one of these modules clears it first (the same shape as the coverage floor, ticket 0069). There is no baseline file: CONVENTIONS forbids allowlists (`lint:escape-hatches`), and an earlier `test/fixture-use.baseline.json` was removed for that reason.
- `dlaein` (earlier evidence) is clean now, and `dlaqr4`'s `40x40_wantt_wantz` and `80x80_wantt_wantz` are loaded.

## Reproduce

```bash
node bin/fixture-use.mjs dgecon ztbcon zlatrs
node bin/fixture-use.mjs --all | tail -1
```

## Done when

`node bin/fixture-use.mjs --all --check` passes, and CI runs it over every module rather than only the changed ones.
