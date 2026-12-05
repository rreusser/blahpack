---
id: 0144
title: test_zla_gbrfsx_extended and test_zla_porfsx_extended no longer build, so their fixtures cannot be regenerated
status: resolved
area: tests
opened: 2026-12-05
resolved: 2026-12-05
---

## Problem

`test/fortran/test_zla_gbrfsx_extended.f90` and `test_zla_porfsx_extended.f90` do not link: the reference `ZLA_GBRFSX_EXTENDED` and `ZLA_PORFSX_EXTENDED` call the extended-precision XBLAS routines (`BLAS_ZGBMV_X`, `BLAS_ZGBMV2_X`, `BLAS_ZHEMV_X`, `BLAS_ZHEMV2_X`), which the reference BLAS does not have. Their committed fixtures came from modified sources that strip those calls; the zla_gbrfsx one was `pipeline/zla_gbrfsx_extended/base_only.f` (its header says so), deleted with the rest of `pipeline/` in 6402fa75a9. Nothing records where the zla_porfsx one came from. So the two fixtures cannot be rebuilt with the current compiler flags (ticket 0121), and nobody can check them.

## Evidence

- Regenerating every fixture on 2026-12-04 (ticket 0121): 900 of 902 programs build; these two fail at link time with undefined `_blas_zgbmv_x_`, `_blas_zgbmv2_x_` (gbrfsx) and `_blas_zhemv_x_`, `_blas_zhemv2_x_` (porfsx). Their committed `test/fixtures/*.jsonl` were kept unchanged.
- `git show 6402fa75a9^:pipeline/zla_gbrfsx_extended/base_only.f` still has the gbrfsx source.

## Reproduce

```bash
./test/run_fortran.sh lapack zla_gbrfsx_extended --output /tmp/x.jsonl
./test/run_fortran.sh lapack zla_porfsx_extended --output /tmp/y.jsonl
```

## Direction

Restore the modified sources under `test/fortran/` (gbrfsx from 6402fa75a9^; write the porfsx one the same way, or stub the `BLAS_*_X` routines to the base-precision path the JS translates), name them in the programs, and make `test/generate_fixtures.sh` pass them as `--source`.

## Resolution

Both programs now link the unmodified reference against XBLAS stubs at the end of the file (plain ZGBMV / ZHEMV, as dla_gbrfsx and zla_gerfsx already did), so test/generate_fixtures.sh builds them with no --source. zla_porfsx_extended's fixture is unchanged byte for byte. zla_gbrfsx_extended's changed: the old fixture came from an edited copy that forced Y_PREC_STATE = BASE_RESIDUAL, a branch the reference never reaches, whose ZGBMV uses M = KL+KU+1 rows; the JS had copied it and diverged on banded systems (BERR 0.48 on the tridiagonal case). The JS now starts at EXTRA_RESIDUAL and forms the residual over N rows; five of its fixture cases fail on the old code (test/harness/LEARNINGS.md, 2026-12-04). Both fixtures regenerate byte for byte twice and with NaN-initialized memory.
