# dla_gbamv: Translation Learnings

## Translation pitfalls

- **Two distinct inner-loop X indexing schemes in the reference.** `dla_gbamv.f`
  splits on `INCX.EQ.1`. The INCX=1 branch reads `X(J)` by band column; the
  general branch resets `JX = KX` on every row, so it reads x from its start
  for every row: a reference bug. This port reads x by column in both
  branches (`DIFFERENCES.md`, ticket 0005); a test that replicates the
  reference's `INCX != 1` results fails the layout probe
  (`bin/layout-probe.mjs`), which requires the same product at every stride.

- **Banded transpose indexing.** The Fortran `AB(KE-I+J, I)` with
  `KE = KL+1` simplifies to 0-based band row `kl + j - i`, column `i`.
  This is different from what you might first write by analogy to the
  non-transposed `ku + i - j` formula. The test fixture with three KL/KU
  configurations and transpose cases caught two indexing attempts.

- **LDAB declaration in the Fortran test.** The test program originally
  declared `AB(10, 10)` but called the routine with `LDAB=3`. The
  routine indexes using its own LDAB, so the fixture values came out as
  garbage aligned to a different stride. Fix: declare `AB(3, 10)` so the
  Fortran array's leading dimension matches the LDAB passed to the
  routine. This is the same "leading dimension vs declared dimension"
  trap that the skill warns about for EQUIVALENCE printing, but here it
  manifests through the routine itself reading the wrong columns.

## Dependency interface surprises

- Only `dlamch('Safe minimum')` is required at runtime. `ilatrans` is
  replaced by direct JS string comparison (`trans === 'no-transpose'`),
  so there is no JS dependency on an `ilatrans` module.
