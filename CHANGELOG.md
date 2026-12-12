# Changelog

Changes to `@rreusser/blahpack` that a user of the package can see: a wrong
result fixed, an API changed, a routine added or removed. Changes to how the
project is built and checked are not listed. Newest first; versions follow
[Semantic Versioning](https://semver.org/). What belongs here and how to write
an entry: [docs/changelog.md](docs/changelog.md).

## [Unreleased]

### Added

- `dstemr`, `zstemr`: selected eigenvalues and eigenvectors of a real
  symmetric tridiagonal matrix by the MRRR algorithm (real or complex
  eigenvectors), with its building blocks `dlarre` (representations and
  eigenvalue approximations) and `dlarrv`, `zlarrv` (eigenvectors).

### Changed

- **Breaking:** the generalized eigenvalue and Schur reordering routines take
  and return their index arguments 0-based, as every index in the library
  will be; they were 1-based. Subtract 1 from each in existing calls, and add
  1 to read a returned one as the reference's:
  - `dggbal`, `zggbal` return `ilo` and `ihi` 0-based (`ilo = 0`, `ihi = -1`
    for `N = 0`), and the permutation entries of `LSCALE` and `RSCALE` (those
    outside `ilo`..`ihi`) are 0-based row and column indices.
  - `dggbak`, `zggbak` take `ilo`, `ihi` and those `LSCALE`/`RSCALE` entries
    0-based.
  - `dgghrd`, `zgghrd`, `zhgeqz` take `ilo` and `ihi` 0-based, as `dhgeqz`
    already did.
  - `dggevx`, `zggevx` return `ilo`, `ihi`, `LSCALE` and `RSCALE` as
    `dggbal` does.
  - `dlaexc` takes `j1` 0-based, as `dtgex2` and `ztgex2` already did.
  - `dtrexc` takes and returns `ifst` and `ilst` 0-based; `ztrexc` takes them
    0-based, as `dtgexc` and `ztgexc` already did.
- **Breaking:** the Hessenberg and nonsymmetric eigenvalue routines take and
  return their index arguments 0-based; they were 1-based. Subtract 1 from
  each in existing calls, and add 1 to read a returned one as the reference's:
  - `dgebal`, `zgebal` return `ilo` and `ihi` 0-based (`ilo = 0`, `ihi = -1`
    for `N = 0`), and the permutation entries of `SCALE` (those outside
    `ilo`..`ihi`) are 0-based row and column indices.
  - `dgebak`, `zgebak` take `ilo`, `ihi` and those `SCALE` entries 0-based.
  - `dgeevx`, `zgeevx` return `ilo`, `ihi` and `SCALE` as `dgebal` does.
  - `dgehd2`, `dgehrd`, `dorghr`, `dormhr`, `dhseqr` and their complex
    counterparts take `ilo` and `ihi` 0-based.
  - `dlahqr`, `dlaqr0`, `dlaqr4` and their complex counterparts take `ilo`,
    `ihi`, `iloz` and `ihiz` 0-based; `dlaqr2`, `dlaqr3`, `zlaqr2`,
    `zlaqr3` and `zlaqr5` take `ktop`, `kbot`, `iloz` and `ihiz` 0-based.
  - `dlaqr5` already took `ktop`, `kbot`, `iloz` and `ihiz` 0-based; its
    main form documented them as 1-based, and now documents them as 0-based.
  - `iparmq` documents `ilo` and `ihi` as 0-based; it uses only `ihi - ilo`,
    so its results do not change.
  - The ndarray forms of `dlaqr0`, `dlaqr4`, `zlaqr0` and `zlaqr4` take
    `ihi` as an argument after `ilo`; they read it from the number of columns
    of `Z`.
- **Breaking:** the symmetric and Hermitian eigenvalue routines that compute
  a range of eigenvalues by index take `il` and `iu` 0-based: `range =
  'index'` computes the eigenvalues `il` through `iu` in ascending order,
  counting from 0 (`0 <= il <= iu <= N-1`; `il = 0`, `iu = -1` for `N = 0`).
  They were 1-based; subtract 1 from each in existing calls. These are
  `dstebz`, `dstemr`, `zstemr`, the `dsyevx`, `dsyevr`, `dspevx`, `dsbevx`,
  `dstevx`, `dstevr`, `dsygvx`, `dspgvx`, `dsbgvx` drivers and their
  Hermitian counterparts (`zheevx`, `zheevr`, `zhpevx`, `zhbevx`, `zhegvx`,
  `zhpgvx`, `zhbgvx`), and `dlarre` and `dlarrd`.
- **Breaking:** the remaining routines with 1-based index arguments take
  them 0-based; subtract 1 from each in existing calls (and add 1 to a
  returned one to read it as the reference's). Every index in the library is
  now 0-based.
  - `dlasq3`–`dlasq6` take `i0` and `n0` (and `dlasq4` `n0in`) 0-based;
    `dlasq3` returns `n0` 0-based.
  - `dlaneg` takes `r`, `dlarrb` `ifirst`, `ilast` and `twist`, `dlarrj`
    `ifirst` and `ilast`, `dlarrk` `iw`, and `dlarrf` `clstrt` and `clend`
    0-based. A `twist` outside `[0, N-1]` (such as `-1`) selects `N-1`.
  - `dlar1v`, `zlar1v` take `b1` and `bn` 0-based, and take and return the
    twist index `r` 0-based.
  - `dlarrv`, `zlarrv` take `dol` and `dou` 0-based.
  - `dlaed5`, `dlasd5` take `i` as 0 or 1 (it was 1 or 2), and `dlasyf_aa`,
    `zlasyf_aa` take `j1` as 0 or 1.
  - `dgetv0` takes `j`, the index of the Arnoldi vector it generates,
    0-based: `j = 0` is the first vector, and `j > 0` is a restart.
- **Breaking:** `dlasq5`: `tau` is now an in/out `Float64Array` of length 1,
  as in the reference, where it was a number. The routine sets `tau[ 0 ]`
  to 0 when the shift is negligible.
- `dgbrfs`, `zgbrfs`, `dporfs`, `zporfs`, `dptrfs`, `zptrfs`, `zgtrfs`,
  `dsprfs`, `zsprfs`, `dsyrfs`, `zherfs`, `zhprfs`, `ztrrfs`: in the
  backward error, a component whose denominator is tiny (the reference's
  SAFE1 branch) now ignores a NaN as the reference does, instead of
  returning NaN for `berr`.
- `dbdsqr`, `dgbequ`, `dgebal`, `dgelss`, `dgerfs`, `dggbal`, `dggevx`,
  `dgsvj0`, `dgsvj1`, `dgtrfs`, `dhgeqz`, `dla_gbrpvgrw`, `dlaebz`,
  `dlaed6`, `dlaein`, `dlaexc`, `dlag2`, `dlagtf`, `dlagts`, `dlagv2`,
  `dlahqr`, `dlaqr2`, `dlaqr5`, `dlarrb`, `dlarrd`, `dlarrf`, `dlarrj`,
  `dlarrk`, `dlasq2`, `dlasq3`, `dlasq4`, `dlasq5`, `dlasq6`, `dlatbs`,
  `dlatps`, `dlatrs`, `dlatrs3`, `dpbrfs`, `dposvx`, `dpprfs`, `dsptrf`,
  `dstebz`, `dstein`, `dsytf2`, `dtbrfs`, `dtgevc`, `dtgsna`, `dtprfs`,
  `dtrrfs`, `zbdsqr`, `zgbequ`, `zgebal`, `zgelss`, `zgerfs`, `zggbal`,
  `zgsvj0`, `zgsvj1`, `zhetf2`, `zhgeqz`, `zhptrf`, `zla_gbrpvgrw`,
  `zla_gerfsx_extended`, `zlahqr`, `zlaqr2`, `zlaqr3`, `zlaqr5`, `zlargv`,
  `zlatbs`, `zlatps`, `zlatrs`, `zpbrfs`, `zposvx`, `zpprfs`, `zppsvx`,
  `zsptrf`, `zstein`, `zsyrfs`, `zsytf2`, `ztbrfs`, `ztprfs`, `ztrsna`: a
  floating-point maximum or minimum with one NaN argument now returns the
  other argument, as the reference compiled with gfortran on arm64 does;
  before, it returned NaN. This completes the change listed above for the
  remaining routines, including maxima and minima that were written as
  comparisons. On input containing NaN these routines can take a different
  branch and return different results.
- `ddisna`, `dgbrfs`, `dgbsvx`, `dgeequ`, `dgetc2`, `dggev`, `dggsvd3`,
  `dla_gerpvgrw`, `dla_porpvgrw`, `dla_syrpvgrw`, `dladiv`, `dlaed2`,
  `dlaic1`, `dlaln2`, `dlanv2`, `dlapy3`, `dlaqp2`, `dlaqps`, `dlaqtr`,
  `dlartg`, `dlas2`, `dlasd2`, `dlasd7`, `dlasq1`, `dlasq6`, `dlasy2`,
  `dlasyf`, `dlasyf_rk`, `dlasyf_rook`, `dpbsvx`, `dporfs`, `dppsvx`,
  `dptrfs`, `drotg`, `dsaup2`, `dsconv`, `dseupd`, `dsprfs`, `dsyrfs`,
  `dsytf2_rk`, `dsytf2_rook`, `dtrevc`, `dtrevc3`, `dtrsna`, `dtrsyl`,
  `zgbequ`, `zgbrfs`, `zgeequ`, `zgetc2`, `zggev`, `zggevx`, `zggsvd3`,
  `zgtrfs`, `zherfs`, `zhetf2_rk`, `zhetf2_rook`, `zhprfs`, `zla_gerpvgrw`,
  `zla_herpvgrw`, `zla_porpvgrw`, `zla_syrpvgrw`, `zlaein`, `zlaesy`,
  `zlahef`, `zlahef_rk`, `zlahef_rook`, `zlaic1`, `zlaqp2`, `zlaqps`,
  `zlartg`, `zlasyf`, `zlasyf_rk`, `zlasyf_rook`, `zpbsvx`, `zporfs`,
  `zptrfs`, `zrotg`, `zsprfs`, `zsytf2_rk`, `zsytf2_rook`, `ztgevc`,
  `ztgex2`, `ztrevc`, `ztrevc3`, `ztrrfs`, `ztrsm`, `ztrsyl`: a
  floating-point maximum or minimum with one NaN argument now returns the
  other argument, as the reference compiled with gfortran on arm64 does;
  before, it returned NaN. On input containing NaN these routines can now
  take a different branch and return different results (for example, a scale
  or norm that was NaN is now finite).
- `zlahqr`, `zhgeqz`, `zlaesy` (and through them `zhseqr`, `zgees`, `zgeev`,
  `zgeevx`, `zgges`, `zggev`, `zggevx`): a complex value multiplied or divided
  by a real one is now computed part by part, like the rest of the library;
  before, these routines used the full complex operation. Results change
  only in the sign of a zero part. Where that sign picks between equally valid
  results, the conjugate Schur form can be returned instead.
- **Breaking:** every integer array that holds positions is now 0-based,
  and holds `-1` where the reference stores 0 to mean "none" (CONVENTIONS
  S12; each module's README lists its 0-based arguments under "Known
  divergence from the reference implementation"). The returned `info` keeps
  the reference's values. Routines that returned or took 1-based values:
  - `dstebz`: `IBLOCK` and `ISPLIT` are 0-based (block numbers count from
    0). A non-converged eigenvalue's negative `IBLOCK` stays the reference's
    value, `~b` for the 0-based block `b`.
  - `dstein`, `zstein`: take 0-based `IBLOCK` and `ISPLIT`, as `dstebz`
    returns them, and return 0-based `IFAIL` with `-1` for each eigenvector
    that converged.
  - `dsyevx`, `dstevx`, `dspevx`, `dsbevx`, `dsygvx`, `dspgvx`, `dsbgvx`,
    `zheevx`, `zhpevx`, `zhbevx`, `zhegvx`, `zhpgvx`, `zhbgvx`: `IFAIL` is
    0-based, and `-1` where it was 0.
  - `dgeqp3`, `zgeqp3`: on entry `JPVT[j] = -1` marks a free column and any
    other value a fixed one, where 0 meant free; a zero-filled `JPVT` now
    fixes every column. On exit `JPVT` is 0-based.
  - `dhsein`, `zhsein`: `IFAILL` and `IFAILR` hold the 0-based index of the
    eigenvalue whose eigenvector failed to converge, and `-1` where they
    held 0.
  - `dlagtf`: the last entry of `IN` is the 0-based index of the first
    small pivot, or `-1` when there is none (it was 1-based, 0 for none);
    its other entries are the 0/1 interchange flags as before.
  - `dlarra`, `dlarrd`, `dlar1v`, `zlar1v`: `ISPLIT`, `IBLOCK`, `INDEXW` and
    `ISUPPZ` are 0-based.
  - `dlaed2`, `dlaeda`, `dlasd2`, `dlasd7`: their permutations and pointers
    (`INDXQ`, `INDX`, `INDXC`, `INDXP`, `PRMPTR`, `PERM`, `GIVPTR`, `QPTR`,
    `GIVCOL`, `IDXP`, `IDXC`, `IDXQ`) are 0-based.
  - `dsaupd`, `dseupd`: every `ipntr` entry is a 0-based offset into
    `workd` or `workl`; the `workl` pointers (`ipntr[3]` to `ipntr[10]`)
    were 1-based.
  - The ndarray forms allocate an index output whose "none" is `-1`
    (`IFAIL`, `IFAILL`, `IFAILR`, `IN`) filled with `-1`, so entries the
    routine does not write do not read as position 0.

### Fixed

- `zlaqr5`: with `strideS` other than 1, read the shifts at unit stride
  (`s[offsetS+k]` instead of `s[offsetS+k*strideS]`), so the sweep used the
  wrong shifts and `H` and `Z` came out wrong.
- `zlanhf`: with `norm = 'frobenius'` and `strideA` other than 1, summed the
  wrong elements of `A`, so the norm was wrong (or NaN).
- `ztprfs`: with `strideAP` other than 1, read the wrong elements of `AP` when
  bounding the error, so `FERR` and `BERR` were wrong (or NaN).
- `zla_herfsx_extended`: with `nrhs > 1` and `strideBERR_OUT` other than 1,
  wrote the backward error of each right-hand side after the first at
  `offsetBERR_OUT + j` instead of `offsetBERR_OUT + j*strideBERR_OUT`, leaving
  those entries unset and overwriting the slots in between.
- `dla_gbamv`, `zla_gbamv`: with `strideX` other than 1, read `x` from its first
  element for every row (the reference's `JX = KX` reset), so `y` differed from
  the result at `strideX = 1`; `x` is now read by column at every stride, a
  documented deviation from the reference (`DIFFERENCES.md`).
- `zla_gbamv`, `zla_geamv`: with a negative `strideX` or `strideY`, shifted the
  start of `x` and `y` a second time after the wrapper had, so they read and
  wrote past the end of the vectors (NaN or a wrong `y`).
- `zhgeqz`: never set `WORK[offsetWork]` to the optimal workspace size `N` on
  exit, as the reference and `dhgeqz` do.
- `zhpgst`: with `strideAP` or `strideBP` other than 1, read and wrote the
  wrong elements of `AP` and `BP`, so the reduced matrix was wrong; `zhpgv` and
  `zhpgvx`, which call it, returned wrong eigenvalues and eigenvectors.
- `dgerfs`: with a nonzero `offsetWork`, solved the refinement and error-bound
  systems in `WORK[N..2N-1]` instead of `WORK[offsetWork+N..]`, so the
  refined `X` came out wrong (worse than the input), `FERR` and `BERR` were
  wrong, and `WORK[N..2N-1]` was overwritten even where it lies before the
  workspace.
- `dstevr`, `dsyevr`, `zheevr`: with vectors and all eigenvalues wanted
  (`range = 'all'`, or `'index'` with `il = 1` and `iu = N`), computed the
  eigenvectors by bisection and inverse iteration where the reference uses
  MRRR (`dstemr`/`zstemr`), so the eigenvectors (and their signs) differed
  from the reference's, and `ISUPPZ` was not written (`dstevr` never wrote
  it). They now take the reference's path and match it.
- `dstevr`, `dsyevr`, `zheevr`: with `N = 1`, vectors wanted and
  `range = 'value'` excluding the eigenvalue, left `Z` (and `ISUPPZ`)
  unwritten, where the reference sets `Z(1,1) = 1` and `ISUPPZ = [0, 0]`.
- `dlasq3` (and so `dlasq2`, `dlasq1`, `dbdsqr`, `zbdsqr` and the SVD and
  eigenvalue drivers that use them): after `dlasq5` dropped a negligible
  shift, kept the nonzero shift for its `sigma` update and the next shift,
  where the reference uses 0, so results could differ from the reference in
  the last bits (891 of 4,000 random `dlasq2` inputs).
- With a negative vector stride, 17 `<routine>.js` wrappers started the
  vector at the wrong element, because they sized it with the wrong length:
  `dorg2l`, `dorg2r`, `dorgql`, `dorgqr`, `zung2l` and `zungql` (TAU has K
  elements, not N), `dlarfg`, `dlarfgp` and `zlarfg` (x has N-1 elements),
  `dlasr` (C and S have N-1 elements when `side = 'right'`), `dlaqp2` and
  `zlaqp2` (TAU has min(M,N) elements), `dlaqps` and `zlaqps` (TAU has at
  most `nb` elements), `dlaed2` (COLTYP has max(N,4) elements), and
  `dsyevr` and `zheevr` (ISUPPZ has up to 2N elements). Callers
  got NaN or wrong results, or outputs written outside the array; positive
  strides were not affected.
- `dlaed2`: the ndarray form allocated `COLTYP` with N elements when none
  was given, so for N < 4 the counts of the column types past N were lost
  (the routine always writes four counts).
- `dstebz`: with `range = 'index'`, when the index-range discard found no
  eigenvalue left to discard, wrote 0 into the element before `IBLOCK`
  (the reference writes `IBLOCK(0)`), overwriting the caller's data when
  `offsetIBLOCK > 0`. Reached, for example, by N = 4,
  `d = [ 1, 0.5, -0.5, 0 ]`, `e = [ 0, 0, -0.5 ]`, `il = iu = 4`.
- `ztrti2`, `ztptri`, and through them `ztrtri`, `ztftri`, `zpptri`,
  `zpotri`, `zgetri` and the `zhetri*`/`zsytri*` inverses: with a unit
  diagonal, scaled each column by (-1, +0) where the reference uses
  `-ONE` = (-1, -0). With real data stored as complex, zero imaginary parts
  of the inverse came out with the opposite sign to the reference's.
- `zhetri_3x`: multiplied by the inverse of the block diagonal `D` using
  only the real part of its diagonal entries, where the reference
  multiplies the full complex value. Zero imaginary parts of the result,
  on the diagonal and with real data elsewhere, could take the wrong sign.
- `zlatdf`: wrote `-CONE` as (-1, +0) where the reference has (-1, -0).
  With `ijob = 2` and zero imaginary parts in `RHS`, the result could have
  a zero imaginary part of the wrong sign.
- `dlaqr0`: with `ihi < N` and a negative `strideWR` or `strideWI`, started
  `WR` and `WI` at element `N - 1` instead of `ihi - 1`. The eigenvalues
  landed one or more elements away from where the reference puts them, and
  an array of the reference's length `ihi` lost the ones written past its
  end.
- `zheevr`: decided whether to scale `A` from a norm that ignored the
  imaginary parts of its diagonal, where the reference counts them. With
  such a diagonal near the overflow or underflow threshold it skipped a
  scaling the reference does (or the reverse), and the eigenvalues came
  out different in the last digits.
- `dlaqtr`: with `lreal = false` and a NaN in `b`, took the largest finite
  `|b(i)|` into its norm, where the reference drops `b` from it. A NaN in
  the unused `b(0)` with a large `b(i)` elsewhere then perturbed a small
  diagonal entry the reference keeps, changing `x` and returning
  `info = 1` where the reference returns 0.
- `dlarrf`: set `sigma[0]` to 0 on entry and on failure (`info = 1`), and
  so at `N = 0` too. It now leaves `sigma` as the caller passed it in those
  cases, as the reference does, and writes it only when a shift is accepted.
- `dgesv`, `zgesv`, `dposv`, `zposv`, `dppsv`, `zppsv`, `dptsv`, `zptsv`,
  `dspsv`, `zspsv`, `zhpsv`: with `nrhs = 0`, returned at once without
  factoring the matrix. They now factor it as the reference does, writing
  the factors (and `IPIV`), and `info` can report a singular or
  non-positive-definite matrix.
- `dptsvx`, `zptsvx`, `dspsvx`, `zspsvx`, `dsysvx`, `zsysvx`, `zhesvx`,
  `zhpsvx`: with `N = 0`, returned without setting `rcond` to 1 or `ferr`
  and `berr` to zero, as the reference does. `zsysvx` no longer requires
  `RWORK` at `N = 0`.
- `dgeqp3`, `zgeqp3`: with `M = 0` and `N > 0`, returned without setting
  `jpvt`; the reference still numbers the free columns and moves the fixed
  ones to the front.
- `dla_lin_berr`, `zla_lin_berr`: with `N = 0`, left `berr` unchanged
  instead of setting it to zero.
- `zlarzt`: with `N = 0`, returned without forming `T` from `tau`.
- `zla_porfsx_extended`, `zla_herfsx_extended`: with a negative
  `prec_type`, returned without refining (`zla_herfsx_extended` returned
  `-1`); the reference has no such check and refines the solution.
- `dgesvx`, `zgesvx`, `dgbsvx`, `zgbsvx`, `dposvx`, `zposvx`, `dpbsvx`,
  `zpbsvx`, `dppsvx`, `zppsvx`: with `fact = 'factored'` and `equed` set, a
  scale factor in `r`, `c` or `s` that is zero or negative is now rejected
  with the reference's negative `info` (for example `-11` for `r` in
  `dgesvx`), and nothing is written. Before, the routine went on and solved
  with that factor.
- `dgesvx`, `zgesvx`, `zgbsvx`, `dposvx`, `zposvx`: with `nrhs = 0`,
  returned at once with `rcond = 1`: `A` was not equilibrated, and `AF`
  (with `IPIV` and the reciprocal pivot growth for the `ge`/`gb` drivers)
  was not computed. They now are, as
  in the reference, and `info` can be `N+1` or a failed pivot. With `N = 0`,
  these and `dppsvx`, `zppsvx` now set `ferr` and `berr` to zero (and the
  reciprocal pivot growth to 1) as the reference does.
- `dgesvx`, `zgesvx`, `zgbsvx`: with `fact = 'factored'` and `equed` set to
  row, column or both, returned `ferr` as NaN; they did not compute the row
  and column scaling ratios from the caller's `r` and `c`. `x` was correct.
- `dgbsvx`, `zgbsvx`: on a singular matrix (`info > 0`) with a NaN below the
  pivot, returned the reciprocal pivot growth as NaN; the reference ignores
  the NaN.
- `dpoequ`, `zpoequ`, `dpbequ`, `zpbequ`, `dppequ`, `zppequ`: with a NaN as
  the first diagonal entry, returned `scond` and `amax` as NaN, and `info =
  0` even when a later diagonal entry was not positive.
- `dlasyf`, `zlasyf`: when the pivot search's row maximum read a NaN, chose
  a 2-by-2 pivot where the reference chooses a 1-by-1, giving a different
  factorization.
- `dlas2`: with `f = 0` and `g` NaN, returned NaN for the larger singular
  value; the reference returns the finite value it computes from `h`.
- `dlaln2`: for a 2-by-2 system that is nearly singular, a NaN in `b` gave
  NaN for `xnorm` instead of the reference's finite value.
- `dlasq2`: when the dqds iteration limit was reached (`info = 2`) with
  several unfinished blocks, the pass that adds the shift back processed a
  different block from the reference, so the returned array differed, and
  when a split taken with a positive shift lay under the last block the call
  never returned. It now restores the same block the reference does and
  matches it bit for bit wherever the reference returns; where the reference
  would repeat that pass forever, it stops and returns `info = 2`. Callers
  of `dlasq1`, `dbdsqr` and `zbdsqr` could see this when the iteration limit
  was reached.
- `dlasq5`, `dlasq6`: with `n0 <= i0 + 1` (nothing to transform) they set
  `dmin`, `dmin1`, `dmin2`, `dn`, `dnm1` and `dnm2` to 0, where the
  reference leaves them unchanged; `dlasq5` with `ieee = false` did the same
  with the outputs it had not reached when it returned early on a negative
  `d`. Through it, `dlasq3` with `ieee = false` could return 0 for `dmin2`,
  `dn`, `dn1` and `dn2` instead of the values it had.
- `dgges`, `zgges`: when the QZ iteration failed (`info` from 1 to
  `N+1`), they went on to unscale `A`, `B` and the eigenvalues and, with
  `sort = 'sort'`, called `selctg` and recounted `sdim`, so `sdim` could be
  nonzero and `info` could become `N+2`. They now return at once with
  `sdim = 0` and `A` and `B` as the QZ step left them, as LAPACK does.
- `dbdsqr`, `zbdsqr` (and through them `dgesvd`, `zgesvd`, `dgelss`,
  `zgelss`, `dpteqr`, `zpteqr`): with a NaN or infinity in `d` or `e`, they
  could loop forever where the reference returns. When they ran out of
  iterations (`info > 0`), they also sorted the singular values and flipped
  their signs, swapping and negating the vectors to match. They now return
  `d` as the reference does, unsorted and with signs unchanged.
- `dtgsja`, `ztgsja` (and through them `dggsvd3`, `zggsvd3`): when they did
  not converge (`info = 1`), `ncycle` was one less than the reference's
  (40 instead of 41).
- `dsbmv`, `dspmv`, `zhbmv`, `zhpmv`, `zspmv`: with `uplo = 'upper'`,
  the diagonal update added its two terms before adding them to `y`, where
  reference BLAS adds them to `y` one at a time, so `y` could differ from
  the reference in the last bits.
- `dsyr2`, `dspr2`, `zher2`, `zhpr2`: each updated element added
  `x*temp1 + y*temp2` as one sum, where reference BLAS adds the two products
  to `A` one at a time (and `zhpr2` did the reverse on the diagonal), so `A`
  could differ from the reference in the last bits; through them, so could
  the results of `dsytrd`, `zhetrd`, `dsygv`, `dspgv`, `dspgvx`, `zhpevx` and
  other routines that reduce to tridiagonal form.
- `dporfs`, `zporfs`, `dpbrfs`, `zpbrfs`, `dpprfs`, `zpprfs`, `dsprfs`,
  `zsprfs`, `dsyrfs`, `zsyrfs`, `zherfs`, `zhprfs`, and the expert drivers
  that call them (`dposvx`, `zposvx`, `dpbsvx`, `zpbsvx`, `dppsvx`, `zppsvx`,
  `dspsvx`, `zspsvx`, `dsysvx`, `zsysvx`, `zhesvx`, `zhpsvx`): with
  `uplo = 'upper'`, the forward and backward error bounds `ferr` and `berr`
  (and refined solutions) could differ from LAPACK's, `berr` by up to about
  40%, because a sum was grouped differently from the reference.
- `dlagtm`, `zlagtm`: `B = alpha*A*X + beta*B` added the row's two or three
  products together before adding them to `B`, where the reference adds them
  to `B` one at a time; so the residuals in `dgtrfs`/`zgtrfs` and the
  `ferr`/`berr` of `dgtsvx`/`zgtsvx` (`berr` by up to about 23%) differed from
  LAPACK's.
- `dgeqrt`, `zgeqrt`: factored each panel with the unblocked `dgeqrt2`/
  `zgeqrt2`, where LAPACK uses the recursive `dgeqrt3`/`zgeqrt3`; the
  factors were equal in exact arithmetic but rounded differently from
  LAPACK's, and so did `dlatsqr`'s and `zlatsqr`'s.
- `zsytf2`, `zsptrf` (and so `zsytrf`, `zsptrf`'s solvers and the `zsysv`/
  `zspsv` drivers): the rank-2 update `A - A(i,k)*wk - A(i,k+1)*wkp1`
  subtracted the sum of the two products, where LAPACK subtracts them one at
  a time, so the factors could differ from LAPACK's in the last bits.
- `zhetri_3x`: a 2-by-2 block product added the two parts of a complex
  product to the first term separately, so the inverse could differ from
  LAPACK's in the last bits.
- `zpttrf`: the diagonal update `d(i+1) - f*eir - g*eii` grouped its two
  products first, so `d` could differ from the reference in the last bit, and
  with it the results of `zpttrs`, `zptsv`, `zptrfs` and `zptsvx`.
- `dzsum1`, `izmax1`, `zlacn2`, `zlacon`: the complex modulus differed
  from the reference's `ABS` in the last bit for some inputs, so condition
  estimates (`rcond`, `ferr` of the complex expert drivers) could differ
  from LAPACK's in the last bits.
- `zsyr2k`, `zsymm`, `zsyrk`: the update of `C` added a complex
  product to the other terms one real product at a time, and `zsyr2k`'s
  also grouped its terms in the other order, so results could differ from
  reference BLAS in the last bits (`zsyr2k` for both `trans` values,
  `zsymm` with `beta` nonzero, `zsyrk` with `trans = 'transpose'` and
  `beta` nonzero).
- `dsptrf` (and so `dspsv`, `dspsvx`): the rank-2 update subtracted the
  sum of its two products, where LAPACK subtracts them one at a time, so
  the factors could differ from LAPACK's in the last bits.
- `dlaein` (and so `dhsein`): for a complex eigenvalue, the update of the
  upper Hessenberg system grouped its terms differently from LAPACK, so the
  eigenvector could differ from LAPACK's in the last bits.
- `dlaed2`, `dspgst`, `dsygs2`, `zhegs2`, `zhpgst` (and the routines
  built on them: `dstedc`, `dsygst`, `zhegst`, the generalized symmetric
  and Hermitian eigensolvers): Fortran's `A*B**2` was computed as
  `(A*B)*B` instead of `A*(B*B)`, so results could differ from LAPACK's in
  the last bits.
- `zlarfx`: for reflectors of order 2 to 10, each sum `v1*c1 + v2*c2 + ...`
  started from `+0`, so a zero entry of `C` could come out `-0` where LAPACK's
  is `+0` when every product in the sum was `-0`.
- `zlanhe`, `zlanhf`: the Frobenius norm computed `SUM*(SCALE/ABSA)**2` as
  `(SUM*R)*R`, so it could differ from LAPACK's in the last bit.
- `dggbal`, `zggbal`: the scale factors `10**IR` used `Math.pow`, which is
  correctly rounded, where LAPACK compiled with gfortran multiplies by
  repeated squaring; for some `|IR| >= 23` (badly scaled pencils) the factors,
  and so the balanced `A` and `B`, differed from LAPACK's in the last bit.

### Performance

- Complex routines no longer allocate a `Complex128` or a small
  `Complex128Array` on every call: scalar arguments, `zdotc`/`zdotu` results
  used internally and small scratch arrays are reused instead. `ztrevc3` is
  25% faster at N = 200, `zgees` 7% and `zgeev` 5% faster at N = 100, and
  other complex drivers 1–2% faster. Results are unchanged.
- Real routines no longer allocate small `Float64Array` and `Int32Array`
  out-parameters and scratch (such as the rotation outputs of `dlartg` or
  the scale of `dlaln2`) on every call: they are reused instead. `dgeev`
  is 12% faster at N = 8 and 7% faster at N = 30 and 100, `dggev` 12%
  faster at N = 10, and `dsyev` 3% faster at N = 10. Results are unchanged.
- `dlaqr0`, `dlaqr2`, `dlaqr4`, `dlaqr5`, `dtrexc`, `dlaexc`, `dlansf`,
  `zlansf`, `dsapps`: index arrays directly instead of through helper
  functions. `dhseqr` (and through it `dgees`, `dgeev`) is 1.8 to 5.4 times
  as fast for N = 400 down to 100 (27 ms to 5 ms at N = 100), `dlansf` 41%
  faster and `zlansf` 33% faster at N = 1000 and 500. Results are unchanged.
- `zlaqr5`, `dsbgst`, `zhbgst`: index arrays directly instead of through
  helper functions; `zlaqr5` no longer allocates an array for every element
  it reads. `zhseqr` (and through it `zgees`, `zgeev`) is 20–36% faster for
  N = 200 down to 100, `dsbgst` about 5% faster. Results are unchanged.
- Complex routines no longer allocate a new `Float64Array` view each time they
  read a whole complex array, and `zlarfg`, `zlarfgp`, `zlahqr` no longer build
  a new complex number for every vector they scale. `zhseqr` (and through it
  `zgees`, `zgeev`) is 22–41% faster for N = 200 down to 100, `zhbgst` 35%
  faster. Results are unchanged.
- `dlasq2`, `dlasq3`, `dlasq4`, `dlasq5`, `dlasq6` (and through them
  `dlasq1`): about twice as fast; `dlasq1` with N = 1000 went from 39 ms to
  19 ms. Results are unchanged.

## [0.1.1] - 2026-12-08

### Changed

- `dtrmv`, `dtrsv`: results now match reference BLAS bit for bit for every
  `uplo`, `trans`, `diag` and storage layout; before, they could differ from
  it in the last bits, including the sign of a zero result, and column-major
  and row-major storage of the same matrix could give different bits.
- `dgemv`, `zgemv`: results now match reference BLAS bit for bit in every
  storage layout, with and without a transpose; before, they could differ
  from it in the last bits (except `dgemv`'s transpose of column-major `A`
  and `zgemv` with column-major `A`), and a row-major transpose could
  overflow where the reference's sum cancels first. A row-major transpose
  is also 6 to 9% faster at order 2048.
- `zgemm`: results now match reference BLAS bit for bit for every
  `transa`/`transb`, `alpha`/`beta` and storage layout; before, they could
  differ from it in the last bits, and with `transa = 'no-transpose'` and
  `K = 0` a zero result could have the wrong sign. With
  `transa = 'no-transpose'` it is also 9 to 14% faster at order 512.
- `dsyrk`, `zherk`, `zher2k`: results now match reference BLAS bit for bit
  on every branch, signed zeros included (for `zherk`'s conjugate transpose,
  in the reference-exact mode); before, they could differ from it in the
  last bits, and a zero result could have the wrong sign when `A` held
  zeros or `beta = 0`. With `trans = 'no-transpose'`, `dsyrk` and `zher2k`
  are faster at large orders (`dsyrk` about 2x at order 2048, `zher2k` up
  to 4x for row-major `C` at order 512); `dsyrk` is up to 11% slower at
  order 64, and both are up to about 20% slower at order 8.
- `zhemv`, `dsymv`: results now match reference BLAS bit for bit for both
  `uplo` values in every storage layout; before, they could differ from it
  in the last bits (`dsymv` with row-major `A` ran the other triangle's
  summation order). `zhemv` is 1 to 2% slower.
- `dgemm`: results now match reference BLAS bit for bit for every
  `transa`/`transb` combination and storage layout; before, results with
  `transa = 'no-transpose'`, or with a transpose and `K > 256`, could differ
  from it in the last bits. At order 8 without a transpose it is about 16%
  slower.
- `dsymm`, `zhemm`: results now match reference BLAS bit for bit for every
  `side` and `uplo` in every storage layout; before, they could differ from
  it in the last bits. `dsymm` is 5 to 7% slower at order 64 and up to 20%
  slower at order 8 with `side = 'right'`.
- `dtrmm`, `ztrmm`: results now match reference BLAS bit for bit for every
  `side`, `uplo`, `transa` and `diag` in every storage layout, signed zeros
  included; before, they could differ from it in the last bits, and a zero
  result could have the wrong sign. Both are up to about 13% (`ztrmm` left
  without a transpose: 24%) slower at order 8.
- `dtrsm`, `ztrsm`: results now match reference BLAS bit for bit on every
  branch except `dtrsm` with (`side = 'left'`, `uplo = 'lower'`,
  `transa = 'transpose'`) or (`side = 'right'`, `uplo = 'lower'`,
  `transa = 'no-transpose'`), and `ztrsm` with (`side = 'left'`,
  `uplo = 'lower'`, a transpose) or (`side = 'right'`, `uplo = 'lower'`,
  `transa = 'no-transpose'`), where nonzero results can still differ in the
  last bits; zero results match the reference's sign on every branch.
  Before, results could differ in the last bits and in the sign of a zero.
  With `side = 'right'` and a transpose both are up to about 17% slower at
  order 8.
- **Breaking:** `zlaswp` takes the same arguments as `dlaswp`, in the
  same order and with the same meaning: `zlaswp( order, N, A, LDA, k1, k2,
  inck, IPIV, strideIPIV )` and `zlaswp.strided( N, A, strideA1, strideA2,
  offsetA, k1, k2, inck, IPIV, strideIPIV, offsetIPIV )`, with the direction
  `inck` before `IPIV` (it was last, named `incx`). As in `dlaswp`,
  `k1 <= k2` for both directions, the pivot for row `k` is at
  `IPIV[ offsetIPIV + k*strideIPIV ]`, and `inck = 0` applies the pivots
  in order where it was a no-op.
- **Breaking:** `dlamrg` returns 0-based indices in `INDEX`, as its
  documentation said; it returned the reference's 1-based ones. The
  `IDX` workspace of `dlasd2` and `dlasd7`, which holds `dlamrg`'s output,
  is one lower in entries 2 to N accordingly; their results are unchanged.
- `dasum`, `dzasum`, `idamax` and `izamax`: a negative stride now walks
  the vector, as in stdlib, instead of returning `0` (`dasum`, `dzasum`) or
  `-1` (`idamax`, `izamax`) as reference BLAS does; a zero stride uses the
  one element `N` times. Results for positive strides are unchanged.

### Fixed

- `dsyr2k`: a zero result could have the wrong sign: with
  `trans = 'transpose'` and `beta = 0`, a `-0` came out as `+0`; with
  `trans = 'no-transpose'`, a `-0` could come out as `+0` or the reverse.
  With `trans = 'transpose'` results now match reference BLAS bit for bit;
  with `trans = 'no-transpose'` nonzero results can still differ from it in
  the last bits.
- `dgemv`, `zgemv`: with `trans` other than `'no-transpose'`, `M` not equal
  to `N` and a negative `strideX` or `strideY`, started reading `x` (or
  writing `y`) at the wrong element, because the offset assumed `x` had `N`
  entries and `y` had `M`; with a transpose they have `M` and `N`.
- `dlanv2`, `dlarfg`, `dlartg` and every routine that calls them (`dhseqr`,
  `dgees`, `dgeev` and the other eigenvalue drivers): with a NaN in the
  input, the same call could return different results from one call to
  the next (`dhseqr` gave NaN or 0 in unconverged entries of `WI`), as the
  code warmed up. Fortran's `SIGN( A, B )` with a NaN `B` now always gives
  `|A|`.
- `dtrmv`: without a transpose, an Inf or NaN in a column of `A` whose entry
  of `x` is zero (or a NaN diagonal there) gave NaN where the reference
  returns a finite result, and a -0 in `x` could come back +0; with a
  transpose and row-major `A`, the last columns skipped a zero entry of `x`,
  so an Inf in `A` gave a finite result where the reference returns NaN.
- `dtrsv`: without a transpose, an Inf or NaN in `A` in the column of an
  unknown that is zero (or a zero or NaN diagonal under it) gave NaN where
  the reference returns a finite result, and a -0 in `x` could come back +0.
- `dsyrk`: with `trans = 'no-transpose'` and an Inf or NaN in `A` (or an
  infinite `alpha`), returned NaN in entries of `C` where the reference skips
  a zero `A(j,l)` and returns a finite value.
- `dsyr2k`: with `trans = 'no-transpose'` and an Inf or NaN in `A` or `B` (or
  an infinite `alpha`), returned NaN in entries of `C` where the reference
  skips a zero pair `A(j,l)`, `B(j,l)` and returns a finite value.
- `dtrsm`, `dtrmm`: an Inf or NaN in `alpha` or in the triangle of `A` that is
  read, or on the right side an Inf or NaN in `B` next to a zero in `A`'s
  strict triangle, gave NaN where the reference BLAS skips the zero product
  and returns a finite result; `dtrsm` with a zero on a non-unit diagonal
  did the same, and with an Inf there rounded differently from the
  reference. These inputs now give the reference's result bit for bit.
- `ztrsm`, `ztrmm`: the same cases as `dtrsm` and `dtrmm`, with a (0,0)
  entry as the zero. In addition, an `(Inf, 0)` in `B` came back as
  `(Inf, NaN)` where the reference does not multiply by a complex one:
  `ztrsm` with `alpha = (1,0)`, and `ztrmm` on the right with a transpose
  and `alpha*op(A(k,k)) = (1,0)`.
- `dznrm2`: when the vector held both tiny components (below about
  `1.5e-154`) and moderate ones of comparable size, the result could differ
  from the reference in the last bit; it now combines the two partial sums
  as the reference does.
- `zgemm`: with `K = 0` and `beta = (1,0)`, rewrote `C` as `alpha*0 + C`
  instead of leaving it untouched, so an `(Inf, x)` entry became
  `(Inf, NaN)` and a `-0` became `+0`.
- `zherk`: with `trans = 'no-transpose'`, an Inf or NaN in `A(i,l)` (or an
  infinite `alpha`) gave NaN in `C(i,j)` where the reference skips a zero
  `A(j,l)` and returns a finite value. With `K = 0`,
  `trans = 'conjugate-transpose'` and `beta` not 1, returned `beta*C` where
  the reference forms `alpha*0 + beta*C`, so an infinite or NaN `alpha` left
  `C` finite instead of NaN, and the sign of a zero could differ.
- `dgemm` (with `transa` not `'no-transpose'`), `dsyrk` and `dsyr2k` (with
  `trans = 'transpose'`) and `zher2k` (with
  `trans = 'conjugate-transpose'`): with `K = 0` and `beta` not 1, returned
  `beta*C` where the reference forms `alpha*0 + beta*C`, so an infinite or
  NaN `alpha` left `C` finite instead of NaN, and the sign of a zero could
  differ.
- Pivoting factorizations given a negative row stride (or, for the packed
  routines, a negative packed stride): `dgetrf`, `zgetrf`, `dgbtrf`,
  `dsytrf`, `zsytrf`, `zhetrf`, `dsptrf`, `zsptrf` and the rest of
  their families found no pivot, read outside the matrix and returned NaN or
  wrong factors with `info = 0`. They now match the positive-stride result.
- `dlatrs`, `dlatps`, `dlatbs`, `zlatrs`, `zlatps` and `zlatbs` with
  `normin = 'no'` and a negative matrix stride returned every column norm in
  `CNORM` as `0`, and a wrong `x` when the solve needed rescaling.
- `dlassq` and `zlassq` with a negative stride started past the end of the
  vector and returned NaN, and so did the Frobenius norms built on them (for
  example `dlangt( 'frobenius', ... )`).
- `dlarrd` with `range = 'index'` and `offsetIBLOCK > 0` could overwrite
  the element just before `IBLOCK` with `0`.
- `dsteqr` and `zsteqr`, and through them `dsyev`, `dstev`, `dsbev`,
  `dspev`, `dpteqr`, `zheev`, `zhbev`, `zhpev` and the other symmetric and
  Hermitian eigensolvers that call them: when two adjacent diagonal entries
  were equal (a constant diagonal, for example), took a shift with the wrong
  sign, so eigenvalues and eigenvectors could differ from the reference in the
  last bits. `dsterf` did the same when a diagonal entry of `-0` sat next to
  one of `+0`.
- `dlarfg`, `zlarfg` and `zlarfgp`, and through them the QR, Hessenberg and
  tridiagonal reductions and `zlahqr`: with `alpha` (for the complex
  routines, its real part) equal to `-0`, `dlarfg` and `zlarfg` returned
  `beta` and the reflector with the opposite sign to the reference, and
  `zlarfgp` returned `tau` and the reflector differing in the last bit.
- Routines that took a `-0` as positive where the reference follows its sign:
  `dlartgp` with `g = 0` and `f = -0` returned `cs = 1`, not -1; `dlag2` with
  `B(1,1)` or `B(2,2)` equal to `-0` returned `wr1` or `wr2` with the wrong
  sign; `dlagts` (`job = -1` or `-2`) perturbed a `-0` diagonal entry to
  `+tol`, not `-tol`; `dlacon` took a `-0` entry of the vector handed back
  as positive, returning the wrong sign vector and possibly another estimate;
  `dtgsen` (and so `dgges`) with `B(k,k) = -0` did not negate row `k` of `A`
  and `B` and column `k` of `Q`; `dlaorhr_col_getrfnp2` and
  `zlaunhr_col_getrfnp2` (and so `dorhr_col` and `zunhr_col`) with a `-0`
  pivot returned `D(i)` and `U(i,i)` with the opposite sign; and
  `dla_gbamv`, `dla_geamv`, `dla_syamv`, `zla_gbamv`, `zla_geamv`,
  `zla_heamv` and `zla_syamv` perturbed an entry of `y` that was `-0` by
  `+safe1`, not `-safe1`.
- Every complex routine that takes the modulus of a complex number (the
  complex norms such as `zlange` and `zlanhe`, balancing, pivoting, and the
  eigenvalue and Schur routines): the modulus differed from the reference's
  in the last bit for about 5% of ordinary inputs, so results could differ in
  the last bit. The modulus now matches the reference bit for bit, and is
  `Infinity` when either part is infinite, even when the other is NaN.
- `zlahqr`, `zhgeqz` and `zlaesy`, and through them `zhseqr`, `zgees`,
  `zgeev`, `zgges`, `zggev` and `zggevx`: computed complex square roots
  without the sign of a zero imaginary part, so on real-valued matrices
  stored as complex they could return the conjugate Schur form, eigenvectors
  or rotations of the reference's (and differ in the last bit elsewhere). A
  real times a complex value is still computed componentwise, which can
  differ from the reference in the sign of a zero part and so, on such
  matrices, still select the conjugate result; every nonzero value is the
  reference's. `zlaesy` also wrote zeros to `cs1` and `sn1` when
  the eigenvector norm is below its threshold, where the reference returns
  `sn1` and leaves `cs1` as given, and wrote `evscal` when `b` is zero, which
  the reference leaves as given.
- `zhetf2`, `zhetf2_rk` and `zhetf2_rook`, and through them `zhetrf`,
  `zhetrf_rk`, `zhetrf_rook` and the solvers built on them: for a 2×2 pivot
  used the modulus of the off-diagonal entry where the reference uses
  `DLAPY2`, so the factor could differ in the last bit.
- `zgttrf`, `zgtts2`, `zlatdf`, `zlahef`, `zlahef_rk` and `zlahef_rook`, and
  through them `zgttrs`, `zgtsvx`, `zgtcon`, `zgtrfs`, `ztgsy2`, `ztgsyl`,
  `ztgsna`, `zhetrf`, `zhetrf_rk`, `zhetrf_rook`, `zhesv` and `zhesvx`: divided
  complex numbers by squaring the divisor, so for matrices with entries near
  `1e160` they returned NaN, and near `1e-160` results that were wrong in the
  fourth digit, where the reference returns the solution. Divisions of one
  complex number by another now match the reference bit for bit.
- `zhetrs`, `zhetrs2`, `zhetrs_3`, `zhetrs_rook` and `zhptrs`: ignored the
  imaginary part of the diagonal of a 2×2 pivot block, so with a factor whose
  diagonal is not exactly real the solution differed from the reference.
  Factors from `zhetrf` and `zhptrf` are unaffected.
- `zgtsv`: when no rows were interchanged at the last step, overwrote
  `DL(N-1)`, which the reference leaves as given.
- `ztrsm`: with `side = 'right'`, a non-unit diagonal and odd `M`, divided the
  last row of `B` by the diagonal where the reference multiplies by its
  reciprocal, so it differed in the last bit.
- `zlarfg`, `zlarfgp` and `zlaein`, and every routine that builds Householder
  reflectors with them (the complex QR, LQ, Hessenberg, bidiagonal and
  tridiagonal reductions): divided with a different algorithm from the
  reference's `ZLADIV`, so reflectors and eigenvectors could differ in the
  last bit.
- `zsptri`, `zsytri2x` and `zsytri_3x`, and through them `zsytri2` and
  `zsytri_3`: took a complex number divided by itself as exactly 1, so the
  inverse could differ from the reference in the last bit.
- `zlatdf`: with `ijob = 2` and a `Z` whose entries are near `1e200` or
  larger, returned finite `RHS` and `RDSUM` where the reference returns NaN.
- `zhpgst`, and through it `zhpgv` and `zhpgvx`: with `itype = 1` and
  `uplo = 'upper'`, set the imaginary part of each diagonal entry of the
  reduced matrix to zero, where the reference keeps the rounding-level value
  of `( AP(JJ) - ZDOTC )/BJJ`.
- `ztgevc`: the right-eigenvector back-substitution added `CA*S - CB*P` as
  one term where the reference adds `CA*S` and then subtracts `CB*P`, so
  eigenvectors could differ from the reference in the last bit.
- `zla_lin_berr`, and through it `zla_gerfsx_extended`,
  `zla_gbrfsx_extended`, `zla_herfsx_extended` and `zla_porfsx_extended`:
  added the safe minimum to `|re( res )|` before `|im( res )|` where the
  reference adds it to their sum, so for residuals near the underflow
  threshold `berr` could differ from the reference in the last bit.
- `zlarfx`: with `M = 1` (`side = 'left'`) or `N = 1` (`side = 'right'`),
  computed `1 - tau*v(1)*conj( v(1) )` as `1 - tau*|v(1)|^2`, so the result
  could differ from the reference in the last bits.
- `zung2r`, `zung2l`, `zungl2`, `zungr2`, `zlarf1f`, `zlarf1l`, `zlarfx` and
  `zlatdf`: a complex constant minus or plus a complex value (`1 - tau`) gave
  its imaginary part the sign of the value's zero where the reference keeps
  the constant's +0. `zlar1v` set every imaginary part of `Z` to +0 where the
  reference's are mostly -0.
- `zrotg`: with nonzero `a` and `b`, formed `conj( b )*a` before dividing by
  the norm where the reference divides first, so `s` could differ from the
  reference in the last bit; with `a = 0` and a real `b`, the imaginary part
  of `s` was +0 where the reference gives -0.
- `dsbgst`, and through it `dsbgv` and `dsbgvx`: with `uplo = 'upper'`,
  `kb >= 2` and `N` larger than about `4*ka`, rotated against the wrong column
  of `AB`, so the reduced matrix, `X`, and the eigenvalues and eigenvectors of
  the drivers were wrong.
- `dtrevc`: its underflow and overflow thresholds were `N` times too small, so
  for a `T` with entries near the underflow threshold (or eigenvectors near
  overflow) the eigenvectors differed from the reference.
- `zsytf2_rk`, and through it `zsytrf_rk`: after a 2×2 pivot, updated the
  rest of the matrix in a different order from the reference, so the factors
  differed in the last bits, and with off-diagonal entries near `1e300` entries
  of the factor underflowed to zero.
- The complex norms (`zlange`, `zlangb`, `zlangt`, `zlanhb`, `zlanhs`,
  `zlanht`, `zlansb`, `zlantb`, `zlantp`, `zlantr`) and the other routines
  that take the modulus of a complex number now compute it as the reference
  does. Results that were one ulp off now match; through the norm, `ztrsyl`
  with a nearly singular system (`info = 1`) could return a solution that
  differed from the reference by several percent.
