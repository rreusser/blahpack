# dstebz: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IBLOCK` and `ISPLIT` are outputs, and both are 0-based. The computation keeps
the reference's 1-based block numbers internally; `base.js` converts the first
`M` entries of `IBLOCK` and the first `NSPLIT` entries of `ISPLIT` on every
return that has written them (the `N = 1` path, the `INFO = 4` return, and the
normal exit).

- **`IBLOCK`**: the reference stores the block number of `W(i)`, from 1 to
  `NSPLIT`. The JS stores it from 0 to `nsplit[0] - 1`. When the reference
  reports non-convergence (`INFO = 1` or `3`), it marks an eigenvalue of block
  `JB` that did not converge with `-JB`; the JS keeps that value, which is `~b`
  (`-(b+1)`) for the 0-based block `b` (block 0 gives -1), the same encoding
  as the symmetric-indefinite `IPIV`. So only nonnegative entries shift by one. The reference's internal
  "discarded" marker 0 never appears in the first `M` entries.
- **`ISPLIT`**: the reference stores the 1-based last row of each block
  (`ISPLIT(NSPLIT) = N`). The JS stores the 0-based last row
  (`ISPLIT[nsplit[0] - 1] = N - 1`).
- **Example**: a 4x4 unsplit `T`: reference `IBLOCK = 1 1 1 1`, `ISPLIT = 4`;
  JS `IBLOCK = [0, 0, 0, 0]`, `ISPLIT = [3]`. The 5x5 `n5_split_orderB` fixture
  (`e(2) = 0`): reference `IBLOCK = 1 1 2 2 2`, `ISPLIT = 2 5`; JS
  `IBLOCK = [0, 0, 1, 1, 1]`, `ISPLIT = [1, 4]`.
- `dstein` and `zstein` take these 0-based arrays as they are.
- `INFO` keeps the reference's meaning. The scalar index arguments `il` and `iu`
  (`range = 'index'`) are 0-based: the reference's `IL`, `IU` minus 1.

## [SAFETY] base.js — no write before IBLOCK in the index-range discard

The reference (LAPACK 3.12.1 `dstebz.f`, loops 100 and 120) trims the
`RANGE = 'I'` candidates with `IW = 0`, then `IBLOCK( IW ) = 0`. When no entry
with `IBLOCK ≠ 0` is left, `IW` stays 0 and the reference writes `IBLOCK( 0 )`,
one element before the array. Our `base.js` skips that write when no candidate
was found, as `dlarrd` does (ticket 0118).

- **Reached by**: `N = 4`, `D = [ 1, 0.5, -0.5, 0 ]`, `E = [ 0, 0, -0.5 ]`,
  `IL = IU = 4`, `ABSTOL = 0` (either `ORDER`): the reference returns `INFO = 2`,
  `M = 0`, after the stray write.
- **Why**: in JS the stray write lands on `IBLOCK[ offsetIBLOCK - strideIBLOCK ]`,
  which, for `offsetIBLOCK > 0`, is the caller's own data.
- **Effect on results**: none. The skipped write is outside the array, so every
  output the reference defines is unchanged.
