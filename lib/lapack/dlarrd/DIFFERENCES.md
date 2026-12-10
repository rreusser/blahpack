# dlarrd: Differences from the Reference Implementation

## [SAFETY] base.js — no write before IBLOCK in the index-range discard

The reference (LAPACK 3.12.1 `dlarrd.f`, labels 90 and 110) trims the
`RANGE = 'I'` candidates with `IW = 0`, then `IBLOCK( IW ) = 0`. When no entry
with `IBLOCK ≠ 0` is left, `IW` stays 0 and the reference writes `IBLOCK( 0 )`,
one element before the array. Our `base.js` skips that write when no candidate
was found.

- **Why**: in JS the stray write lands on `IBLOCK[ offsetIBLOCK - strideIBLOCK ]`,
  which, for `offsetIBLOCK > 0`, is the caller's own data (ticket 0118).
- **Effect on results**: none. The skipped write is outside the array, so every
  output the reference defines is unchanged.

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

The index arrays hold 0-based positions; the reference's hold 1-based ones.

| Array | Reference (Fortran) | JS |
|---|---|---|
| `ISPLIT` (input) | 1-based: `ISPLIT(k)` is the last row of block `k` | 0-based: `ISPLIT[k]` is the last row of block `k` (block numbers count from 0) |
| `IBLOCK` (output) | 1-based block number of each eigenvalue | 0-based block number of each eigenvalue |
| `INDEXW` (output) | 1-based index of each eigenvalue within its block | 0-based index within its block |

Example: a 6x6 `T` that splits after row 3, all eigenvalues, `order = 'block'`.
Reference: `ISPLIT = 3 6`, `IBLOCK = 1 1 1 2 2 2`, `INDEXW = 1 2 3 1 2 3`.
JS: `ISPLIT = [2,5]`, `IBLOCK = [0,0,0,1,1,1]`, `INDEXW = [0,1,2,0,1,2]`.

- **No -1 sentinel.** The reference marks an eigenvalue discarded by the
  index-range trim with `IBLOCK = 0`, but compresses those entries out before
  returning, so no "none" value reaches the first `M` entries. `base.js` keeps
  the reference's 1-based values (and its 0 marker) internally and converts the
  first `M` entries just before returning. Entries past `M` are scratch and
  hold what the reference leaves there.
- **Non-converged eigenvalues.** The reference documents a negative block
  number (`-k`) for an eigenvalue that did not converge, but it returns
  `INFO = IINFO` as soon as `dlaebz` reports one, before storing any, so no
  negative `IBLOCK` reaches the output and none is defined here.
- `INFO` keeps the reference's meaning. The scalar index arguments `il` and
  `iu` stay 1-based, as in the reference (ticket 0097).
