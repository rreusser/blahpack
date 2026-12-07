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
