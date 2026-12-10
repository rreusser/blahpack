# dlaeda: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

The pointer and position arrays hold 0-based values; the reference's hold
1-based ones. None uses 0 to mean "none", so there is no -1 sentinel.

| Array | Reference (Fortran) | JS |
|---|---|---|
| `PRMPTR` (input) | 1-based offset into `PERM` of each sub-problem's permutation | 0-based offset |
| `PERM` (input) | 1-based row permutation within each sub-problem | 0-based |
| `GIVPTR` (input) | 1-based column of `GIVCOL`/`GIVNUM` where each sub-problem's rotations start | 0-based |
| `GIVCOL` (input, 2-by-*) | 1-based pair of rows (within the sub-problem) each rotation applies to | 0-based |
| `QPTR` (input) | 1-based offset into `q` of each orthogonal sub-block | 0-based offset |

Each pointer array is shifted by one as a whole, so the difference between
consecutive entries (a permutation length, a rotation count, a sub-block size
squared) is unchanged. Which entries are read (`CURR`, `CURR+1`, `CURR+2`,
computed from `curlvl` and `curpbm`) is unchanged too.

Example: `N = 4`, `curlvl = 1`, two 2x2 sub-blocks packed in `q`.
Reference: `QPTR = 1 5 9`. JS: `QPTR = [0,4,8]`. A merge step whose
permutation reverses 4 rows and whose rotation mixes rows 1 and 2: reference
`PERM = 4 3 2 1`, `GIVCOL(:,1) = 1 2`; JS `PERM = [3,2,1,0]`,
`GIVCOL[:,0] = [0,1]`.

- `base.js` keeps the reference's 1-based sub-problem counters (`curr`,
  `ptr`, `mid`) and reads the 0-based values directly. Every floating-point
  result is unchanged.
- The return value (`INFO`) keeps the reference's meaning. The scalar
  arguments `curlvl` (1 to `tlvls`) and `curpbm` keep the reference's
  meaning (ticket 0097).
