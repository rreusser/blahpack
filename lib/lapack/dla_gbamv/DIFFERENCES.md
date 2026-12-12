# dla_gbamv: Differences from the Reference Implementation

## [STRIDE] `x` at a non-unit stride is read by column (ticket 0005)

The reference splits on `INCX`. With `INCX = 1` it reads `X( J )` for the
band column `J` of each row. With `INCX ≠ 1` it sets `JX = KX` at the start of
**every** row and steps `JX` by `INCX` through the row's band, so a row whose
band starts at column `j0 > 0` (any row `i > kl` without transpose, any
`i > ku` with it) reads `x` from its first element instead of element `j0`.
The two branches compute different products from the same data; only the
unit-stride one is `|A|·|x|`.

This port reads element `j` of `x` (at `offsetX + j*strideX`) in both
branches, so `strideX ≠ 1` gives the same result as `strideX = 1` on the same
data, which is what the documented contract and every other stride in the
library promise.

- **Who sees it**: only a caller that passes `strideX ≠ 1` (or a negative
  stride) and a band with rows past the first `kl` (no transpose) or `ku`
  (transpose). The reference's own callers (`dla_gbrfsx_extended`) pass
  `INCX = 1`; their results are unchanged.
- **Example**: the 4-by-4 tridiagonal case in `test/test.strided.js` with
  `strideX = 2`: the reference gives `y = [5, 26, 44, 29]`, this port
  `[5, 26, 65, 67]`, the same as at `strideX = 1`.
- **Fixtures**: the reference's results for `INCX ≠ 1` stay in
  `test/fixtures/dla_gbamv.jsonl` but are no longer asserted; those tests check
  `|A|·|x|` computed by hand.
