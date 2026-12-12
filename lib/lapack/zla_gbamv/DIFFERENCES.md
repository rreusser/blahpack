# zla_gbamv: Differences from the Reference Implementation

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
  (transpose). The reference's own callers (`zla_gbrfsx_extended`) pass
  `INCX = 1`; their results are unchanged.
- **Example**: a diagonal matrix (`kl = ku = 0`) with `strideX = 2`: the
  reference gives every `y(i) = |A(i,i)|·|x(1)|`, this port `|A(i,i)|·|x(i)|`.
- **Negative strides**: the wrapper (`zla_gbamv.js`) already turns a negative
  stride into the offset of the first element (`stride2offset`); base.js used
  to shift it again (the reference's `KX = 1 - (LENX-1)*INCX`) and read past the
  end of `x` and `y`. That was a translation error, not a deviation, and is
  fixed.
- **Fixtures**: the reference's results for `INCX ≠ 1` stay in
  `test/fixtures/zla_gbamv.jsonl` but are no longer asserted; those tests check
  `|A|·|x|` computed by hand.
