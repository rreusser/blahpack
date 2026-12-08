---
id: 0163
title: zlarfx starts its unrolled SUM at 0.0, so an all -0 sum comes out +0
status: open
area: base
opened: 2026-12-08
---

## Problem

For M (or N) from 2 to 10 the reference writes each sum out in full,
`SUM = V1*C( 1, J ) + V2*C( 2, J ) + ...`, so the first product is the
starting value. The JS folds these cases into one loop that starts at
`sumR = 0.0; sumI = 0.0` and adds every product. `0.0 + x` differs from `x`
only when `x` is -0, so when every product's part is -0 the JS sum is +0
where the reference's is -0. It then reaches C as `C - SUM*T`; a C entry of
-0 can come out +0 where the reference keeps -0 (CONVENTIONS X8(c): signed
zeros propagate as in the reference). Values are otherwise bit-identical.

## Evidence

- `lib/lapack/zlarfx/lib/base.js` lines 99-108 (left side) and 158-167
  (right side): `sumR = 0.0` then `sumR += ...` from the first term.
- zlarfx.f lines 188, 204, 223 and on: `SUM = V1*C( 1, J ) + V2*C( 2, J )`.
- Found 2026-12-08 in the ticket 0161 complex-term review (the products
  themselves are grouped correctly).

## Reproduce

```bash
sed -n 96,110p lib/lapack/zlarfx/lib/base.js
grep -n "SUM = V1" data/lapack-3.12.1/SRC/zlarfx.f | head -3
```

## Done when

Each sum starts from its first product, and a reference fixture whose
products are all -0 passes bit for bit.
