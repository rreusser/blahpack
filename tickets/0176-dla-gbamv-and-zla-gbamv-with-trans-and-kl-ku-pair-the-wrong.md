---
id: 0176
title: dla_gbamv and zla_gbamv with trans and kl != ku pair the wrong band entries with x, as the reference does
status: open
area: base
opened: 2026-12-12
---

## Problem

With `trans` other than `'no-transpose'`, `dla_gbamv` and `zla_gbamv` compute `y(i) += |A(j,i)|·|x(j)|` reading `AB(KE-I+J, I)` with `KE = KL+1` over `J = MAX(I-KL,1) .. MIN(I+KU,LENX)`. The band entry `A(j,i)` is at `AB(KU+1+J-I, I)` for `J = I-KU .. I+KL`. The two agree only when `KL = KU`; otherwise the transposed product pairs band entries with the wrong elements of `x` (and skips or adds entries). The port copies the reference exactly (its LEARNINGS.md says so), so `dla_gbrfsx_extended` and `zla_gbrfsx_extended`, which call it with `trans_type` transposed, compute `|op(A)|·|x|` and so `BERR` from wrong entries for an unsymmetric band (`kl ≠ ku`). Whether to deviate from the reference is a policy decision (as for ticket 0047); until then the behavior is pinned by the reference fixtures.

## Evidence

- `data/lapack-3.12.1/SRC/dla_gbamv.f` (transpose branches, `AB( KE-I+J, I )`); `zla_gbamv.f` the same.
- 3-by-3 lower bidiagonal `A = [[1,0,0],[2,3,0],[0,4,5]]` (`kl = 1`, `ku = 0`), `x = [1, 10, 100]`, `trans = 'transpose'`: `|A|ᵀ·|x| = [21, 430, 500]`; `dla_gbamv` returns `[2, 43, 50]`.
- Found while fixing the `INCX ≠ 1` deviation in the same routines (ticket 0005, `DIFFERENCES.md`).

## Reproduce

```bash
node -e "import('./lib/lapack/dla_gbamv/lib/base.js').then(m=>{const y=new Float64Array(3);m.default('transpose',3,3,1,0,1,new Float64Array([1,2,3,4,5,0]),1,2,0,new Float64Array([1,10,100]),1,0,0,y,1,0);console.log(Array.from(y),'expected [21,430,500]')})"
```
