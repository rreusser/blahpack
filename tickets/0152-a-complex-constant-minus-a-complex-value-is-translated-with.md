---
id: 0152
title: Mixed real/complex arithmetic is translated componentwise, where gfortran gives +0 in place of -0
status: open
area: base
opened: 2026-12-07
---

## Problem

gfortran evaluates arithmetic that mixes a DOUBLE PRECISION value with a COMPLEX*16 value as complex arithmetic, with the real operand converted to `(r, +0)`. A complex PARAMETER constant keeps its +0 imaginary part in the same way. Translations write these operations componentwise, which differs in the sign of a zero imaginary part:

| Fortran | gfortran computes | usual translation | differs when |
|---|---|---|---|
| `H * Z` or `Z * H` (H real) | `( x*H - y*0, x*0 + y*H )` | `( x*H, y*H )` | `y` is -0 and `x*0` is +0 (or `x*H` is ±0) |
| `R + Z`, `R - Z` | `( R ± x, 0 ± y )` | `( R ± x, ±y )` | `y` is ∓0 |
| `CONE - Z` (`CONE = (1, 0)`) | `( 1 - x, 0 - y )` | `( 1 - x, -y )` | `y` is +0 |
| `Z / D` (D real) | Smith with `( D, +0 )` | `cmplx.divTo( ..., D, 0 )` | already right (ticket 0143) |

Since cmplx.divTo and cmplx.sqrtTo honor signed zeros (tickets 0143 and 0149), a wrong-signed zero now picks a branch: the conjugate square root, and from it the conjugate Schur form. On 300 random real 2x2 pencils with ±0 imaginary parts, zhgeqz with the reference-exact square root but componentwise `ASCALE*H(...)` products took the wrong branch in 129 cases. So every module that uses divTo or sqrtTo on values built by mixed arithmetic needs these sites translated in gfortran's form.

## Evidence

- zlahqr's `TEMP = ONE - T1` was `tempi = -t1i`; fixed to `0.0 - t1i` with the ticket 0149 work (2026-12-07). A gfortran program printing `DIMAG( ONE - DCMPLX( 0.5D0, 0D0 ) )` gives `0000000000000000` (+0).
- zlaesy (`S = ( A+C )*HALF`, `T = Z*SQRT(...)`, `CONE + SN1*SN1`), zhgeqz and zlahqr were fixed with the ticket 0149 work (2026-12-07), checked against gfortran drivers on random real-stored-as-complex inputs. A gfortran program shows the rules in the table: with `Z = (2, -0)` and `H = 0.5`, `DIMAG( Z*H )`, `DIMAG( H+Z )` and `DIMAG( H-Z )` are all +0, and `DIMAG( Z/H )` is -0.
- zlartg divides a complex `F` by a real componentwise in `S = DCONJG( G )*( F / SQRT( F2*H2 ) )` and the like, where gfortran divides by `( D, +0 )` (Smith, `cmplx.divTo`): the remaining zhgeqz mismatches against a gfortran driver, a few real 2x2 and 3x3 pencils in 500 that differ in the sign of one zero, all vanish with zlartg patched that way. zrot (`C*CX + S*CY`, `C*CY - DCONJG( S )*CX`) has the same mixed products; it caused no mismatch in those samples. The rule `no-naive-complex-division` does not see a componentwise complex/real division (ticket 0143's known gap).
- `cmplx.rmulRe( r, x, y )` / `cmplx.rmulIm( r, x, y )` in lib/cmplx.js are the real-times-complex products in gfortran's form; zlaesy, zlahqr and zhgeqz use them.
- Not yet swept: 45 lines in the z-routines subtract from `ONE`, `CONE`, `ZERO` or `CZERO` (the command below); many are real-valued (zbbcsd's `SQRT( ONE - MU**2 )`), so each needs the operands' declared types.
- 2026-12-07 (ticket 0153 work): zlasr applies a real rotation to complex vectors componentwise (e.g. lines 204-207 and 221-224), where gfortran multiplies REAL*COMPLEX as a full complex product with ( c, +0 ): `c = -0.5`, `t = (1, +0)`, `a = (2, +0)` gives `c*t - s*a` an imaginary part of +0 in gfortran (-O0 and -O2) and -0 componentwise. zsteqr( 'initialize', N = 4, d = [4, 3, 2, 2], e = [1, 1, 1] ) then returns Z with the sign of zero imaginary parts flipped at interleaved indices 17, 25, 27, 29 and 31; d and the real parts match bit for bit. zsteqr's ticket 0153 tests compare those imaginary parts by value until this is fixed. zdrot and every z-routine applying real rotations likely share it.
- 2026-12-07 (decision): exact mixed arithmetic costs zdrot 6.5%, zlasr 17% and zrot 27%, for results that agree in every nonzero bit. So it is a tier, not a fix (CONVENTIONS C6): every mixed site calls `lib/mixed.js` (`rmulRe`/`rmulIm`/`rdivRe`/`rdivIm`), componentwise by default; `npm run test:exact` (`node --import ./bin/exact-mode.mjs`) swaps in `lib/mixed-exact.js`, gfortran's form, and CI runs the suite both ways (`unit-exact`). zdrot, zrot, zlasr and zlartg are routed; the `rmul*` helpers moved from lib/cmplx.js to lib/mixed.js, which zlaesy, zlahqr and zhgeqz use too. Tests whose bits depend on the tier use `assertReference` / `EXACT_ONLY` (test/harness/exact.js).

- 2026-12-07 (sweep): every translated routine in `data/fortran-mixed-arith.json` is routed through lib/mixed.js, or writes its `K ± Z` / `R ± Z` sites inline in gfortran's form (`0.0 - y`), in three agent waves; each wave added gfortran signed-zero cases that pass bit for bit in the reference-exact mode. Exceptions: zhemm builds the real diagonal as a complex value and multiplies fully (already gfortran's form); zlaqr0 and zlaqr4's two-shift fallback stays componentwise until an input reaches it (ticket 0151). The sweep found value bugs in zrotg, ztgevc, zhpgst, zla_lin_berr and zlarfx (test/harness/LEARNINGS.md).
- 2026-12-08: the 13 other `cmplx.divTo( ..., d, 0.0 )` calls in the library were checked against the Fortran types. zlaesy's 3 (`T/Z`, `B/Z`, `SN1/TABS`, Z and TABS DOUBLE PRECISION) were mixed and are now routed through lib/mixed.js; bits are unchanged in the reference-exact mode and the default-tier tests still pass. The other 10 divide by a COMPLEX variable whose imaginary part is zero, which gfortran divides in full, so `cdivTo` is the right translation: zrotg (`CONJG( G ) / R`, R complex), zhetri2x (`.../ T`, T COMPLEX*16) and zlaic1 (`C / ( B+SQRT( B*B+C ) )`, a complex denominator). No `cdivTo( ..., d, 0.0 )` with a real `d` remains.

## Remaining

- Routines in the site list with no translation yet: zgejsv, zgesvj, zggev3, zheequb, zhetrd_hb2st, zlaqz0, zlaqz3, zsyequb. Their translations must follow C6.
- The scanner (`bin/gen-fortran-mixed-arith.mjs`) misses a real promoted with `DCMPLX( R )` and used as a factor (`VEC*DCMPLX( SCALOC )`, ztrsyl lines 282, 330, 382, 432; routed by hand).
- A lint rule enforcing C6 (a componentwise complex × real or complex / real written inline in a z-routine).
- zlar1v uses `Math.abs( re )` for `ABS( Z )` and `zr*zr` for `DBLE( Z*Z )`, equal only while the imaginary parts are ±0.
- The published bundles' exact build is ticket 0155.
- A COMPLEX workspace entry that holds a real value (`WORK( K, INVD ) = ONE / DBLE( A( K, K ) )`, zhetri_3x.f lines 279, 462) is stored with a +0 imaginary part and multiplied as a full complex number; `lib/lapack/zhetri_3x/lib/base.js` drops that zero part (`invd00R * u` only), so `d*ui + 0*ur` loses gfortran's +0. Found 2026-12-08 in the 0133 test sweep: in the lower fixture cases `4x4_lower_def`, `4x4_lower_indef` and `5x5_lower_mixed` one diagonal imaginary part is -0 where the reference has +0, in both modes. Not a DOUBLE operand, so the scanner does not see it; the test compares it with a tolerance that ignores zero signs.
- 2026-12-08 (ticket 0161 complex-term review): zlahqr and zhgeqz still wrote some mixed sites in gfortran's full form inline, outside lib/mixed.js: zlahqr's `T2*H( K+1, J )` (the real `T2 = DBLE( T1*V2 )` kept as `( t2r, 0 )`, 6 products) and its 9 complex-by-real divisions (`H( I, I-1 )/CABS1(..)`, `DCONJG( SC )/ABS( SC )`, `X/S`, `U/S`, `X/SX`, `H11S/S` twice, `TEMP/ABS( TEMP )`, `TEMP/RTEMP`), and zhgeqz's 6 (`T( J, J )/ABSB` three times, `X/TEMP`, `CTEMP/TEMP`, `X/TEMP2`), all through `cmplx.divTo( ..., d, 0.0 )`. Now routed (same branch): bits are unchanged in the reference-exact mode (with a positive real divisor `cdivTo` takes the same operations as `lib/mixed-exact.js`); in the default tier one zlahqr test and one zhgeqz test differ in a zero's sign (zhgeqz then returns the conjugate Schur form) and now run in the reference-exact mode only. A new zlahqr case, `complex_subdiagonal_4x4`, has subdiagonal entries with nonzero real and imaginary parts; no earlier test made the direction of SC matter.

## Reproduce

```bash
grep -rnE "(CONE|ONE|CZERO|ZERO) *-[ (]*[A-Z]" data/lapack-3.12.1/SRC/z*.f | grep -v ":\\*"
```
