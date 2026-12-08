# dznrm2: ticket 0133 audit

Scratch: `bench/audit-0133/dznrm2/`. Repo untouched. Files:

- proto.js (recommended)
- proto1.js (simple form, and the exact `blue` loop with the reference combine)
- check.mjs, bench.mjs
- fnrm2 (built from `../dnrm2/drv.F90` with -DCPLX)

## Reference order

dznrm2.f90 (3.12.1) is dnrm2's Blue algorithm applied to the components: for i = 1..n, first `abs(real(x(i)))`, then `abs(aimag(x(i)))`.

- Each component is classified (big, small or medium) and added to abig, asml or amed. So amed is one sequential chain `re_1², im_1², re_2², im_2², ...`, and the same holds for asml and abig.
- The combine step is identical to dnrm2's:
  - big: `(1/sbig)*sqrt(abig + (amed*sbig)*sbig)`;
  - small plus medium: `1*sqrt(ymax**2*(1+(ymin/ymax)**2))`, with ymin and ymax from `sqrt(amed)` and `sqrt(asml)/ssml`;
  - small only: `(1/ssml)*sqrt(asml)`;
  - medium only: `1*sqrt(amed)`.

## Where the shipped kernel departs

`lib/blas/dznrm2/lib/base.js`:

- **Fast path** (lines 66-119): **departs**.
  - It uses four accumulators. Unit stride interleaves re/im as s0..s3 over doubles; strided puts re in s0/s2 and im in s1/s3. It returns `sqrt((s0+s1)+(s2+s3))` inside the (1e-140, 1e140) window.
  - This differs from the reference in the order of amed, and, as in dnrm2, in adding components < 2^-511 unscaled.
- **Fallback loop** (lines 122-155): identical to the reference.
- **Fallback combine** (lines 158-178): **departs. This is a translation slip, independent of the fast path, and the same slip is in the oracle.**
  - In the small-plus-medium case it returns `ymax * sqrt(1 + (ymin/ymax)^2)`. The reference computes `sqrt(ymax**2 * (1 + (ymin/ymax)**2))`; the rounding differs.
  - The abig and asml-only branches use `sqrt(s)/SBIG` and `sqrt(s)/SSML` where the reference uses `(1/s)*sqrt(...)`. That is harmless: both are a single correctly rounded scaling by a power of two.
- **Result:** 319 of 2405 cases mismatch gfortran:
  - 74 of 185 in the class where small and medium components are comparable (`smallmed`, 1e-155 against 3e-154): this is the combine slip;
  - the rest are fast-path order and classification differences.

## Oracle

`bench/dznrm2-opt/variants/v0-reference.js` is **NOT bit-identical** to gfortran DZNRM2. It mismatches in 75 of 2405 cases: 74 `smallmed` and 1 `nearthr`, all in the small-plus-medium combine.

- Example: n = 1, a single component of each kind; v0 gives 2.855181428824819e-154 and gfortran 2.8551814288248188e-154.
- v0 has the same `ymax*sqrt(1+r²)` combine as the shipped fallback, so the bench's bit-identity check of the fallback against v0 could not catch it.
- Every other branch of v0 (big, small only, medium only, NaN/Inf) matches.
- **Fix both:** v0 and base.js should use dnrm2's combine (`scl = 1; sumsq = ymax*ymax*(1 + (ymin/ymax)*(ymin/ymax)); return scl*sqrt(sumsq)`). Under CONVENTIONS P5 this verified defect, confined to one module, should be fixed with a regression case rather than only ticketed. It needs a Fortran fixture case with one component of about 1e-155 and one of about 3e-154.

## Prototype

`bench/audit-0133/dznrm2/proto.js`:

- **Fast path.** While every component is medium (`v*v in [2^-1022, 2^972]`, the same exact test as dnrm2) or exactly zero, the reference touches only amed. So the fast path is one chain, `s = s + re0² + im0² + re1² + ...`, running over 4 complex elements (8 squares) per group with one combined check. It returns `sqrt(s)`.
- **Fallback.** Any other component hands over to the reference Blue loop (proto1.js `blue`). The loop resumes at that complex element with `amed = s`, which is exact, and it uses the **reference's** combine.

**Bit-identity: 0 of 2405 cases mismatch** (proto and proto1). The case matrix is the same as dnrm2's:

- n in 0..33, 64, 129 and 1000.
- Strides 1, 2, -1, 3 and -2, in complex elements.
- The same 13 data classes, applied to both components. They include `smallmed`, which separates the two combine formulas.

## Indicative timing

Measured on a noisy machine, median of 5 interleaved processes, µs per call, uniform data. `node .../dznrm2/bench.mjs <current|proto|proto1|ref> <n> [stride]`.

| n | stride | current | proto | ref (v0) | proto/current | current/ref | proto/ref |
|---|---|---|---|---|---|---|---|
| 8 | 1 | 0.0330 | 0.0374 | 0.0465 | 1.13 | 0.71 | 0.80 |
| 32 | 1 | 0.0553 | 0.0747 | 0.1082 | 1.35 | 0.51 | 0.69 |
| 128 | 1 | 0.1397 | 0.2124 | 0.3608 | 1.52 | 0.39 | 0.59 |
| 512 | 1 | 0.4689 | 0.7670 | 1.3715 | 1.64 | 0.34 | 0.56 |
| 4096 | 1 | 3.428 | 5.735 | 11.290 | 1.67 | 0.30 | 0.51 |
| 512 | 2 | 0.500 | 0.763 | 1.370 | 1.53 | 0.37 | 0.56 |
| 4096 | 2 | 3.735 | 5.946 | 11.191 | 1.59 | 0.33 | 0.53 |

- **The large-size cost is about 1.6-1.7x. It cannot be removed while staying exact.**
  - The prototype runs at the latency of one floating-point add per component, about 0.7 ns. That is 2 adds per complex element, so 2n dependent adds.
  - The current code is throughput-bound: four chains, plus the overhead of reinterpreting complex storage.
- **The prototype is still about 2x faster than the reference loop.**

## Recommendation

**Convert with caveats, and fix the combine slip regardless.**

1. **Combine slip.** Fix the fallback combine in base.js and in v0-reference.js, with a Fortran regression case. This is a real reference mismatch even in the shipped "bit-identical" fallback, and it needs a `Fixed` changelog entry. Effort: under 1 hour.
2. **Fast path.** Replace the four-accumulator fast path with proto.js's exact chain. It costs 1.6x at large n and is bounded by the latency of the add, so no further optimization can recover it.
   - The same argument as for dnrm2 applies. dznrm2 is O(n) and sits beside O(n·m) zgemv/zgerc work in zlarfg-based reductions, and the gain is a bit-exact oracle for all of them.
   - The DIFFERENCES.md should state the floor explicitly.
   - Effort: about 1 hour.

## Impact

- **Direct callers (18):** zgeev, zgeevx, zgebal, zgeqp3, zgsvj0, zgsvj1, ztrsna, ztgsna, zunbdb1-5, zlaqps, zlaqp2, zlarfg, zlarfgp, zlaein.
- **Through zlarfg (24):** zgeqr2, zgelq2, zgeql2, zgerq2, zgehd2, zlahr2, zgebd2, zlabrd, zhetd2, zlatrd, zhptrd, zlahqr, zlaqr2, zlaqr3, zlaqr5, zlatrz, zgeqrt2/3, zgelqt3, ztpqrt2, ztplqt2, zlapll, zlaqps, zlaqp2. Their drivers (zgeqrf, zgehrd, zhetrd, zgebrd, zhseqr, zgeev, ...) sit above them.
- **Tests that cite 0133 on paths through dznrm2:**
  - zgsvj0 `test/test.strided.js:103` (normwise);
  - zstein `test/test.strided.js:94` (normwise);
  - zlaqps `test/test.strided.js:303` (it blames zgemm, but zlaqps also calls dznrm2 directly).
  - All of these also depend on reordered zgemv/zgemm, so converting dznrm2 alone drops no tolerance.
- **Combine slip:** no test found that exercises it. The fixtures' inputs are all medium.
