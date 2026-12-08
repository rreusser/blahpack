# dnrm2: ticket 0133 audit

Scratch: `bench/audit-0133/dnrm2/`. Repo untouched. Files:

- proto.js (recommended)
- proto1.js (simple form, and the shared `blue` fallback)
- proto2.js (unrolled by 4)
- check.mjs, bench.mjs
- drv.F90 and fnrm2 (the Fortran driver)

## Reference order

dnrm2.f90 (3.12.1) uses Blue's algorithm.

- **Constants:** tsml = 2^-511, tbig = 2^486, ssml = 2^537, sbig = 2^-538.
- **Main loop**, over i = 1..n left to right (for INCX < 0 it starts at the last element):
  - `ax = |x|`.
  - If `ax > tbig`: `abig = abig + (ax*sbig)**2` and notbig = false.
  - Else if `ax < tsml`: `asml = asml + (ax*ssml)**2`, only while notbig.
  - Else: `amed = amed + ax**2`.
  - Each accumulator is one strictly sequential chain.
- **Combine:**
  - If abig > 0, fold in amed (`abig + (amed*sbig)*sbig`); the result is `(1/sbig)*sqrt(abig)`.
  - Else, if asml > 0 and amed > 0: `ymax**2*(1+(ymin/ymax)**2)` of `sqrt(amed)` and `sqrt(asml)/ssml`, with scl = 1.
  - Else, if only asml > 0: `(1/ssml)*sqrt(asml)`.
  - Else: `1*sqrt(amed)`.
- There is a single code path for all INCX.

## Where the shipped kernel departs

`lib/blas/dnrm2/lib/base.js`:

- **Fast path** (lines 56-93): **departs**. It accumulates the squares in four interleaved accumulators (s0..s3; the tail goes into s0) and returns `sqrt((s0+s1)+(s2+s3))` when that sum is in (1e-140, 1e140). This differs from the reference in two ways:
  1. **The order** within amed (the one-ulp differences in tickets 0120 and 0121).
  2. **Classification.** Elements with |x| < 2^-511 are added unscaled, where the reference puts them in asml and combines it separately. So small-plus-medium inputs (the `smallmix` class: 53 of 185 cases) differ for a reason other than amed's order.
- **Fallback** (lines 96-147): a verbatim Blue loop, **identical** to the reference.
- **Result:** 197 of 2405 cases mismatch gfortran. Most are 1-ulp differences in uniform data; the rest are the classification differences.

## Oracle

`bench/dnrm2-opt/variants/v0-reference.js` is **bit-identical** to gfortran DNRM2 (`-O2 -ffp-contract=off -march=armv8-a`): 0 of 2405 cases mismatch. The cases cover all of Blue's branches, including mixed big/small/medium, threshold edges, NaN/Inf and subnormals.

## Prototype

**Can the reference order be had cheaply?** Only up to the latency of one dependent add per element. amed is a single sequential chain of rounded additions. Its result depends on every intermediate rounding, so no exact reassociation exists, and any bit-exact implementation is bounded by the latency of one add per element.

What the prototype keeps cheap:

- **One chain.** While every element is "medium" or exactly zero, the reference only touches amed. So the fast path is a single chain, `s = s + x*x`, and its result is `sqrt(s)`, which is exactly the reference's `1*sqrt(amed)`.
  - Adding +0 for a zero element is exact, and the reference also leaves amed unchanged for it (the zero goes to asml as 0).
- **Exact classification test** on the square: `|v| in [2^-511, 2^486]` ⇔ `v*v in [2^-1022, 2^972]`. The squares of the boundary values are exact, and the largest double below 2^-511 squares to 2^-1022 - 2^-1074. I checked ±2000 ulps around both thresholds with 0 misclassifications. The fast path also accepts `v === 0`.
- **Fallback:** the first group that holds an element that is neither medium nor zero (tiny, big, Inf or NaN) hands over to the reference Blue loop.
  - The loop resumes at that group with `amed = s`. This is exact, because every earlier element touched only amed; a zero adds 0 to asml.
  - Nothing is recomputed. The loop is the same as v0, with an optional start index.
- **Unrolled by 8:** `s = s + q0 + q1 + ... + q7`, which is still left to right, with one combined range check per group. Unrolling removes the loop and branch overhead, and the chain then runs at the latency of the floating-point add: about 0.77 ns per element at n = 4096, roughly 3 cycles.
  - The simple one-at-a-time loop (proto1.js) is 1.9x slower at n = 512.
  - Unrolling by 4 (proto2.js) is 1.15x slower.

**Bit-identity: 0 of 2405 cases mismatch**, for proto, proto1 and proto2 alike. The case matrix (`node check.mjs dnrm2`):

- n in 0..33, 64, 129 and 1000.
- Strides 1, 2, -1, 3 and -2.
- 13 data classes: uniform, mixed (1e±20), wide (1e±300), 40% ±0, all tiny, all big, small+medium mix, big+medium mix, threshold edges (2^-511·(1-2^-53), 2^486·(1+2^-52), 2^-537.5, ...), near-threshold, 10% NaN/±Inf, comparable small and medium (1e-155 against 3e-154), and all subnormal.

## Indicative timing

Measured on a noisy machine, median of 5 interleaved processes, µs per call, uniform data in [-1, 1]. `node .../dnrm2/bench.mjs <current|proto|ref|proto1|proto2> <n> [stride]`.

| n | stride | current | proto | ref (v0) | proto/current | current/ref | proto/ref |
|---|---|---|---|---|---|---|---|
| 8 | 1 | 0.0087 | 0.0117 | 0.0220 | 1.35 | 0.40 | 0.53 |
| 32 | 1 | 0.0189 | 0.0362 | 0.0710 | 1.92 | 0.27 | 0.51 |
| 128 | 1 | 0.0580 | 0.1182 | 0.3045 | 2.04 | 0.19 | 0.39 |
| 512 | 1 | 0.2101 | 0.4368 | 1.1498 | 2.08 | 0.18 | 0.38 |
| 4096 | 1 | 1.572 | 3.408 | 9.135 | 2.17 | 0.17 | 0.37 |
| 512 | 2 | 0.338 | 0.442 | 1.150 | 1.31 | 0.29 | 0.38 |
| 4096 | 2 | 2.576 | 3.415 | 9.096 | 1.33 | 0.28 | 0.38 |

- **The large-size cost is about 2.1-2.2x at stride 1 and 1.3x strided. It cannot be removed while staying exact.**
  - The current code runs four independent chains, so it is bound by the throughput of the add and multiply units.
  - Any bit-exact code is bound by the latency of one serial add per element; the prototype is already at that floor.
- **The prototype is still 2.6x faster than the reference loop v0.**
- **Inputs that are not all medium** hand over to the reference loop from the first such element, so they cost about the reference's speed from that point on.
  - Current is faster on inputs with a few tiny (< 2^-511) entries among medium ones, because it adds them unscaled, which is not the reference's result. Measured at n = 4096 (µs, current / proto / ref):

    | input | current | proto | ref |
    |---|---|---|---|
    | one tiny entry, last | 1.6 | 3.6 | 10.0 |
    | one tiny entry, in the middle | 1.6 | 4.2 | 9.8 |
    | all tiny but one | 1.6 | 6.9 | 10.5 |

  - Inputs that are genuinely out of range (all tiny or huge) cost about the same in proto and current. Current wastes a full pass first; proto wastes at most one group of 8.

## Recommendation

**Convert with caveats.** Replace the four-accumulator fast path with the exact single-chain fast path in proto.js:

- **Result:** bit-identical on every input, including NaN/Inf and every Blue branch, which also removes the classification difference.
- **Cost:** dnrm2 becomes 2x slower than today for large unit-stride vectors (still 2.6x faster than the reference).
- **Why the cost is acceptable here:**
  - dnrm2 is O(n) and is called once per Householder reflector (dlarfg), next to O(n·m) dgemv/dger work. So the end-to-end LAPACK cost is negligible.
  - In exchange, every dlarfg-based reduction gets a bit-exact oracle again (tickets 0120 and 0121).
- **Caveat to document:** the policy says a penalty that persists for large problems "means the implementation needs more work". Here no further work can remove it (the latency of the sequential sum is the floor), so the DIFFERENCES.md should say that explicitly.
- **Not recommended:** an opt-in "fast" mode that keeps the old path. It would bring back a second tier.
- **Estimated effort:** about 1 hour. Rewrite base.js from proto.js, switch DIFFERENCES.md to bit-identical, and change bench/dnrm2-opt/check.mjs to require bit identity.

## Impact

- **Direct callers (24):** dgebal, dgeevx, dgeev, dgeqp3, dgsvj0, dgsvj1, dlaein, dlaqps, dlaqp2, dlarfg, dlarfgp, dorbdb1-5, dstein, dtgsna, dtrsna, zstein, and the ARPACK modules dgetv0, dsaitr, dsaup2, dseupd.
- **Through dlarfg (25 more):** dgeqr2, dgelq2, dgeql2, dgerq2, dgehd2, dlahr2, dgebd2, dlabrd, dsytd2, dlatrd, dsptrd, dlahqr, dlaqr2, dlaqr5, dhgeqz, dlaexc, dlatrz, dgeqrt2/3, dgelqt3, dtpqrt2, dtplqt2, dlapll, dlaqps, dlaqp2. Their drivers (dgeqrf, dgehrd, dsytrd, dgebrd, dhseqr, dgeev, ...) sit above them.
- **Tests that exist because of this kernel:**
  - **dlaqr4** `test/test.strided.js:~777`: the 80x80 multishift case compares the spectrum sorted, because dnrm2's fast path flips a near-tied deflation (ticket 0121). With the exact dnrm2 it can compare the unsorted order again.
  - **dgehrd** `test/test.strided.js:50` (normwise, tickets 0120/0133): its graded 8x8 case matches gfortran bit for bit with the reference-order dnrm2 (ticket 0120). The blocked cases also need dlahr2's dtrmv, dgemv and dgemm.
  - **dlaein** `test/test.js:68`, **dstein** `test/test.strided.js:110`, **dlahr2** `test/test.strided.js:26`, and **dtpqrt2** `test/test.strided.js:238` are normwise and cite 0133. Each also depends on other reordered kernels (dgemv, dtrmv, dtrsv).
  - test/harness/LEARNINGS.md entries at lines ~3140 and ~3205 cite this kernel.
- **Most impactful:** of the four kernels audited here, dnrm2 is the first difference found when bisecting dgehrd (ticket 0120) and the 80x80 dlaqr4 case (ticket 0121).
