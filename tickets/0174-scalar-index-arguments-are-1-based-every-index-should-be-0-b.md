---
id: 0174
title: Scalar index arguments are 1-based; every index should be 0-based
status: resolved
area: specs
opened: 2026-12-11
resolved: 2026-12-12
---

## Problem

Ruled by the maintainer on 2026-12-11: every index in the JS API is 0-based, with no exceptions. That covers scalar index arguments as well as the integer arrays of positions that S12 already converts.

S12 currently says the opposite for scalars: "scalar index arguments stay 1-based unless a spec override marks one `base: 0`". So a JS caller mixes bases, even within one routine: `dgebal` returns a 1-based `ilo`, while `IPIV`-style arrays everywhere are 0-based. The only stdlib precedent is `dlaswp`'s `k1`/`k2`. They are 0-based, and ours follow it. Ticket 0097 made dhgeqz, dtgex2, ztgex2 and dlaqr5 1-based to match the S12 default. Under this ruling, they and everything else go 0-based.

## Evidence

These are the scalar int32 params in `spec/*.json` that name a row, column or element. Each line gives the names, then how many routines take them:

- ILO 34, IHI 32 (dgebal, dgebak, dgehrd, dgghrd, dhgeqz, dhseqr, dlahqr, dlaqr0-4, dorghr, dormhr, the drivers, z twins)
- IL 21, IU 21 (dstebz, dlarrd, dlarre, dstemr, every `*evx`/`*evr`/`*gvx` driver)
- ILOZ 12, IHIZ 12, KTOP 8, KBOT 6 (dlahqr, dlaqr0-5, z twins)
- J1 5 (dlaexc, dlasyf_aa, dtgex2, zlasyf_aa, ztgex2)
- IFST, ILST 4: dtrexc and ztrexc take them 1-based; dtgexc and ztgexc already take them 0-based, through `base: 0` overrides.
- Internal kernels:
  - dlasq3-6: I0, N0
  - dsyswapr, zsyswapr, zheswapr: I1, I2
  - dlaed5, dlasd5: I
  - dlaneg, dlar1v, zlar1v: R, B1, BN
  - dlarrb, dlarrj: IFIRST, ILAST, TWIST
  - dlarrf: CLSTRT, CLEND
  - dlarrk: IW
  - dlarrv, zlarrv: DOU
  - dlaqz2, zlaqz1: K, ISTARTM, ISTOPM, QSTART, ZSTART
  - dstemr, zstemr: NZC
- K1, K2 (dlaswp, zlaswp) are 0-based in code. The spec classifies them `role: dim`, so no index check sees them.

The spec classifies some of these inconsistently: IHI is a `dim` in dlaqr0/dlaqr4, KBOT in dlaqr2/dlaqr3, and IHIZ in dlaqr5. The list above was found by name and reference text. The sweep must check every int32 scalar against the reference docs, not only these names.

## Decisions for the sweep

- **INFO (ruled 2026-12-11):** INFO is a status code, not an index. It keeps the reference's values and the 0 = success convention. Wherever an INFO value names a position, its docs must say that the position is 1-based. This matters most where INFO is read against 0-based ILO/IHI (dhseqr, dlahqr, dlaqr0/4, dhgeqz, dtrexc, dtgexc, dstebz, dlarrd): the docs must spell out the shift, e.g. "INFO = i (1-based): rows i through ihi (0-based) …". INFO is the only exception; every real index has none. stdlib's dgttrf returns a 0-based INFO, so a zero first pivot reads as success. That is the failure this rule avoids.
- **INFO docs gate:** the sweep adds a check that each module whose INFO names a position says "1-based" in its INFO `@returns`.
- **Counts:** M (the number of eigenvalues found) and other counts are not positions, so they stay as they are.
- **Internal kernels:** they follow the same rule as public routines. S12 already applies to "internal kernels included".

## Plan

1. **Rewrite S12:** every index, scalar or array, is 0-based, with no exceptions; INFO is a status code (above). 0-based becomes the default, so the `base: 0` overrides are dropped.
2. **Classify every scalar index in the spec**, either with a scalar `role: index` or with an `INDEX_SCALARS` table next to `INDEX_POSITIONS` in `bin/spec-gen/build.cjs`. Then the validators, the docs and `bin/twin-index-base.mjs` see all of them, K1/K2 included.
3. **Convert routines in families**, so that each caller chain changes in one PR. The families are Hessenberg QR, generalized QZ, eigenvalue ranges, MRRR internals, dqds and reordering. In each:
   - base.js converts at entry, keeping reference-shaped bodies; this is the `ilo += 1` mirror of 0097's approach.
   - Callers pass 0-based values.
   - Tests, examples and benchmarks shift to match.
   - CHANGELOG gets one Breaking entry per family.
4. **Add a lint/spec gate** that rejects any 1-based index. Ticket 0173's boundary check then verifies the code against the spec.

## Progress

**Foundation (done):**

- S12 is rewritten: every index is 0-based.
- `INDEX_SCALARS` in `bin/spec-gen/build.cjs` marks every scalar index `index: true` with `base: 0`, or `base: 1` while its routine is in `bin/spec-gen/index-base-pending.json`.
- `bin/index-base.mjs --check` runs in CI. It fails on an unclassified index-like scalar, on a stale pending entry, and on any pending entry `origin/main` doesn't have, so the list only shrinks.
- `spec-index-base` reports a pending (1-based) index whose `@param` calls it 0-based.
- READMEs list the arguments still 1-based. Each "Status codes" section says a position named by `info` is 1-based.
- The dtgexc/ztgexc overrides are gone, since 0 is now the default.

**Already 0-based in code, now recorded as such** (the spec had said 1-based, the ticket 0173 class): dlaswp/zlaswp K1/K2, dlaqz2/zlaqz1 (K, ISTARTM, ISTOPM, IHI, QSTART, ZSTART), dlaqz4 ILO/IHI, and dsyswapr/zsyswapr/zheswapr I1/I2.

**Generalized eigenvalue and reordering group (done):** dggbal, zggbal, dggbak, zggbak, dgghrd, zgghrd, dhgeqz, zhgeqz, dggevx, zggevx, dtgex2, ztgex2, dlaexc, dtrexc, ztrexc. Their callers changed to match: dgges, dggev, zgges, zggev, dtgexc, ztgexc, dlaqr2, zlaqr2, zlaqr3, dtrsen, ztrsen, dtrsna, ztrsna.
- dhgeqz, dtgex2 and ztgex2 went back to their pre-0097 code, which was already 0-based.
- The permutation entries of LSCALE/RSCALE are now 0-based too (`positions: 'permutation'`, FLOAT_POSITIONS in build.cjs). dgebal's SCALE needs the same change in the Hessenberg group.

**Hessenberg and nonsymmetric eigenvalue group (done):** dgebal, zgebal, dgebak, zgebak, dgeevx, zgeevx, dgehd2, zgehd2, dgehrd, zgehrd, dorghr, zunghr, dormhr, zunmhr, dhseqr, zhseqr, dlahqr, zlahqr, dlaqr0, zlaqr0, dlaqr2, zlaqr2, dlaqr3, zlaqr3, dlaqr4, zlaqr4, dlaqr5, zlaqr5, iparmq. Callers changed to match: dgees, dgeev, zgees, zgeev.
- dlaqr5 went back to its pre-0097 code, which was already 0-based.
- The permutation entries of dgebal's SCALE are 0-based (`positions: 'permutation'`).
- iparmq uses only IHI - ILO, so ilaenv passes N2/N3 through unchanged.

**Selected-eigenvalue group, `il`/`iu` (done):** dstebz, dlarrd, dlarre, dstemr, zstemr, dsyevx, dsyevr, dspevx, dsbevx, dstevx, dstevr, dsygvx, dspgvx, dsbgvx, zheevx, zheevr, zhpevx, zhbevx, zhegvx, zhpgvx, zhbgvx.
- dstebz and dlarrd convert at entry; the drivers, dlarre and dstemr/zstemr compare 0-based values directly (`il === 0 && iu === N - 1`) and forward `il`/`iu` unchanged.

**Last group (done):** dlasq3–dlasq6 (`i0`, `n0`, `n0in`; caller dlasq2), dlaneg (`r`), dlarrb (`ifirst`, `ilast`, `twist`; a twist outside [0, N-1] selects N-1), dlarrj, dlarrk, dlarrf, dlar1v/zlar1v (`b1`, `bn`, in/out twist `r`; -1 on input means "choose"), dlarrv/zlarrv (`dol`, `dou`), dlaed5/dlasd5 (`i`), dlasyf_aa/zlasyf_aa (`j1`; callers dsytrf_aa/zsytrf_aa). The IWORK twist slots inside dlarrv/zlarrv are workspace and keep the reference's 1-based values, converted around each dlar1v call.

**Left:** none. `node bin/index-base.mjs --check` reports all 211 scalar index arguments 0-based, and rejects any new entry in `bin/spec-gen/index-base-pending.json`.

## Reproduce

```bash
grep -n "scalar index arguments stay 1-based" CONVENTIONS.md
node bin/twin-index-base.mjs   # twins agree, but on base 1, not 0
```

## Resolution

Every scalar index argument is 0-based (the last group, the dqds and MRRR kernels, dlaed5, dlasd5 and dlasyf_aa, in branch zero-based-rest). bin/index-base.mjs --check, a CI gate, fails if a scalar index argument is 1-based: the pending list is empty and may not gain entries.
