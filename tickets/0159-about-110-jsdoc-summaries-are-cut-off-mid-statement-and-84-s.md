---
id: 0159
title: About 110 JSDoc summaries are cut off mid-statement and 84 strided.js docs have Fortran * mangled into _
status: resolved
area: docs
opened: 2026-12-08
resolved: 2026-12-08
---

## Problem

The API reference site and every generated README open each routine with the
first sentence of its JSDoc. In about 110 modules that sentence was cut off by
the translation agents and codemods, at a Fortran line wrap or at a `*` or `.`
inside a formula: `ztrsv` reads "Solve one of the systems of equations.", and
`dger` reads "Performs the rank 1 operation A := alpha.". About 84
`lib/strided.js` JSDoc bodies have Fortran `*` turned into `_` (`A__T_x = b`).
The `jsdoc-summary` check (ticket 0086) accepts all of these, because each is a
sentence that ends in a period.

## Evidence

- `lib/blas/ztrsv/lib/ztrsv.js`: "Solve one of the systems of equations."
- `lib/blas/dger/lib/dger.js`, `zgerc`, `zgeru`: "Performs the rank 1 operation A := alpha."
- `dpotrs`, `dsytrs`, `zpotrs`, `dgbsv`, `dposv`: "...system of linear equations A."
- `lib/lapack/dlapy2`: "Returns sqrt(x."
- `dsytrf`, `dsterf`, `dlansy`: a wrapped Fortran line with a period added ("...using the.").
- A wider detector (below) found, on `cf544b4c79`, 702 exported-function or
  module JSDoc blocks in 374 modules with a cut-off summary or mangled formula;
  254 modules had one in a public file (`index.js`, the wrapper or
  `strided.js`), which the docs site and README show. Of the 702, 88 had `*`
  mangled into `_`, some as the comment's own line prefix (`_   B := …`).
- A codemod had put a period at the end of each wrapped first line, so the
  sentence went on lowercase after it ("…using partial.\n* pivoting with row
  interchanges."): about 340 blocks.

## Reproduce

```bash
grep -lE "^\s*\* .*\b[A-Za-z]{1,5}(__?[A-Za-z]{1,3}){1,}\b ?(=|\+|,)" lib/*/*/lib/strided.js | wc -l
```

## Resolution

Fixed on branch `slop/cool-shamir-b0c3c5` (PR "Repair cut-off and mangled JSDoc summaries").

- `lint/lib/doc-health.cjs` `summaryProblem` (rule `jsdoc-summary`, and the
  docs site's health report) now rejects a summary that ends on a function
  word or `alpha`, has unbalanced brackets, ends at an ellipsis or "i.e.",
  names an operation without its formula, continues after its period, or is a
  strict prefix of the reference Purpose that goes on into a formula; and a
  description with Fortran `*` mangled into `_`. Fixtures in
  `lint/rules/jsdoc-summary/fixtures/`.
- `bin/codemod-spec/summaries.cjs` repairs in place first (drops the stray
  period, turns mangled `_` back into Unicode math), then falls back to the
  curated one-liner. `bin/gen-descriptions.js` gained overrides for briefs that
  were themselves cut off (`dorgql`, `dopgtr`, `dlapy2`, ...) and names
  same-precision routines (`dgeqlf`, not `sgeqlf`).
- Every summary the codemod wrote was reviewed; a few were written by hand
  (`zunhr_col`, `zunmql`, `zupmtr`, `zgghrd`, `dlagtm`, `zlagtm`).
- READMEs, `ndarray.js` summaries and the curated `docs/repl.txt` lines were
  regenerated. The detector reports zero offenders across the corpus.
