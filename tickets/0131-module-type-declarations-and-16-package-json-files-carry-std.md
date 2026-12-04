---
id: 0131
title: Module type declarations and 16 package.json files carry stdlib's license and authorship, not this project's
status: resolved
area: conventions
opened: 2026-11-27
resolved: 2026-12-03
---

## Problem

Files copied from stdlib's package template kept stdlib's license header and
authorship. Each module's source says `@license MIT`, "Copyright (c) 2026
Ricky Reusser", but its type declarations say `@license Apache-2.0`,
"Copyright (c) 2025 The Stdlib Authors". Sixteen module `package.json` files
also give stdlib's author, contributors, homepage, repository, bugs URL and
Apache-2.0 license. A reader, or a licence scanner, gets two contradictory
answers about who wrote the code and under what licence.

The project is diverging from stdlib (decided 2026-11-27): it is no longer
meant to flow into stdlib unmodified, so its files should credit this
project, as the sources already do. Derived-from notices for the reference
implementations (LAPACK, BLAS, ARPACK) stay.

## Evidence

- `docs/types/index.d.ts` and `docs/types/test.ts` of every module (915 of
  each) say `@license Apache-2.0` and "Copyright (c) 2025 The Stdlib Authors";
  none say MIT.
- `package.json` of the 13 ARPACK modules and 3 LAPACK modules: author and
  contributors "The Stdlib Authors", `license` Apache-2.0, homepage,
  repository and bugs pointing at stdlib-js/stdlib. The other 899 say MIT
  and Ricky Reusser.
- `benchmark/benchmark.js` and `benchmark.ndarray.js` of dgetv0, dsaitr,
  dsaup2, dsaupd and dsband credit The Stdlib Authors.
- Those 16 `name` fields were `@stdlib/<pkg>/base/<routine>`; the layout
  flatten (ticket 0125) recomputes every module name, which fixes them.
- `bin/scaffold.py` writes the stdlib author and Apache-2.0 license into
  generated files, so new modules repeat the problem.

## Reproduce

```bash
git grep -l "The Stdlib Authors" -- lib | sed -E 's#^lib/[a-z]+/(base/)?[^/]+/##' | sort | uniq -c
```

## Resolution

Branch `license-mit-ownership`. `node bin/codemod-license.mjs --all` rewrote
4,621 files: every license header is `@license MIT`, "Copyright (c) 2026
Ricky Reusser." and the reference package's derived-from notice. That covers
the 1,830 type declarations and 10 ARPACK benchmarks that credited The Stdlib
Authors, and about 2,700 benchmarks, examples and tests that credited this
project but under Apache-2.0. The 16 `package.json` files have the shape of
the other 899. Eight `lib/` files lost a second, redundant header; three
(`ieeeck`, `ilaenv`, `iparmq` `lib/index.js`) gained the one they lacked. The
`@license Apache-2.0.` line standing in for the summary in 70 `docs/repl.txt`
and 71 `docs/types/index.d.ts` is now the routine's JSDoc summary.

The generators (`bin/scaffold.py`, `bin/gen_examples.js`,
`bin/gen_test_ts.js`, `bin/gen_routine_js.py`) write the same header, from
`license_header()` in `scaffold.py` and `licenseHeader()` in
`bin/conformance/util.js`.

Recurrence: `node bin/codemod-license.mjs --check` is a CI step (CONVENTIONS
F4). It fails on any file the codemod would change, on any `@license` tag
other than MIT, and on any mention of The Stdlib Authors.

Kept on purpose: `bench/dgemm-opt/variants/upstream-stdlib.js` is stdlib's
own dgemm and keeps stdlib's notice; `dist/` vendors stdlib under Apache-2.0
with `THIRD_PARTY_LICENSES.txt`.
