---
id: 0154
title: ndarray forms leave out results that routines write into in/out arrays
status: open
area: wrappers
opened: 2026-12-07
---

## Problem

S15 (as ruled 2026-12-07) says an ndarray form's result object holds every
array that carries a documented result on exit, and leaves out any array whose
exit contents the reference leaves unspecified. The generator
(`bin/gen-ndarray.mjs`) still applies the earlier rule: it returns only
`intent: out` arrays, so the decision follows where Fortran happens to put a
result rather than whether it is one.

So a caller can unpack some routines' results and not others:

- `dgesv` returns `{ info, IPIV }`; the solution is in `B` and the factors in
  `A`, neither returned. `dgesvd` returns `{ info, s, U, VT }`.
- `dgeev` returns its eigenvectors (`VL`, `VR` are `out`); `dsyev` writes them
  into `A` and returns `{ info, w }`.
- `dgesvd` with `jobu = 'overwrite'` writes U into `A` and returns a zero-row
  `U`.
- Array-returning forms with two result arrays (`drot`, `dswap`, `zrot`, ...)
  return only the last.

Nothing in the spec says which in/out arrays hold scratch on exit, so the new
rule cannot be generated yet. That fact is flag-dependent: `dsyev`'s `A` holds
the eigenvectors when `jobz = 'compute-vectors'` and is destroyed otherwise;
`dgesvd`'s `A` holds U or V^T only for `'overwrite'`.

## Evidence

- 404 ndarray forms return INFO; 365 of them have in/out arrays (549 arrays),
  none of which they return.
- 14 array-returning forms have more than one result array: `dla_wwaddw`,
  `dlarzt`, `dlatrz`, `drot`, `drotm`, `dsgets`, `dswap`, `zdrot`,
  `zla_wwaddw`, `zlacrt`, `zlarzt`, `zlatrz`, `zrot`, `zswap`.
- The destroyed-on-exit pattern in `bin/reference-facts.mjs` matches 31 of the
  549 in/out arrays' `reference` text, a starting point for the scratch field:
  `dbdsqr.e dgeev.A dgeevx.A dgesvd.A dggev.A dggev.B dggevx.A dggevx.B
  dlasq1.e dpteqr.e dsteqr.e dsterf.e dstev.e dsyev.A dsyevx.A dsygv.A
  dsygvx.A` and their `z` counterparts. Several are conditional (`dsyev.A`,
  `dgesvd.A`, `dsygv.A`), so a bare match is not enough.

What is left:

1. A spec field on every non-`in` array, `scratchOnExit`: `true`, or a
   `{ fortran, js }` condition over the flags. Derived by `bin/gen_spec` from
   the reference text, with overrides (each with a reason) where the text
   defeats it; schema in `spec/schema.json`, documented in `spec/README.md`.
2. `bin/gen-ndarray.mjs` builds the result per S15: in/out arrays included,
   scratch ones left out (a conditional one is present only when its condition
   is false, and typed optional); an array-returning form with more than one
   result array returns the object instead.
3. Regenerate every form, its `test/test.ndarray.js`, `docs/types`, README, and
   `types/callers/ndarray-forms.js`; `test/harness/ndarray-form.js` compares
   the added keys too.
4. A `### Changed` CHANGELOG entry (keys added to ndarray-form results; the 14
   array-returning forms now return an object, `**Breaking:**`).

## Reproduce

```bash
grep -n "'IPIV': IPIV" -B2 lib/lapack/dgesv/lib/ndarray.js   # B and A not returned
grep -n "return {" -A3 lib/lapack/dsyev/lib/ndarray.js       # eigenvectors in A not returned
grep -c scratchOnExit spec/schema.json                        # 0: the field does not exist
```
