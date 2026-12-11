---
id: 0135
title: Four routines have no ndarray form because the generic harness cannot make inputs within their contracts
status: open
area: tooling
opened: 2026-11-28
---

## Problem

`bin/gen-ndarray.mjs` gives every eligible routine an ndarray-object form,
tested by `test/harness/ndarray-form.js`, which draws random dimensions,
option strings, scalars and arrays from the spec and compares the form with
the layout wrapper. For four routines no random input is reliably within the
routine's contract, so the comparison fails on inputs the routine does not
promise to handle, not on a defect in the form. The generator therefore
excludes them (its `EXCLUDE` table cites this ticket), and they get no ndarray
form:

- `dlasd2`: `IDXQ` must sort each of the two subproblems; a random
  permutation makes the deflation read entries the reference never sets.
- `dlarrb`, `dlarrj`: bisection on random intervals and tolerances does not
  terminate (the test times out).
- `dlarrv`, `zlarrv` (2026-12-10, ticket 0105 PR): random representations,
  eigenvalue approximations and splits are out of contract, and the
  eigenvector iteration never ends; the generated test hung the full suite
  and a value-mutant worker until they were excluded.
- `zlascl`: its band `type`s read `A` as band storage of `kl`/`ku`, which the
  spec's `[M, N]` shape does not describe (`dlascl` happens to pass).

## Evidence

- Runs of every `lib/*/*/test/test.ndarray.js` while step 5b was developed:
  `dlasd2` case 4 (`nl = 1, nr = 1, sqre = 1`) gave `VT[3]` NaN in the form
  and -0.00956 in the wrapper; `dlarrb` and `dlarrj` hit the 120 s timeout;
  `zlascl` case 21 (`type = 'upper-band', kl = 1, ku = 4`) differed in `A[6]`.

## Reproduce

```bash
node bin/gen-ndarray.mjs --report | grep 'ticket 0135'
```

## Resolution

Either give the harness per-routine input constraints (a valid `IDXQ`,
bounded bisection intervals, band shapes for band types), or test these four
forms by hand; then drop them from `EXCLUDE`.
