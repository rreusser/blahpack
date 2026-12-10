---
id: 0167
title: The X9 check cannot see a floating-point MAX/MIN that no test reaches or that is written as a comparison
status: resolved
area: conformance
opened: 2026-12-09
resolved: 2026-12-10
---

## Problem

CONVENTIONS X9 (a floating-point MAX/MIN is `maxnum`/`minnum`) is enforced by `bin/minmax-sites.mjs`, which records at run time the `Math.max`/`Math.min` calls the module's tests make and fails one that receives a non-integer. It cannot see two kinds of violation:

- a `Math.max`/`Math.min` call on floating-point values that no test reaches (typically a scaling or tiny-denominator branch, such as the SAFE1 branch of the `*rfs` backward error);
- a Fortran MAX/MIN translated as a comparison (`if ( x > s ) { s = x; }`, `( a > b ) ? a : b`), which never calls `Math.max` at all. When the accumulator starts from the first element, such a comparison keeps a NaN that the reference drops (the `dpoequ` bug below).

So a new or edited translation can break X9 with every gate green. Ticket 0058's sweep closed these by auditing each routine by hand against the Fortran; nothing keeps them closed.

## Evidence

- 2026-12-09 (ticket 0058, branches nan-minmax-0058b and nan-minmax-0058c): the hand audit found about 90 unreached or comparison-form sites in the 92 modules of 0058b and the remaining sites in 73 more routines in 0058c, among them six reference disagreements the gate had passed: `dpoequ`/`zpoequ`/`dpbequ`/`zpbequ`/`dppequ`/`zppequ`, `dlasyf`/`zlasyf`, `dlas2`, `dlaln2`, `dgbsvx`/`zgbsvx`.
- A static count of each routine's floating-point MAX/MIN in the Fortran (from a parse of the reference) against its `maxnum(`/`minnum(` calls found the 73; it is a heuristic (one JS loop can stand for several Fortran statements), with 11 routines still short and each explained in ticket 0058's resolution.

## Reproduce

```bash
# Passes with a float site written as a comparison, or unreached by any test:
node bin/minmax-sites.mjs dpoequ --check
```

Possible enforcement: a static rule that maps each floating-point MAX/MIN in the parsed Fortran (data/fortran-signatures.json carries the parse) to a `maxnum`/`minnum` call in the JS, with recorded exceptions for the explained shortfalls; or a coverage requirement that every `Math.max`/`Math.min` line in base.js is reached by a test (then the runtime check sees it).

## Resolution

New gate ci:minmax-static (bin/minmax-static.mjs --check, CONVENTIONS X9): for every routine it counts the reference's floating-point MAX/MIN operations (types from the declarations; k arguments count k-1; nested calls counted) and the maxnum/minnum calls in lib/base.js, and fails a routine whose JS count is short, MAX and MIN apart. That covers both blind spots of the runtime check: a site written as a comparison and a Math.max/min no test reaches (shown by reverting dpoequ's maxnum to a comparison, and its minnum to Math.min: both fail). On the current corpus it flags exactly the 11 routines ticket 0058's audit explained; they are recorded with their counts and reasons in test/minmax-static.reviewed.json, and an entry goes stale when either count changes. Where the JS has more calls than the Fortran (13 routines), a comparison could hide behind the extra: an audit mapped every Fortran site in those 13 to a maxnum/minnum (the extras are inlined statement functions, the label-150 copies in the *latrs family, split complex divisions, JS-only helpers), and found one real bug, not X9 but NaN-related: dlaqtr inlined DLANGE('M',N,1,B) as a maxnum loop, which skips a NaN where DLANGE returns it and the outer MAX drops B; fixed with a reference test (battery case nanb1). A scan for other inlined DLANxx/ZLANxx('M') calls found only zheevr's ZLANSY -> zlanhe substitution, ticket 0168. Classifier unit tests in bin/lib/minmax-static.test.mjs; docs/nan-minmax.md updated.
