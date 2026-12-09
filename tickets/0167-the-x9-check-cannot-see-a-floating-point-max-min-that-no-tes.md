---
id: 0167
title: The X9 check cannot see a floating-point MAX/MIN that no test reaches or that is written as a comparison
status: open
area: conformance
opened: 2026-12-09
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
