---
id: 0173
title: Nothing checks that a scalar index's spec base matches what base.js does
status: open
area: specs
opened: 2026-12-11
---

## Problem

A scalar index argument's base (ILO, IHI, KTOP, J1, IFST, ...) is declared once, in `spec/<routine>.json` (1, the reference's, unless a `spec/overrides/` entry sets `base: 0`). The wrapper validation, the generated docs and `bin/twin-index-base.mjs` all trust that declaration. Nothing compares it with what `base.js` actually does with the value, so a spec can say 1-based while the code indexes 0-based. Then a caller who follows the docs is off by one, and the twin check passes because the wrong spec happens to agree with the twin.

## Evidence

- ztgex2: the spec said J1 was 1-based (the default), but base.js indexed with it directly, as 0-based. Found by hand while fixing ticket 0097.
- dlaqr5: the spec and main-form JSDoc said KTOP, KBOT, ILOZ and IHIZ were 1-based, but base.js added 1 to each on entry, so all were 0-based. Found by the ticket 0094 part-07 agent.
- dtgex2's `j1` was documented "1 <= J1 <= N" in one form while the code was 0-based (ticket 0097 evidence).

All three are fixed (ticket 0097); there is no check that would have caught them.

## Reproduce

No command finds this class today. A check could call each routine that takes a scalar index at the boundary of its declared range (`ihi = N`, `ilo = 1` for a 1-based index; `N - 1`, `0` for a 0-based one) on poisoned storage (test/harness, unused slots NaN) and fail when the result reads outside the matrix or differs from the same call shifted by one.
