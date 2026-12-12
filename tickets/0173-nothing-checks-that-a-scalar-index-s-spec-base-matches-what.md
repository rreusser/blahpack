---
id: 0173
title: Nothing checks that a scalar index's spec base matches what base.js does
status: resolved
area: specs
opened: 2026-12-11
resolved: 2026-12-12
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

## Resolution

Resolved by bin/index-probe.mjs (test/harness/index-probe.js), a CI gate (job index-probe; also in npm run check:modules) on changed modules, changed specs, and every module when the probe or bin/spec-gen changes. On each module's recorded strided.js calls, relocated into storage poisoned with NaN, 0 and 0.375, it calls the routine with each scalar index at both ends of its declared range (it must stay inside its storage, and strided.js must accept the value) and just past the end the index bounds, through base.js (it must leave the storage). IL and IU are checked by an eigenvalue oracle: range = 'index' with il = iu = 0 or N-1 must find one eigenvalue, the one at that position with range = 'all'. Returned scalar indices must lie in their range. It would have caught every case in Evidence: with the entry conversion removed from dgehrd (ILO, IHI), dlaqr5 (KTOP, KBOT, ILOZ, IHIZ), dtrexc (IFST, ILST) and dstebz (IL, IU), or one added to or taken from ztgex2's J1 (both directions of the ztgex2 and dlaqr5 mismatches), the gate fails. All 93 modules with scalar indices pass. Per-routine ranges, ends where the reference itself stays inside, and three exemptions (iparmq, the dlaqz2/zlaqz1 bulge positions, dlarre's IL/IU) are listed with their reasons in test/harness/index-probe.js.
