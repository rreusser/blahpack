---
id: 0175
title: The index probe never reaches the code that indexes with dlaqr2/dlaqr3 KTOP or dlarrv DOL/DOU below their range
status: open
area: harness
opened: 2026-12-12
---

## Problem

bin/index-probe.mjs (ticket 0173) checks a scalar index's base partly by calling the routine with the value just past the end of its declared range and requiring it to leave its storage. For KTOP of dlaqr2, dlaqr3, zlaqr2 and zlaqr3, and DOL/DOU of dlarrv and zlarrv, it cannot: none of the modules' recorded test calls reaches the code that indexes with them, so those ends are listed in `NOT_TIGHT` (test/harness/index-probe.js) as coverage gaps. A routine that read one of them 1-based at the low end would pass this part of the probe. The in-range probe (KTOP = 0, DOL = 0, which must stay inside the storage) still runs.

## Evidence

- dlaqr3.f:322, 380, 647: KTOP bounds the deflation window `JW = MIN(NW, KBOT-KTOP+1)` and, without WANTT, the rows `LTOP = KTOP .. KWTOP-1` updated above it. With KTOP one below its range these index row 0 only when NW > KBOT-KTOP+1 or the window starts below KTOP. No recorded call (48 for dlaqr2, 13 for dlaqr3) does.
- dlarrv.f:547-552, 649-654: in the partial-computation branches (not DOL = 1 and DOU = M), `J = DOL - 1` and `NEWFTT = DOL - 1` name columns of Z. No recorded call with DOL moved to 0 reaches them.

## Reproduce

```bash
grep -n "coverage gap" test/harness/index-probe.js
```
