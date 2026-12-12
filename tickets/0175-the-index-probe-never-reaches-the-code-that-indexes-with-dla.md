---
id: 0175
title: The index probe never reaches the code that indexes with dlaqr2/dlaqr3 KTOP or dlarrv DOL/DOU below their range
status: resolved
area: harness
opened: 2026-12-12
resolved: 2026-12-12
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

## Update 2026-12-12: only dlaqr3 was a coverage gap

Checked against the Fortran and by running the probe without the exemptions. dlaqr2, zlaqr2 and zlaqr3 already leave the storage at KTOP = -1 on their recorded calls, so their entries were stale. dlaqr3 did not: its update of the rows above the window (LTOP = KTOP without WANTT, dlaqr3.f:647) runs only when the window deflates, and no test call had WANTT false with deflation. For dlarrv and zlarrv the evidence above is wrong. `J = DOL - 1`, `J = DOU` and `NEWFTT` (dlarrv.f:547-552, 649-654) are reached only for an eigenvalue numbered below DOL or above DOU, and there is none when DOL = 0 (the reference's) or DOU = M + 1. So those ends cannot leave the storage under any call, and the probe never checked DOL/DOU's base at all.

## Resolution

Resolved on branch slop/bold-pasteur-g2n0v3. dlaqr3's tests gain two fixture cases with WANTT false and a deflating window (KTOP = 0 and 1), which reach the LTOP = KTOP update, so the probe's KTOP = -1 run now leaves the storage. The KTOP exemptions of dlaqr2, zlaqr2 and zlaqr3 were stale and are removed. DOL/DOU of dlarrv and zlarrv get an eigenvector oracle in test/harness/index-probe.js (vectorOracle): dol = dou = t (t = 0, M-1) must compute eigenvector t in column t of Z and nothing in columns t +/- 1. Removing either entry conversion, or making it += 2, now fails bin/index-probe.mjs (8 mutants over both routines). The DOL-below and DOU-above exemptions stay, with the true reason.
