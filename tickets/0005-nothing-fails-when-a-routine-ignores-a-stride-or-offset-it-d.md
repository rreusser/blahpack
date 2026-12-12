---
id: 0005
title: Nothing fails when a routine ignores a stride or offset it declares
status: resolved
area: conformance
opened: 2026-11-18
resolved: 2026-12-12
---

## Problem

An ignored stride or offset is a silent wrong answer for any caller that passes a non-default value. The `workspace-addressing-honored` lint rule enforces this for workspace arguments only. For matrices, vectors and packed arrays, the only guard is the harness's layout fuzzing, which covers a minority of routines. With `noUnusedParameters`, `tsc` reports 82 unread `base.js` parameters. Most are workspace strides ignored by design (unit-stride workspaces), and that noise hides the real ones.

## Evidence

- `zlaqr5` ignores `strideS` and reads the shifts at unit stride.
- `ztgsna` ignores `strideVL1`/`strideVR1`.
- Past instances, found only by the harness:
  - LEARNINGS.md #21: `zlatps` ignored `strideAP`;
  - LEARNINGS.md #26: `zpptri` ignored the packed stride;
  - LEARNINGS.md #47: `ztgevc` ignored `offsetWork`/`strideWork`.
- Unread locals include `dtrevc` `allv`, possibly a missing branch.

## Reproduce

```bash
node -e 'const b=require("./tsconfig.json");Object.assign(b.compilerOptions,JSON.parse(process.argv[1]));require("fs").writeFileSync("tsconfig.probe.json",JSON.stringify(b))' '{"noUnusedParameters":true,"noUnusedLocals":true}' && npx tsc -p tsconfig.probe.json | grep -vE 'stride(Work|IWork|Iwork|RWork|Bwork)'; rm -f tsconfig.probe.json
```

## Resolution

Resolved on branch slop/bold-pasteur-g2n0v3. bin/layout-probe.mjs (test/harness/layout-probe.js; CI job layout-probe on changed modules, and npm run check:modules) reruns every module's recorded strided.js calls with every array at a nonzero offset, at doubled strides, stored back to front with negated strides, and with the workspaces at stride 2, in storage poisoned with NaN, 0 and 0.375; a run that reads or writes the poison or whose results differ from the original call's fails. Over all 902 probed modules it found and this branch fixes: zlaqr5 (strideS ignored; the ticket's case), zlanhf frobenius (strideA), ztprfs (strideAP), zhpgst and through it zhpgv/zhpgvx (strideAP/strideBP), zla_herfsx_extended (strideBERR_OUT), dla_gbamv/zla_gbamv (the reference's JX = KX reset at INCX != 1, now a documented deviation), zla_gbamv/zla_geamv (negative-stride start shifted twice), plus test bugs in dgesvx and zgels. ztgsna's strideVL1/strideVR1 had already been fixed. The tsc --noUnusedParameters sweep now lists only dlaebz E (unused by the reference too), zlatps's helper offsetAP (folded into its index) and zhgeqz offsetWork, now used: zhgeqz sets WORK(1) = N like the reference. dtrevc allv is read only by the reference's argument check. Paths no recorded call reaches stay unprobed (coverage, ticket 0069); the transposed band product of dla_gbamv/zla_gbamv is ticket 0176. LEARNINGS.md has the entry.
