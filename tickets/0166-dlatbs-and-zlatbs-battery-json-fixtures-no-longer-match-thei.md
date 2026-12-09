---
id: 0166
title: dlatbs and zlatbs battery.json fixtures no longer match their regenerated Fortran output
status: open
area: tests
opened: 2026-12-09
---

## Problem

`lib/lapack/dlatbs/test/fixtures/battery.json` and `lib/lapack/zlatbs/test/fixtures/battery.json` hold an older Fortran run of the battery: the same case names, but different random inputs (AB, x0) and so different outputs from `test/fixtures/dlatbs.jsonl` / `zlatbs.jsonl`, which were regenerated in the ticket 0121 run. The tests stay self-consistent (each case's inputs and outputs come from one run), but the fixture the tests read cannot be reproduced from the current Fortran test program, and `bin/sync-fixtures.mjs` does not cover aggregate files like `battery.json`, so nothing reports the drift.

## Evidence

- 2026-12-09 (ticket 0058 sweep): 518 of 519 dlatbs cases and 768 of 769 zlatbs cases differ from the JSONL line of the same name; e.g. dlatbs `battery_4_f1r1_UNNN` has AB(9) = -1.1419… in battery.json, -1.4038… in the JSONL. The one matching case in each is the case appended during that sweep. The dlatrs, zlatrs, dlatps and zlatps battery.json files match their JSONL exactly.
- `git log`: the JSONL changed in 013cd50189 (ticket 0121); battery.json did not.

## Reproduce

```bash
node -e "const fs=require('fs');for(const r of ['dlatbs','zlatbs','dlatrs']){const b=JSON.parse(fs.readFileSync('lib/lapack/'+r+'/test/fixtures/battery.json'));const a=Array.isArray(b)?b:(b.cases||Object.values(b));const L=new Map(fs.readFileSync('test/fixtures/'+r+'.jsonl','utf8').trim().split('\n').map(l=>{const o=JSON.parse(l);return [o.name,l];}));console.log(r,a.filter(c=>JSON.stringify(JSON.parse(L.get(c.name)))!==JSON.stringify(c)).length,'differ');}"
```
