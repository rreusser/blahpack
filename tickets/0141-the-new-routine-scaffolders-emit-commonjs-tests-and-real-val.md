---
id: 0141
title: The new-routine scaffolders emit CommonJS tests and real-valued examples for complex routines
status: open
area: scaffolding
opened: 2026-12-04
---

## Problem

Every module is ESM, and complex routines take `Complex128Array`, but the scaffolders a new routine starts from produce CommonJS tests and real-valued examples. Each translator rewrites the output by hand, which is the repeated manual work CLAUDE.md calls a tooling bug.

## Evidence

Reported by the agents that created dgemmtr, zgemmtr and dlarf1f during the LAPACK 3.12.1 migration (ticket 0137):
- `bin/gen_test.py` prints `var test = require( 'node:test' );` and other `require` calls (lines 61-63); the test files are ESM (`import test from 'node:test';`).
- `bin/scaffold.py` imports `Float64Array` into the generated examples and benchmarks unconditionally (lines 707, 735), and `bin/init_routine.py` fills real scalars and `Float64Array` buffers for a z-prefix routine, so the zgemmtr scaffold had to be rewritten to `Complex128Array` and `Complex128` scalars.
- The scaffolded `docs/types/index.d.ts` names the offset-form method `ndarray` where the module exports `strided` (see also ticket 0037 for the d.ts signatures).

## Reproduce

```bash
sed -n 58,64p bin/gen_test.py; sed -n 705,708p bin/scaffold.py
```

## Direction

Emit ESM from `gen_test.py`; choose array and scalar types in `scaffold.py` and `init_routine.py` from the routine's prefix (or from `data/fortran-signatures.json`), as `bin/signature.py` already does.
