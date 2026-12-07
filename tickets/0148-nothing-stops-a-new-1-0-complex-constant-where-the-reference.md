---
id: 0148
title: Nothing stops a new (-1, +0) complex constant where the reference means -CONE
status: open
area: lint
opened: 2026-12-06
---

## Problem

Ticket 0147 found 70 modules that wrote the reference's `-CONE` (or `-ONE` of a complex (1, 0)) as `new Complex128( -1.0, 0.0 )`, which is (-1, +0); the reference's negation gives (-1, -0), and exact zeros then come out with the other sign. All were fixed in 06084ea887, but nothing rejects a new one: a translation of a routine that passes `-CONE` can reintroduce it, and no conformance check or lint rule compares the constant with the reference argument.

## Evidence

- Ticket 0147's resolution: 70 changed, 8 correctly left as (-1, +0) (`DCMPLX( -1 )`, an explicit `(-1.0D+0, 0.0D+0)` PARAMETER, a real -1).
- Signed-zero tests exist in only 12 of the 70 modules, so a regression in the other 58 would pass their tests.

## Reproduce

```bash
grep -rnE "new Complex128\( -1(\.0)?, 0(\.0)? \)" lib/*/*/lib/*.js
# every hit must translate an explicit (-1, 0) or a real -1, never -CONE
```

A lint rule could flag `new Complex128( -1.0, 0.0 )` (and `-1, 0`) unless an allow-comment cites the reference form, the way `no-naive-complex-modulus` handles faithful sites (ticket 0142).
