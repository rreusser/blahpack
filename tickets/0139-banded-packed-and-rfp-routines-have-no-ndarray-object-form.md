---
id: 0139
title: Banded, packed and RFP routines have no ndarray-object form
status: open
area: wrappers
opened: 2026-12-04
---

## Problem

`bin/gen-ndarray.mjs` gives no ndarray-object form (CONVENTIONS S15, ticket
0111) to any routine with a `banded` or `packed` argument or an RFP-format one,
because the array's shape is not the matrix's shape. That decision (2026-11-27,
ticket 0111) was "for now". The result: no banded or packed solver, factorization
or BLAS kernel (`dgbsv`, `dpbtrf`, `dspmv`, `dtpsv`, `dpftrf`, …) can be called
with ndarrays. Their callers still pass `N`, every stride and offset, and the
workspace by hand.

Full-storage symmetric, Hermitian, triangular and tridiagonal routines already
have a form: the ndarray is the N×N matrix with `uplo` naming the triangle, or
the `d`/`e` vectors. The missing ones fit the same model if the ndarray holds
the *storage* rather than pretending to be the matrix. That is the treatment the
"Hard cases" table in `docs/ndarray-layer.md` proposes:

- **Banded:** `AB` is a (kl+ku+1)×N ndarray (or (k+1)×N for symmetric/triangular
  band). `kl`/`ku` (`k`) stay explicit arguments because they cannot be read
  from `LDAB`. `N` comes from `AB.shape[1]`, and the form checks
  `AB.shape[0] ≥ kl+ku+1` (factorizations such as `dgbtrf` need `2*kl+ku+1`).
- **Packed:** `AP` is a 1-D ndarray. `N` is solved from its length N(N+1)/2,
  and a length that is not a triangular number throws. `uplo` stays.
- **RFP:** the same as packed, plus `transr`.

The ndarray form saves less here than for full storage: the caller still lays
out band or packed storage. It still removes `N`, the strides, the offsets and
the workspace from the call, and makes the three APIs uniform across the
library. A tagged object (`{ kind: 'banded', kl, ku, data }`) would invent a
type stdlib does not use; stdlib's own packed kernels take `AP` as a plain
vector with `uplo`.

ARPACK's reverse-communication `state` (4 routines) is a different problem
(hand-written or no form, per `docs/ndarray-layer.md`) and is not this ticket.

## Evidence

- `bin/gen-ndarray.mjs:252` skips every `banded`/`packed` role and
  `format === 'rfp'`.
- `node bin/gen-ndarray.mjs --report` (2026-12-04): 103 routines skipped for a
  packed argument (RFP included), 63 for a banded one. Counted over
  `spec/*.json`: 63 routines have a `banded` param, 89 a `packed` one, 16 an
  RFP one. Some will hit another `--report` reason once this one is lifted.
- `zlascl` is excluded under ticket 0135 because its band `type`s read `A` as
  band storage that its `[M, N]` spec shape does not describe. Band shapes in
  the spec would bear on it too.

## Reproduce

```bash
node bin/gen-ndarray.mjs --report 2>&1 | grep -E 'packed|banded'
ls lib/blas/dgbmv/lib/ndarray.js lib/blas/dspmv/lib/ndarray.js lib/lapack/dpftrf/lib/ndarray.js
```
