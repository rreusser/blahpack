---
id: 0111
title: There is no ndarray-object API: callers unpack data, strides, offsets, dimensions and workspace by hand
status: open
area: wrappers
opened: 2026-11-27
---

## Problem

Every public entry point takes raw storage. `ndarray.js` takes each array as
`data, stride1[, stride2], offset`; `<routine>.js` takes `order` and leading
dimensions. A caller holding stdlib ndarrays (or anything shaped like one:
`{ dtype, data, shape, strides, offset, order }`) has to unpack each one by
hand, pass every dimension separately, allocate length-1 typed arrays for
scalar outputs, and allocate the workspace. Each of those is a chance to pass a
wrong stride, offset or dimension, a mistake no static check sees (ticket
0013). It also differs from stdlib, whose top-level packages (e.g.
`@stdlib/blas/ddot`) take ndarrays and infer dimensions from shapes.

Decided (2026-11-27): the ndarray-object form is opt-in, not the default.
`import zggev from '@rreusser/blahpack/lapack/zggev'` returns the layout form
(ticket 0126); `import zggev from '@rreusser/blahpack/lapack/zggev/ndarray'`
returns the ndarray-object form. It exists only for routines whose arrays are
all full-storage matrices and vectors (740 of 917). Symmetric, Hermitian and
triangular matrices in full storage fit ndarrays: the ndarray is the square
matrix and `uplo` names the triangle. Banded (63 routines), packed (103), RFP
(23) and ARPACK reverse-communication state (4) do not: the array's shape is
not the matrix's shape. Those 177 routines get no ndarray form for now.

## Evidence

- `lib/blas/` and `lib/lapack/` contain only `base/`; no module takes an
  ndarray object.
- `lib/lapack/base/zggbal/lib/ndarray.js`: 21 positional parameters for a
  routine whose ndarray form needs 3 (`job, A, B`); `N`, 10 stride/offset
  arguments, `ilo`/`ihi` output arrays and `WORK` are all derivable or
  allocatable.
- A hand-written prototype of the ndarray-object form of zggbal (the
  sketch in `docs/ndarray-layer.md`) passes the ndarrays' `data`, `strides` and
  `offset` straight to `ndarray.js` with no copy: for both a column-major
  ndarray and a strided, offset, row-major slice view, `ilo`, `ihi`, `lscale`
  and `rscale` came out bit-identical to a direct strided call. Complex
  strides already count complex elements (CONVENTIONS C1), as stdlib's
  complex128 ndarrays do, and index arrays are already 0-based (S12).
- Spec roles that the shapes alone cannot settle (counted over `spec/*.json`
  params): `banded` 103, `packed` 123, `state` 4.

- Progress: step 5a (docs/ndarray-layer.md) moved the `null`-workspace
  allocation of 437 layout wrappers into `lib/<pkg>/<routine>/lib/workspace.js`
  (`bin/codemod-workspace-helper.mjs`; CONVENTIONS D5e), so the ndarray form
  can allocate exactly what the wrapper does. `ztgsen` is exempt: its null
  checks are nested in the `ijob`/`wantq` branches.
- Progress: step 5b generated the ndarray-object form for 562 routines
  (`bin/gen-ndarray.mjs`, CONVENTIONS S15; `--report` lists why the other 353
  have none; four are excluded under ticket 0135). Left on this ticket:
  outputs that a flag leaves unreferenced are still allocated at full size
  (zggev's `VL` with `jobvl = 'no-vectors'`); a run-time count (dstevx's `m`)
  is returned beside full-size arrays, not as views sliced to it; the module
  README and docs site do not yet document the ndarray form.

## Reproduce

```bash
ls lib/blas lib/lapack; grep -E "^function zggbal" lib/lapack/base/zggbal/lib/ndarray.js | tr ',' '\n' | wc -l
```
