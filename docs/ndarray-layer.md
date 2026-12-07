# ndarray-Object Layer and Piecemeal Distribution

**Status.** The package is published (0.1.0, 2026-12-04); Observable's `npm:`
import and jsDelivr load routines from it (ticket 0112, resolved). The
ndarray-object layer is a proposal; nothing of it is built (ticket 0111). The
migration plan below orders the work.
Ticket 0114 tracks the per-routine bundle floor. Measurements were taken on
2026-11-27 with esbuild (minified, ESM, gzipped) against `@stdlib/*` 0.3.3.

## Why

The library follows stdlib's split: `base` packages hold the numerics behind
inconvenient strided interfaces, and convenience layers sit on top. Today
every public entry point still takes raw storage:

| Layer | File | Takes |
| --- | --- | --- |
| kernel | `base.js` | data, strides, offsets, dimensions, workspace; no validation |
| offset form | `strided.js` (exposed as `routine.strided`) | same parameters as `base.js`, validated (S3) |
| BLAS form | `<routine>.js` | `order`, leading dimensions, `null` workspace (D1, D5c) |

zggbal's `strided.js` takes 21 positional arguments. Its ndarray-object form
needs 3: `zggbal( job, A, B )`.

## Naming and layout (decided 2026-11-27)

The raw interface stays the default, and the ndarray-object form is opt-in.
Banded, packed and RFP storage, and ARPACK's reverse-communication state,
are arrays whose shape is not the matrix's shape. An ndarray describes them
poorly, so a default that took ndarrays could not be uniform across
routines. Of 917 routines, 740 take only full-storage matrices and vectors
(symmetric, Hermitian and triangular included: the ndarray is the square
matrix and `uplo` names the triangle). The other 177 get no ndarray form for
now.

```js
import zggev from '@rreusser/blahpack/lapack/zggev';          // layout form: order, LDA, WORK = null allocates
zggev.strided( … );                                             // offset form: data, strides, offsets
import zggevNd from '@rreusser/blahpack/lapack/zggev/ndarray'; // ndarray objects (740 routines)
```

Source layout after the migration:

```
lib/lapack/zggev/
  lib/index.js       default export: the layout form, with .strided attached
  lib/zggev.js       layout form (order, leading dimensions)
  lib/strided.js     offset form (was ndarray.js)
  lib/base.js        kernel; never public
  lib/ndarray.js     ndarray-object form, where it fits (generated: bin/gen-ndarray.mjs)
dist/lapack/zggev.js, dist/lapack/zggev/ndarray.js   browser builds of the same subpaths
```

`base.js` is never a public entry point. stdlib names the offset form
`.ndarray`; here that name would collide with the ndarray-object subpath, so
the offset form becomes `.strided` (ticket 0126).

## Migration plan

One PR per step, each with green CI before the next. The mechanical renames
come first, so the ndarray-object generator writes into the final layout and
names. The package is unpublished, so no step keeps compatibility aliases.

| # | Step | Ticket |
| --- | --- | --- |
| 1 | Fold `main.js` into `index.js` in every module; update F1/F3, conformance, lint and the scaffold (done: `bin/codemod-fold-main.mjs`) | ticket 0124 |
| 2 | Export ARPACK (done; conformance now covers it too, ticket 0043) | ticket 0123 |
| 3 | Drop the `base` level from every module path, so modules live at `lib/<pkg>/<routine>` (done: `bin/codemod-flatten.mjs`, rerunnable; CI runs its `--check`) | ticket 0125 |
| 4 | Rename the offset form: `ndarray.js` to `strided.js`, `.ndarray` to `.strided`, and the tooling's name for `<routine>.js` from `strided` to `wrapper` (done: `bin/codemod-strided.mjs`, rerunnable; CI runs its `--check`) | ticket 0126 |
| 5a | Move each layout wrapper's `null`-workspace allocation into a shared `lib/workspace.js`, so every entry point that accepts `null` sizes workspace the same way (done: `bin/codemod-workspace-helper.mjs`, rerunnable; CI runs its `--check`; CONVENTIONS D5e) | ticket 0111 |
| 5b | Generate the opt-in ndarray-object form `lib/ndarray.js` from `spec/*.json`, exported at `<pkg>/<routine>/ndarray` and allocating through `lib/workspace.js` (done for 562 routines: `bin/gen-ndarray.mjs`, CONVENTIONS S15; CI runs its `--check`; `node bin/gen-ndarray.mjs --report` says why each other routine has none; four excluded, ticket 0135) | ticket 0111 |
| 6 | Publish this package and verify the `npm:` import in Observable, including the best-guess CDN layout (done: 0.1.0; the `npm:` subpath imports and the raw `dist/` URL load) | ticket 0112 |
| — | Any time: inline option checks to cut about 17 KB from each browser bundle | ticket 0114 |

The sections below were written while the ndarray-object form was proposed
as the default. Their rules still apply to the opt-in form.

## API rules

These are written as candidate CONVENTIONS rules. They would get an ID family
and enforcers when adopted.

1. **Drop what an ndarray carries.** Parameters with spec roles `dim`, `ld`,
   `inc` and `lwork`, every stride and offset, and `order` disappear. The
   wrapper reads `data`, `shape`, `strides` and `offset` from each argument.
2. **Infer dimensions from shapes.** Each `dim` is bound by the first array
   whose spec `rows`/`cols`/`length` expression names it. Every later array
   is checked against that binding: `RangeError` on mismatch, `TypeError` on
   wrong dtype or rank. Dimensions that no shape determines stay explicit
   (see Hard cases).
3. **Validate structurally, not by class.** Accept anything ndarray-like
   (`{ dtype, data, shape, strides, offset, order }`), so stdlib ndarrays,
   views and plain objects all work. The dtype must match the spec exactly;
   no silent conversion or copying.
4. **In-place semantics stay.** `intent: in`/`inout` arrays are passed
   through and overwritten as in LAPACK.
5. **Allocate pure outputs.** `intent: out` arrays (scaling vectors, `IPIV`,
   eigenvalues, `TAU`) are allocated when absent. A caller may supply them in
   an `out` options object to reuse storage.
6. **Return every result, and nothing else** (CONVENTIONS S15, ruled
   2026-12-07, ticket 0154). The result object holds `info`, the scalar
   outputs, and every array that holds a documented result on exit, keyed by
   spec name, whether Fortran allocated it (`out`) or reused an input for it
   (`inout`). `out` versus `inout` is where Fortran keeps a result, not
   whether it is one:

   | Routine | Result |
   | --- | --- |
   | `dgesv` | `{ info, A, IPIV, B }` (L and U in `A`, X in `B`) |
   | `dsyev`, `jobz = 'compute-vectors'` | `{ info, A, w }` (eigenvectors in `A`) |
   | `dsyev`, `jobz = 'no-vectors'` | `{ info, w }` (`A` is destroyed) |
   | `dgesvd`, `jobu = 'overwrite'` | `{ info, A, s, U, VT }` (U in `A`; `U` has 0 rows) |
   | `dgeev` | `{ info, WR, WI, VL, VR }` (`A` "has been overwritten") |

   An array the reference leaves unspecified on exit ("destroyed", "has been
   overwritten" with nothing said about what with) is scratch: it has no
   public use, so it is never returned. Where that depends on the flags, the
   key is present exactly when the flags make the array a result, and typed
   optional. An `out` array the flags leave unreferenced is still returned,
   with zero rows: it holds nothing, not garbage. A routine that returns one
   of its arrays (`daxpy`'s `y`) returns that ndarray when it is the only
   result array, and the object otherwise (`drot`, `dswap`: `{ x, y }`).

   The strided and layout forms keep the reference's shape (S1, S10, S11):
   this rule is the only place results are regrouped. Names stay the spec's
   (`B`, not `X`); semantic names or trimmed views (`dgels`'s solution as
   the first N rows of `B`) would be per-routine result shapes, which S10
   rules out.
7. **Return scalars in the same object.** Scalar outputs and `info` come back
   together, e.g. `{ info, ilo, ihi, lscale, rscale }`. A positive `info` is
   returned, not thrown: it is data (singular pivot, convergence failure
   count). Negative `info` cannot occur because the offset form validates first.
8. **Allocate workspace internally.** Use the size the `<routine>.js` `null`
   branch already computes (D5c, W6), then call `strided.js` so the workspace
   guard (W3) still runs.
9. **Options are unchanged.** Option strings stay positional, with the same
   vocabulary as the other two forms (N8).

Two existing conventions make this zero-copy. Complex strides and offsets are
counted in complex elements (C1), as stdlib's complex128 ndarrays count them,
and public index arrays are 0-based (S12).

### Sketch (zggbal)

This is what a generator would emit from `spec/zggbal.json`. A hand-written
version of it gave bit-identical `ilo`, `ihi`, `lscale` and `rscale` to a
direct strided call for a column-major ndarray and for a strided, offset,
row-major slice view of a larger matrix. The overwritten `A` and `B` were not
compared.

```js
function zggbal( job, A, B, out = {} ) {
	assertComplex128Matrix( A, 'A' );               // dtype + rank (rule 3)
	assertComplex128Matrix( B, 'B' );
	const N = A.shape[ 0 ];                         // binds N (rule 2)
	assertShape( A, [ N, N ], 'A' );
	assertShape( B, [ N, N ], 'B' );
	const lscale = out.lscale ?? float64Vector( N ); // rule 5
	const rscale = out.rscale ?? float64Vector( N );
	assertShape( lscale, [ N ], 'lscale' );
	assertShape( rscale, [ N ], 'rscale' );
	const ilo = new Int32Array( 1 );
	const ihi = new Int32Array( 1 );
	const WORK = new Float64Array( Math.max( 1, 6 * N ) ); // rule 8
	const info = zggbalStrided( job, N, // lib/lapack/zggbal/lib/strided.js
		A.data, A.strides[ 0 ], A.strides[ 1 ], A.offset,
		B.data, B.strides[ 0 ], B.strides[ 1 ], B.offset,
		ilo, ihi,
		lscale.data, lscale.strides[ 0 ], lscale.offset,
		rscale.data, rscale.strides[ 0 ], rscale.offset,
		WORK, 1, 0 );
	return { info, A, B, ilo: ilo[ 0 ], ihi: ihi[ 0 ], lscale, rscale }; // rules 6–7
}
```

The sketch predates rule 6's present form: the generated `zggbal` returns
`{ info, ilo, ihi, lscale, rscale }` until ticket 0154 lands, without the
balanced `A` and `B`.

## Generating it

Writing the layer by hand would repeat the same work across 900+ modules, so
it should be generated from the spec (CLAUDE.md, "Automation-First"). The spec
already has everything rules 1–9 need: each parameter's `role`, `dtype` and
`intent`, and its `rows`/`cols`/`length` in JS terms. The `null`-workspace
size rules live in each module's `lib/workspace.js` (step 5a), which the
layout wrapper calls and the ndarray form will call too. A `bin/gen-ndarray.js`
would emit `lib/<pkg>/<routine>/` with the stdlib file set (F1), plus
`package.json` exports.

### Hard cases

The spec roles say where shapes alone are not enough (counts are parameters
over `spec/*.json`):

| Case | Count | Treatment |
| --- | --- | --- |
| `banded` storage | 103 | `kl`/`ku` cannot be read from `LDAB`; they stay explicit arguments. The matrix argument is the band-storage ndarray. |
| `packed` / RFP storage | 123 | `N` is solved from the length `N(N+1)/2`; `uplo` (and `transr`) stay. |
| Output count known only at run time (`dstevx`'s `M`, rank from `dgelss`) | — | Allocate the maximum, return a view sliced to the count. |
| `state` (ARPACK reverse communication) | 4 | Not wrapped mechanically; hand-written or omitted. |
| Workspace that is also a documented output (`dlasd5`, D5b) | — | Returned like an output. |
| Scalar inputs that are not dimensions (`ilo`/`ihi` into `zgghrd`, `K` in `dormqr`) | — | Stay positional; `K` is checked against `TAU`'s length. |

### Batching (later)

ndarrays of rank > 2 could be looped over their leading dimensions, as
`@stdlib/blas/ddot` does. That helps workloads with many small matrices.
It is out of scope for the first version.

### Pilot

The generator was piloted on zggbal (square, complex), dgesv (rectangular
RHS, `IPIV` output), dgeev (workspace, optional eigenvectors), dpotrf, dstevx
(run-time output count) and zggev, then run over every routine. Banded
routines get no form (above), so dgbsv is not among them.

### As built (step 5b)

- **Return keys are the spec's parameter names** (`IPIV`, `ALPHA`, `w`, `m`),
  the same names the other two forms' parameters have.
- **Outputs are allocated column-major**, with stdlib's
  `@stdlib/ndarray/base/ctor`, at the spec's shape. An output matrix whose
  leading-dimension check is guarded by flags takes its rows from that check
  (`lint/lib/spec.cjs` `outputRows`): dgesvd's `VT` is N-by-N for
  `jobvt = 'all-rows'` and min(M,N)-by-N for `'economy'`, and an output the
  flags leave unreferenced (zggev's `VL` with `jobvl = 'no-vectors'`) has 0
  rows. A supplied `out` array needs at least those rows. A run-time count
  (dstevx's `m`) is returned beside the full-size arrays rather than as a
  slice of them (ticket 0111).
- **An empty array's strides** may be 0 (stdlib gives `[ 1, 0 ]` for shape
  `[ 0, 3 ]`); the form passes non-zero ones, since `strided.js` rejects 0.
- **Validation before allocation:** `strided.js` validates; a workspace size
  computed from invalid arguments can be negative or NaN, so a failed
  allocation passes empty workspaces and `strided.js` reports the argument.
- **Types:** each parameter is typed with `@stdlib/types/ndarray`
  (`float64ndarray`, `complex128ndarray`, `int32ndarray`, `uint8ndarray`), so
  a stdlib ndarray passes with no cast and one of the wrong dtype is a type
  error (`types/callers/ndarray-forms.js`). The package publishes those
  types: `dist/types/` is emitted from the JSDoc and named by each export's
  `types` condition, and `npm run check:types` type-checks a strict consumer
  of the packed package (ticket 0134).

## Testing

Each form's generated `test/test.ndarray.js` runs `test/harness/ndarray-form.js`:
random dimensions, option strings, scalars and arrays drawn from the spec; the
form on stdlib ndarray views compared with the layout wrapper on column-major
copies (`WORK = null`). Bit for bit on padded column-major views with offsets,
to rounding on row-major ones; the form's argument checks (non-ndarray, wrong
dtype or rank, each extent one short). Calls outside a routine's contract are
recognized and not compared: the reference is rerun with other poison outside
the logical elements, and a NaN from finite inputs marks one
(test/harness/LEARNINGS.md 2026-11-28).

## Distribution

### What ships

Since 2026-11-30 the package publishes built code only, all of it under
`dist/` (the `files` whitelist, generated by `bin/gen-exports.js`):

| Part | Built by | Unpacked |
| --- | --- | --- |
| `dist/esm/`: the npm build, one minified, code-split bundle of every entry point | `bin/build-esm.mjs` | 5.6 MB code, 27.7 MB source maps (they embed the sources) |
| `dist/types/`: the declarations the entry points reach | `bin/build-types.mjs` | 5.0 MB |
| `dist/<pkg>/<routine>.js` and `dist/_stdlib.js`: per-routine browser files | `bin/build-dist.mjs` | 23.7 MB |

The tarball is 13.2 MB (62 MB unpacked, 11,943 files). Each export's
`default` is its `dist/esm/` file, so the code a Node or bundler user runs
inlines the stdlib code it uses, and `dependencies` is only `@stdlib/types`
(for the declarations): an install brings no other stdlib package, where
the umbrella stdlib dependencies came to 388 MB and 33 packages
(`npm run check:types` asserts it). Shared code (Complex128Array, dgemm,
dlamch, …) is in shared chunks, so it loads once however many routines a
program imports, and the barrel and a subpath give the same function.
`lib/` stays the source: tests, tools and the type check read it.

### Bundler users

The `exports` map lists every module, so a bundler already pulls in one
routine and its dependencies. Bundled from source (esbuild, minified,
gzipped; 2026-11-30, after the small stdlib modules were replaced with
`lib/util.js`, which imports nothing):

| Entry | Bundle (gz) | Before (gz) |
| --- | --- | --- |
| ddot | 0.9 KB | 4 KB |
| zggbal | 3.6 KB | 25 KB |
| dgesv | 5.1 KB | 27 KB |
| dgesvd | 23.4 KB | 45 KB |
| zgeev | 43.5 KB | 53 KB |
| root `index.js` | 588 KB | 680 KB |

The floor used to be stdlib's option asserts, which reach every typed-array
constructor (ticket 0114); a complex routine still carries stdlib's
Complex128Array, which it uses.

The package also has no `"sideEffects": false`. Each module's only side
effect is attaching `.strided` to its own function, so the flag looks safe,
but no one has checked that yet.

### Browser / CDN users

The source cannot be loaded by a browser directly. The library imports stdlib
by bare specifier (`@stdlib/...`), which a browser cannot resolve, and stdlib
on npm is CommonJS, which a browser cannot run even with an import map.
jsDelivr's `+esm` and esm.sh convert on the fly, but are untested on this
package: it is not published, and those hosts are unreachable from the
development container.

So the package ships a build, `dist/`, made by `npm run build:dist`
(`bin/build-dist.mjs`, run by `prepack`):

| File | Contents |
| --- | --- |
| `dist/_stdlib.js` | Every stdlib module the library imports (47 specifiers from 13 packages), converted to ESM and bundled once: 21.5 KB gzipped |
| `dist/<pkg>/<routine>.js` | One file per `./<pkg>/<routine>` export (902): the routine and its in-library dependencies, importing only `../../_stdlib.js` |
| `dist/THIRD_PARTY_LICENSES.txt` | The licenses and notices of the vendored stdlib packages (Apache-2.0) |

A routine costs two requests, and `_stdlib.js` is cached across routines.
Sizes, gzipped: ddot 0.6 KB, zggbal 3.2 KB, dgesv 4.8 KB, zgeev 29 KB, the
largest (zhegvx) 33.8 KB. The paths mirror the package's subpaths, so
`dist/lapack/<routine>.js` stays free for the ndarray-object layer.

Once published, a notebook imports a routine with no bundler:

```js
// Observable notebook
dgesv = ( await import( 'https://cdn.jsdelivr.net/npm/@rreusser/blahpack@1/dist/lapack/dgesv.js' ) ).default

// Observable Framework, or any ESM page
import dgesv from 'https://cdn.jsdelivr.net/npm/@rreusser/blahpack@1/dist/lapack/dgesv.js';
```

`npm run check:dist` (`bin/check-dist.mjs`, in CI) checks that:

- the files match the exports map exactly;
- no file imports anything but the runtime, and none calls `require`;
- headless Chromium loads all 902 routines with no request outside `dist/`;
- a few calls (ddot, dgesv, dsyev and dgesvd with `WORK = null`) give
  bit-identical results in the browser and in Node;
- the gzipped sizes stay under a budget (runtime, largest routine, total).

When it was added, the check was shown to fail on a leftover bare import, a
missing file, and a one-ulp change to ddot's result.

### Shared dependencies between routines

Each routine file includes its whole dependency tree once. Two routine files
loaded on the same page repeat the dependencies they share. Measured (KB
gzipped, cold load, not counting the runtime):

| Layout | dgesv alone | zgeev alone | 5 real drivers¹ | 4 complex eigen-drivers² |
| --- | --- | --- | --- | --- |
| **One file per routine (built)** | 5 | 29 | 77 | 103 |
| Same, plus one shared "core" file³ | 22 | 41 | 67 | 86 |
| One file per module | 7 | 44 | 75 | 80 |
| No repetition (the set bundled together) | 5 | 29 | 51 | 53 |

¹ dgesv, dgeev, dgesvd, dsyev, dposv. ² zgeev, zggev, zgees, zheev.
³ the 64 modules used by 40 or more routines (20 KB).

- **The cost is bounded:** at most about twice the minimum, only on pages
  that load several large drivers with overlapping dependencies. A page with
  one or two routines pays nothing.
- **A single shared core does not work.** It adds 17 KB to every
  single-routine page and still lands well above the minimum, because no one
  core fits every combination of routines.
- **One file per module repeats nothing but costs more for one routine.**
  Each small file compresses alone and nothing is optimized across files.
  zgeev would also be 67 files in an import chain 14 levels deep: about 14
  round trips on a cold load, unless each entry imports its whole closure
  directly so the browser fetches it in parallel.
- **Repeated copies are harmless.** The 16 modules with mutable top-level
  variables hold scratch values (a packing buffer, complex-division
  temporaries), not caches.

A page that loads many drivers can install from npm and bundle the set
itself, which gives the minimum. If such pages turn out to be common, the
build can also write a one-file-per-module layout from the same script.

Other options measured: esbuild code-splitting over all entries produced 642
chunks and 29 (zggbal) to 91 (zgeev) requests per routine, which is too
fragmented to serve.

### The ndarray layer in `dist/`

The ndarray layer must stay browser-bundleable. `@stdlib/ndarray/zeros`
fails to bundle for the browser (it requires Node's `buffer`), and
`@stdlib/ndarray/ctor` is 34 KB alone. The layer should build its returned
ndarrays with `@stdlib/ndarray/base/ctor` (17 KB, largely shared with the
runtime) or return plain ndarray-like objects.

## Open questions

1. Naming: `lib/lapack/<routine>` (proposed) or another path.
2. Should rule 7 offer a throwing variant for positive `info`, or leave that
   to callers?
3. Should a reused-workspace hook (`out.work`) exist, or is internal
   allocation the whole contract for this layer?
4. Ticket 0114: keep stdlib's option asserts for conformance, or inline
   whitelists for size?
5. Ship `dist/` in the main package (built; nearly triples the npm download)
   or as a separate browser package?
