# Worked examples

A worked example teaches how to *use* a routine meaningfully, not just how to
call it. It poses one concrete problem with a checkable answer, solves it
through the ndarray API, and says in a few sentences what the outputs mean. It
appears in the module README and on the routine's reference page after the API
documentation (signatures, status codes, notes), just before the plain `Examples`.

Pilots: [`dgesv`](../lib/lapack/dgesv/docs/worked-example.md),
[`dstev`](../lib/lapack/dstev/docs/worked-example.md),
[`dggev`](../lib/lapack/dggev/docs/worked-example.md).

## Where it lives and how it is checked

- Source: `lib/<pkg>/<routine>/docs/worked-example.md`, written by hand.
  `bin/docs/extract.js` reads it; `bin/docs/readme.js` and the site render it
  (`## Worked example`, after the API docs and notes). Regenerate the README after
  editing: `node bin/docs/readme.js lib/<pkg>/<routine>`.
- Its ```` ```js ```` blocks, in order, form **one** ES module that
  `npm run docs:worked` (`bin/docs/run-examples.js --worked`) runs in CI. Later
  blocks can use earlier variables. Every claim is checked, and an example
  that makes no claim fails.
- Claims use the `run-examples.js` annotations: `// returns <value>` after a
  statement, and `// name => <value>` for a variable (including names
  destructured from a result). Values may be nested arrays
  (`[ [ 1 ], [ -2 ] ]`, as `ndarray2array` returns); `~0.26795` means "equal
  to the digits shown". Exact-looking values pass within a relative 1e-12, so
  write an exact `0`, never `~0` (which accepts anything below 0.5). Complex
  values are written `1-2i`, `~0.70711+0.70711i` or `3i` (`~` covers both
  parts) and match the `Complex128` that `ndarray2array` and `.get()` return.
  A complex result with a zero imaginary part is still written as complex
  (`~0.8165+0i`): a real-looking value does not match it.

## Format

1. **One sentence: what the routine computes**, in math ($AX = B$, $Tz = \lambda z$).
2. **`**Example: <problem>.**`** A problem a reader recognizes (fitting a curve,
   a vibrating string, an oscillator), with the matrices shown in KaTeX
   (`$…$` inline, `$$` on their own lines for display; GitHub and the site
   both render them). Prefer problems whose answer is known in closed form,
   so the output can be checked by eye.
3. **Code through the ndarray API** (`@rreusser/blahpack/<pkg>/<routine>/ndarray`).
   Build inputs with `@stdlib/ndarray-array` and read results with
   `@stdlib/ndarray-to-array` or `.get( i, j )`; say once which packages these
   are, with links. Use the standalone package names a reader would install:
   the runner maps them onto the installed `@stdlib/ndarray` namespace, and
   runs this package's imports from `lib/`, so no build is needed.
   For a complex routine, build each input from an interleaved
   `Complex128Array` (`@stdlib/array-complex128`) with a `shape`:
   `array( new Complex128Array( [ re, im, … ] ), { 'shape': [ M, N ] } )`. Do not
   pass nested `Complex128` values to `array()`: they need an unsafe cast,
   which silently yields zeros.
   Fall back to the layout API only when the routine has no `lib/ndarray.js`
   (banded, packed, reverse communication), and say so.
4. **A short paragraph on reading the output**: what is overwritten, how
   results are packed (conjugate pairs, $(\alpha, \beta)$, sign freedom), what
   a positive `info` means.
5. **One line pointing onward**: the companion routine (factor once with
   `dgetrf`, then reuse it via `dgetrs`), the specialized alternative (`dsygv`
   for SPD $B$), or the selected-eigenvalue variant. Link other modules
   relative to the module directory (`[`dgetrs`](../dgetrs)`,
   `[`ddot`](../../blas/ddot)`); the site rewrites those links to its pages.

Keep it short: the main path only, with no tour of `trans`/`uplo`/`job`
variants. Write it once, for the representative routine of a family. The
other precisions, and the banded and packed forms, link to it rather than
repeating it.

## Short form (Tier 2)

Simple kernels, mostly BLAS, and the less central LAPACK routines get a
short worked example in the same file and with the same checking:

1. **One sentence** saying what the routine computes, in math
   ($y \leftarrow \alpha x + y$, $\lVert x \rVert_2$).
2. **A plain example is fine.** Do not invent a physical scenario for a
   simple kernel: `ddot` of two small vectors, with the sum written out, is
   enough. Show a use only when it is the routine's natural purpose, in a
   sentence or two: the residual  - Ax$ (`dgemv`), a Gram matrix (`dsyrk`),
   overflow-safe length (`dnrm2`), zeroing an entry (`drotg`).
3. **One code block** of about 5–15 lines, with checked claims.
4. **One or two sentences** on the output (what is overwritten, what is
   returned) and an onward link if there is an obvious one.

No `**Example: …**` heading is needed if the use fits in the first
paragraph. Mention `@stdlib/ndarray-array` and `@stdlib/ndarray-to-array`
with links once, as the long form does. When a routine has no ndarray form,
call the default export (the layout API: `order`, then leading dimensions and
strides) with plain typed arrays, and say in a clause that it has no ndarray
form.

## Candidates

Tier 1, a full worked example:

| Routine | Problem |
|---|---|
| `dgesv` ✓ | parabola through three points |
| `dposv` ✓ | SPD system: spring network or normal equations |
| `dgtsv` ✓ | 1D Poisson / steady heat, $-u'' = f$ |
| `dptsv` ✓ | cubic-spline second derivatives |
| `dgels` ✓ | least-squares polynomial fit |
| `dgetrf` ✓ | $PA = LU$; determinant from the diagonal and pivot sign |
| `dpotrf` ✓ | $A = LL^\mathsf{T}$: SPD test, correlated Gaussian samples |
| `dgeqrf` + `dorgqr` ✓ | orthonormal basis of a column set |
| `dgecon` ✓ | Hilbert matrix condition number |
| `dsyev` ✓ | principal axes of a covariance matrix |
| `dstev` ✓ | string modes / discrete Laplacian |
| `dsygv` ✓ | mass–spring modes, $Kx = \omega^2 Mx$ |
| `dgeev` ✓ | Markov chain stationary distribution; rotation's conjugate pair |
| `dggev` ✓ | damped oscillator; massless limit, $\beta = 0$ |
| `dgees` ✓ | Schur form $A = QTQ^\mathsf{T}$ |
| `dgesvd` ✓ | low-rank approximation; numerical rank |
| `dsband`, `dsaupd`/`dseupd` | a few eigenvalues of a large sparse operator (layout API; the reverse-communication loop) |
| `zgesv` ✓ | AC circuit with complex impedances |
| `zheev` ✓ | Hermitian 2×2 (spin Hamiltonian) |

Tier 2, the short form above: `ddot` ✓, `daxpy` ✓,
`dscal` ✓, `dnrm2` ✓, `idamax` ✓, `dasum` ✓, `drotg`/`drot` ✓, `dgemv` ✓, `dgemm` ✓,
`dtrsv` ✓, `dtrsm` ✓, `dsyrk` ✓, `dger` ✓, `dsyevx`/`dsyevr` ✓, `dgeqp3` ✓, `dgelss` ✓,
`dpstrf` ✓, `dtrsyl` ✓, `dgetri`/`dpotri` ✓, `dlange` ✓, `dlamch` ✓, `dgesvx`/`dposvx` ✓.

Not candidates: the auxiliary `dla*`/`zla*` routines, the unblocked `*2`
variants, internals (`dlaed*`, `dlaqp*`, the ARPACK `dsaitr`/`dsapps`/…),
balancing and reduction steps, most `dorm*`/`dorg*`/`zung*`, and `*rfs`/`*equ`.
