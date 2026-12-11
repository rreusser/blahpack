# `spec-index-base`

**Every index the spec marks `base: 0` is documented as 0-based, and every
"none" it marks `none: -1` is documented as -1 (CONVENTIONS S12).**

The JS counts every position held in an integer array from 0, where the
reference counts from 1, and writes -1 where the reference writes 0 to mean
"none" (no failure in `IFAIL`, a free column in `JPVT`). The spec records this
per parameter:

| Spec field | Set by | Meaning |
| --- | --- | --- |
| `base: 0` | `INDEX_POSITIONS` (arrays) and `INDEX_SCALARS` (scalars, `index: true`) in `bin/spec-gen/build.cjs` | 0-based where the reference is 1-based |
| `base: 1` | `INDEX_SCALARS`, for a routine listed in `bin/spec-gen/index-base-pending.json` (ticket 0174) | a scalar index not yet converted: still 1-based |
| `none: -1` | `INDEX_POSITIONS` | -1 where the reference stores 0 ("none") |
| `blocks: true` | `bin/spec-gen/build.cjs` (symmetric-indefinite `IPIV`) | a negative entry, a 2-by-2 block, is `~p`: the reference's value |

The rule reads the `@param` of each such parameter in the JSDoc of the exported
function of `base.js`, `strided.js` and `<routine>.js`, and reports:

- `missing`: the description does not say `0-based` (autofixed by appending
  `(0-based)` to a one-line description);
- `oneBased`: it says `1-based` (other than about the reference: "the
  reference's is 1-based" is fine);
- `none`: a `none: -1` parameter whose description does not mention `-1`;
- `pendingZero`: a scalar index the spec still marks `base: 1` whose
  description calls it 0-based (and never 1-based): the spec or the code is
  wrong (ticket 0173).

The README's "Known divergence from the reference implementation" entry for
these parameters is generated from the same fields (`bin/docs/extract.js`), so
the published docs and the JSDoc say the same thing.

What it does not check: that the code actually stores 0-based values. That is
each module's tests (they compare with the reference fixture minus 1) and, for
pivots, `harness:reconstruction`.
