# `jsdoc-summary`

**The JSDoc of a module's exported function (`base.js`, `strided.js`,
`<routine>.js`) opens with a complete summary sentence. So does the module
JSDoc in `lib/index.js`, when there is one.** The API reference (`bin/docs`)
uses the first sentence as the routine's summary in listings, search,
`llms.txt` and page titles.

Rejected:

- no description, or an exported function with no JSDoc;
- an `@license` tag in a function's JSDoc. Scaffolding left these in place of
  the summary; the license belongs in the file header;
- a summary that ends mid-statement: `Performs one of the matrix-matrix
  operations:.` (the formula that followed was lost in translation);
- a summary cut off by a translation codemod (ticket 0159):
  - it ends on a word no sentence ends on: "…using the.", "…of.",
    "A := alpha.";
  - its brackets do not balance: "Returns sqrt(x.";
  - it ends at an ellipsis or a stray " .": "…Q = H(k) ...";
  - it ends at "i.e." or "e.g.", where the first-sentence split stops;
  - it names an operation and leaves out its formula: "Performs one of the
    matrix-matrix operations.";
  - its sentence goes on, lowercase or with `N-by-N`, after the period: a
    codemod put a period at the end of a wrapped line;
  - it is a strict prefix of the routine's reference Purpose
    (`data/fortran-routine-docs.json`) and the Purpose goes on, in the same
    sentence, into a formula: "Solves a system of linear equations A." ←
    "DPOTRS solves a system of linear equations A*X = B …". A Purpose that goes
    on with `,` or `;` ("…, where A is N-by-N") is a clause a summary may drop;
- Fortran `*` turned into `_` by a markdown pass, anywhere in the description:
  `A__T_x = b`, `alpha_A_x`, `A _ X`, a description line that starts with
  `_` where the comment's `*` was, or `Q__T*A*P` in a code span. Names in code
  spans (`Q_out`, `V_k`) and identifiers (`DLASYF_RK`) are not flagged;
- a scaffold placeholder (`TODO`, `FIXME`, `TBD`);
- a summary that is not a sentence ending in `.`, `!` or `?`.

Not checked: a sentence that is grammatical, ends on a content word and has no
reference formula after it, but is still cut short ("…of a complex." followed
by "Hermitian matrix A." in a later paragraph).

Fix: `node bin/codemod-spec/summaries.cjs [routine ...]`. It first repairs
what it can in place (drops a period that splits a wrapped sentence, turns
mangled `_` back into Unicode math: `A__T_x` → `Aᵀ·x`), then replaces a
summary that is still cut off with the curated one-liner in
`data/descriptions.generated.json`
(`node bin/gen-descriptions.js --print <routine>`). Review what it writes. A
repaired formula is shorter than the mangled one, so check that display
formulas still line up with their neighbouring rows. The
curated text comes from LAPACK's briefs, some of which are wrong; correct
those in `OVERRIDES` in `bin/gen-descriptions.js`.

The predicate lives in [`lint/lib/doc-health.cjs`](../../lib/doc-health.cjs).
