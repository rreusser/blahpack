# The changelog

`CHANGELOG.md` tells someone who installs `@rreusser/blahpack` what changed
between the version they have and the one they are about to get. It is not a
record of the project's work: the git history, tickets and PRs are that. The
rules are CONVENTIONS R1–R3; this page explains them.

## The lifecycle

1. **Every PR that changes the published package adds its entry** under
   `## [Unreleased]`, in the same PR as the change. The author knows best what
   a caller will see, and the reviewer reads the entry with the diff.
2. **A release cuts the section.** `node bin/changelog.mjs release X.Y.Z`
   renames the Unreleased entries to `## [X.Y.Z] - <today>`, opens a new empty
   `## [Unreleased]`, and sets `package.json` `version`. Edit the cut section if
   entries need merging or a summary line, then commit it as its own PR.
3. Released sections are not rewritten afterwards, except to correct an entry
   that is wrong.

## What goes in

An entry for every change a user of the package could notice: by calling a
routine, importing a path, reading a type, or comparing results.

| Section | For | Example |
|---|---|---|
| `### Added` | A new routine, entry point, export path, option or form. | ``- `dgesvd`, `zgesvd`: singular value decomposition (all three forms).`` |
| `### Changed` | Existing behaviour or API that is different now: a signature, a default, a thrown error, an output convention, a dependency floor. Start a breaking change with `**Breaking:**`. | ``- **Breaking:** `dlange` takes `order` as its first argument.`` |
| `### Deprecated` | Something that still works but will be removed. | |
| `### Removed` | Something that is gone. | |
| `### Fixed` | A wrong result, crash, hang, wrong throw, or out-of-bounds read or write. | ``- `zhpmv`: with `uplo = 'lower'` and a negative `strideX`, read one element before the start of `x`.`` |
| `### Performance` | A measurable speedup or memory change that callers would care about. | ``- `dgemm`: about 2× faster for column-major inputs over 256×256.`` |

The section headings come in that order, each at most once per version, and
only when they have entries.

Things that are **user-facing**, and so get an entry:

- An off-by-one in an index, a loop bound, or a workspace size.
- A `return` or `break` in the wrong place, so part of the computation is
  skipped or repeated.
- A result that differs from the reference LAPACK, beyond rounding.
- A routine that throws when it should not, or does not throw when it should,
  or throws a different error type or message a caller might match on.
- A changed signature, parameter order, accepted string (`'upper'`, `'no-transpose'`, ...),
  default workspace size, or return value.
- A new or removed routine, export path, or published type.
- A fix to a published TypeScript type that changes what type-checks.
- A dependency or `engines` change that affects who can install it.

Things that are **not user-facing**, and get no entry, even when they are large:

- Tests, fixtures, benchmarks, examples, the validation harness.
- Lint rules, conformance checks, CI, codemods, tickets, scripts in `bin/`
  (other than a change to what the build publishes).
- Refactors that keep every result bit-identical, renamed local variables,
  comments, JSDoc wording, module READMEs, `docs/`.
- Fixing a bug introduced and fixed within the same unreleased window: the
  user never saw it, so amend or remove the earlier entry instead.

When in doubt, ask: could someone who only uses the package tell, from their
code's behaviour or its type-check, that this PR happened? If yes, write an
entry. If no, opt out (below).

## How to write an entry

- One `- ` list item per change; wrap long lines with an indented
  continuation.
- Lead with the routine(s) in backticks, then what a caller sees, in the
  present tense of the fixed behaviour or the past tense of the bug:
  ``- `dlarfb`: with `side = 'right'` and `trans = 'transpose'`, returned
  `C·H` instead of `C·Hᵀ` when `k > n`.``
- Say when it bites (which arguments, sizes, flags), so a user can tell
  whether their results were affected.
- Describe behaviour, not implementation: not "fixed the loop bound in
  `base.js`", but "ignored the last column of `A` when `N` is odd".
- No tickets, CI, lint, fixtures, harness, mutants or repository paths: they
  mean nothing to a user. `bin/changelog.mjs lint` rejects them (R3).
- One entry may cover several routines fixed the same way (``- `dgbtrf`,
  `zgbtrf`: ...``); one PR may add several entries.

## The check, and the opt-out

`node bin/changelog.mjs pr` (CI job `changelog`, in
`.github/workflows/pr-body.yml`) decides whether a PR changes the published
package from the paths it touches:

- module code: `lib/<pkg>/<routine>/lib/**` (not tests);
- shared runtime code: `lib/*.js`;
- the entry point `index.js`;
- the published build: `bin/build-{esm,dist,types}.mjs`, `types/`,
  `tsconfig.types.json`;
- `package.json` fields a consumer sees (`exports`, `dependencies`, `engines`, ...;
  not `scripts` or `devDependencies`).

If it does, the PR must add an Unreleased entry or cut a release. The check is
by path, so it also fires on changes no user can see: a comment, a JSDoc
wording fix, a bit-identical refactor in `base.js`. For those, and only those,
the PR description carries one line:

```
Changelog: none — <why no user of the package would notice>
```

The reason is required, the check prints it in the CI log next to the files it
covers, and the reviewer judges it. It is not a way to skip a user-facing
change: a reviewer who can name what a caller would see asks for an entry
instead. The check reruns when the description is edited.

Locally, before opening the PR:

```bash
node bin/changelog.mjs pr --body-file <your-pr-description.md>
```

`node bin/changelog.mjs lint` checks the file's shape and wording alone; CI
runs it on every push.
