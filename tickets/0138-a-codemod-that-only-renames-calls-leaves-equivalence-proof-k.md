---
id: 0138
title: A codemod that only renames calls leaves equivalence-proof keys stale, so each run needs the proofs re-keyed by hand
status: resolved
area: harness
opened: 2026-12-04
resolved: 2026-12-10
---

## Problem

Equivalence proofs in `test/break-mutants.equivalent.json` and `test/value-mutants.equivalent.json` are keyed on a fingerprint of the code around the mutant. That is deliberate: a proof goes stale exactly when its code changes (ticket 0093). But a mechanical rename that cannot change behaviour (`abs(` -> `Math.abs(`, `isnan` -> `Number.isNaN`, `FLOAT64_MAX` -> `Number.MAX_VALUE`) changes the fingerprint too. So after every such codemod, `--check` fails on the touched modules until someone re-keys each proof by hand and re-reads it against the new code. That is repeated manual work the tooling could do (CLAUDE.md, Automation-First), and a re-key done by hand can just as easily carry a proof onto code it no longer fits.

## Evidence

- `efe7de5bff` (2026-11-29): three break-mutant proofs (dla_gbrfsx_extended, dlarrf) re-keyed by hand after `bin/codemod-builtin-math.mjs`.
- 2026-12-04, ticket 0136: the same codemod on dlasd2, dlasd7 and dlarrr made their break-mutant keys stale (`8add8670db07` -> `0785f9401eaa`, `9231d584c038` -> `eb3bc1cc03d3`, `6b4b0134dcd2` -> `56cf050cf4b9`); re-keyed by hand again.

## Reproduce

```bash
# On a commit before a builtin-math run, apply the codemod to a module with a proof:
node bin/codemod-builtin-math.mjs dlarrr && node bin/break-mutants.mjs dlarrr --check   # stale entry
```

## Direction

Either fingerprint a normalized form in which the codemods' renames are identities (map the old names to the builtins before hashing), or have each codemod re-key the proofs of the files it rewrites, with the old and new key printed for review.

## Resolution

Both mutant gates now fingerprint with bin/lib/builtin-renames.mjs: an identifier bound to a default import of a module bin/codemod-builtin-math.mjs replaces is hashed as the builtin it becomes (abs -> Math . abs, isnan -> Number . isNaN, FLOAT64_MAX -> Number . MAX_VALUE), so the codemod no longer makes proofs stale; a property of the same name, and every other token change, still changes the key. The codemod reads the same table (one place to add a rename). Checked on the ticket's case: across commit 5216027be7 (the codemod) every break key of dlarrf (6) and dla_gbrfsx_extended (2) now survives (none did before), and the post-codemod keys are exactly the ones efe7de5bff re-keyed by hand. No module imports these modules any more (codemod-builtin-math --check), so no existing key changes. Unit tests: bin/lib/builtin-renames.test.mjs. The other codemods leave hashed tokens alone (codemod-local-util keeps local names; the path codemods touch imports and files only).
