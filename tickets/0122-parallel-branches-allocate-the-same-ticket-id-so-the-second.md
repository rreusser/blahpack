---
id: 0122
title: Parallel branches allocate the same ticket id, so the second merge fails CI or breaks main
status: open
area: tickets
opened: 2026-11-27
---

## Problem

`bin/tickets.js new` takes the next id as one more than the highest id in the local tree. Two branches that each open a ticket pick the same id. Each PR passes `tickets.js check` on its own. Whichever merges second either fails CI, if CI runs against the updated main, or puts two tickets with the same id on main, which then fails the check for every later PR.

## Evidence

Three collisions in one session, 2026-11-27:
- PRs #61 and #62 both added a 0110 and both merged. main then failed `tickets.js check`, and PR #63 renumbered the stdlib ticket to 0114.
- PR #61's own 0109 collided with main's AAA 0109 and was renumbered to 0110 before merging.
- PR #65's 0117–0120 collided with main's notebook 0117; they were renumbered to 0118–0121.
- PR #67's 0118–0120 (fortran-docs) collided with main's 0118–0120 (dlarrd, dgeevx/dgeev fixtures, dgehrd); they were renumbered to 0127–0129.

Each renumbering also meant updating every `ticket NNNN` reference by hand: CONVENTIONS, docs and other tickets.

2026-11-28: the class is a per-branch check of a property (unique ids) that holds only for the merged result. CI already runs `tickets.js check` on every push to main, so a collision that lands is caught at once; what was missing is catching it before the second PR lands, and making it rarer. Changes (uncommitted on `slop/gracious-dijkstra-q3yg0i`):
- `tickets.js new` allocates past every local and fetched branch (`refs/heads`, `refs/remotes`, including PR heads fetched to `refs/remotes/pr/*`), not only origin/main. It cannot see a branch that has not been pushed.
- `tickets.js collisions [<rev>...]` checks a revision's created ids against origin/main, and duplicate ids within it (the branch merged main after both took the id, which the merge-base check alone misses). On the checkout it also warns about collisions with other fetched, unmerged branches.
- `.github/workflows/tickets-main.yml`: on every push to main, runs `collisions` on each open PR head and sets a `tickets / ids vs main` commit status on it. The PR that lost the race goes red without a new push.
- `tickets.js renumber <id> [<new>]` renames the file, rewrites its id and the references this branch added; lines origin/main also has are left, since they cite main's ticket; ranges covering the id are reported.
- `bin/lib/tickets.test.mjs` (`npm run test:tools`) reproduces the scenario in temp repos: allocation past a pushed branch, PR b clean before a merges and failing after, retitle not a collision, renumber. All four fail against the previous `bin/tickets.js`.

Still open: the status is advisory. A PR can merge in the minute before the workflow runs, or while red, because GitHub does not block on a status context unless branch protection requires it, and that context is set only when main moves, so it cannot be required as is. Closing the class needs a repository setting: a merge queue (plus a `merge_group` trigger in ci.yml) or "Require branches to be up to date before merging" with Conformance required; then the existing merge-commit check runs against the real post-merge state.

## Reproduce

```bash
git log --oneline --all -- 'tickets/0110-*' | head
```

## Direction

Pick ids that can't collide, for example by reading the highest id on `origin/main` and on open PR branches at allocation time, or by reserving ids on main. Otherwise, make the PR check run against the merge with the current main and require the branch to be up to date before merging.
