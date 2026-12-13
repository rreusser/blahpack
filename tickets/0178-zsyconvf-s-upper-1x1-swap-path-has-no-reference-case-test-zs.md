---
id: 0178
title: zsyconvf's upper 1x1-swap path has no reference case: test_zsyconvf test 9b never pivots
status: open
area: tests
opened: 2026-12-13
---

## Problem

`test/fortran/test_zsyconvf.f90` test 9b (lines 227-253, cases `upper_1x1_swap_convert` and `upper_1x1_swap_revert`) is meant to cover ZSYCONVF's upper-triangle 1x1 row interchange, but ZSYTRF does not pivot on its input: `ipiv_trf` is [1, 2, 3, 4]. So convert and revert leave A and IPIV unchanged and E stays zero. No other case has a positive IPIV(k) ≠ k with `uplo = 'upper'` (`upper_swap_convert` has [1, 2, -1, -1], a 2x2 block), so that branch of the JS has no reference to compare with. The lower 1x1 swap is covered by `lower_swap_convert` ([3, 2, 4, 4]).

## Evidence

- Found while adding the fixture tests for these two cases (ticket 0048, 2026-12-13). The tests now read both cases and pass, but they exercise no swap.
- IPIV of every case in `test/fixtures/zsyconvf.jsonl`: only `lower_swap_convert` has a positive off-diagonal pivot.

## Reproduce

```bash
python3 -c "import json;[print(c['name'],c.get('ipiv_trf')) for c in map(json.loads,open('test/fixtures/zsyconvf.jsonl')) if c.get('ipiv_trf')]"
```

## Direction

Change test 9b's matrix so ZSYTRF picks a 1x1 pivot with an interchange in the upper triangle (a small diagonal entry next to a larger off-diagonal one), regenerate those lines, and check the JS against them. Check whether `test_zsyconv.f90` and the real `dsyconvf` share the gap.
