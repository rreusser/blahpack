# dstein: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IBLOCK` and `ISPLIT` (inputs, as returned by `dstebz`) and `IFAIL` (output)
are 0-based.

- **`IBLOCK`**: the reference expects block numbers from 1 (`IBLOCK(i) = 1` if
  `W(i)` belongs to the first block). The JS expects them from 0. A negative
  value (the mark `dstebz` leaves on an eigenvalue that did not converge: `-JB`
  in the reference, the same value `~b` for the 0-based block `b` in the JS)
  matches no block, in both.
- **`ISPLIT`**: the reference expects the 1-based last row of each block; the JS
  expects the 0-based last row.
- **`IFAIL`**: the reference sets the first `M` entries to 0, then stores the
  1-based index `J` of each eigenvector that failed to converge in
  `IFAIL(1..INFO)`. The JS sets the first `M` entries to -1 (none) and stores the
  0-based index.
- **Example**: `N = 3`, block 1 = row 1, block 2 = rows 2-3 with norm 1e-300, so
  the second eigenvector does not converge (the `ifail_second_vector` fixture).
  Reference `IBLOCK = 1 2`, `ISPLIT = 1 3`, result `INFO = 1`, `IFAIL = 2 0`;
  JS `IBLOCK = [0, 1]`, `ISPLIT = [0, 2]`, result `info = 1`, `IFAIL = [1, -1]`.
  A 4x4 unsplit `T`: reference `IBLOCK = 1 1 1 1`, `ISPLIT = 4`; JS
  `IBLOCK = [0, 0, 0, 0]`, `ISPLIT = [3]`.
- `INFO` keeps the reference's meaning (the number of eigenvectors that failed).
  dstein has no scalar index arguments.
