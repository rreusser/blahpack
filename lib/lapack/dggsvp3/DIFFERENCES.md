# dggsvp3: Differences from the Reference Implementation

## [INDEXING] 0-based index arrays (CONVENTIONS S12)

`IWORK` is workspace here: dggsvp3 passes it to `dgeqp3` as `JPVT` and then to
`dlapmt` as the column permutation. The reference fills it with 0 ("every column
free") before each `dgeqp3` call and gets 1-based pivots back; the JS fills it with
-1 (`dgeqp3`'s "free" value) and gets 0-based pivots, which `dlapmt` takes as they
are. The contents of `IWORK` on exit are not part of the interface (the
reference documents `IWORK` as workspace only); they are the 0-based column
permutation of the second `dgeqp3` call in the first `N-L` entries.

- **Example**: for a 3-column `B` whose pivoted QR moves column 3 first, the
  reference's `dgeqp3` returns `IWORK = 3 1 2` and the JS `[2, 0, 1]`.
- `INFO` keeps the reference's meaning. The outputs `K` and `L` are counts
  (ranks), not indices, and are unchanged.
