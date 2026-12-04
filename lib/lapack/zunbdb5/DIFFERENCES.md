# zunbdb5: differences from the reference

## The basis search zeroes and sets `X1` and `X2` with their strides

When the projection of `X` collapses to zero, the reference searches the
standard basis vectors. It builds each one with unit-stride indexing:

```fortran
DO J = 1, M1
   X1(J) = ZERO
END DO
X1(I) = ONE
```

and then passes `X1, INCX1` to `ZUNBDB6` and `DZNRM2`, which read it with
`INCX1`. With `INCX1 = 1` the two agree. With `INCX1 > 1` the reference
zeroes and sets the wrong elements: `ZUNBDB6` projects a vector made of the
caller's old values, and the elements between the strided ones are
overwritten. The same holds for `X2` and `INCX2`. The reference's own callers
(`ZUNBDB1`–`ZUNBDB4`) always pass unit increments, so it never shows
there. It is still present in LAPACK 3.12.1 and on the reference's master
branch (checked 2026-12-04).

`base.js` zeroes and sets the elements at `offsetX1 + i*strideX1` (and
likewise for `X2`). That gives the reference's result whenever the reference
is right (unit strides) and stays correct for any stride. That matters here,
because this port's callers pass a non-unit stride for row-major storage.

Regression test: `test/test.strided.js`, "the basis search honors
strideX1/strideX2", which runs the zero-`X` basis search at stride 2 with
sentinels between the elements. Found while adding the ticket-0136 boundary
fixtures.
