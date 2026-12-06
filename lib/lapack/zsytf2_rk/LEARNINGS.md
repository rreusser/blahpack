# zsytf2_rk: Translation Learnings

## Translation pitfalls

- `zsytf2_rk` is structurally identical to `dsytf2_rk` except all arithmetic
  is complex. The swap loops use plain `zswap` — NOT the Hermitian
  conjugate-swap loop of `zhetf2_rk`.
- `ABSAKK = CABS1(A(k,k)) = |Re| + |Im|` (L1 norm), not the complex
  modulus. Same for `COLMAX`, `ROWMAX`, `DTEMP`.
- The SFMIN guard uses `CABS1(A(k,k)) >= SFMIN` — compare magnitude in
  the L1 norm, not the 2-norm.
- The 2x2 update keeps `D12`, `D22`, `D11`, `T` all complex, and `WK`,
  `WKM1` are complex. Follow the reference expression by expression:
  `WK = T*(D22*A(j,k) - A(j,k-1))`, then `A(i,j) - (A(i,k)/D12)*WK -
  (A(i,k-1)/D12)*WKM1` (one complex division per term) and `A(j,k) = WK/D12`.
  An earlier port folded `T/D12` into one factor first (the `zsytf2` form):
  mathematically equal, but it rounded differently in 78 of 110 battery
  cases, and with huge off-diagonals (|D12| ~ 1e300) T/D12 underflowed:
  an L entry came out 0 where the reference has 4.5e248 (ticket 0110).
- Diagonal entries of `A` remain fully complex — no imaginary-zeroing
  (that's Hermitian-only).

## Complex number handling

- `D11 = 1 / A(k,k)` uses Smith's formula for numerical stability
  (avoid overflow/underflow in the complex reciprocal). Never inline
  naive complex division `(re+im*i)/(br+bi*i) = ((re*br+im*bi) + i*(im*br-re*bi))/(br*br+bi*bi)`
  — the denominator can overflow or underflow.
- The port uses a module-local `smithDiv` helper writing to scratch
  `cdR`/`cdI` globals (one result at a time). An indexed `cmplx.divAt`
  would overwrite the source before reading it — read `zsytf2`'s
  `cDiv` pattern for the same reason.
- `zsyr` and `zscal` take a `Complex128` scalar (constructed via
  `new Complex128( re, im )`). `zsyr`'s `-D11` is passed as
  `new Complex128( -r1R, -r1I )`.

## Dependency interface surprises

- `zsyr` lives under `lib/lapack/zsyr`, not under `lib/blas/`.
- `izamax` returns a 0-based index in JS.
