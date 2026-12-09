program test_zbdsqr
  use test_utils
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_negative_inf
  implicit none

  double precision :: d(10), e(10), rwork(100)
  complex*16 :: vt(100), u(100), c(100)
  double precision :: vt_r(200), u_r(200), c_r(200)
  equivalence (vt, vt_r)
  equivalence (u, u_r)
  equivalence (c, c_r)
  integer :: info, n, ncvt, nru, ncc, ldvt, ldu, ldc

  ! Test 1: Upper bidiagonal 4x4, values only (no vectors)
  n = 4
  ncvt = 0
  nru = 0
  ncc = 0
  ldvt = 1
  ldu = 1
  ldc = 1
  d(1) = 4.0d0
  d(2) = 3.0d0
  d(3) = 2.0d0
  d(4) = 1.0d0
  e(1) = 1.0d0
  e(2) = 1.0d0
  e(3) = 1.0d0
  rwork = 0.0d0

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_4x4_values_only')
  call print_int('info', info)
  call print_array('d', d, n)
  call end_test()

  ! Test 2: Upper bidiagonal 3x3 with right singular vectors (VT)
  n = 3
  ncvt = 3
  nru = 0
  ncc = 0
  ldvt = 3
  ldu = 1
  ldc = 1
  d(1) = 3.0d0
  d(2) = 2.0d0
  d(3) = 1.0d0
  e(1) = 0.5d0
  e(2) = 0.5d0
  rwork = 0.0d0

  ! Initialize VT to 3x3 complex identity
  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_3x3_with_vt')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call end_test()

  ! Test 3: Upper bidiagonal 3x3 with both VT and U
  n = 3
  ncvt = 3
  nru = 3
  ncc = 0
  ldvt = 3
  ldu = 3
  ldc = 1
  d(1) = 5.0d0
  d(2) = 3.0d0
  d(3) = 1.0d0
  e(1) = 2.0d0
  e(2) = 1.0d0
  rwork = 0.0d0

  ! Initialize VT and U to complex identity
  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(5) = (1.0d0, 0.0d0)
  u(9) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_3x3_with_vt_and_u')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call end_test()

  ! Test 4: Lower bidiagonal 3x3
  n = 3
  ncvt = 0
  nru = 0
  ncc = 0
  ldvt = 1
  ldu = 1
  ldc = 1
  d(1) = 4.0d0
  d(2) = 3.0d0
  d(3) = 2.0d0
  e(1) = 1.5d0
  e(2) = 0.5d0
  rwork = 0.0d0

  call zbdsqr('L', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('lower_3x3_values_only')
  call print_int('info', info)
  call print_array('d', d, n)
  call end_test()

  ! Test 5: Lower bidiagonal 3x3 with U
  n = 3
  ncvt = 0
  nru = 3
  ncc = 0
  ldvt = 1
  ldu = 3
  ldc = 1
  d(1) = 4.0d0
  d(2) = 3.0d0
  d(3) = 2.0d0
  e(1) = 1.5d0
  e(2) = 0.5d0
  rwork = 0.0d0

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(5) = (1.0d0, 0.0d0)
  u(9) = (1.0d0, 0.0d0)

  call zbdsqr('L', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('lower_3x3_with_u')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('u', u_r, 2*n*n)
  call end_test()

  ! Test 6: N=1 edge case
  n = 1
  ncvt = 0
  nru = 0
  ncc = 0
  ldvt = 1
  ldu = 1
  ldc = 1
  d(1) = -5.0d0
  rwork = 0.0d0

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('n_1')
  call print_int('info', info)
  call print_array('d', d, n)
  call end_test()

  ! Test 7: N=0 quick return
  n = 0
  ncvt = 0
  nru = 0
  ncc = 0
  ldvt = 1
  ldu = 1
  ldc = 1

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('n_0')
  call print_int('info', info)
  call end_test()

  ! Test 8: N=2 upper bidiagonal with vectors
  n = 2
  ncvt = 2
  nru = 2
  ncc = 0
  ldvt = 2
  ldu = 2
  ldc = 1
  d(1) = 3.0d0
  d(2) = 1.0d0
  e(1) = 2.0d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(4) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(4) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_2x2_with_vectors')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call end_test()

  ! Test 9: N=1 with negative value and VT (tests zdscal path)
  n = 1
  ncvt = 2
  nru = 0
  ncc = 0
  ldvt = 1
  ldu = 1
  ldc = 1
  d(1) = -3.0d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 2.0d0)
  vt(2) = (3.0d0, 4.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('n_1_neg_with_vt')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*ncvt)
  call end_test()

  ! Test 10: Upper bidiagonal 3x3 with C matrix
  n = 3
  ncvt = 0
  nru = 0
  ncc = 2
  ldvt = 1
  ldu = 1
  ldc = 3
  d(1) = 4.0d0
  d(2) = 2.0d0
  d(3) = 1.0d0
  e(1) = 1.0d0
  e(2) = 0.5d0
  rwork = 0.0d0

  ! Initialize C to a 3x2 complex matrix
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0)
  c(2) = (0.0d0, 1.0d0)
  c(3) = (1.0d0, 1.0d0)
  c(4) = (2.0d0, 0.0d0)
  c(5) = (0.0d0, 2.0d0)
  c(6) = (2.0d0, 2.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_3x3_with_c')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('c', c_r, 2*n*ncc)
  call end_test()

  ! Test 11: Upper bidiagonal where |d(1)| < |d(n)| to trigger idir=2
  n = 4
  ncvt = 0
  nru = 0
  ncc = 0
  ldvt = 1
  ldu = 1
  ldc = 1
  d(1) = 0.5d0
  d(2) = 1.0d0
  d(3) = 2.0d0
  d(4) = 4.0d0
  e(1) = 0.1d0
  e(2) = 0.1d0
  e(3) = 0.1d0
  rwork = 0.0d0

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_4x4_idir2')
  call print_int('info', info)
  call print_array('d', d, n)
  call end_test()

  ! Test 12: Upper bidiagonal with very small off-diag to trigger zero shift
  ! Make smin/smax very small so the zero-shift path is taken
  n = 3
  ncvt = 3
  nru = 3
  ncc = 0
  ldvt = 3
  ldu = 3
  ldc = 1
  d(1) = 1.0d0
  d(2) = 1.0d-15
  d(3) = 1.0d0
  e(1) = 1.0d0
  e(2) = 1.0d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(5) = (1.0d0, 0.0d0)
  u(9) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_3x3_zero_shift')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call end_test()

  ! Test 13: Lower bidiagonal with C matrix
  n = 3
  ncvt = 0
  nru = 0
  ncc = 2
  ldvt = 1
  ldu = 1
  ldc = 3
  d(1) = 3.0d0
  d(2) = 2.0d0
  d(3) = 1.0d0
  e(1) = 0.5d0
  e(2) = 0.5d0
  rwork = 0.0d0

  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0)
  c(2) = (0.0d0, 0.0d0)
  c(3) = (0.0d0, 0.0d0)
  c(4) = (0.0d0, 0.0d0)
  c(5) = (1.0d0, 0.0d0)
  c(6) = (0.0d0, 0.0d0)

  call zbdsqr('L', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('lower_3x3_with_c')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('c', c_r, 2*n*ncc)
  call end_test()

  ! Test 14: Reverse-ordered (idir=2) with vectors
  n = 3
  ncvt = 3
  nru = 3
  ncc = 0
  ldvt = 3
  ldu = 3
  ldc = 1
  d(1) = 0.1d0
  d(2) = 0.5d0
  d(3) = 3.0d0
  e(1) = 0.2d0
  e(2) = 0.3d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(5) = (1.0d0, 0.0d0)
  u(9) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_3x3_idir2_with_vectors')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call end_test()

  ! Test 15: Negative singular values to test sign flip and VT negate
  n = 3
  ncvt = 3
  nru = 0
  ncc = 0
  ldvt = 3
  ldu = 1
  ldc = 1
  d(1) = -3.0d0
  d(2) = 2.0d0
  d(3) = -1.0d0
  e(1) = 0.5d0
  e(2) = 0.5d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_3x3_negative_d')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call end_test()

  ! Test 16: Nearly diagonal (very small off-diagonal)
  n = 4
  ncvt = 0
  nru = 0
  ncc = 0
  ldvt = 1
  ldu = 1
  ldc = 1
  d(1) = 5.0d0
  d(2) = 3.0d0
  d(3) = 2.0d0
  d(4) = 1.0d0
  e(1) = 1.0d-16
  e(2) = 1.0d-16
  e(3) = 1.0d-16
  rwork = 0.0d0

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('nearly_diagonal')
  call print_int('info', info)
  call print_array('d', d, n)
  call end_test()

  ! Test 17: Lower bidiagonal with VT and U
  n = 3
  ncvt = 3
  nru = 3
  ncc = 0
  ldvt = 3
  ldu = 3
  ldc = 1
  d(1) = 3.0d0
  d(2) = 2.0d0
  d(3) = 1.0d0
  e(1) = 0.5d0
  e(2) = 0.5d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(5) = (1.0d0, 0.0d0)
  u(9) = (1.0d0, 0.0d0)

  call zbdsqr('L', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('lower_3x3_with_vt_and_u')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call end_test()

  ! Test 18: Lower bidiagonal with VT, U, and C (triggers lower-bidiag + ncc rotation)
  n = 3
  ncvt = 3
  nru = 3
  ncc = 2
  ldvt = 3
  ldu = 3
  ldc = 3
  d(1) = 4.0d0
  d(2) = 2.0d0
  d(3) = 1.0d0
  e(1) = 1.0d0
  e(2) = 0.5d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(5) = (1.0d0, 0.0d0)
  u(9) = (1.0d0, 0.0d0)

  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0)
  c(2) = (0.0d0, 1.0d0)
  c(3) = (1.0d0, 1.0d0)
  c(4) = (2.0d0, 0.0d0)
  c(5) = (0.0d0, 2.0d0)
  c(6) = (2.0d0, 2.0d0)

  call zbdsqr('L', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('lower_3x3_all_vectors')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call print_array('c', c_r, 2*n*ncc)
  call end_test()

  ! Test 19: Upper bidiag with d=0 entry (triggers sminoa=0 path)
  n = 3
  ncvt = 3
  nru = 3
  ncc = 0
  ldvt = 3
  ldu = 3
  ldc = 1
  d(1) = 2.0d0
  d(2) = 0.0d0
  d(3) = 3.0d0
  e(1) = 1.0d0
  e(2) = 1.0d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(5) = (1.0d0, 0.0d0)
  u(9) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_3x3_zero_d')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call end_test()

  ! Test 20: Upper bidiag idir=2 zero-shift with all vectors (ncvt, nru, ncc > 0)
  ! d ascending with very small middle element triggers zero shift + idir=2
  n = 3
  ncvt = 3
  nru = 3
  ncc = 2
  ldvt = 3
  ldu = 3
  ldc = 3
  d(1) = 1.0d-15
  d(2) = 1.0d0
  d(3) = 1.0d0
  e(1) = 1.0d0
  e(2) = 1.0d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(5) = (1.0d0, 0.0d0)
  u(9) = (1.0d0, 0.0d0)

  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0)
  c(2) = (0.0d0, 1.0d0)
  c(3) = (1.0d0, 1.0d0)
  c(4) = (2.0d0, 0.0d0)
  c(5) = (0.0d0, 2.0d0)
  c(6) = (2.0d0, 2.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_3x3_zero_shift_all_vecs')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call print_array('c', c_r, 2*n*ncc)
  call end_test()

  ! Test 21: idir=2 with vectors (ascending singular values, ncvt/nru/ncc > 0)
  n = 4
  ncvt = 4
  nru = 4
  ncc = 2
  ldvt = 4
  ldu = 4
  ldc = 4
  d(1) = 0.5d0
  d(2) = 1.0d0
  d(3) = 2.0d0
  d(4) = 4.0d0
  e(1) = 0.1d0
  e(2) = 0.1d0
  e(3) = 0.1d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(6) = (1.0d0, 0.0d0)
  vt(11) = (1.0d0, 0.0d0)
  vt(16) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(6) = (1.0d0, 0.0d0)
  u(11) = (1.0d0, 0.0d0)
  u(16) = (1.0d0, 0.0d0)

  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0)
  c(2) = (0.0d0, 1.0d0)
  c(3) = (1.0d0, 1.0d0)
  c(4) = (0.5d0, 0.5d0)
  c(5) = (2.0d0, 0.0d0)
  c(6) = (0.0d0, 2.0d0)
  c(7) = (2.0d0, 2.0d0)
  c(8) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_4x4_idir2_all_vecs')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call print_array('c', c_r, 2*n*ncc)
  call end_test()

  ! Test 22: idir=1 zero-shift with all vectors
  ! Descending diagonal (d[0] > d[n-1]) makes idir=1; tiny d[1] makes smin/smax small -> zero shift
  n = 4
  ncvt = 4
  nru = 4
  ncc = 2
  ldvt = 4
  ldu = 4
  ldc = 4
  d(1) = 10.0d0
  d(2) = 1.0d-15
  d(3) = 5.0d0
  d(4) = 1.0d0
  e(1) = 0.1d0
  e(2) = 0.1d0
  e(3) = 0.1d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(6) = (1.0d0, 0.0d0)
  vt(11) = (1.0d0, 0.0d0)
  vt(16) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(6) = (1.0d0, 0.0d0)
  u(11) = (1.0d0, 0.0d0)
  u(16) = (1.0d0, 0.0d0)

  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0)
  c(2) = (0.0d0, 1.0d0)
  c(3) = (1.0d0, 1.0d0)
  c(4) = (0.5d0, 0.5d0)
  c(5) = (2.0d0, 0.0d0)
  c(6) = (0.0d0, 2.0d0)
  c(7) = (2.0d0, 2.0d0)
  c(8) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_4x4_idir1_zero_shift_all_vecs')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call print_array('c', c_r, 2*n*ncc)
  call end_test()

  ! Test 23: Trigger (shift/sll)^2 < eps for the near-zero shift
  ! Large sll relative to shift, with ascending diagonal and small off-diagonal
  n = 3
  ncvt = 3
  nru = 3
  ncc = 0
  ldvt = 3
  ldu = 3
  ldc = 1
  d(1) = 1.0d8
  d(2) = 1.0d0
  d(3) = 1.0d0
  e(1) = 0.5d0
  e(2) = 0.5d0
  rwork = 0.0d0

  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  u = (0.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(5) = (1.0d0, 0.0d0)
  u(9) = (1.0d0, 0.0d0)

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_3x3_near_zero_shift')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call print_array('u', u_r, 2*n*n)
  call end_test()

  ! Test 24: N=1 with D(1) = -0 (LAPACK 3.12.1 resets -0 to +0)
  n = 1
  ncvt = 1
  nru = 0
  ncc = 0
  ldvt = 1
  ldu = 1
  ldc = 1
  d(1) = sign( 0.0d0, -1.0d0 )
  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 2.0d0)
  rwork = 0.0d0

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('n_1_negzero')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2)
  call end_test()

  ! Test 25: 2x2 upper, D(2) = -0 and E(1) = 0, with VT (QR path, -0 reaches the sign step)
  n = 2
  ncvt = 2
  nru = 0
  ncc = 0
  ldvt = 2
  ldu = 1
  ldc = 1
  d(1) = 2.0d0
  d(2) = sign( 0.0d0, -1.0d0 )
  e(1) = 0.0d0
  vt = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(4) = (1.0d0, 0.0d0)
  rwork = 0.0d0

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('upper_2x2_negzero_with_vt')
  call print_int('info', info)
  call print_array('d', d, n)
  call print_array('vt', vt_r, 2*n*n)
  call end_test()

  ! Iteration limit (ticket 0052): E(1) = 0 splits off D(1); the NaN in D(2) keeps the block
  ! below from converging. D(1) keeps its sign, nothing is sorted. NaN prints as 0, flagged in *_nan.
  n = 4
  ncvt = 4
  nru = 4
  ncc = 0
  ldvt = 4
  ldu = 4
  ldc = 1
  d(1:4) = (/ -1.5d0, ieee_value( 0.0d0, ieee_quiet_nan ), 0.5d0, 1.5d0 /)
  e(1:3) = (/ 0.0d0, 0.5d0, 0.5d0 /)
  vt = (0.0d0, 0.0d0)
  u = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(6) = (1.0d0, 0.0d0)
  vt(11) = (1.0d0, 0.0d0)
  vt(16) = (1.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(6) = (1.0d0, 0.0d0)
  u(11) = (1.0d0, 0.0d0)
  u(16) = (1.0d0, 0.0d0)
  rwork = 0.0d0

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('iteration_limit_negative_split')
  call print_int('info', info)
  call print_masked('d', d, n)
  call print_masked('e', e, n-1)
  call print_masked('vt', vt_r, 2*n*n)
  call print_masked('u', u_r, 2*n*n)
  call end_test()

  ! Iteration limit, lower: E(3) = 0 splits off D(4:5), which converge to an unsorted pair.
  n = 5
  ncvt = 5
  nru = 5
  ncc = 0
  ldvt = 5
  ldu = 5
  ldc = 1
  d(1:5) = (/ -1.5d0, -0.5d0, 0.5d0, 1.5d0, 2.5d0 /)
  e(1:4) = (/ 0.5d0, ieee_value( 0.0d0, ieee_negative_inf ), 0.0d0, 0.5d0 /)
  vt = (0.0d0, 0.0d0)
  u = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(7) = (1.0d0, 0.0d0)
  vt(13) = (1.0d0, 0.0d0)
  vt(19) = (1.0d0, 0.0d0)
  vt(25) = (1.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0)
  u(7) = (1.0d0, 0.0d0)
  u(13) = (1.0d0, 0.0d0)
  u(19) = (1.0d0, 0.0d0)
  u(25) = (1.0d0, 0.0d0)
  rwork = 0.0d0

  call zbdsqr('L', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('iteration_limit_unsorted_lower')
  call print_int('info', info)
  call print_masked('d', d, n)
  call print_masked('e', e, n-1)
  call print_masked('vt', vt_r, 2*n*n)
  call print_masked('u', u_r, 2*n*n)
  call end_test()

  ! A NaN in E(2) with E(1) = 0: MAX ignores the NaN, so THRESH stays finite and E(1) splits (ticket 0058).
  n = 3
  ncvt = 3
  nru = 0
  ncc = 0
  ldvt = 3
  ldu = 1
  ldc = 1
  d(1:3) = (/ -1.0d0, 2.0d0, 3.0d0 /)
  e(1:2) = (/ 0.0d0, ieee_value( 0.0d0, ieee_quiet_nan ) /)
  vt = (0.0d0, 0.0d0)
  u = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0)
  vt(5) = (1.0d0, 0.0d0)
  vt(9) = (1.0d0, 0.0d0)

  rwork = 0.0d0

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('nan_e_split_converges')
  call print_int('info', info)
  call print_masked('d', d, n)
  call print_masked('e', e, n-1)
  call print_masked('vt', vt_r, 2*n*n)
  call end_test()

  ! N*TOL*( SMIN/SMAX ) equals MAX( EPS, HNDRTH*TOL ) = EPS exactly on the first sweep
  ! (SMAX = 1, SMIN = D(3)*( 0.5/1.5 )), so the .LE. takes the zero shift (ticket 0058).
  n = 3
  ncvt = 3
  nru = 3
  ncc = 0
  ldvt = 3
  ldu = 3
  ldc = 1
  d(1:3) = (/ 1.0d0, 1.0d0, 0.010131559020711015d0 /)
  e(1:2) = (/ 1.0d0, 1.0d0 /)
  vt = (0.0d0, 0.0d0)
  u = (0.0d0, 0.0d0)
  vt(1) = (1.0d0, 0.0d0); vt(5) = (1.0d0, 0.0d0); vt(9) = (1.0d0, 0.0d0)
  u(1) = (1.0d0, 0.0d0); u(5) = (1.0d0, 0.0d0); u(9) = (1.0d0, 0.0d0)
  rwork = 0.0d0

  call zbdsqr('U', n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, rwork, info)

  call begin_test('zero_shift_tie')
  call print_int('info', info)
  call print_masked('d', d, n)
  call print_masked('e', e, n-1)
  call print_masked('vt', vt_r, 2*n*n)
  call print_masked('u', u_r, 2*n*n)
  call end_test()

contains

  ! Prints arr with each NaN as 0, and name_nan: 1 where arr is NaN.
  subroutine print_masked(name, arr, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    double precision :: v(n)
    integer :: mask(n), i
    do i = 1, n
      mask(i) = 0
      v(i) = arr(i)
      if (arr(i) /= arr(i)) then
        mask(i) = 1
        v(i) = 0.0d0
      end if
    end do
    call print_array(name, v, n)
    call print_int_array(name // '_nan', mask, n)
  end subroutine

end program
