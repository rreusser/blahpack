program test_ztrsm
  use test_utils
  implicit none
  complex*16 :: a(4, 4), b(4, 4), alpha
  double precision :: b_r(32)
  ! Zero-skip cases (ticket 0156):
  complex*16 :: za(5, 5), zb(5, 5), zalpha
  complex*16 :: ga(17, 17), gb(289), gfull(17, 17)
  double precision :: pinf, dnan, nz
  character(1) :: sides(2), uplos(2), transs(3), diags(2)
  character(5) :: snames(2), unames(2)
  character(60) :: cname
  integer :: is, iu, it, id, kind, mm, nn, ldg, ig, jg
  equivalence (b, b_r)
  integer :: m, n, lda, ldb

  lda = 4
  ldb = 4

  ! =====================================================================
  ! Tests 1-12: All side x uplo x trans combinations with non-unit diag
  ! Using 2x2 matrices with known values
  ! Upper triangular A: a(1,1)=(2,1), a(1,2)=(3,1), a(2,2)=(4,2)
  ! Lower triangular A: a(1,1)=(2,1), a(2,1)=(3,1), a(2,2)=(4,2)
  ! B (2x2): [(1,0),(0,1); (0,1),(1,0)]
  ! alpha = (1,0)
  ! =====================================================================

  ! Test 1: Left, Upper, No-transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_upper_notrans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 2: Left, Upper, Transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'U', 'T', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_upper_trans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 3: Left, Upper, Conj-transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'U', 'C', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_upper_conjtrans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 4: Left, Lower, No-transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'L', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_lower_notrans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 5: Left, Lower, Transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'L', 'T', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_lower_trans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 6: Left, Lower, Conj-transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'L', 'C', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_lower_conjtrans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 7: Right, Upper, No-transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_upper_notrans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 8: Right, Upper, Transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'U', 'T', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_upper_trans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 9: Right, Upper, Conj-transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'U', 'C', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_upper_conjtrans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 10: Right, Lower, No-transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'L', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_lower_notrans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 11: Right, Lower, Transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'L', 'T', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_lower_trans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 12: Right, Lower, Conj-transpose, Non-unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'L', 'C', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_lower_conjtrans_nonunit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! =====================================================================
  ! Tests 13-24: Unit diagonal versions (same as 1-12 but diag='U')
  ! =====================================================================

  ! Test 13: Left, Upper, No-transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'U', 'N', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_upper_notrans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 14: Left, Upper, Transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'U', 'T', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_upper_trans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 15: Left, Upper, Conj-transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'U', 'C', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_upper_conjtrans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 16: Left, Lower, No-transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'L', 'N', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_lower_notrans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 17: Left, Lower, Transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'L', 'T', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_lower_trans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 18: Left, Lower, Conj-transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'L', 'C', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('left_lower_conjtrans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 19: Right, Upper, No-transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'U', 'N', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_upper_notrans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 20: Right, Upper, Transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'U', 'T', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_upper_trans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 21: Right, Upper, Conj-transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'U', 'C', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_upper_conjtrans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 22: Right, Lower, No-transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'L', 'N', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_lower_notrans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 23: Right, Lower, Transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'L', 'T', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_lower_trans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 24: Right, Lower, Conj-transpose, Unit
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'L', 'C', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_lower_conjtrans_unit')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! =====================================================================
  ! Edge case tests
  ! =====================================================================

  ! Test 25: alpha = (0,0) -- should zero B
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (0.0d0, 0.0d0)
  call ztrsm('L', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('alpha_zero')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 26: complex alpha = (0,1)
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (2.0d0, 0.0d0)
  b(2,2) = (0.0d0, 2.0d0)
  alpha = (0.0d0, 1.0d0)
  call ztrsm('L', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('complex_alpha')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 27: complex alpha = (2, -1) with non-identity A
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (2.0d0, -1.0d0)
  call ztrsm('L', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('complex_alpha_nonidentity')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 28: M=0 quick return
  b = (0.0d0, 0.0d0)
  b(1,1) = (99.0d0, 99.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'U', 'N', 'N', 0, 2, alpha, a, lda, b, ldb)
  call begin_test('m_zero')
  call print_cmatrix('b', b_r, ldb, 1, 1)
  call end_test()

  ! Test 29: N=0 quick return
  b = (0.0d0, 0.0d0)
  b(1,1) = (99.0d0, 99.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'U', 'N', 'N', 2, 0, alpha, a, lda, b, ldb)
  call begin_test('n_zero')
  call print_cmatrix('b', b_r, ldb, 1, 1)
  call end_test()

  ! Test 30: 3x3 left upper no-transpose (larger matrix)
  m = 3
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(1,2) = (2.0d0, 0.0d0)
  a(1,3) = (0.0d0, 1.0d0)
  a(2,2) = (3.0d0, -1.0d0)
  a(2,3) = (1.0d0, 2.0d0)
  a(3,3) = (2.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(3,1) = (2.0d0, -1.0d0)
  b(1,2) = (-1.0d0, 1.0d0)
  b(2,2) = (3.0d0, 0.0d0)
  b(3,2) = (0.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('L', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('3x2_left_upper_notrans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 31: Right, Upper, Conj-trans with complex alpha (2,-1) -- exercises
  ! the right-side conj-trans branch with non-trivial alpha scaling
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (2.0d0, -1.0d0)
  call ztrsm('R', 'U', 'C', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_upper_conjtrans_alpha')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 32: Right, Lower, Trans with complex alpha
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (2.0d0, -1.0d0)
  call ztrsm('R', 'L', 'T', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_lower_trans_alpha')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 33: Right, Upper, No-trans, Non-unit with odd M: the reference forms
  ! TEMP = ONE/A(J,J) and multiplies B(I,J) by it for every row I, including
  ! the last row (7/3 and 7*(1/3) differ in the last bit)
  m = 3
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (3.0d0, 0.0d0)
  a(1,2) = (1.0d0, 1.0d0)
  a(2,2) = (5.0d0, 0.0d0)
  b(1,1) = (7.0d0, 5.0d0)
  b(2,1) = (7.0d0, 11.0d0)
  b(3,1) = (7.0d0, 5.0d0)
  b(1,2) = (7.0d0, 13.0d0)
  b(2,2) = (11.0d0, 7.0d0)
  b(3,2) = (13.0d0, 7.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrsm('R', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('right_upper_notrans_recip_odd_m')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()


  ! Zero skips (ticket 0156). The reference skips an update whose multiplier
  ! is zero, (0,0): IF (B(K,J).NE.ZERO) on the left with no transpose,
  ! IF (A(K,J).NE.ZERO) on the right. Every combination of side, uplo, transa
  ! and diag on a 5x5 A and B (left: M=5, N=4; right: M=4, N=5), with values
  ! assigned at run time so nothing is constant-folded. Printed as IEEE bits.
  !   nonfinite: an Inf and a NaN part in both triangles of A, zero columns of B
  !   zero_diag: finite A with (0,0) on the diagonal (non-unit only)
  !   b_inf:     finite A with zeros in both triangles, an Inf in B (non-unit only)
  !   alpha_inf: finite A, alpha = (Inf, 0) (non-unit only)
  !   diag_inf:  finite A but (Inf, 0) at A(3,3) (non-unit only)
  !   diag_ninf: finite A but (-Inf, 1) at A(2,2) (non-unit only)
  pinf = huge(1.0d0)
  pinf = pinf * 2.0d0
  dnan = pinf - pinf
  nz = -0.0d0
  sides = (/ 'L', 'R' /)
  snames = (/ 'left ', 'right' /)
  uplos = (/ 'U', 'L' /)
  unames = (/ 'upper', 'lower' /)
  transs = (/ 'N', 'T', 'C' /)
  diags = (/ 'N', 'U' /)
  do kind = 1, 6
    do is = 1, 2
      do iu = 1, 2
        do it = 1, 3
          do id = 1, 2
            if (kind > 1 .and. id == 2) cycle
            call setup_zero_skip(kind, za, zb, pinf, dnan, nz)
            if (is == 1) then
              mm = 5
              nn = 4
            else
              mm = 4
              nn = 5
            end if
            zalpha = (1.0d0, 0.0d0)
            if (id == 2) zalpha = (-2.0d0, 0.5d0)
            if (kind == 4) zalpha = dcmplx(pinf, 0.0d0)
            call ztrsm(sides(is), uplos(iu), transs(it), diags(id), mm, nn, zalpha, za, 5, zb, 5)
            select case (kind)
            case (1)
              cname = 'nonfinite_'
            case (2)
              cname = 'zero_diag_'
            case (3)
              cname = 'b_inf_'
            case (5)
              cname = 'diag_inf_'
            case (6)
              cname = 'diag_ninf_'
            case default
              cname = 'alpha_inf_'
            end select
            cname = trim(cname) // trim(snames(is)) // '_' // trim(unames(iu)) // '_' // &
              achar(iachar(transs(it)) + 32) // '_' // achar(iachar(diags(id)) + 32)
            call begin_test(trim(cname))
            call print_zbits('B', zb, 25)
            call end_test()
          end do
        end do
      end do
    end do
  end do

  ! Order-17 zero-skip cases (ticket 0156), past the tiled kernel's small-size
  ! scan: A(i,j) = v*(1, 1/2) with v = (mod(3*min+5*max, 7) - 3)/16 off the
  ! diagonal (with zeros), (2 + mod(i, 3), 1) on it. big_nonfinite: (Inf, 0)
  ! at (2,9)/(9,2) and (1, NaN) at (5,14)/(14,5); B has a zero column, a column
  ! zero from row 9 down and zeros in rows 1-2 (left: M=17, N=5 or 2, LDB=17;
  ! right: M=5, N=17, LDB=5). big_b_inf: finite A, (Inf, 0) in B(3,1).
  ! big_zero_{last,first,corner} (right only): A(i,j) = v*(1, 1/2) with
  ! v = 1/(4(i+j)) off the diagonal but one zero at (16,17)/(17,16),
  ! (1,2)/(2,1) or (1,17)/(17,1), and (Inf, 0) in row 1 of B in the two
  ! columns of that zero. big_{nonfinite,b_inf}_n1: left only, N=1.
  ! big_diag_inf / big_diag_ninf: finite A but (Inf, 0) at A(9,9) or (-Inf, 1)
  ! at A(16,16), every transa.
  do kind = 1, 11
    do is = 1, 2
      do iu = 1, 2
        do it = 1, 3
          if (kind <= 9 .and. it == 2) cycle
          if ((kind == 3 .or. kind == 4 .or. kind == 8 .or. kind == 9) .and. is == 2) cycle
          if ((kind >= 5 .and. kind <= 7) .and. is == 1) cycle
          call setup_big(kind, ga, gfull, pinf, dnan, nz)
          if (is == 1) then
            mm = 17
            nn = 5
            if (kind == 3 .or. kind == 4) nn = 2
            if (kind == 8 .or. kind == 9) nn = 1
            ldg = 17
          else
            mm = 5
            nn = 17
            ldg = 5
          end if
          gb = (0.0d0, 0.0d0)
          do jg = 1, nn
            do ig = 1, mm
              gb(ig + (jg - 1)*ldg) = gfull(ig, jg)
            end do
          end do
          call ztrsm(sides(is), uplos(iu), transs(it), 'N', mm, nn, (1.0d0, 0.0d0), ga, 17, gb, ldg)
          select case (kind)
          case (1)
            cname = 'big_nonfinite_'
          case (2)
            cname = 'big_b_inf_'
          case (3)
            cname = 'big_nonfinite_n2_'
          case (4)
            cname = 'big_b_inf_n2_'
          case (5)
            cname = 'big_zero_last_'
          case (6)
            cname = 'big_zero_first_'
          case (7)
            cname = 'big_zero_corner_'
          case (10)
            cname = 'big_diag_inf_'
          case (11)
            cname = 'big_diag_ninf_'
          case (8)
            cname = 'big_nonfinite_n1_'
          case default
            cname = 'big_b_inf_n1_'
          end select
          cname = trim(cname) // trim(snames(is)) // '_' // trim(unames(iu)) // '_' // &
            achar(iachar(transs(it)) + 32) // '_n'
          call begin_test(trim(cname))
          call print_zbits('B', gb, mm*nn)
          call end_test()
        end do
      end do
    end do
  end do

contains

  subroutine setup_zero_skip(kind, a, b, pinf, dnan, nz)
    integer, intent(in) :: kind
    complex*16, intent(out) :: a(5, 5), b(5, 5)
    double precision, intent(in) :: pinf, dnan, nz
    double precision :: br(5, 5)
    integer :: i, j
    a = (0.0d0, 0.0d0)
    a(1, 1) = (2.0d0, 1.0d0)
    a(2, 2) = (-1.0d0, 0.5d0)
    a(3, 3) = (4.0d0, -1.0d0)
    a(4, 4) = (0.5d0, 0.25d0)
    a(5, 5) = (-3.0d0, 0.0d0)
    call zsym(a, 1, 2, (0.0d0, 0.0d0))
    call zsym(a, 1, 3, (1.25d0, 0.625d0))
    call zsym(a, 1, 4, (1.5d0, 0.75d0))
    call zsym(a, 1, 5, (-2.0d0, -1.0d0))
    call zsym(a, 2, 3, (0.25d0, 0.125d0))
    call zsym(a, 2, 4, (0.0d0, 0.75d0))
    call zsym(a, 2, 5, (-0.75d0, -0.375d0))
    call zsym(a, 3, 4, (3.0d0, 1.5d0))
    call zsym(a, 3, 5, (-0.5d0, -0.25d0))
    call zsym(a, 4, 5, (0.0d0, 0.0d0))
    if (kind == 1) then
      call zsym(a, 1, 3, dcmplx(pinf, 1.0d0))
      call zsym(a, 2, 5, dcmplx(0.0d0, dnan))
    else if (kind == 2) then
      a(2, 2) = (0.0d0, 0.0d0)
      a(4, 4) = (0.0d0, 0.0d0)
    end if
    br(:, 1) = (/ 0.0d0, nz, 0.0d0, 0.0d0, nz /)
    br(:, 2) = (/ 1.0d0, nz, 0.0d0, 0.0d0, 0.0d0 /)
    br(:, 3) = (/ nz, 2.0d0, 0.0d0, 1.0d0, 0.0d0 /)
    br(:, 4) = (/ 3.0d0, -1.0d0, 0.5d0, 2.0d0, -4.0d0 /)
    br(:, 5) = (/ 0.0d0, 0.0d0, nz, 0.0d0, 1.0d0 /)
    do j = 1, 5
      do i = 1, 5
        if (br(i, j) /= 0.0d0) then
          b(i, j) = dcmplx(br(i, j), -0.25d0*br(i, j))
        else if (mod(i + j, 2) == 0) then
          b(i, j) = dcmplx(br(i, j), nz)
        else
          b(i, j) = dcmplx(br(i, j), 0.0d0)
        end if
      end do
    end do
    if (kind == 3) b(3, 4) = dcmplx(pinf, 0.0d0)
    if (kind == 5) a(3, 3) = dcmplx(pinf, 0.0d0)
    if (kind == 6) a(2, 2) = dcmplx(-pinf, 1.0d0)
  end subroutine

  subroutine zsym(a, i, j, v)
    complex*16, intent(inout) :: a(5, 5)
    integer, intent(in) :: i, j
    complex*16, intent(in) :: v
    a(i, j) = v
    a(j, i) = v
  end subroutine

  subroutine setup_big(kind, a, b, pinf, dnan, nz)
    integer, intent(in) :: kind
    complex*16, intent(out) :: a(17, 17), b(17, 17)
    double precision, intent(in) :: pinf, dnan, nz
    double precision :: v
    integer :: i, j
    do j = 1, 17
      do i = 1, 17
        if (i == j) then
          a(i, j) = dcmplx(2.0d0 + dble(mod(i, 3)), 1.0d0)
        else
          v = dble(mod(3*min(i, j) + 5*max(i, j), 7) - 3) / 16.0d0
          if (kind >= 5 .and. kind <= 7) v = 1.0d0 / dble(4*(i + j))
          a(i, j) = dcmplx(v, 0.5d0*v)
        end if
        v = dble(mod(i + 2*j, 5) - 2)
        b(i, j) = dcmplx(v, 0.5d0*v)
      end do
    end do
    if (kind == 1 .or. kind == 3 .or. kind == 8) then
      a(2, 9) = dcmplx(pinf, 0.0d0)
      a(9, 2) = dcmplx(pinf, 0.0d0)
      a(5, 14) = dcmplx(1.0d0, dnan)
      a(14, 5) = dcmplx(1.0d0, dnan)
    end if
    do i = 1, 17
      b(i, 1) = (0.0d0, 0.0d0)
      if (mod(i, 2) == 1) b(i, 1) = dcmplx(nz, 0.0d0)
    end do
    do i = 9, 17
      b(i, 2) = (0.0d0, 0.0d0)
    end do
    b(12, 2) = dcmplx(nz, nz)
    b(1, 3) = (0.0d0, 0.0d0)
    b(2, 3) = dcmplx(0.0d0, nz)
    if (kind == 2 .or. kind == 4 .or. kind == 9) b(3, 1) = dcmplx(pinf, 0.0d0)
    if (kind == 5) call zero_edge(a, b, 16, 17, pinf)
    if (kind == 6) call zero_edge(a, b, 1, 2, pinf)
    if (kind == 7) call zero_edge(a, b, 1, 17, pinf)
    if (kind == 10) a(9, 9) = dcmplx(pinf, 0.0d0)
    if (kind == 11) a(16, 16) = dcmplx(-pinf, 1.0d0)
  end subroutine

  subroutine zero_edge(a, b, i, j, pinf)
    complex*16, intent(inout) :: a(17, 17), b(17, 17)
    integer, intent(in) :: i, j
    double precision, intent(in) :: pinf
    a(i, j) = (0.0d0, 0.0d0)
    a(j, i) = (0.0d0, 0.0d0)
    b(1, i) = dcmplx(pinf, 0.0d0)
    b(1, j) = dcmplx(pinf, 0.0d0)
  end subroutine

  subroutine print_zbits(name, z, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    complex*16, intent(in) :: z(n)
    integer(8) :: bits
    integer :: k
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do k = 1, n
      if (k > 1) write(*, '(A)', advance='no') ','
      bits = transfer(dble(z(k)), bits)
      write(*, '(A,Z16.16,A)', advance='no') '"', bits, '",'
      bits = transfer(dimag(z(k)), bits)
      write(*, '(A,Z16.16,A)', advance='no') '"', bits, '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine
  subroutine print_cmatrix(name, arr, lda_val, m_val, n_val)
    character(*), intent(in) :: name
    integer, intent(in) :: lda_val, m_val, n_val
    double precision, intent(in) :: arr(2*lda_val, *)
    integer :: i, j
    logical :: first
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    first = .true.
    do j = 1, n_val
      do i = 1, m_val
        if (.not. first) write(*, '(A)', advance='no') ','
        first = .false.
        write(*, '(ES25.17E3)', advance='no') arr(2*(i-1)+1, j)
        write(*, '(A)', advance='no') ','
        write(*, '(ES25.17E3)', advance='no') arr(2*(i-1)+2, j)
      end do
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

end program
