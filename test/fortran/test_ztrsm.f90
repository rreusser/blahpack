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

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Every side x uplo x transa, non-unit and unit. The order
  ! of the triangle (M on the left, N on the right) reaches the 2x2 row tiles
  ! and the odd row; the other dimension reaches the first 1x2 column block,
  ! the 1x4 blocks, a 1x2 block after them and the odd last column. A is
  ! diagonally dominant: fill*2^-10 off the diagonal, +-(8 + fill*2^-12) +
  ! i*fill*2^-12 on it; B is fill, which mixes magnitudes 2^-12..2^12 with
  ! near-cancelling +-(1 + k*2^-30). Inputs are generated at run time from
  ! `seed` (printed as IEEE bits for the small cases); the result is printed
  ! as IEEE bits.
  call run_case('refOrder_lunn_7x9', 'L', 'U', 'N', 'N', 7, 9, 0.7d0, 0.3d0, 101, 0)
  call run_case('refOrder_lunn_10x11', 'L', 'U', 'N', 'N', 10, 11, 1.0d0, 0.0d0, 138, 0)
  call run_case('refOrder_lunn_33x17', 'L', 'U', 'N', 'N', 33, 17, -1.25d0, 0.5d0, 175, 0)
  call run_case('refOrder_lunu_6x13', 'L', 'U', 'N', 'U', 6, 13, 0.375d0, -1.0d0, 212, 0)
  call run_case('refOrder_lutn_7x9', 'L', 'U', 'T', 'N', 7, 9, 0.7d0, 0.3d0, 249, 0)
  call run_case('refOrder_lutn_10x11', 'L', 'U', 'T', 'N', 10, 11, 1.0d0, 0.0d0, 286, 0)
  call run_case('refOrder_lutn_33x17', 'L', 'U', 'T', 'N', 33, 17, -1.25d0, 0.5d0, 323, 0)
  call run_case('refOrder_lutu_6x13', 'L', 'U', 'T', 'U', 6, 13, 0.375d0, -1.0d0, 360, 0)
  call run_case('refOrder_lucn_7x9', 'L', 'U', 'C', 'N', 7, 9, 0.7d0, 0.3d0, 397, 0)
  call run_case('refOrder_lucn_10x11', 'L', 'U', 'C', 'N', 10, 11, 1.0d0, 0.0d0, 434, 0)
  call run_case('refOrder_lucn_33x17', 'L', 'U', 'C', 'N', 33, 17, -1.25d0, 0.5d0, 471, 0)
  call run_case('refOrder_lucu_6x13', 'L', 'U', 'C', 'U', 6, 13, 0.375d0, -1.0d0, 508, 0)
  call run_case('refOrder_llnn_7x9', 'L', 'L', 'N', 'N', 7, 9, 0.7d0, 0.3d0, 545, 0)
  call run_case('refOrder_llnn_10x11', 'L', 'L', 'N', 'N', 10, 11, 1.0d0, 0.0d0, 582, 0)
  call run_case('refOrder_llnn_33x17', 'L', 'L', 'N', 'N', 33, 17, -1.25d0, 0.5d0, 619, 0)
  call run_case('refOrder_llnu_6x13', 'L', 'L', 'N', 'U', 6, 13, 0.375d0, -1.0d0, 656, 0)
  call run_case('refOrder_lltn_7x9', 'L', 'L', 'T', 'N', 7, 9, 0.7d0, 0.3d0, 693, 0)
  call run_case('refOrder_lltn_10x11', 'L', 'L', 'T', 'N', 10, 11, 1.0d0, 0.0d0, 730, 0)
  call run_case('refOrder_lltn_33x17', 'L', 'L', 'T', 'N', 33, 17, -1.25d0, 0.5d0, 767, 0)
  call run_case('refOrder_lltu_6x13', 'L', 'L', 'T', 'U', 6, 13, 0.375d0, -1.0d0, 804, 0)
  call run_case('refOrder_llcn_7x9', 'L', 'L', 'C', 'N', 7, 9, 0.7d0, 0.3d0, 841, 0)
  call run_case('refOrder_llcn_10x11', 'L', 'L', 'C', 'N', 10, 11, 1.0d0, 0.0d0, 878, 0)
  call run_case('refOrder_llcn_33x17', 'L', 'L', 'C', 'N', 33, 17, -1.25d0, 0.5d0, 915, 0)
  call run_case('refOrder_llcu_6x13', 'L', 'L', 'C', 'U', 6, 13, 0.375d0, -1.0d0, 952, 0)
  call run_case('refOrder_runn_9x7', 'R', 'U', 'N', 'N', 9, 7, 0.7d0, 0.3d0, 989, 0)
  call run_case('refOrder_runn_11x10', 'R', 'U', 'N', 'N', 11, 10, 1.0d0, 0.0d0, 1026, 0)
  call run_case('refOrder_runn_17x33', 'R', 'U', 'N', 'N', 17, 33, -1.25d0, 0.5d0, 1063, 0)
  call run_case('refOrder_runu_13x6', 'R', 'U', 'N', 'U', 13, 6, 0.375d0, -1.0d0, 1100, 0)
  call run_case('refOrder_rutn_9x7', 'R', 'U', 'T', 'N', 9, 7, 0.7d0, 0.3d0, 1137, 0)
  call run_case('refOrder_rutn_11x10', 'R', 'U', 'T', 'N', 11, 10, 1.0d0, 0.0d0, 1174, 0)
  call run_case('refOrder_rutn_17x33', 'R', 'U', 'T', 'N', 17, 33, -1.25d0, 0.5d0, 1211, 0)
  call run_case('refOrder_rutu_13x6', 'R', 'U', 'T', 'U', 13, 6, 0.375d0, -1.0d0, 1248, 0)
  call run_case('refOrder_rucn_9x7', 'R', 'U', 'C', 'N', 9, 7, 0.7d0, 0.3d0, 1285, 0)
  call run_case('refOrder_rucn_11x10', 'R', 'U', 'C', 'N', 11, 10, 1.0d0, 0.0d0, 1322, 0)
  call run_case('refOrder_rucn_17x33', 'R', 'U', 'C', 'N', 17, 33, -1.25d0, 0.5d0, 1359, 0)
  call run_case('refOrder_rucu_13x6', 'R', 'U', 'C', 'U', 13, 6, 0.375d0, -1.0d0, 1396, 0)
  call run_case('refOrder_rlnn_9x7', 'R', 'L', 'N', 'N', 9, 7, 0.7d0, 0.3d0, 1433, 0)
  call run_case('refOrder_rlnn_11x10', 'R', 'L', 'N', 'N', 11, 10, 1.0d0, 0.0d0, 1470, 0)
  call run_case('refOrder_rlnn_17x33', 'R', 'L', 'N', 'N', 17, 33, -1.25d0, 0.5d0, 1507, 0)
  call run_case('refOrder_rlnu_13x6', 'R', 'L', 'N', 'U', 13, 6, 0.375d0, -1.0d0, 1544, 0)
  call run_case('refOrder_rltn_9x7', 'R', 'L', 'T', 'N', 9, 7, 0.7d0, 0.3d0, 1581, 0)
  call run_case('refOrder_rltn_11x10', 'R', 'L', 'T', 'N', 11, 10, 1.0d0, 0.0d0, 1618, 0)
  call run_case('refOrder_rltn_17x33', 'R', 'L', 'T', 'N', 17, 33, -1.25d0, 0.5d0, 1655, 0)
  call run_case('refOrder_rltu_13x6', 'R', 'L', 'T', 'U', 13, 6, 0.375d0, -1.0d0, 1692, 0)
  call run_case('refOrder_rlcn_9x7', 'R', 'L', 'C', 'N', 9, 7, 0.7d0, 0.3d0, 1729, 0)
  call run_case('refOrder_rlcn_11x10', 'R', 'L', 'C', 'N', 11, 10, 1.0d0, 0.0d0, 1766, 0)
  call run_case('refOrder_rlcn_17x33', 'R', 'L', 'C', 'N', 17, 33, -1.25d0, 0.5d0, 1803, 0)
  call run_case('refOrder_rlcu_13x6', 'R', 'L', 'C', 'U', 13, 6, 0.375d0, -1.0d0, 1840, 0)
  call run_case('refOrder_lltn_1x3', 'L', 'L', 'T', 'N', 1, 3, 0.7d0, 0.3d0, 1877, 0)
  call run_case('refOrder_lltn_2x1', 'L', 'L', 'T', 'N', 2, 1, -1.25d0, 0.5d0, 1914, 0)
  call run_case('refOrder_rlnn_3x1', 'R', 'L', 'N', 'N', 3, 1, 0.7d0, 0.3d0, 1951, 0)
  call run_case('refOrder_rlnn_1x2', 'R', 'L', 'N', 'N', 1, 2, -1.25d0, 0.5d0, 1988, 0)
  call run_case('refOrder_lunn_1x3', 'L', 'U', 'N', 'N', 1, 3, 0.7d0, 0.3d0, 2025, 0)
  call run_case('refOrder_lunn_2x1', 'L', 'U', 'N', 'N', 2, 1, -1.25d0, 0.5d0, 2062, 0)
  call run_case('refOrder_rucn_3x1', 'R', 'U', 'C', 'N', 3, 1, 0.7d0, 0.3d0, 2099, 0)
  call run_case('refOrder_rucn_1x2', 'R', 'U', 'C', 'N', 1, 2, -1.25d0, 0.5d0, 2136, 0)

  ! zmode 1: two in five doubles of A and B are +-0 (the diagonal stays
  ! +-(8 + ...)), so the reference's skips of a (0,0) B(K,J) (left, no
  ! transpose) and of a (0,0) A(K,J) (right) decide the signs of zero results.
  call run_case('refOrder_lunn_zeros_9x6', 'L', 'U', 'N', 'N', 9, 6, 0.7d0, 0.3d0, 3001, 1)
  call run_case('refOrder_llnu_zeros_8x7', 'L', 'L', 'N', 'U', 8, 7, 1.0d0, 0.0d0, 3038, 1)
  call run_case('refOrder_lutn_zeros_7x5', 'L', 'U', 'T', 'N', 7, 5, -1.25d0, 0.5d0, 3075, 1)
  call run_case('refOrder_runn_zeros_9x6', 'R', 'U', 'N', 'N', 9, 6, 1.0d0, 0.0d0, 3112, 1)
  call run_case('refOrder_rutn_zeros_7x8', 'R', 'U', 'T', 'N', 7, 8, 0.375d0, -1.0d0, 3149, 1)
  call run_case('refOrder_rlcn_zeros_6x9', 'R', 'L', 'C', 'N', 6, 9, 1.0d0, 0.0d0, 3186, 1)
  ! zmode 2: as zmode 1, with every imaginary part of A and B +0 (real data),
  ! so the imaginary parts of the results are zeros whose signs the skips decide.
  call run_case('refOrder_lunn_real_9x6', 'L', 'U', 'N', 'N', 9, 6, 1.0d0, 0.0d0, 3223, 2)
  call run_case('refOrder_runn_real_9x6', 'R', 'U', 'N', 'N', 9, 6, 1.0d0, 0.0d0, 3260, 2)
  call run_case('refOrder_rutn_real_7x8', 'R', 'U', 'T', 'N', 7, 8, -0.5d0, 0.0d0, 3297, 2)
  call run_case('refOrder_rlcu_real_6x9', 'R', 'L', 'C', 'U', 6, 9, 1.0d0, 0.0d0, 3334, 2)
  ! Outward branches (2x2 tile order kept): zero results take the reference's signs
  call run_case('refOrder_lltn_zeros_9x6', 'L', 'L', 'T', 'N', 9, 6, 1.0d0, 0.0d0, 3371, 1)
  call run_case('refOrder_llcu_zeros_8x7', 'L', 'L', 'C', 'U', 8, 7, 0.75d0, -0.25d0, 3408, 1)
  call run_case('refOrder_rlnn_zeros_7x9', 'R', 'L', 'N', 'N', 7, 9, 1.0d0, 0.0d0, 3445, 1)
  call run_case('refOrder_llcn_real_9x6', 'L', 'L', 'C', 'N', 9, 6, -1.0d0, 0.0d0, 3482, 2)
  call run_case('refOrder_lltu_real_9x6', 'L', 'L', 'T', 'U', 9, 6, 1.0d0, 0.0d0, 3519, 2)
  call run_case('refOrder_rlnu_real_7x8', 'R', 'L', 'N', 'U', 7, 8, 1.0d0, 0.0d0, 3556, 2)
  ! A zero result only in the second column of a 2x2 tile, the odd top row, the odd last column
  call run_case('refOrder_lltn_zeros_5x4', 'L', 'L', 'T', 'N', 5, 4, 1.0d0, 0.0d0, 3964, 1)
  call run_case('refOrder_rlnn_zeros_3x3', 'R', 'L', 'N', 'N', 3, 3, 1.0d0, 0.0d0, 3763, 1)
  call run_case('refOrder_rlnn_zeros_3x3_b', 'R', 'L', 'N', 'N', 3, 3, 1.0d0, 0.0d0, 3799, 1)

contains

  subroutine fill(arr, n, seed, zmode)
    integer, intent(in) :: n, zmode
    double precision, intent(out) :: arr(n)
    integer, intent(inout) :: seed
    integer :: k, e
    double precision :: u
    do k = 1, n
      seed = int(mod(int(seed, 8) * 16807_8, 2147483647_8))
      u = dble(seed) / 2147483647.0d0
      if (zmode >= 1 .and. mod(seed / 5, 5) < 2) then
        if (mod(seed, 2) == 0) then
          arr(k) = 0.0d0
        else
          arr(k) = -0.0d0
        end if
        cycle
      end if
      select case (mod(seed / 3, 4))
      case (0)
        e = mod(seed / 7, 25) - 12
        arr(k) = (u - 0.5d0) * 2.0d0**e
      case (1)
        arr(k) = 1.0d0 + dble(mod(seed, 97)) * 2.0d0**(-30)
      case (2)
        arr(k) = -(1.0d0 + dble(mod(seed, 89)) * 2.0d0**(-30))
      case default
        arr(k) = u - 0.5d0
      end select
    end do
  end subroutine

  ! Fills A (K-by-K, lda = K + 1, K = M on the left, N on the right) and then
  ! B (M-by-N, ldb = M) from `seed`, two doubles per complex element, scales A
  ! as described above, runs ZTRSM and prints all of B.
  subroutine run_case(name, side, uplo, transa, diag, m, n, alr, ali, seed0, zmode)
    character(*), intent(in) :: name
    character, intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, seed0, zmode
    double precision, intent(in) :: alr, ali
    double precision, allocatable :: ar(:), br(:)
    complex*16, allocatable :: aa(:), bb(:)
    complex*16 :: al(1)
    integer :: k, lda, i, j, p, seed
    seed = seed0
    k = merge(m, n, side == 'L')
    lda = k + 1
    allocate(ar(2 * lda * k), br(2 * m * n), aa(lda * k), bb(m * n))
    call fill(ar, 2 * lda * k, seed, zmode)
    call fill(br, 2 * m * n, seed, zmode)
    if (zmode == 2) then
      ar(2:2 * lda * k:2) = 0.0d0
      br(2:2 * m * n:2) = 0.0d0
    end if
    do j = 1, k
      do i = 1, lda
        p = 2 * (i + (j - 1) * lda) - 1
        if (i == j) then
          ar(p) = 8.0d0 + ar(p) * 2.0d0**(-12)
          if (mod(i, 2) == 0) ar(p) = -ar(p)
          ar(p + 1) = ar(p + 1) * 2.0d0**(-12)
        else
          ar(p) = ar(p) * 2.0d0**(-10)
          ar(p + 1) = ar(p + 1) * 2.0d0**(-10)
        end if
      end do
    end do
    do j = 1, lda * k
      aa(j) = dcmplx(ar(2 * j - 1), ar(2 * j))
    end do
    do j = 1, m * n
      bb(j) = dcmplx(br(2 * j - 1), br(2 * j))
    end do
    al(1) = dcmplx(alr, ali)
    call begin_test(name)
    call print_char('side', side)
    call print_char('uplo', uplo)
    call print_char('transa', transa)
    call print_char('diag', diag)
    call print_int('M', m)
    call print_int('N', n)
    call print_int('lda', lda)
    call print_int('seed', seed0)
    call print_int('zmode', zmode)
    call print_zbits('alpha', al, 1)
    if (lda * k + m * n <= 200) then
      call print_zbits('A', aa, lda * k)
      call print_zbits('B0', bb, m * n)
    end if
    call ztrsm(side, uplo, transa, diag, m, n, al(1), aa, lda, bb, m)
    call print_zbits('B', bb, m * n)
    call end_test()
    deallocate(ar, br, aa, bb)
  end subroutine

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
