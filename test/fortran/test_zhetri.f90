program test_zhetri
  use test_utils
  implicit none

  integer, parameter :: NMAX = 10
  complex*16 :: a(NMAX, NMAX), work(NMAX)
  double precision :: a_r(2*NMAX*NMAX), work_r(2*NMAX)
  equivalence (a, a_r)
  equivalence (work, work_r)
  integer :: ipiv(NMAX), info, n, lda

  ! Use LDA = NMAX throughout
  lda = NMAX

  ! Test 1: N=0 quick return
  n = 0
  info = -999
  call zhetri('U', n, a, lda, ipiv, work, info)
  call begin_test('n0')
  call print_int('info', info)
  call end_test()

  ! Test 2: N=1 upper
  n = 1
  a = (0.0d0, 0.0d0)
  a(1,1) = (4.0d0, 0.0d0)
  call zhetrf('U', n, a, lda, ipiv, work, n, info)
  call begin_test('n1_upper_factored')
  call print_array('a', a_r, 2*n*n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('U', n, a, lda, ipiv, work, info)
  call begin_test('n1_upper')
  call print_array('a', a_r, 2*n*n)
  call print_int('info', info)
  call end_test()

  ! Test 3: N=1 lower
  n = 1
  a = (0.0d0, 0.0d0)
  a(1,1) = (9.0d0, 0.0d0)
  call zhetrf('L', n, a, lda, ipiv, work, n, info)
  call begin_test('n1_lower_factored')
  call print_array('a', a_r, 2*n*n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('L', n, a, lda, ipiv, work, info)
  call begin_test('n1_lower')
  call print_array('a', a_r, 2*n*n)
  call print_int('info', info)
  call end_test()

  ! Test 4: 3x3 upper
  n = 3
  a = (0.0d0, 0.0d0)
  a(1,1) = (4.0d0, 0.0d0)
  a(1,2) = (1.0d0, 2.0d0)
  a(2,2) = (5.0d0, 0.0d0)
  a(1,3) = (3.0d0, -1.0d0)
  a(2,3) = (2.0d0, 1.0d0)
  a(3,3) = (7.0d0, 0.0d0)
  call zhetrf('U', n, a, lda, ipiv, work, n, info)
  call begin_test('3x3_upper_factored')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('U', n, a, lda, ipiv, work, info)
  call begin_test('3x3_upper')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call print_int('info', info)
  call end_test()

  ! Test 5: 3x3 lower
  n = 3
  a = (0.0d0, 0.0d0)
  a(1,1) = (4.0d0, 0.0d0)
  a(2,1) = (1.0d0, -2.0d0)
  a(3,1) = (3.0d0, 1.0d0)
  a(2,2) = (5.0d0, 0.0d0)
  a(3,2) = (2.0d0, -1.0d0)
  a(3,3) = (7.0d0, 0.0d0)
  call zhetrf('L', n, a, lda, ipiv, work, n, info)
  call begin_test('3x3_lower_factored')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('L', n, a, lda, ipiv, work, info)
  call begin_test('3x3_lower')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call print_int('info', info)
  call end_test()

  ! Test 6: 4x4 upper indefinite
  n = 4
  a = (0.0d0, 0.0d0)
  a(1,1) = (0.0d0, 0.0d0)
  a(1,2) = (1.0d0, 1.0d0)
  a(2,2) = (0.0d0, 0.0d0)
  a(1,3) = (2.0d0, -1.0d0)
  a(2,3) = (4.0d0, 2.0d0)
  a(3,3) = (0.0d0, 0.0d0)
  a(1,4) = (3.0d0, 0.5d0)
  a(2,4) = (5.0d0, -1.0d0)
  a(3,4) = (6.0d0, 1.0d0)
  a(4,4) = (0.0d0, 0.0d0)
  call zhetrf('U', n, a, lda, ipiv, work, n, info)
  call begin_test('4x4_upper_indef_factored')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('U', n, a, lda, ipiv, work, info)
  call begin_test('4x4_upper_indef')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call print_int('info', info)
  call end_test()

  ! Test 7: 4x4 lower indefinite
  n = 4
  a = (0.0d0, 0.0d0)
  a(1,1) = (0.0d0, 0.0d0)
  a(2,1) = (1.0d0, -1.0d0)
  a(3,1) = (2.0d0, 1.0d0)
  a(4,1) = (3.0d0, -0.5d0)
  a(2,2) = (0.0d0, 0.0d0)
  a(3,2) = (4.0d0, -2.0d0)
  a(4,2) = (5.0d0, 1.0d0)
  a(3,3) = (0.0d0, 0.0d0)
  a(4,3) = (6.0d0, -1.0d0)
  a(4,4) = (0.0d0, 0.0d0)
  call zhetrf('L', n, a, lda, ipiv, work, n, info)
  call begin_test('4x4_lower_indef_factored')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('L', n, a, lda, ipiv, work, info)
  call begin_test('4x4_lower_indef')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call print_int('info', info)
  call end_test()

  ! Test 8: Singular lower
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (1.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  call zhetrf('L', n, a, lda, ipiv, work, n, info)
  call begin_test('singular_lower_factored')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('L', n, a, lda, ipiv, work, info)
  call begin_test('singular_lower')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call print_int('info', info)
  call end_test()

  ! Test 9: 4x4 upper with interchange
  n = 4
  a = (0.0d0, 0.0d0)
  a(1,1) = (0.1d0, 0.0d0)
  a(1,2) = (0.2d0, 0.3d0)
  a(2,2) = (5.0d0, 0.0d0)
  a(1,3) = (10.0d0, 1.0d0)
  a(2,3) = (0.5d0, -0.5d0)
  a(3,3) = (3.0d0, 0.0d0)
  a(1,4) = (0.1d0, 0.2d0)
  a(2,4) = (0.3d0, -0.1d0)
  a(3,4) = (0.4d0, 0.6d0)
  a(4,4) = (4.0d0, 0.0d0)
  call zhetrf('U', n, a, lda, ipiv, work, n, info)
  call begin_test('4x4_upper_swap_factored')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('U', n, a, lda, ipiv, work, info)
  call begin_test('4x4_upper_swap')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call print_int('info', info)
  call end_test()

  ! Test 10: 4x4 lower with interchange
  n = 4
  a = (0.0d0, 0.0d0)
  a(1,1) = (0.1d0, 0.0d0)
  a(2,1) = (0.2d0, -0.3d0)
  a(3,1) = (10.0d0, -1.0d0)
  a(4,1) = (0.1d0, -0.2d0)
  a(2,2) = (5.0d0, 0.0d0)
  a(3,2) = (0.5d0, 0.5d0)
  a(4,2) = (0.3d0, 0.1d0)
  a(3,3) = (3.0d0, 0.0d0)
  a(4,3) = (0.4d0, -0.6d0)
  a(4,4) = (4.0d0, 0.0d0)
  call zhetrf('L', n, a, lda, ipiv, work, n, info)
  call begin_test('4x4_lower_swap_factored')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('L', n, a, lda, ipiv, work, info)
  call begin_test('4x4_lower_swap')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call print_int('info', info)
  call end_test()

  ! Test 11: Singular upper
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(1,2) = (1.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  call zhetrf('U', n, a, lda, ipiv, work, n, info)
  call begin_test('singular_upper_factored')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call end_test()
  call zhetri('U', n, a, lda, ipiv, work, info)
  call begin_test('singular_upper')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int_array('ipiv', ipiv, n)
  call print_int('info', info)
  call end_test()

  ! Complex modulus (ticket 0146): the 2x2 pivot block's T = ABS( A(K,K+1) )
  ! is libm hypot. A hand-made 2x2 factorization, IPIV marking one 2x2 block
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 0.0d0); a(2,2) = (1.0d0, 0.0d0)
  a(1,2) = (0.6d0, 0.7d0)
  ipiv(1) = -1; ipiv(2) = -1
  call zhetri('U', n, a, lda, ipiv, work, info)
  call begin_test('complex_modulus_upper')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int('info', info)
  call end_test()

  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 0.0d0); a(2,2) = (1.0d0, 0.0d0)
  a(2,1) = (0.6d0, -0.7d0)
  ipiv(1) = -2; ipiv(2) = -2
  call zhetri('L', n, a, lda, ipiv, work, info)
  call begin_test('complex_modulus_lower')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int('info', info)
  call end_test()

  ! Complex division (ticket 0143): AKKP1 = A(K,K+1) / T and -AKKP1 / D divide a
  ! complex by a DOUBLE PRECISION value, which gfortran does as Smith's complex
  ! division by ( T, +0 ), not componentwise: the two differ in the sign of a
  ! zero imaginary part. A hand-made 2x2 factorization, IPIV marking one 2x2 block
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (-10.0d0, 0.0d0); a(2,2) = (-10.0d0, 0.0d0)
  a(1,2) = (1.0d0, 0.0d0)
  ipiv(1) = -1; ipiv(2) = -1
  call zhetri('U', n, a, lda, ipiv, work, info)
  call begin_test('complex_division_upper')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int('info', info)
  call end_test()

  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (-10.0d0, 0.0d0); a(2,2) = (-10.0d0, 0.0d0)
  a(2,1) = (1.0d0, -0.0d0)
  ipiv(1) = -2; ipiv(2) = -2
  call zhetri('L', n, a, lda, ipiv, work, info)
  call begin_test('complex_division_lower')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int('info', info)
  call end_test()

  ! Complex division (ticket 0143): an off-diagonal ( -0, 5 ). Smith's division
  ! by ( T, +0 ) gives Re( AKKP1 ) = +0, where the componentwise -0 / T gives -0
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (-3.0d0, 0.0d0); a(2,2) = (-0.5d0, 0.0d0)
  a(1,2) = (-0.0d0, 5.0d0)
  ipiv(1) = -1; ipiv(2) = -1
  call zhetri('U', n, a, lda, ipiv, work, info)
  call begin_test('complex_division_negzero_upper')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int('info', info)
  call end_test()

  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (-3.0d0, 0.0d0); a(2,2) = (-0.5d0, 0.0d0)
  a(2,1) = (-0.0d0, -5.0d0)
  ipiv(1) = -2; ipiv(2) = -2
  call zhetri('L', n, a, lda, ipiv, work, info)
  call begin_test('complex_division_negzero_lower')
  call print_matrix('a', a_r, 2*lda, 2*n, n)
  call print_int('info', info)
  call end_test()

end program
