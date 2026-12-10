program test_zsytf2
  use test_utils
  implicit none

  integer, parameter :: NMAX = 6
  complex*16 :: A(NMAX, NMAX), AORIG(NMAX, NMAX)
  double precision :: A_r(2*NMAX*NMAX)
  equivalence (A, A_r)
  integer :: IPIV(NMAX), INFO, n, i, j

  ! Test 1: Upper, 4x4 complex symmetric (NOT Hermitian) matrix
  ! A symmetric means A = A^T (NOT A = A^H)
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (2.0d0, 1.0d0)
  A(1,2) = (1.0d0, 2.0d0)
  A(1,3) = (3.0d0, -1.0d0)
  A(1,4) = (0.5d0, 0.5d0)
  A(2,2) = (5.0d0, -1.0d0)
  A(2,3) = (2.0d0, 1.0d0)
  A(2,4) = (1.0d0, -2.0d0)
  A(3,3) = (4.0d0, 2.0d0)
  A(3,4) = (3.0d0, 0.0d0)
  A(4,4) = (6.0d0, -3.0d0)
  call ZSYTF2('U', n, A, NMAX, IPIV, INFO)
  call begin_test('upper_4x4')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 2: Lower, 4x4 complex symmetric
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (2.0d0, 1.0d0)
  A(2,1) = (1.0d0, 2.0d0)
  A(2,2) = (5.0d0, -1.0d0)
  A(3,1) = (3.0d0, -1.0d0)
  A(3,2) = (2.0d0, 1.0d0)
  A(3,3) = (4.0d0, 2.0d0)
  A(4,1) = (0.5d0, 0.5d0)
  A(4,2) = (1.0d0, -2.0d0)
  A(4,3) = (3.0d0, 0.0d0)
  A(4,4) = (6.0d0, -3.0d0)
  call ZSYTF2('L', n, A, NMAX, IPIV, INFO)
  call begin_test('lower_4x4')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 3: N=0
  call ZSYTF2('U', 0, A, NMAX, IPIV, INFO)
  call begin_test('n0')
  call print_int('info', INFO)
  call end_test()

  ! Test 4: N=1
  n = 1
  A(1,1) = (3.0d0, 2.0d0)
  call ZSYTF2('U', n, A, NMAX, IPIV, INFO)
  call begin_test('n1')
  call print_int('info', INFO)
  call print_int_array('ipiv', IPIV, n)
  call print_array('A', A_r, 2)
  call end_test()

  ! Test 5: Singular matrix (zero diagonal)
  n = 3
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.0d0, 0.0d0)
  A(1,2) = (1.0d0, 1.0d0)
  A(1,3) = (2.0d0, 0.0d0)
  A(2,2) = (3.0d0, -1.0d0)
  A(2,3) = (1.0d0, 1.0d0)
  A(3,3) = (2.0d0, 2.0d0)
  call ZSYTF2('U', n, A, NMAX, IPIV, INFO)
  call begin_test('singular_upper')
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 6: Lower, 6x6 to exercise 2x2 pivots
  n = 6
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.01d0, 0.0d0)
  A(2,1) = (5.0d0, 1.0d0)
  A(2,2) = (0.02d0, 0.0d0)
  A(3,1) = (1.0d0, -1.0d0)
  A(3,2) = (2.0d0, 1.0d0)
  A(3,3) = (8.0d0, -2.0d0)
  A(4,1) = (0.5d0, 0.5d0)
  A(4,2) = (1.0d0, -1.0d0)
  A(4,3) = (3.0d0, 0.0d0)
  A(4,4) = (7.0d0, 1.0d0)
  A(5,1) = (2.0d0, 0.0d0)
  A(5,2) = (1.5d0, 0.5d0)
  A(5,3) = (0.0d0, 2.0d0)
  A(5,4) = (1.0d0, -0.5d0)
  A(5,5) = (6.0d0, 0.0d0)
  A(6,1) = (1.0d0, 1.0d0)
  A(6,2) = (0.0d0, 3.0d0)
  A(6,3) = (1.0d0, 0.0d0)
  A(6,4) = (2.0d0, 2.0d0)
  A(6,5) = (0.5d0, -1.0d0)
  A(6,6) = (5.0d0, -1.0d0)
  call ZSYTF2('L', n, A, NMAX, IPIV, INFO)
  call begin_test('lower_6x6')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 7: Lower, 3x3 real-valued symmetric with signed-zero entries. R1 = CONE / A(K,K)
  ! of a real pivot has imaginary part +0 in gfortran ((0 - 1*r)/d with r = +0); the signed
  ! zeros of the factor show it.
  n = 3
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.5d0, 0.0d0)
  A(2,1) = (-0.0d0, 0.0d0)
  A(3,1) = (-0.0d0, 0.0d0)
  A(2,2) = (-1.0d0, 0.0d0)
  A(3,2) = (-1.0d0, 0.0d0)
  A(3,3) = (-3.0d0, 0.0d0)
  call ZSYTF2('L', n, A, NMAX, IPIV, INFO)
  call begin_test('lower_3x3_real_signed_zeros')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 8: Upper, 3x3 real-valued symmetric with signed-zero entries (see test 7).
  n = 3
  A = (0.0d0, 0.0d0)
  A(1,1) = (2.0d0, 0.0d0)
  A(1,2) = (0.0d0, 0.0d0)
  A(2,2) = (-0.0d0, 0.0d0)
  A(1,3) = (0.5d0, 0.0d0)
  A(2,3) = (-0.0d0, 0.0d0)
  A(3,3) = (0.5d0, 0.0d0)
  call ZSYTF2('U', n, A, NMAX, IPIV, INFO)
  call begin_test('upper_3x3_real_signed_zeros')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Pivot decided by the off-column part of ROWMAX: at the first step the
  ! largest entry of row IMAX lies outside the column being eliminated
  ! (A(2,3) for UPLO='U', A(3,2) for UPLO='L'), so ROWMAX = CABS1 = 11
  ! selects a 2x2 pivot, where the in-column part alone (ROWMAX = 1.5) would
  ! select a 1x1 pivot. UPLO='L' is the same matrix with rows and columns
  ! reversed.
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (2.0d0, 0.0d0)
  A(1,2) = (0.5d0, 0.1d0)
  A(2,2) = (3.0d0, 0.0d0)
  A(1,3) = (0.2d0, 0.1d0)
  A(2,3) = (10.0d0, 1.0d0)
  A(3,3) = (1.0d0, 0.0d0)
  A(1,4) = (0.3d0, 0.0d0)
  A(2,4) = (0.4d0, 0.1d0)
  A(3,4) = (1.0d0, 0.5d0)
  A(4,4) = (0.01d0, 0.0d0)
  call ZSYTF2('U', n, A, NMAX, IPIV, INFO)
  call begin_test('offcol_rowmax_upper')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.01d0, 0.0d0)
  A(2,1) = (1.0d0, 0.5d0)
  A(3,1) = (0.4d0, 0.1d0)
  A(4,1) = (0.3d0, 0.0d0)
  A(2,2) = (1.0d0, 0.0d0)
  A(3,2) = (10.0d0, 1.0d0)
  A(4,2) = (0.2d0, 0.1d0)
  A(3,3) = (3.0d0, 0.0d0)
  A(4,3) = (0.5d0, 0.1d0)
  A(4,4) = (2.0d0, 0.0d0)
  call ZSYTF2('L', n, A, NMAX, IPIV, INFO)
  call begin_test('offcol_rowmax_lower')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Lower, 5x5, diagonally dominant (1x1 pivots) with every entry outside the
  ! lower triangle, including padding row NMAX, set to garbage. Prints the
  ! input as A0 and the whole NMAX-by-NMAX output: the reference never
  ! touches the unreferenced entries, so any read/write past row N shows.
  n = 5
  do j = 1, NMAX
    do i = 1, NMAX
      A(i,j) = dcmplx(100.0d0 + i, -50.0d0 - j)
    end do
  end do
  do j = 1, n
    A(j,j) = dcmplx(3.0d0 + j, 0.5d0 - 0.2d0*j)
    do i = j+1, n
      A(i,j) = dcmplx(0.1d0*(i + 2*j), 0.05d0*(i - j))
    end do
  end do
  call begin_test('lower_pad_5x5')
  call print_int('n', n)
  call print_array('A0', A_r, 2*NMAX*NMAX)
  call ZSYTF2('L', n, A, NMAX, IPIV, INFO)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*NMAX)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

end program
