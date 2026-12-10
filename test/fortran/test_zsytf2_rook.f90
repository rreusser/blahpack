program test_zsytf2_rook
  use test_utils
  implicit none

  integer, parameter :: NMAX = 6
  complex*16 :: A(NMAX, NMAX)
  double precision :: A_r(2*NMAX*NMAX)
  equivalence (A, A_r)
  integer :: IPIV(NMAX), INFO, n, i, j
  double precision :: s

  ! Test 1: Upper, 4x4 complex symmetric (A = A^T, no conjugation)
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 1.0d0)
  A(1,2) = (1.0d0, 2.0d0)
  A(1,3) = (3.0d0, -1.0d0)
  A(1,4) = (0.5d0, 0.5d0)
  A(2,2) = (5.0d0, -1.0d0)
  A(2,3) = (2.0d0, 1.0d0)
  A(2,4) = (1.0d0, -2.0d0)
  A(3,3) = (7.0d0, 2.0d0)
  A(3,4) = (3.0d0, 1.0d0)
  A(4,4) = (6.0d0, -2.0d0)
  call ZSYTF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('upper_4x4')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 2: Lower, 4x4 complex symmetric
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 1.0d0)
  A(2,1) = (1.0d0, 2.0d0)
  A(2,2) = (5.0d0, -1.0d0)
  A(3,1) = (3.0d0, -1.0d0)
  A(3,2) = (2.0d0, 1.0d0)
  A(3,3) = (7.0d0, 2.0d0)
  A(4,1) = (0.5d0, 0.5d0)
  A(4,2) = (1.0d0, -2.0d0)
  A(4,3) = (3.0d0, 1.0d0)
  A(4,4) = (6.0d0, -2.0d0)
  call ZSYTF2_ROOK('L', n, A, NMAX, IPIV, INFO)
  call begin_test('lower_4x4')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 3: N=0
  call ZSYTF2_ROOK('U', 0, A, NMAX, IPIV, INFO)
  call begin_test('n0')
  call print_int('info', INFO)
  call end_test()

  ! Test 4: N=1
  n = 1
  A(1,1) = (3.0d0, 2.0d0)
  call ZSYTF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('n1')
  call print_int('info', INFO)
  call print_int_array('ipiv', IPIV, n)
  call print_array('A', A_r, 2)
  call end_test()

  ! Test 5: Singular upper (zero diagonal forces 2x2 pivot)
  n = 3
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.0d0, 0.0d0)
  A(1,2) = (1.0d0, 1.0d0)
  A(1,3) = (2.0d0, 0.0d0)
  A(2,2) = (3.0d0, 1.0d0)
  A(2,3) = (1.0d0, 1.0d0)
  A(3,3) = (2.0d0, -1.0d0)
  call ZSYTF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('singular_upper')
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 6: Lower, 6x6 symmetric complex with small diagonal
  n = 6
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.01d0, 0.0d0)
  A(2,1) = (5.0d0, -1.0d0)
  A(2,2) = (0.02d0, 0.01d0)
  A(3,1) = (1.0d0, 1.0d0)
  A(3,2) = (2.0d0, -1.0d0)
  A(3,3) = (8.0d0, 1.0d0)
  A(4,1) = (0.5d0, -0.5d0)
  A(4,2) = (1.0d0, 1.0d0)
  A(4,3) = (3.0d0, 0.0d0)
  A(4,4) = (7.0d0, -1.0d0)
  A(5,1) = (2.0d0, 0.0d0)
  A(5,2) = (1.5d0, -0.5d0)
  A(5,3) = (0.0d0, 2.0d0)
  A(5,4) = (1.0d0, 0.5d0)
  A(5,5) = (6.0d0, 0.5d0)
  A(6,1) = (1.0d0, -1.0d0)
  A(6,2) = (0.0d0, -3.0d0)
  A(6,3) = (1.0d0, 0.0d0)
  A(6,4) = (2.0d0, -2.0d0)
  A(6,5) = (0.5d0, 1.0d0)
  A(6,6) = (5.0d0, 0.0d0)
  call ZSYTF2_ROOK('L', n, A, NMAX, IPIV, INFO)
  call begin_test('lower_6x6')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 7: Upper, 6x6 same matrix, upper stored
  n = 6
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.01d0, 0.0d0)
  A(1,2) = (5.0d0, -1.0d0)
  A(2,2) = (0.02d0, 0.01d0)
  A(1,3) = (1.0d0, 1.0d0)
  A(2,3) = (2.0d0, -1.0d0)
  A(3,3) = (8.0d0, 1.0d0)
  A(1,4) = (0.5d0, -0.5d0)
  A(2,4) = (1.0d0, 1.0d0)
  A(3,4) = (3.0d0, 0.0d0)
  A(4,4) = (7.0d0, -1.0d0)
  A(1,5) = (2.0d0, 0.0d0)
  A(2,5) = (1.5d0, -0.5d0)
  A(3,5) = (0.0d0, 2.0d0)
  A(4,5) = (1.0d0, 0.5d0)
  A(5,5) = (6.0d0, 0.5d0)
  A(1,6) = (1.0d0, -1.0d0)
  A(2,6) = (0.0d0, -3.0d0)
  A(3,6) = (1.0d0, 0.0d0)
  A(4,6) = (2.0d0, -2.0d0)
  A(5,6) = (0.5d0, 1.0d0)
  A(6,6) = (5.0d0, 0.0d0)
  call ZSYTF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('upper_6x6')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 8: Upper, 5x5, 2x2 pivot at the bottom (k=5) with distinct
  ! A(4,4) and A(5,5), followed by a rank-2 update of the leading 3x3.
  n = 5
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 1.0d0)
  A(2,2) = (5.0d0, -1.0d0)
  A(3,3) = (6.0d0, 0.5d0)
  A(4,4) = (0.1d0, 0.2d0)
  A(5,5) = (0.3d0, -0.1d0)
  A(4,5) = (10.0d0, 2.0d0)
  A(1,4) = (1.0d0, -1.0d0)
  A(2,4) = (2.0d0, 0.5d0)
  A(3,4) = (0.5d0, 1.0d0)
  A(1,5) = (1.5d0, 0.5d0)
  A(2,5) = (-1.0d0, 1.0d0)
  A(3,5) = (2.0d0, -1.0d0)
  A(1,2) = (1.0d0, 0.5d0)
  A(1,3) = (0.5d0, 0.0d0)
  A(2,3) = (1.0d0, -0.5d0)
  call ZSYTF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('upper_2x2_bottom_5x5')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Tests 9-11 fill every entry outside the referenced triangle (including
  ! the padding row N+1..NMAX of each column) with garbage, print the input
  ! as A0 and the whole NMAX-by-NMAX output: the reference never touches
  ! the unreferenced entries, so any read/write past row N shows.

  ! Test 9: Lower, 5x5, diagonally dominant (1x1 pivots, normal R1 branch)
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
  call ZSYTF2_ROOK('L', n, A, NMAX, IPIV, INFO)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*NMAX)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 10: Lower, 5x5, same pattern scaled to subnormal magnitude so that
  ! every 1x1 pivot has CABS1(A(k,k)) < SFMIN (column-divide branch)
  n = 5
  s = 1.0d-309
  do j = 1, NMAX
    do i = 1, NMAX
      A(i,j) = dcmplx(100.0d0 + i, -50.0d0 - j)
    end do
  end do
  do j = 1, n
    A(j,j) = dcmplx((3.0d0 + j)*s, (0.5d0 - 0.2d0*j)*s)
    do i = j+1, n
      A(i,j) = dcmplx(0.1d0*(i + 2*j)*s, 0.05d0*(i - j)*s)
    end do
  end do
  ! Padding row NMAX huge: a rank-1 update one row too long reads A(NMAX,k)
  ! and adds -A(NMAX,k)**2 / A(k,k) (about 0.1*A(NMAX,k) here) to A(NMAX,NMAX).
  do j = 1, NMAX
    A(NMAX,j) = dcmplx(1.0d307, -2.0d307)
  end do
  call begin_test('lower_tiny_pad_5x5')
  call print_int('n', n)
  call print_array('A0', A_r, 2*NMAX*NMAX)
  call ZSYTF2_ROOK('L', n, A, NMAX, IPIV, INFO)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*NMAX)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 11: Upper, 5x5, subnormal magnitude (column-divide branch, upper)
  n = 5
  s = 1.0d-309
  do j = 1, NMAX
    do i = 1, NMAX
      A(i,j) = dcmplx(100.0d0 + i, -50.0d0 - j)
    end do
  end do
  do j = 1, n
    A(j,j) = dcmplx((3.0d0 + j)*s, (0.5d0 - 0.2d0*j)*s)
    do i = j+1, n
      A(j,i) = dcmplx(0.1d0*(i + 2*j)*s, 0.05d0*(i - j)*s)
    end do
  end do
  call begin_test('upper_tiny_pad_5x5')
  call print_int('n', n)
  call print_array('A0', A_r, 2*NMAX*NMAX)
  call ZSYTF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*NMAX)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

end program
