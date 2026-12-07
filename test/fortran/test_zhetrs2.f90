program test_zhetrs2
  use test_utils
  implicit none

  integer, parameter :: NMAX = 4, LWMAX = 256
  complex*16 :: A(NMAX, NMAX), B(NMAX, 2), WORK(NMAX)
  double precision :: B_r(2*NMAX*2)
  equivalence (B, B_r)
  integer :: IPIV(NMAX), INFO, n, nrhs
  complex*16 :: A6(6, 6), B6(6, 1), WORK6(6)
  double precision :: A6_r(2*6*6), B6_r(2*6)
  equivalence (A6, A6_r)
  equivalence (B6, B6_r)
  integer :: IPIV6(6), i, j

  ! Test 1: Upper, 4x4, 1 RHS
  n = 4
  nrhs = 1
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 0.0d0)
  A(1,2) = (1.0d0, 2.0d0)
  A(1,3) = (3.0d0, -1.0d0)
  A(1,4) = (0.5d0, 0.5d0)
  A(2,2) = (5.0d0, 0.0d0)
  A(2,3) = (2.0d0, 1.0d0)
  A(2,4) = (1.0d0, -2.0d0)
  A(3,3) = (7.0d0, 0.0d0)
  A(3,4) = (3.0d0, 0.0d0)
  A(4,4) = (6.0d0, 0.0d0)
  call ZHETRF('U', n, A, NMAX, IPIV, WORK, NMAX, INFO)
  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  B(4,1) = (0.5d0, -0.5d0)
  call ZHETRS2('U', n, nrhs, A, NMAX, IPIV, B, NMAX, WORK, INFO)
  call begin_test('upper_4x4_1rhs')
  call print_int('info', INFO)
  call print_array('B', B_r, 2*n*nrhs)
  call end_test()

  ! Test 2: Lower, 4x4, 2 RHS
  n = 4
  nrhs = 2
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 0.0d0)
  A(2,1) = (1.0d0, -2.0d0)
  A(2,2) = (5.0d0, 0.0d0)
  A(3,1) = (3.0d0, 1.0d0)
  A(3,2) = (2.0d0, -1.0d0)
  A(3,3) = (7.0d0, 0.0d0)
  A(4,1) = (0.5d0, -0.5d0)
  A(4,2) = (1.0d0, 2.0d0)
  A(4,3) = (3.0d0, 0.0d0)
  A(4,4) = (6.0d0, 0.0d0)
  call ZHETRF('L', n, A, NMAX, IPIV, WORK, NMAX, INFO)
  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  B(4,1) = (0.5d0, -0.5d0)
  B(1,2) = (0.0d0, 1.0d0)
  B(2,2) = (1.0d0, 0.0d0)
  B(3,2) = (2.0d0, -1.0d0)
  B(4,2) = (-1.0d0, 2.0d0)
  call ZHETRS2('L', n, nrhs, A, NMAX, IPIV, B, NMAX, WORK, INFO)
  call begin_test('lower_4x4_2rhs')
  call print_int('info', INFO)
  call print_array('B', B_r, 2*NMAX*nrhs)
  call end_test()

  ! Test 3: Upper, 6x6, 1 RHS: ZHETF2 makes a 2x2 pivot in rows 5:6 whose D has
  ! distinct, nonzero diagonal entries and a complex off-diagonal entry.
  n = 6
  A6 = (0.0d0, 0.0d0)
  A6(1,1) = (10.0d0, 0.0d0)
  A6(1,2) = (0.5d0, 0.5d0);  A6(2,2) = (10.0d0, 0.0d0)
  A6(1,3) = (0.3d0, -0.3d0); A6(2,3) = (0.4d0, 0.4d0);  A6(3,3) = (10.0d0, 0.0d0)
  A6(1,4) = (0.2d0, 0.1d0);  A6(2,4) = (0.1d0, -0.2d0); A6(3,4) = (0.5d0, 0.0d0)
  A6(4,4) = (10.0d0, 0.0d0)
  A6(1,5) = (1.0d0, 1.0d0);  A6(2,5) = (2.0d0, -1.0d0); A6(3,5) = (3.0d0, 0.5d0)
  A6(4,5) = (1.5d0, -0.5d0); A6(5,5) = (0.01d0, 0.0d0)
  A6(1,6) = (2.0d0, -1.0d0); A6(2,6) = (1.0d0, 1.0d0);  A6(3,6) = (0.5d0, 0.5d0)
  A6(4,6) = (2.0d0, 0.0d0);  A6(5,6) = (5.0d0, 1.0d0);  A6(6,6) = (0.02d0, 0.0d0)
  call ZHETF2('U', n, A6, 6, IPIV6, INFO)
  ! ZHETRS2 never reads the strictly lower triangle: fill it with junk. Give the
  ! 2x2 block's diagonal entries imaginary parts, which ZHETRS2 divides through.
  do j = 1, n
    do i = j+1, n
      A6(i,j) = dcmplx(0.25d0*i, -0.125d0*j)
    end do
  end do
  A6(5,5) = dcmplx(dble(A6(5,5)), 0.003d0)
  A6(6,6) = dcmplx(dble(A6(6,6)), -0.004d0)
  B6(1,1) = (1.0d0, 0.0d0)
  B6(2,1) = (2.0d0, -1.0d0)
  B6(3,1) = (0.5d0, 0.5d0)
  B6(4,1) = (-1.0d0, 3.0d0)
  B6(5,1) = (2.0d0, 0.0d0)
  B6(6,1) = (1.0d0, -1.0d0)
  call begin_test('upper_6x6_2x2')
  call print_array('a_factored', A6_r, 2*6*n)
  call print_int_array('ipiv', IPIV6, n)
  call ZHETRS2('U', n, 1, A6, 6, IPIV6, B6, 6, WORK6, INFO)
  call print_int('info', INFO)
  call print_array('B', B6_r, 2*n)
  call end_test()

  ! Test 4: Lower, 6x6, 1 RHS: ZHETF2 makes a 2x2 pivot in rows 1:2 whose D has
  ! distinct, nonzero diagonal entries and a complex off-diagonal entry.
  n = 6
  A6 = (0.0d0, 0.0d0)
  A6(1,1) = (0.01d0, 0.0d0)
  A6(2,1) = (5.0d0, -1.0d0); A6(2,2) = (0.02d0, 0.0d0)
  A6(3,1) = (1.0d0, 1.0d0);  A6(3,2) = (2.0d0, -1.0d0); A6(3,3) = (8.0d0, 0.0d0)
  A6(4,1) = (0.5d0, -0.5d0); A6(4,2) = (1.0d0, 1.0d0);  A6(4,3) = (3.0d0, 0.0d0)
  A6(4,4) = (7.0d0, 0.0d0)
  A6(5,1) = (2.0d0, 0.0d0);  A6(5,2) = (1.5d0, -0.5d0); A6(5,3) = (0.0d0, 2.0d0)
  A6(5,4) = (1.0d0, 0.5d0);  A6(5,5) = (6.0d0, 0.0d0)
  A6(6,1) = (1.0d0, -1.0d0); A6(6,2) = (0.0d0, -3.0d0); A6(6,3) = (1.0d0, 0.0d0)
  A6(6,4) = (2.0d0, -2.0d0); A6(6,5) = (0.5d0, 1.0d0);  A6(6,6) = (5.0d0, 0.0d0)
  call ZHETF2('L', n, A6, 6, IPIV6, INFO)
  ! ZHETRS2 never reads the strictly upper triangle: fill it with junk. Give the
  ! 2x2 block's diagonal entries imaginary parts, which ZHETRS2 divides through.
  do j = 1, n
    do i = 1, j-1
      A6(i,j) = dcmplx(-0.125d0*i, 0.25d0*j)
    end do
  end do
  A6(1,1) = dcmplx(dble(A6(1,1)), 0.003d0)
  A6(2,2) = dcmplx(dble(A6(2,2)), -0.004d0)
  B6(1,1) = (1.0d0, 0.0d0)
  B6(2,1) = (2.0d0, -1.0d0)
  B6(3,1) = (0.5d0, 0.5d0)
  B6(4,1) = (-1.0d0, 3.0d0)
  B6(5,1) = (2.0d0, 0.0d0)
  B6(6,1) = (1.0d0, -1.0d0)
  call begin_test('lower_6x6_2x2')
  call print_array('a_factored', A6_r, 2*6*n)
  call print_int_array('ipiv', IPIV6, n)
  call ZHETRS2('L', n, 1, A6, 6, IPIV6, B6, 6, WORK6, INFO)
  call print_int('info', INFO)
  call print_array('B', B6_r, 2*n)
  call end_test()

end program
