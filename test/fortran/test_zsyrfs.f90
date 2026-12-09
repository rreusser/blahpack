program test_zsyrfs
  use test_utils
  implicit none

  integer, parameter :: NMAX = 4, LWMAX = 256
  complex*16 :: A(NMAX, NMAX), AF(NMAX, NMAX), B(NMAX, 1), X(NMAX, 1)
  complex*16 :: WORK(LWMAX)
  double precision :: FERR(1), BERR(1), RWORK(NMAX)
  double precision :: X_r(2*NMAX), AF_r(2*NMAX*NMAX), B_r(2*NMAX), A_r(2*NMAX*NMAX)
  equivalence (X, X_r)
  complex*16 :: AFflat(NMAX*NMAX)
  double precision :: AFflat_r(2*NMAX*NMAX)
  equivalence (AFflat, AFflat_r)
  complex*16 :: Aflat(NMAX*NMAX)
  double precision :: Aflat_r(2*NMAX*NMAX)
  equivalence (Aflat, Aflat_r)
  complex*16 :: Bflat(NMAX)
  double precision :: Bflat_r(2*NMAX)
  equivalence (Bflat, Bflat_r)
  complex*16 :: Xinit(NMAX)
  double precision :: Xinit_r(2*NMAX)
  equivalence (Xinit, Xinit_r)
  integer :: IPIV(NMAX), INFO, n, nrhs, i, j
  complex*16 :: A2(16), AF2(16), B2(8), X2(8)
  double precision :: A2_r(32), AF2_r(32), B2_r(16), X2_r(16), FERR2(2), BERR2(2)
  equivalence (A2, A2_r)
  equivalence (AF2, AF2_r)
  equivalence (B2, B2_r)
  equivalence (X2, X2_r)

  ! Test 1: Upper, 4x4 symmetric (not Hermitian), 1 RHS
  n = 4
  nrhs = 1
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

  ! Pack A column-major flat
  do j = 1, n
    do i = 1, n
      Aflat((j-1)*n+i) = A(i, j)
    end do
  end do

  AF = A
  call ZSYTRF('U', n, AF, NMAX, IPIV, WORK, LWMAX, INFO)

  ! Pack AF column-major flat
  do j = 1, n
    do i = 1, n
      AFflat((j-1)*n+i) = AF(i, j)
    end do
  end do

  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  B(4,1) = (0.5d0, -0.5d0)
  do i = 1, n
    Bflat(i) = B(i, 1)
  end do

  X = B
  call ZSYTRS('U', n, nrhs, AF, NMAX, IPIV, X, NMAX, INFO)
  ! Save initial X before refinement
  do i = 1, n
    Xinit(i) = X(i, 1)
  end do

  call ZSYRFS('U', n, nrhs, A, NMAX, AF, NMAX, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('upper_4x4')
  call print_int('info', INFO)
  call print_array('A', Aflat_r, 2*n*n)
  call print_array('AF', AFflat_r, 2*n*n)
  call print_int_array('ipiv', IPIV, n)
  call print_array('B', Bflat_r, 2*n)
  call print_array('Xinit', Xinit_r, 2*n)
  call print_array('X', X_r, 2*n)
  call print_array('ferr', FERR, 1)
  call print_array('berr', BERR, 1)
  call end_test()

  ! Test 2: Lower, 4x4 symmetric, 1 RHS
  n = 4
  nrhs = 1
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

  do j = 1, n
    do i = 1, n
      Aflat((j-1)*n+i) = A(i, j)
    end do
  end do

  AF = A
  call ZSYTRF('L', n, AF, NMAX, IPIV, WORK, LWMAX, INFO)

  do j = 1, n
    do i = 1, n
      AFflat((j-1)*n+i) = AF(i, j)
    end do
  end do

  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  B(4,1) = (0.5d0, -0.5d0)
  do i = 1, n
    Bflat(i) = B(i, 1)
  end do

  X = B
  call ZSYTRS('L', n, nrhs, AF, NMAX, IPIV, X, NMAX, INFO)
  do i = 1, n
    Xinit(i) = X(i, 1)
  end do

  call ZSYRFS('L', n, nrhs, A, NMAX, AF, NMAX, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('lower_4x4')
  call print_int('info', INFO)
  call print_array('A', Aflat_r, 2*n*n)
  call print_array('AF', AFflat_r, 2*n*n)
  call print_int_array('ipiv', IPIV, n)
  call print_array('B', Bflat_r, 2*n)
  call print_array('Xinit', Xinit_r, 2*n)
  call print_array('X', X_r, 2*n)
  call print_array('ferr', FERR, 1)
  call print_array('berr', BERR, 1)
  call end_test()

  ! Test 3: N=0
  FERR = 99.0d0
  BERR = 99.0d0
  call ZSYRFS('U', 0, 1, A, NMAX, AF, NMAX, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('n0')
  call print_int('info', INFO)
  call print_array('ferr', FERR, 1)
  call print_array('berr', BERR, 1)
  call end_test()

  ! Inexact factor: AF is the factorization of 4*A, not of A, so each
  ! refinement step removes only a quarter of the error and BERR stays far
  ! from zero. Row and column 4 of A are decoupled from the rest; in the
  ! second right-hand side B(4) = X(4) = 0, so row 4 of |A|*|X| + |B| is
  ! zero and BERR takes the SAFE1 branch there. Upper, 4x4, 2 RHS.
  n = 4
  A2 = (0.0d0, 0.0d0)
  A2(1) = (4.0d0, 1.0d0)
  A2(5) = (1.0d0, 2.0d0);  A2(6) = (5.0d0, -1.0d0)
  A2(9) = (0.5d0, -1.0d0); A2(10) = (2.0d0, 1.0d0); A2(11) = (4.0d0, 2.0d0)
  A2(16) = (6.0d0, -3.0d0)
  AF2 = 4.0d0 * A2
  call ZSYTRF('U', n, AF2, n, IPIV, WORK, LWMAX, INFO)
  B2(1) = (1.0d0, 0.0d0); B2(2) = (2.0d0, 1.0d0); B2(3) = (-1.0d0, 3.0d0)
  B2(4) = (0.5d0, -0.5d0)
  B2(5) = (1.0d0, 0.0d0); B2(6) = (2.0d0, 1.0d0); B2(7) = (-1.0d0, 3.0d0)
  B2(8) = (0.0d0, 0.0d0)
  X2(1:7) = (0.5d0, 0.25d0); X2(8) = (0.0d0, 0.0d0)
  call begin_test('inexact_factor')
  call print_array('A', A2_r, 32)
  call print_array('AF', AF2_r, 32)
  call print_int_array('ipiv', IPIV, n)
  call print_array('B', B2_r, 16)
  call print_array('Xinit', X2_r, 16)
  call ZSYRFS('U', n, 2, A2, n, AF2, n, IPIV, B2, n, X2, n, &
              FERR2, BERR2, WORK, RWORK, INFO)
  call print_int('info', INFO)
  call print_array('X', X2_r, 16)
  call print_array('ferr', FERR2, 2)
  call print_array('berr', BERR2, 2)
  call end_test()

end program
