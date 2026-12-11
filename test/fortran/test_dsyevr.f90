program test_dsyevr
  use test_utils
  implicit none

  integer, parameter :: NMAX = 4
  integer :: N, LDA, LDZ, LWORK, LIWORK, IL, IU, M, INFO, i, j
  double precision :: A(NMAX, NMAX), Z(NMAX, NMAX), WORK(512)
  double precision :: W(NMAX)
  integer :: IWORK(512), ISUPPZ(2*NMAX)
  double precision :: VL, VU, ABSTOL
  double precision :: Aflat(NMAX*NMAX), Zflat(NMAX*NMAX)
  integer, parameter :: NBIG = 48
  double precision :: A2(NBIG, NBIG), Z2(NBIG, NBIG), W2(NBIG), X(2*NBIG)
  double precision :: A2flat(NBIG*NBIG), WORK2(26*NBIG)
  integer :: IWORK2(10*NBIG), ISUPPZ2(2*NBIG), ISEED4(4)
  double precision :: DLAMCH, DD(NBIG), EE(NBIG)
  external DLAMCH

  LWORK = 512
  LIWORK = 512
  ABSTOL = 0.0d0

  ! =====================================================
  ! Test 1: JOBZ='V', RANGE='A', UPLO='L', 4x4
  ! Diagonally dominant symmetric matrix
  ! =====================================================
  N = 4
  LDA = NMAX
  LDZ = NMAX

  ! Pack column-major lower triangle only (Fortran reads lower)
  A = 0.0d0
  A(1,1) = 10.0d0
  A(2,1) =  1.0d0;  A(2,2) = 8.0d0
  A(3,1) =  0.5d0;  A(3,2) = 0.5d0;  A(3,3) = 12.0d0
  A(4,1) =  0.25d0; A(4,2) = 0.0d0;  A(4,3) =  1.0d0;  A(4,4) = 6.0d0

  ! Save A for printing (pack the full symmetric matrix column-major)
  do j = 1, N
    do i = 1, N
      if (i >= j) then
        Aflat((j-1)*N + i) = A(i,j)
      else
        Aflat((j-1)*N + i) = A(j,i)
      end if
    end do
  end do

  call DSYEVR('V', 'A', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('V_A_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('A_in', Aflat, N*N)
  call print_array('w', W, M)
  call print_matrix('Z', Z, LDZ, N, M)
  call print_int_array('ISUPPZ', ISUPPZ, 2*M)
  call end_test()

  ! =====================================================
  ! Test 2: JOBZ='V', RANGE='A', UPLO='U', 4x4
  ! Same matrix but stored as upper triangle
  ! =====================================================
  N = 4

  A = 0.0d0
  A(1,1) = 10.0d0
  A(1,2) =  1.0d0;  A(2,2) = 8.0d0
  A(1,3) =  0.5d0;  A(2,3) = 0.5d0;  A(3,3) = 12.0d0
  A(1,4) =  0.25d0; A(2,4) = 0.0d0;  A(3,4) =  1.0d0;  A(4,4) = 6.0d0

  call DSYEVR('V', 'A', 'U', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('V_A_U')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call print_matrix('Z', Z, LDZ, N, M)
  call print_int_array('ISUPPZ', ISUPPZ, 2*M)
  call end_test()

  ! =====================================================
  ! Test 3: JOBZ='N', RANGE='A', UPLO='L'
  ! Eigenvalues only
  ! =====================================================
  N = 4

  A = 0.0d0
  A(1,1) = 10.0d0
  A(2,1) =  1.0d0;  A(2,2) = 8.0d0
  A(3,1) =  0.5d0;  A(3,2) = 0.5d0;  A(3,3) = 12.0d0
  A(4,1) =  0.25d0; A(4,2) = 0.0d0;  A(4,3) =  1.0d0;  A(4,4) = 6.0d0

  call DSYEVR('N', 'A', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N_A_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call end_test()

  ! =====================================================
  ! Test 4: JOBZ='V', RANGE='V', UPLO='L'
  ! Value range: eigenvalues in (7, 11)
  ! =====================================================
  N = 4

  A = 0.0d0
  A(1,1) = 10.0d0
  A(2,1) =  1.0d0;  A(2,2) = 8.0d0
  A(3,1) =  0.5d0;  A(3,2) = 0.5d0;  A(3,3) = 12.0d0
  A(4,1) =  0.25d0; A(4,2) = 0.0d0;  A(4,3) =  1.0d0;  A(4,4) = 6.0d0

  VL = 7.0d0
  VU = 11.0d0
  call DSYEVR('V', 'V', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('V_V_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  if (M > 0) then
    call print_matrix('Z', Z, LDZ, N, M)
  end if
  call end_test()

  ! =====================================================
  ! Test 5: JOBZ='V', RANGE='I', UPLO='L'
  ! Index range: eigenvalues 2 through 3
  ! =====================================================
  N = 4

  A = 0.0d0
  A(1,1) = 10.0d0
  A(2,1) =  1.0d0;  A(2,2) = 8.0d0
  A(3,1) =  0.5d0;  A(3,2) = 0.5d0;  A(3,3) = 12.0d0
  A(4,1) =  0.25d0; A(4,2) = 0.0d0;  A(4,3) =  1.0d0;  A(4,4) = 6.0d0

  IL = 2
  IU = 3
  call DSYEVR('V', 'I', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('V_I_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call print_matrix('Z', Z, LDZ, N, M)
  call end_test()

  ! =====================================================
  ! Test 6: N=0
  ! =====================================================
  N = 0
  call DSYEVR('V', 'A', 'L', N, A, NMAX, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, NMAX, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N0')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! =====================================================
  ! Test 7: N=1
  ! =====================================================
  N = 1
  A(1,1) = 5.0d0
  call DSYEVR('V', 'A', 'L', N, A, NMAX, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, NMAX, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N1')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call print_matrix('Z', Z, NMAX, N, M)
  call end_test()

  ! =====================================================
  ! Test 7b: N=1 with LWORK = LIWORK = 1, the 3.12.1 minimum
  ! (3.12.0 demanded 26 and 10)
  ! =====================================================
  N = 1
  A(1,1) = -3.0d0
  call DSYEVR('V', 'A', 'U', N, A, NMAX, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, NMAX, ISUPPZ, WORK, 1, IWORK, 1, INFO)
  call begin_test('N1_minwork')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call print_matrix('Z', Z, NMAX, N, M)
  call end_test()

  ! =====================================================
  ! Test 8: JOBZ='N', RANGE='V', UPLO='U'
  ! Eigenvalues only, value range, upper
  ! =====================================================
  N = 4

  A = 0.0d0
  A(1,1) = 10.0d0
  A(1,2) =  1.0d0;  A(2,2) = 8.0d0
  A(1,3) =  0.5d0;  A(2,3) = 0.5d0;  A(3,3) = 12.0d0
  A(1,4) =  0.25d0; A(2,4) = 0.0d0;  A(3,4) =  1.0d0;  A(4,4) = 6.0d0

  VL = 7.0d0
  VU = 11.0d0
  call DSYEVR('N', 'V', 'U', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N_V_U')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call end_test()

  ! =====================================================
  ! Test 9: JOBZ='N', RANGE='I', UPLO='L'
  ! Eigenvalues only, index range
  ! =====================================================
  N = 4

  A = 0.0d0
  A(1,1) = 10.0d0
  A(2,1) =  1.0d0;  A(2,2) = 8.0d0
  A(3,1) =  0.5d0;  A(3,2) = 0.5d0;  A(3,3) = 12.0d0
  A(4,1) =  0.25d0; A(4,2) = 0.0d0;  A(4,3) =  1.0d0;  A(4,4) = 6.0d0

  IL = 1
  IU = 2
  call DSYEVR('N', 'I', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N_I_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call end_test()

  ! =====================================================
  ! Test 10: JOBZ='V', RANGE='I' with IL = 1, IU = N (DSTEMR path)
  ! =====================================================
  N = 4
  A = 0.0d0
  A(1,1) = 10.0d0
  A(2,1) =  1.0d0;  A(2,2) = 8.0d0
  A(3,1) =  0.5d0;  A(3,2) = 0.5d0;  A(3,3) = 12.0d0
  A(4,1) =  0.25d0; A(4,2) = 0.0d0;  A(4,3) =  1.0d0;  A(4,4) = 6.0d0
  IL = 1
  IU = N
  ISUPPZ = 0
  call DSYEVR('V', 'I', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('V_I_full_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call print_matrix('Z', Z, LDZ, N, M)
  call print_int_array('ISUPPZ', ISUPPZ, 2*M)
  call end_test()

  ! =====================================================
  ! Tests 11-13: N = 12, diagonal |2i-13|/2, subdiagonal 1, the rest
  ! 1e-3*sin(i*j): pairs of close eigenvalues; RANGE='A' (DSTEMR path),
  ! with LWORK = 26*N, LIWORK = 10*N
  ! =====================================================
  N = 12

  call build_n12()
  ISUPPZ2 = 0
  call DSYEVR('V', 'A', 'L', N, A2, NBIG, VL, VU, IL, IU, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 26*N, IWORK2, 10*N, INFO)
  call begin_test('V_A_n12_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('A_in', A2flat, N*N)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
  call end_test()

  call build_n12()
  ISUPPZ2 = 0
  call DSYEVR('V', 'A', 'U', N, A2, NBIG, VL, VU, IL, IU, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 26*N, IWORK2, 10*N, INFO)
  call begin_test('V_A_n12_U')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('A_in', A2flat, N*N)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
  call end_test()

  call build_n12()
  ISUPPZ2 = 0
  call DSYEVR('V', 'A', 'U', N, A2, NBIG, VL, VU, IL, IU, 1.0d-3, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 26*N, IWORK2, 10*N, INFO)
  call begin_test('V_A_n12_abstol_U')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('A_in', A2flat, N*N)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
  call end_test()

  ! =====================================================
  ! Test 14: tridiagonal A of order 48, glued Wilkinson W21+ blocks (DLARNV
  ! seed 70), where DSTEMR fails (INFO = 22): DSYEVR falls back to DSTEBZ
  ! and DSTEIN
  ! =====================================================
  N = NBIG
  ISEED4 = (/ 70, 4, 7, 1 /)
  call DLARNV( 1, ISEED4, 2*N, X )
  A2 = 0.0d0
  do i = 1, N
    A2(i,i) = dble(abs(mod(i-1,21)-10))
    if (i < N) then
      A2(i+1,i) = 1.0d0
      if (mod(i,21)==0) A2(i+1,i) = 10.0d0**(-X(i)*14)
      A2(i,i+1) = A2(i+1,i)
    end if
  end do
  do j = 1, N
    do i = 1, N
      A2flat((j-1)*N + i) = A2(i,j)
    end do
  end do
  ISUPPZ2 = 0
  call DSYEVR('V', 'A', 'L', N, A2, NBIG, VL, VU, IL, IU, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 26*N, IWORK2, 10*N, INFO)
  call begin_test('dstemr_fails')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('A_in', A2flat, N*N)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
  call end_test()

  ! =====================================================
  ! Test 15: graded tridiagonal A (DLARRR accepts it) with ABSTOL = 2*N*EPS
  ! exactly: TRYRAC is set, so DLARRJ refines the eigenvalues
  ! =====================================================
  N = 6
  do i = 1, N
    DD(i) = 10.0d0**(i-1)
    EE(i) = 0.1d0 * 10.0d0**(i-1)
  end do
  call build_tridiag()
  ISUPPZ2 = 0
  call DSYEVR('V', 'A', 'L', N, A2, NBIG, VL, VU, IL, IU, 2.0d0*N*DLAMCH('Precision'), &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 26*N, IWORK2, 10*N, INFO)
  call begin_test('graded_abstol_2neps')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('A_in', A2flat, N*N)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
  call end_test()

  ! =====================================================
  ! Test 16: split tridiagonal A whose blocks' eigenvalues interleave,
  ! RANGE='I' (DSTEBZ with ORDER = 'B', then DSTEIN)
  ! =====================================================
  N = 5
  DD(1:5) = (/ 4.0d0, 10.0d0, 6.0d0, 8.0d0, 12.0d0 /)
  EE(1:4) = (/ 1.0d0, 0.0d0, 1.0d0, 0.5d0 /)
  call build_tridiag()
  call DSYEVR('V', 'I', 'U', N, A2, NBIG, VL, VU, 2, 4, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 26*N, IWORK2, 10*N, INFO)
  call begin_test('V_I_split')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('A_in', A2flat, N*N)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call end_test()

contains

  subroutine build_tridiag()
    integer :: ii, jj
    A2 = 0.0d0
    do ii = 1, N
      A2(ii,ii) = DD(ii)
      if (ii < N) then
        A2(ii+1,ii) = EE(ii)
        A2(ii,ii+1) = EE(ii)
      end if
    end do
    do jj = 1, N
      do ii = 1, N
        A2flat((jj-1)*N + ii) = A2(ii,jj)
      end do
    end do
  end subroutine

  subroutine build_n12()
    integer :: ii, jj
    A2 = 0.0d0
    do jj = 1, N
      do ii = 1, N
        if (ii == jj) then
          A2(ii,jj) = dble(abs(2*ii - 13)) / 2.0d0
        else if (abs(ii - jj) == 1) then
          A2(ii,jj) = 1.0d0
        else
          A2(ii,jj) = 1.0d-3 * sin(dble(ii*jj))
        end if
        A2flat((jj-1)*N + ii) = A2(ii,jj)
      end do
    end do
  end subroutine

end program
