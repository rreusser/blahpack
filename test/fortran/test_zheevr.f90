program test_zheevr
  use test_utils
  implicit none

  integer, parameter :: NMAX = 4
  integer :: N, LDA, LDZ, LWORK, LRWORK, LIWORK, IL, IU, M, INFO, i, j
  complex*16 :: A(NMAX, NMAX), Z(NMAX, NMAX), WORK(256)
  double precision :: W(NMAX), RWORK(256)
  integer :: IWORK(256), ISUPPZ(2*NMAX)
  double precision :: VL, VU, ABSTOL

  ! For printing complex arrays via EQUIVALENCE
  double precision :: Aflat_r(2*NMAX*NMAX), Zflat_r(2*NMAX*NMAX)
  complex*16 :: Aflat(NMAX*NMAX), Zflat(NMAX*NMAX)
  equivalence (Aflat, Aflat_r)
  equivalence (Zflat, Zflat_r)
  integer, parameter :: NBIG = 48
  complex*16 :: A2(NBIG, NBIG), Z2(NBIG, NBIG), WORK2(2*NBIG)
  complex*16 :: A2flat(NBIG*NBIG), Z2flat(NBIG*NBIG)
  double precision :: A2flat_r(2*NBIG*NBIG), Z2flat_r(2*NBIG*NBIG)
  equivalence (A2flat, A2flat_r)
  equivalence (Z2flat, Z2flat_r)
  double precision :: W2(NBIG), RWORK2(24*NBIG), X(2*NBIG)
  integer :: IWORK2(10*NBIG), ISUPPZ2(2*NBIG), ISEED4(4)
  double precision :: DLAMCH, DD(NBIG), EE(NBIG)
  external DLAMCH

  LWORK = 256
  LRWORK = 256
  LIWORK = 256
  ABSTOL = 0.0d0

  ! =====================================================
  ! Test 1: JOBZ='V', RANGE='A', UPLO='L', 4x4
  ! Hermitian matrix (diag dominant, real diagonal)
  ! =====================================================
  N = 4
  LDA = NMAX
  LDZ = NMAX

  A(1,1) = dcmplx(10.0d0, 0.0d0)
  A(2,1) = dcmplx( 1.0d0,-0.5d0); A(1,2) = dcmplx( 1.0d0, 0.5d0)
  A(3,1) = dcmplx( 0.0d0, 1.0d0); A(1,3) = dcmplx( 0.0d0,-1.0d0)
  A(4,1) = dcmplx( 0.5d0, 0.0d0); A(1,4) = dcmplx( 0.5d0, 0.0d0)
  A(2,2) = dcmplx( 8.0d0, 0.0d0)
  A(3,2) = dcmplx( 0.5d0, 0.5d0); A(2,3) = dcmplx( 0.5d0,-0.5d0)
  A(4,2) = dcmplx( 0.0d0, 1.0d0); A(2,4) = dcmplx( 0.0d0,-1.0d0)
  A(3,3) = dcmplx(12.0d0, 0.0d0)
  A(4,3) = dcmplx( 1.0d0,-0.5d0); A(3,4) = dcmplx( 1.0d0, 0.5d0)
  A(4,4) = dcmplx( 6.0d0, 0.0d0)

  call ZHEEVR('V', 'A', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('V_A_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  do j = 1, M
    do i = 1, N
      Zflat((j-1)*N + i) = Z(i,j)
    end do
  end do
  call print_array('Z', Zflat_r, 2*N*M)
  call print_int_array('ISUPPZ', ISUPPZ, 2*M)
  call end_test()

  ! =====================================================
  ! Test 2: JOBZ='V', RANGE='A', UPLO='U', 4x4
  ! =====================================================
  N = 4

  A(1,1) = dcmplx(10.0d0, 0.0d0)
  A(2,1) = dcmplx( 1.0d0,-0.5d0); A(1,2) = dcmplx( 1.0d0, 0.5d0)
  A(3,1) = dcmplx( 0.0d0, 1.0d0); A(1,3) = dcmplx( 0.0d0,-1.0d0)
  A(4,1) = dcmplx( 0.5d0, 0.0d0); A(1,4) = dcmplx( 0.5d0, 0.0d0)
  A(2,2) = dcmplx( 8.0d0, 0.0d0)
  A(3,2) = dcmplx( 0.5d0, 0.5d0); A(2,3) = dcmplx( 0.5d0,-0.5d0)
  A(4,2) = dcmplx( 0.0d0, 1.0d0); A(2,4) = dcmplx( 0.0d0,-1.0d0)
  A(3,3) = dcmplx(12.0d0, 0.0d0)
  A(4,3) = dcmplx( 1.0d0,-0.5d0); A(3,4) = dcmplx( 1.0d0, 0.5d0)
  A(4,4) = dcmplx( 6.0d0, 0.0d0)

  call ZHEEVR('V', 'A', 'U', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('V_A_U')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  do j = 1, M
    do i = 1, N
      Zflat((j-1)*N + i) = Z(i,j)
    end do
  end do
  call print_array('Z', Zflat_r, 2*N*M)
  call print_int_array('ISUPPZ', ISUPPZ, 2*M)
  call end_test()

  ! =====================================================
  ! Test 3: JOBZ='N', RANGE='A', UPLO='L'
  ! Eigenvalues only
  ! =====================================================
  N = 4

  A(1,1) = dcmplx(10.0d0, 0.0d0)
  A(2,1) = dcmplx( 1.0d0,-0.5d0); A(1,2) = dcmplx( 1.0d0, 0.5d0)
  A(3,1) = dcmplx( 0.0d0, 1.0d0); A(1,3) = dcmplx( 0.0d0,-1.0d0)
  A(4,1) = dcmplx( 0.5d0, 0.0d0); A(1,4) = dcmplx( 0.5d0, 0.0d0)
  A(2,2) = dcmplx( 8.0d0, 0.0d0)
  A(3,2) = dcmplx( 0.5d0, 0.5d0); A(2,3) = dcmplx( 0.5d0,-0.5d0)
  A(4,2) = dcmplx( 0.0d0, 1.0d0); A(2,4) = dcmplx( 0.0d0,-1.0d0)
  A(3,3) = dcmplx(12.0d0, 0.0d0)
  A(4,3) = dcmplx( 1.0d0,-0.5d0); A(3,4) = dcmplx( 1.0d0, 0.5d0)
  A(4,4) = dcmplx( 6.0d0, 0.0d0)

  call ZHEEVR('N', 'A', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('N_A_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call end_test()

  ! =====================================================
  ! Test 4: JOBZ='V', RANGE='V', UPLO='L'
  ! Value range
  ! =====================================================
  N = 4

  A(1,1) = dcmplx(10.0d0, 0.0d0)
  A(2,1) = dcmplx( 1.0d0,-0.5d0); A(1,2) = dcmplx( 1.0d0, 0.5d0)
  A(3,1) = dcmplx( 0.0d0, 1.0d0); A(1,3) = dcmplx( 0.0d0,-1.0d0)
  A(4,1) = dcmplx( 0.5d0, 0.0d0); A(1,4) = dcmplx( 0.5d0, 0.0d0)
  A(2,2) = dcmplx( 8.0d0, 0.0d0)
  A(3,2) = dcmplx( 0.5d0, 0.5d0); A(2,3) = dcmplx( 0.5d0,-0.5d0)
  A(4,2) = dcmplx( 0.0d0, 1.0d0); A(2,4) = dcmplx( 0.0d0,-1.0d0)
  A(3,3) = dcmplx(12.0d0, 0.0d0)
  A(4,3) = dcmplx( 1.0d0,-0.5d0); A(3,4) = dcmplx( 1.0d0, 0.5d0)
  A(4,4) = dcmplx( 6.0d0, 0.0d0)

  VL = 7.0d0
  VU = 11.0d0
  call ZHEEVR('V', 'V', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('V_V_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  if (M > 0) then
    do j = 1, M
      do i = 1, N
        Zflat((j-1)*N + i) = Z(i,j)
      end do
    end do
    call print_array('Z', Zflat_r, 2*N*M)
  end if
  call end_test()

  ! =====================================================
  ! Test 5: JOBZ='V', RANGE='I', UPLO='L'
  ! Index range: eigenvalues 2 through 3
  ! =====================================================
  N = 4

  A(1,1) = dcmplx(10.0d0, 0.0d0)
  A(2,1) = dcmplx( 1.0d0,-0.5d0); A(1,2) = dcmplx( 1.0d0, 0.5d0)
  A(3,1) = dcmplx( 0.0d0, 1.0d0); A(1,3) = dcmplx( 0.0d0,-1.0d0)
  A(4,1) = dcmplx( 0.5d0, 0.0d0); A(1,4) = dcmplx( 0.5d0, 0.0d0)
  A(2,2) = dcmplx( 8.0d0, 0.0d0)
  A(3,2) = dcmplx( 0.5d0, 0.5d0); A(2,3) = dcmplx( 0.5d0,-0.5d0)
  A(4,2) = dcmplx( 0.0d0, 1.0d0); A(2,4) = dcmplx( 0.0d0,-1.0d0)
  A(3,3) = dcmplx(12.0d0, 0.0d0)
  A(4,3) = dcmplx( 1.0d0,-0.5d0); A(3,4) = dcmplx( 1.0d0, 0.5d0)
  A(4,4) = dcmplx( 6.0d0, 0.0d0)

  IL = 2
  IU = 3
  call ZHEEVR('V', 'I', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('V_I_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  do j = 1, M
    do i = 1, N
      Zflat((j-1)*N + i) = Z(i,j)
    end do
  end do
  call print_array('Z', Zflat_r, 2*N*M)
  call end_test()

  ! =====================================================
  ! Test 6: N=0
  ! =====================================================
  N = 0
  call ZHEEVR('V', 'A', 'L', N, A, NMAX, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, NMAX, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('N0')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! =====================================================
  ! Test 7: N=1
  ! =====================================================
  N = 1
  A(1,1) = dcmplx(5.0d0, 0.0d0)
  call ZHEEVR('V', 'A', 'L', N, A, NMAX, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, NMAX, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('N1')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  Zflat(1) = Z(1,1)
  call print_array('Z', Zflat_r, 2*N*M)
  call end_test()

  ! =====================================================
  ! Test 8: JOBZ='V', RANGE='V', UPLO='U'
  ! =====================================================
  N = 4

  A(1,1) = dcmplx(10.0d0, 0.0d0)
  A(2,1) = dcmplx( 1.0d0,-0.5d0); A(1,2) = dcmplx( 1.0d0, 0.5d0)
  A(3,1) = dcmplx( 0.0d0, 1.0d0); A(1,3) = dcmplx( 0.0d0,-1.0d0)
  A(4,1) = dcmplx( 0.5d0, 0.0d0); A(1,4) = dcmplx( 0.5d0, 0.0d0)
  A(2,2) = dcmplx( 8.0d0, 0.0d0)
  A(3,2) = dcmplx( 0.5d0, 0.5d0); A(2,3) = dcmplx( 0.5d0,-0.5d0)
  A(4,2) = dcmplx( 0.0d0, 1.0d0); A(2,4) = dcmplx( 0.0d0,-1.0d0)
  A(3,3) = dcmplx(12.0d0, 0.0d0)
  A(4,3) = dcmplx( 1.0d0,-0.5d0); A(3,4) = dcmplx( 1.0d0, 0.5d0)
  A(4,4) = dcmplx( 6.0d0, 0.0d0)

  VL = 7.0d0
  VU = 11.0d0
  call ZHEEVR('V', 'V', 'U', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('V_V_U')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  if (M > 0) then
    do j = 1, M
      do i = 1, N
        Zflat((j-1)*N + i) = Z(i,j)
      end do
    end do
    call print_array('Z', Zflat_r, 2*N*M)
  end if
  call end_test()

  ! =====================================================
  ! Ticket 0168: the scaling norm is ZLANSY('M'), which takes |A(1,1)| with
  ! its imaginary part (ZLANHE would use DBLE(A(1,1)) only). Here that puts
  ! ANRM above RMAX (about 8e76), so the reference scales A.
  ! =====================================================
  N = 2
  A = dcmplx(0.0d0, 0.0d0)
  A(1,1) = dcmplx(1.0d76, 1.0d77)
  A(2,1) = dcmplx(3.0d75, 1.0d75); A(1,2) = dcmplx(3.0d75, -1.0d75)
  A(2,2) = dcmplx(2.0d76, 0.0d0)
  call ZHEEVR('V', 'A', 'L', N, A, NMAX, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, NMAX, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('imag_diag_scale')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  do j = 1, M
    do i = 1, N
      Zflat((j-1)*N + i) = Z(i,j)
    end do
  end do
  call print_array('Z', Zflat_r, 2*N*M)
  call print_int_array('ISUPPZ', ISUPPZ, 2*M)
  call end_test()

  ! =====================================================
  ! JOBZ='V', RANGE='I' with IL = 1, IU = N (ZSTEMR path)
  ! =====================================================
  N = 4
  A(1,1) = dcmplx(10.0d0, 0.0d0)
  A(2,1) = dcmplx( 1.0d0,-0.5d0); A(1,2) = dcmplx( 1.0d0, 0.5d0)
  A(3,1) = dcmplx( 0.0d0, 1.0d0); A(1,3) = dcmplx( 0.0d0,-1.0d0)
  A(4,1) = dcmplx( 0.5d0, 0.0d0); A(1,4) = dcmplx( 0.5d0, 0.0d0)
  A(2,2) = dcmplx( 8.0d0, 0.0d0)
  A(3,2) = dcmplx( 0.5d0, 0.5d0); A(2,3) = dcmplx( 0.5d0,-0.5d0)
  A(4,2) = dcmplx( 0.0d0, 1.0d0); A(2,4) = dcmplx( 0.0d0,-1.0d0)
  A(3,3) = dcmplx(12.0d0, 0.0d0)
  A(4,3) = dcmplx( 1.0d0,-0.5d0); A(3,4) = dcmplx( 1.0d0, 0.5d0)
  A(4,4) = dcmplx( 6.0d0, 0.0d0)
  IL = 1
  IU = N
  ISUPPZ = 0
  call ZHEEVR('V', 'I', 'L', N, A, LDA, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, RWORK, LRWORK, &
              IWORK, LIWORK, INFO)
  call begin_test('V_I_full_L')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  do j = 1, M
    do i = 1, N
      Zflat((j-1)*N + i) = Z(i,j)
    end do
  end do
  call print_array('Z', Zflat_r, 2*N*M)
  call print_int_array('ISUPPZ', ISUPPZ, 2*M)
  call end_test()

  ! =====================================================
  ! N = 12 Hermitian: diagonal |2i-13|/2, subdiagonal 0.8+0.6i, the rest
  ! 1e-3*(sin(i*j) + i*cos(i+j)) below the diagonal: pairs of close
  ! eigenvalues; RANGE='A' (ZSTEMR path), with LWORK = 2*N, LRWORK = 24*N,
  ! LIWORK = 10*N
  ! =====================================================
  N = 12

  call build_n12()
  ISUPPZ2 = 0
  call ZHEEVR('V', 'A', 'L', N, A2, NBIG, VL, VU, IL, IU, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 2*N, RWORK2, 24*N, &
              IWORK2, 10*N, INFO)
  call print_big('V_A_n12_L')

  call build_n12()
  ISUPPZ2 = 0
  call ZHEEVR('V', 'A', 'U', N, A2, NBIG, VL, VU, IL, IU, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 2*N, RWORK2, 24*N, &
              IWORK2, 10*N, INFO)
  call print_big('V_A_n12_U')

  call build_n12()
  ISUPPZ2 = 0
  call ZHEEVR('V', 'A', 'U', N, A2, NBIG, VL, VU, IL, IU, 1.0d-3, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 2*N, RWORK2, 24*N, &
              IWORK2, 10*N, INFO)
  call print_big('V_A_n12_abstol_U')

  ! =====================================================
  ! Tridiagonal A of order 48, glued Wilkinson W21+ blocks (DLARNV seed 70),
  ! where ZSTEMR fails (INFO = 22): ZHEEVR falls back to DSTEBZ and ZSTEIN
  ! =====================================================
  N = NBIG
  ISEED4 = (/ 70, 4, 7, 1 /)
  call DLARNV( 1, ISEED4, 2*N, X )
  A2 = dcmplx(0.0d0, 0.0d0)
  do i = 1, N
    A2(i,i) = dcmplx(dble(abs(mod(i-1,21)-10)), 0.0d0)
    if (i < N) then
      A2(i+1,i) = dcmplx(1.0d0, 0.0d0)
      if (mod(i,21)==0) A2(i+1,i) = dcmplx(10.0d0**(-X(i)*14), 0.0d0)
      A2(i,i+1) = A2(i+1,i)
    end if
  end do
  do j = 1, N
    do i = 1, N
      A2flat((j-1)*N + i) = A2(i,j)
    end do
  end do
  ISUPPZ2 = 0
  call ZHEEVR('V', 'A', 'L', N, A2, NBIG, VL, VU, IL, IU, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 2*N, RWORK2, 24*N, &
              IWORK2, 10*N, INFO)
  call print_big('zstemr_fails')

  ! =====================================================
  ! Graded tridiagonal A (DLARRR accepts it) with ABSTOL = 2*N*EPS exactly:
  ! TRYRAC is set, so DLARRJ refines the eigenvalues
  ! =====================================================
  N = 6
  do i = 1, N
    DD(i) = 10.0d0**(i-1)
    EE(i) = 0.1d0 * 10.0d0**(i-1)
  end do
  call build_tridiag()
  ISUPPZ2 = 0
  call ZHEEVR('V', 'A', 'L', N, A2, NBIG, VL, VU, IL, IU, 2.0d0*N*DLAMCH('Precision'), &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 2*N, RWORK2, 24*N, &
              IWORK2, 10*N, INFO)
  call print_big('graded_abstol_2neps')

  ! =====================================================
  ! Split tridiagonal A whose blocks' eigenvalues interleave, RANGE='I'
  ! (DSTEBZ with ORDER = 'B', then ZSTEIN)
  ! =====================================================
  N = 5
  DD(1:5) = (/ 4.0d0, 10.0d0, 6.0d0, 8.0d0, 12.0d0 /)
  EE(1:4) = (/ 1.0d0, 0.0d0, 1.0d0, 0.5d0 /)
  call build_tridiag()
  ISUPPZ2 = 0
  call ZHEEVR('V', 'I', 'U', N, A2, NBIG, VL, VU, 2, 4, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 2*N, RWORK2, 24*N, &
              IWORK2, 10*N, INFO)
  call print_big('V_I_split')

contains

  subroutine build_tridiag()
    integer :: ii, jj
    A2 = dcmplx(0.0d0, 0.0d0)
    do ii = 1, N
      A2(ii,ii) = dcmplx(DD(ii), 0.0d0)
      if (ii < N) then
        A2(ii+1,ii) = dcmplx(EE(ii), 0.0d0)
        A2(ii,ii+1) = dcmplx(EE(ii), 0.0d0)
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
    do jj = 1, N
      do ii = 1, N
        if (ii == jj) then
          A2(ii,jj) = dcmplx(dble(abs(2*ii - 13)) / 2.0d0, 0.0d0)
        else if (ii == jj + 1) then
          A2(ii,jj) = dcmplx(0.8d0, 0.6d0)
        else if (ii > jj) then
          A2(ii,jj) = 1.0d-3 * dcmplx(sin(dble(ii*jj)), cos(dble(ii+jj)))
        end if
      end do
    end do
    do jj = 1, N
      do ii = 1, jj - 1
        A2(ii,jj) = conjg(A2(jj,ii))
      end do
    end do
    do jj = 1, N
      do ii = 1, N
        A2flat((jj-1)*N + ii) = A2(ii,jj)
      end do
    end do
  end subroutine

  subroutine print_big(name)
    character(*), intent(in) :: name
    integer :: ii, jj
    call begin_test(name)
    call print_int('N', N)
    call print_int('M', M)
    call print_int('info', INFO)
    call print_array('A_in', A2flat_r, 2*N*N)
    call print_array('w', W2, M)
    do jj = 1, M
      do ii = 1, N
        Z2flat((jj-1)*N + ii) = Z2(ii,jj)
      end do
    end do
    call print_array('Z', Z2flat_r, 2*N*M)
    call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
    call end_test()
  end subroutine

end program
