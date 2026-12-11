program test_dstevr
  use test_utils
  implicit none

  integer, parameter :: NMAX = 5
  integer :: N, LDZ, LWORK, LIWORK, IL, IU, M, INFO, i
  double precision :: D(NMAX), E(NMAX), W(NMAX), Z(NMAX, NMAX), WORK(512)
  integer :: IWORK(512), ISUPPZ(2*NMAX)
  double precision :: VL, VU, ABSTOL
  double precision :: D_save(NMAX), E_save(NMAX)
  integer, parameter :: NBIG = 48
  double precision :: D2(NBIG), E2(NBIG), W2(NBIG), Z2(NBIG, NBIG), X(2*NBIG)
  double precision :: D2_save(NBIG), E2_save(NBIG), WORK2(20*NBIG)
  integer :: IWORK2(10*NBIG), ISUPPZ2(2*NBIG), ISEED4(4)
  double precision :: DLAMCH
  external DLAMCH

  LWORK = 512
  LIWORK = 512
  ABSTOL = 0.0d0

  ! =====================================================
  ! Test 1: JOBZ='V', RANGE='A', 5x5 tridiagonal
  ! Diagonally dominant
  ! =====================================================
  N = 5
  LDZ = NMAX

  D(1) = 4.0d0;  D(2) = 6.0d0;  D(3) = 8.0d0;  D(4) = 10.0d0; D(5) = 12.0d0
  E(1) = 1.0d0;  E(2) = 0.5d0;  E(3) = 1.0d0;  E(4) = 0.5d0

  D_save(1:N) = D(1:N)
  E_save(1:N-1) = E(1:N-1)

  call DSTEVR('V', 'A', N, D, E, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('V_A')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('D_in', D_save, N)
  call print_array('E_in', E_save, N-1)
  call print_array('w', W, M)
  call print_matrix('Z', Z, LDZ, N, M)
  call print_int_array('ISUPPZ', ISUPPZ, 2*M)
  call end_test()

  ! =====================================================
  ! Test 2: JOBZ='N', RANGE='A'
  ! Eigenvalues only
  ! =====================================================
  N = 5

  D(1) = 4.0d0;  D(2) = 6.0d0;  D(3) = 8.0d0;  D(4) = 10.0d0; D(5) = 12.0d0
  E(1) = 1.0d0;  E(2) = 0.5d0;  E(3) = 1.0d0;  E(4) = 0.5d0

  call DSTEVR('N', 'A', N, D, E, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N_A')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call end_test()

  ! =====================================================
  ! Test 3: JOBZ='V', RANGE='V'
  ! Value range: eigenvalues in (5, 9)
  ! =====================================================
  N = 5

  D(1) = 4.0d0;  D(2) = 6.0d0;  D(3) = 8.0d0;  D(4) = 10.0d0; D(5) = 12.0d0
  E(1) = 1.0d0;  E(2) = 0.5d0;  E(3) = 1.0d0;  E(4) = 0.5d0

  VL = 5.0d0
  VU = 9.0d0
  call DSTEVR('V', 'V', N, D, E, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('V_V')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  if (M > 0) then
    call print_matrix('Z', Z, LDZ, N, M)
  end if
  call end_test()

  ! =====================================================
  ! Test 4: JOBZ='V', RANGE='I'
  ! Index range: eigenvalues 2 through 4
  ! =====================================================
  N = 5

  D(1) = 4.0d0;  D(2) = 6.0d0;  D(3) = 8.0d0;  D(4) = 10.0d0; D(5) = 12.0d0
  E(1) = 1.0d0;  E(2) = 0.5d0;  E(3) = 1.0d0;  E(4) = 0.5d0

  IL = 2
  IU = 4
  call DSTEVR('V', 'I', N, D, E, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('V_I')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call print_matrix('Z', Z, LDZ, N, M)
  call end_test()

  ! =====================================================
  ! Test 5: N=0
  ! =====================================================
  N = 0
  call DSTEVR('V', 'A', N, D, E, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, NMAX, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N0')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! =====================================================
  ! Test 6: N=1
  ! =====================================================
  N = 1
  D(1) = 7.0d0
  call DSTEVR('V', 'A', N, D, E, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, NMAX, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N1')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call print_matrix('Z', Z, NMAX, N, M)
  call end_test()

  ! =====================================================
  ! Test 7: JOBZ='N', RANGE='V'
  ! Eigenvalues only, value range
  ! =====================================================
  N = 5

  D(1) = 4.0d0;  D(2) = 6.0d0;  D(3) = 8.0d0;  D(4) = 10.0d0; D(5) = 12.0d0
  E(1) = 1.0d0;  E(2) = 0.5d0;  E(3) = 1.0d0;  E(4) = 0.5d0

  VL = 5.0d0
  VU = 9.0d0
  call DSTEVR('N', 'V', N, D, E, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N_V')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call end_test()

  ! =====================================================
  ! Test 8: JOBZ='N', RANGE='I'
  ! Eigenvalues only, index range
  ! =====================================================
  N = 5

  D(1) = 4.0d0;  D(2) = 6.0d0;  D(3) = 8.0d0;  D(4) = 10.0d0; D(5) = 12.0d0
  E(1) = 1.0d0;  E(2) = 0.5d0;  E(3) = 1.0d0;  E(4) = 0.5d0

  IL = 1
  IU = 3
  call DSTEVR('N', 'I', N, D, E, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('N_I')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call end_test()

  ! =====================================================
  ! Test 9: JOBZ='V', RANGE='I' with IL = 1, IU = N (DSTEMR path)
  ! =====================================================
  N = 5

  D(1) = 4.0d0;  D(2) = 6.0d0;  D(3) = 8.0d0;  D(4) = 10.0d0; D(5) = 12.0d0
  E(1) = 1.0d0;  E(2) = 0.5d0;  E(3) = 1.0d0;  E(4) = 0.5d0

  IL = 1
  IU = N
  ISUPPZ = 0
  call DSTEVR('V', 'I', N, D, E, VL, VU, IL, IU, ABSTOL, &
              M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK, INFO)
  call begin_test('V_I_full')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('w', W, M)
  call print_matrix('Z', Z, LDZ, N, M)
  call print_int_array('ISUPPZ', ISUPPZ, 2*M)
  call end_test()

  ! =====================================================
  ! Tests 10-11: N = 12, D = |2i-13|/2 (pairs of close eigenvalues),
  ! E = 1, RANGE='A' (DSTEMR path), with ABSTOL = 0 (TRYRAC) and 1e-3 (not)
  ! =====================================================
  N = 12
  do i = 1, N
    D2_save(i) = dble(abs(2*i - 13)) / 2.0d0
    E2_save(i) = 1.0d0
  end do
  D2(1:N) = D2_save(1:N)
  E2(1:N) = E2_save(1:N)
  ISUPPZ2 = 0
  call DSTEVR('V', 'A', N, D2, E2, VL, VU, IL, IU, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 20*N, IWORK2, 10*N, INFO)
  call begin_test('V_A_n12')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('D_in', D2_save, N)
  call print_array('E_in', E2_save, N-1)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
  call end_test()

  D2(1:N) = D2_save(1:N)
  E2(1:N) = E2_save(1:N)
  ISUPPZ2 = 0
  call DSTEVR('V', 'A', N, D2, E2, VL, VU, IL, IU, 1.0d-3, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 20*N, IWORK2, 10*N, INFO)
  call begin_test('V_A_n12_abstol')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('D_in', D2_save, N)
  call print_array('E_in', E2_save, N-1)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
  call end_test()

  ! =====================================================
  ! Test 12: glued Wilkinson W21+ blocks (DLARNV seed 70) where DSTEMR
  ! fails (INFO = 22): DSTEVR falls back to DSTEBZ and DSTEIN
  ! =====================================================
  N = NBIG
  ISEED4 = (/ 70, 4, 7, 1 /)
  call DLARNV( 1, ISEED4, 2*N, X )
  do i = 1, N
    D2_save(i) = dble(abs(mod(i-1,21)-10))
    E2_save(i) = 1.0d0
    if (mod(i,21)==0) E2_save(i) = 10.0d0**(-X(i)*14)
  end do
  D2(1:N) = D2_save(1:N)
  E2(1:N) = E2_save(1:N)
  ISUPPZ2 = 0
  call DSTEVR('V', 'A', N, D2, E2, VL, VU, IL, IU, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 20*N, IWORK2, 10*N, INFO)
  call begin_test('dstemr_fails')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('D_in', D2_save, N)
  call print_array('E_in', E2_save, N-1)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
  call end_test()

  ! =====================================================
  ! Test 13: graded matrix (DLARRR accepts it) with ABSTOL = 2*N*EPS
  ! exactly: TRYRAC is set, so DLARRJ refines the eigenvalues
  ! =====================================================
  N = 6
  do i = 1, N
    D2_save(i) = 10.0d0**(i-1)
    E2_save(i) = 0.1d0 * 10.0d0**(i-1)
  end do
  D2(1:N) = D2_save(1:N)
  E2(1:N) = E2_save(1:N)
  ISUPPZ2 = 0
  call DSTEVR('V', 'A', N, D2, E2, VL, VU, IL, IU, 2.0d0*N*DLAMCH('Precision'), &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 20*N, IWORK2, 10*N, INFO)
  call begin_test('graded_abstol_2neps')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('D_in', D2_save, N)
  call print_array('E_in', E2_save, N-1)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call print_int_array('ISUPPZ', ISUPPZ2, 2*M)
  call end_test()

  ! =====================================================
  ! Test 14: split matrix whose blocks' eigenvalues interleave, RANGE='I'
  ! (DSTEBZ with ORDER = 'B', then DSTEIN)
  ! =====================================================
  N = 5
  D2_save(1:5) = (/ 4.0d0, 10.0d0, 6.0d0, 8.0d0, 12.0d0 /)
  E2_save(1:4) = (/ 1.0d0, 0.0d0, 1.0d0, 0.5d0 /)
  D2(1:N) = D2_save(1:N)
  E2(1:N) = E2_save(1:N)
  call DSTEVR('V', 'I', N, D2, E2, VL, VU, 2, 4, 0.0d0, &
              M, W2, Z2, NBIG, ISUPPZ2, WORK2, 20*N, IWORK2, 10*N, INFO)
  call begin_test('V_I_split')
  call print_int('N', N)
  call print_int('M', M)
  call print_int('info', INFO)
  call print_array('D_in', D2_save, N)
  call print_array('E_in', E2_save, N-1)
  call print_array('w', W2, M)
  call print_matrix('Z', Z2, NBIG, N, M)
  call end_test()

end program
