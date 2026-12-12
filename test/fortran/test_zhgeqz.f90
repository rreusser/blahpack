program test_zhgeqz
  use test_utils
  implicit none

  integer, parameter :: NMAX = 5
  complex*16 :: H(NMAX, NMAX), T(NMAX, NMAX)
  complex*16 :: Q(NMAX, NMAX), Z(NMAX, NMAX)
  complex*16 :: ALPHA(NMAX), BETA(NMAX)
  complex*16 :: WORK(NMAX)
  double precision :: RWORK(NMAX)
  double precision :: H_r(2*NMAX*NMAX), T_r(2*NMAX*NMAX)
  double precision :: Q_r(2*NMAX*NMAX), Z_r(2*NMAX*NMAX)
  double precision :: ALPHA_r(2*NMAX), BETA_r(2*NMAX)
  equivalence (H, H_r)
  equivalence (T, T_r)
  equivalence (Q, Q_r)
  equivalence (Z, Z_r)
  equivalence (ALPHA, ALPHA_r)
  equivalence (BETA, BETA_r)
  integer :: info, n, ilo, ihi, ldh, ldt, ldq, ldz, lwork
  integer :: i, j
  double precision :: negz

  ldh = NMAX
  ldt = NMAX
  ldq = NMAX
  ldz = NMAX

  ! ==================================================================
  ! Test 1: N=0 quick return
  ! ==================================================================
  n = 0
  ilo = 1
  ihi = 0
  lwork = 1
  WORK = (0.0d0, 0.0d0)

  call ZHGEQZ('E', 'N', 'N', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('n_eq_0')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call end_test()

  ! ==================================================================
  ! Test 2: N=1, trivial case
  ! ==================================================================
  n = 1
  ilo = 1
  ihi = 1
  lwork = 1

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  H(1,1) = (3.0d0, 1.0d0)
  T(1,1) = (2.0d0, 0.5d0)

  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('n_eq_1')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('H', H_r(1), 2)
  call print_array('T', T_r(1), 2)
  call print_array('alpha', ALPHA_r(1), 2)
  call print_array('beta', BETA_r(1), 2)
  call print_array('Q', Q_r(1), 2)
  call print_array('Z', Z_r(1), 2)
  call end_test()

  ! ==================================================================
  ! Test 3: 3x3 eigenvalues only (JOB='E'), already Hessenberg-triangular
  ! H is upper Hessenberg, T is upper triangular
  ! ==================================================================
  n = 3
  ilo = 1
  ihi = 3
  lwork = 3

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  ! Upper Hessenberg H
  H(1,1) = (2.0d0, 1.0d0)
  H(1,2) = (1.0d0, 0.5d0)
  H(1,3) = (0.5d0, -0.5d0)
  H(2,1) = (1.0d0, -1.0d0)
  H(2,2) = (3.0d0, 0.0d0)
  H(2,3) = (1.0d0, 1.0d0)
  ! H(3,1) = 0 (Hessenberg)
  H(3,2) = (0.5d0, 0.5d0)
  H(3,3) = (4.0d0, -1.0d0)

  ! Upper triangular T
  T(1,1) = (3.0d0, 0.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, 0.5d0)
  T(2,2) = (2.0d0, 1.0d0)
  T(2,3) = (1.0d0, 0.0d0)
  T(3,3) = (1.0d0, 0.5d0)

  call ZHGEQZ('E', 'N', 'N', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('eig_only_3x3')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 4: 3x3 Schur form (JOB='S'), COMPQ='I', COMPZ='I'
  ! Same matrix pair as test 3 (re-initialize)
  ! ==================================================================
  n = 3
  ilo = 1
  ihi = 3
  lwork = 3

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  H(1,1) = (2.0d0, 1.0d0)
  H(1,2) = (1.0d0, 0.5d0)
  H(1,3) = (0.5d0, -0.5d0)
  H(2,1) = (1.0d0, -1.0d0)
  H(2,2) = (3.0d0, 0.0d0)
  H(2,3) = (1.0d0, 1.0d0)
  H(3,2) = (0.5d0, 0.5d0)
  H(3,3) = (4.0d0, -1.0d0)

  T(1,1) = (3.0d0, 0.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, 0.5d0)
  T(2,2) = (2.0d0, 1.0d0)
  T(2,3) = (1.0d0, 0.0d0)
  T(3,3) = (1.0d0, 0.5d0)

  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('schur_3x3')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  ! Print H (Schur form S)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('H_col3', H_r(4*ldh+1), 2*n)
  ! Print T (Schur form P)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('T_col3', T_r(4*ldt+1), 2*n)
  ! Print Q
  call print_array('Q_col1', Q_r(1), 2*n)
  call print_array('Q_col2', Q_r(2*ldq+1), 2*n)
  call print_array('Q_col3', Q_r(4*ldq+1), 2*n)
  ! Print Z
  call print_array('Z_col1', Z_r(1), 2*n)
  call print_array('Z_col2', Z_r(2*ldz+1), 2*n)
  call print_array('Z_col3', Z_r(4*ldz+1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 5: 4x4 Schur form with COMPQ='I', COMPZ='I'
  ! ==================================================================
  n = 4
  ilo = 1
  ihi = 4
  lwork = 4

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  ! Upper Hessenberg H
  H(1,1) = (1.0d0, 0.5d0)
  H(1,2) = (2.0d0, -1.0d0)
  H(1,3) = (0.5d0, 0.5d0)
  H(1,4) = (1.0d0, 0.0d0)
  H(2,1) = (0.5d0, 0.3d0)
  H(2,2) = (3.0d0, 1.0d0)
  H(2,3) = (1.0d0, -0.5d0)
  H(2,4) = (0.5d0, 1.0d0)
  ! H(3,1) = 0
  H(3,2) = (0.8d0, -0.2d0)
  H(3,3) = (2.0d0, 0.0d0)
  H(3,4) = (1.5d0, 0.5d0)
  ! H(4,1) = 0, H(4,2) = 0
  H(4,3) = (0.3d0, 0.1d0)
  H(4,4) = (4.0d0, -0.5d0)

  ! Upper triangular T
  T(1,1) = (2.0d0, 0.0d0)
  T(1,2) = (0.5d0, 0.5d0)
  T(1,3) = (0.0d0, 1.0d0)
  T(1,4) = (0.5d0, 0.0d0)
  T(2,2) = (3.0d0, 1.0d0)
  T(2,3) = (1.0d0, 0.0d0)
  T(2,4) = (0.5d0, -0.5d0)
  T(3,3) = (1.0d0, 0.5d0)
  T(3,4) = (0.5d0, 0.5d0)
  T(4,4) = (2.0d0, -1.0d0)

  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('schur_4x4')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('H_col3', H_r(4*ldh+1), 2*n)
  call print_array('H_col4', H_r(6*ldh+1), 2*n)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('T_col3', T_r(4*ldt+1), 2*n)
  call print_array('T_col4', T_r(6*ldt+1), 2*n)
  call print_array('Q_col1', Q_r(1), 2*n)
  call print_array('Q_col2', Q_r(2*ldq+1), 2*n)
  call print_array('Q_col3', Q_r(4*ldq+1), 2*n)
  call print_array('Q_col4', Q_r(6*ldq+1), 2*n)
  call print_array('Z_col1', Z_r(1), 2*n)
  call print_array('Z_col2', Z_r(2*ldz+1), 2*n)
  call print_array('Z_col3', Z_r(4*ldz+1), 2*n)
  call print_array('Z_col4', Z_r(6*ldz+1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 6: IHI < ILO (skip QZ steps, only set eigenvalues)
  ! ==================================================================
  n = 3
  ilo = 2
  ihi = 1
  lwork = 3

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  ! Diagonal H and T
  H(1,1) = (5.0d0, 1.0d0)
  H(2,2) = (3.0d0, -1.0d0)
  H(3,3) = (1.0d0, 2.0d0)
  T(1,1) = (2.0d0, 0.0d0)
  T(2,2) = (1.0d0, 0.5d0)
  T(3,3) = (3.0d0, -0.5d0)

  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('ihi_lt_ilo')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 7: Partial range ILO=2, IHI=3 on 4x4
  ! Already upper triangular outside [ILO,IHI]
  ! ==================================================================
  n = 4
  ilo = 2
  ihi = 3
  lwork = 4

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  ! H is upper Hessenberg with subdiag only in rows ILO..IHI
  H(1,1) = (1.0d0, 0.0d0)
  H(1,2) = (0.5d0, 0.5d0)
  H(1,3) = (0.0d0, 1.0d0)
  H(1,4) = (0.5d0, 0.0d0)
  H(2,2) = (2.0d0, 1.0d0)
  H(2,3) = (1.0d0, -0.5d0)
  H(2,4) = (0.5d0, 0.5d0)
  H(3,2) = (0.8d0, 0.3d0)
  H(3,3) = (3.0d0, 0.0d0)
  H(3,4) = (1.0d0, 1.0d0)
  H(4,4) = (4.0d0, -1.0d0)

  T(1,1) = (2.0d0, 0.0d0)
  T(1,2) = (0.5d0, 0.0d0)
  T(1,3) = (0.0d0, 0.5d0)
  T(1,4) = (1.0d0, 0.0d0)
  T(2,2) = (1.0d0, 0.5d0)
  T(2,3) = (0.5d0, 0.0d0)
  T(2,4) = (0.0d0, 0.5d0)
  T(3,3) = (3.0d0, 0.0d0)
  T(3,4) = (1.0d0, -0.5d0)
  T(4,4) = (1.0d0, 0.0d0)

  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('partial_4x4')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('H_col3', H_r(4*ldh+1), 2*n)
  call print_array('H_col4', H_r(6*ldh+1), 2*n)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('T_col3', T_r(4*ldt+1), 2*n)
  call print_array('T_col4', T_r(6*ldt+1), 2*n)
  call print_array('Q_col1', Q_r(1), 2*n)
  call print_array('Q_col2', Q_r(2*ldq+1), 2*n)
  call print_array('Q_col3', Q_r(4*ldq+1), 2*n)
  call print_array('Q_col4', Q_r(6*ldq+1), 2*n)
  call print_array('Z_col1', Z_r(1), 2*n)
  call print_array('Z_col2', Z_r(2*ldz+1), 2*n)
  call print_array('Z_col3', Z_r(4*ldz+1), 2*n)
  call print_array('Z_col4', Z_r(6*ldz+1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 7b: ILO=2 with a complex T(1,1) and COMPQ=COMPZ='V' on dense Q, Z:
  ! the eigenvalue below ILO is normalized and column 1 of Z (all N rows)
  ! is scaled by conjg(T(1,1))/|T(1,1)|
  ! ==================================================================
  n = 4
  ilo = 2
  ihi = 3
  lwork = 4

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  H(1,1) = (1.0d0, 0.0d0)
  H(1,2) = (0.5d0, 0.5d0)
  H(1,3) = (0.0d0, 1.0d0)
  H(1,4) = (0.5d0, 0.0d0)
  H(2,2) = (2.0d0, 1.0d0)
  H(2,3) = (1.0d0, -0.5d0)
  H(2,4) = (0.5d0, 0.5d0)
  H(3,2) = (0.8d0, 0.3d0)
  H(3,3) = (3.0d0, 0.0d0)
  H(3,4) = (1.0d0, 1.0d0)
  H(4,4) = (4.0d0, -1.0d0)

  T(1,1) = (2.0d0, 1.0d0)
  T(1,2) = (0.5d0, 0.0d0)
  T(1,3) = (0.0d0, 0.5d0)
  T(1,4) = (1.0d0, 0.0d0)
  T(2,2) = (1.0d0, 0.5d0)
  T(2,3) = (0.5d0, 0.0d0)
  T(2,4) = (0.0d0, 0.5d0)
  T(3,3) = (3.0d0, 0.0d0)
  T(3,4) = (1.0d0, -0.5d0)
  T(4,4) = (1.0d0, 0.0d0)

  do j = 1, n
    do i = 1, n
      Q(i,j) = dcmplx(0.1d0*i + 0.3d0*j, 0.2d0*i - 0.1d0*j)
      Z(i,j) = dcmplx(0.2d0*i - 0.1d0*j, 0.1d0*i + 0.4d0*j)
    end do
  end do

  call ZHGEQZ('S', 'V', 'V', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('partial_4x4_accumulate')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('H_col3', H_r(4*ldh+1), 2*n)
  call print_array('H_col4', H_r(6*ldh+1), 2*n)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('T_col3', T_r(4*ldt+1), 2*n)
  call print_array('T_col4', T_r(6*ldt+1), 2*n)
  call print_array('Q_col1', Q_r(1), 2*n)
  call print_array('Q_col2', Q_r(2*ldq+1), 2*n)
  call print_array('Q_col3', Q_r(4*ldq+1), 2*n)
  call print_array('Q_col4', Q_r(6*ldq+1), 2*n)
  call print_array('Z_col1', Z_r(1), 2*n)
  call print_array('Z_col2', Z_r(2*ldz+1), 2*n)
  call print_array('Z_col3', Z_r(4*ldz+1), 2*n)
  call print_array('Z_col4', Z_r(6*ldz+1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 8: JOB='E' with COMPQ='N', COMPZ='N' on 4x4
  ! Only eigenvalues, no Schur vectors
  ! ==================================================================
  n = 4
  ilo = 1
  ihi = 4
  lwork = 4

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  H(1,1) = (1.0d0, 0.5d0)
  H(1,2) = (2.0d0, -1.0d0)
  H(1,3) = (0.5d0, 0.5d0)
  H(1,4) = (1.0d0, 0.0d0)
  H(2,1) = (0.5d0, 0.3d0)
  H(2,2) = (3.0d0, 1.0d0)
  H(2,3) = (1.0d0, -0.5d0)
  H(2,4) = (0.5d0, 1.0d0)
  H(3,2) = (0.8d0, -0.2d0)
  H(3,3) = (2.0d0, 0.0d0)
  H(3,4) = (1.5d0, 0.5d0)
  H(4,3) = (0.3d0, 0.1d0)
  H(4,4) = (4.0d0, -0.5d0)

  T(1,1) = (2.0d0, 0.0d0)
  T(1,2) = (0.5d0, 0.5d0)
  T(1,3) = (0.0d0, 1.0d0)
  T(1,4) = (0.5d0, 0.0d0)
  T(2,2) = (3.0d0, 1.0d0)
  T(2,3) = (1.0d0, 0.0d0)
  T(2,4) = (0.5d0, -0.5d0)
  T(3,3) = (1.0d0, 0.5d0)
  T(3,4) = (0.5d0, 0.5d0)
  T(4,4) = (2.0d0, -1.0d0)

  call ZHGEQZ('E', 'N', 'N', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('eig_only_4x4')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 9: 2x2 - minimal QZ iteration case
  ! ==================================================================
  n = 2
  ilo = 1
  ihi = 2
  lwork = 2

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  H(1,1) = (1.0d0, 2.0d0)
  H(1,2) = (3.0d0, -1.0d0)
  H(2,1) = (0.5d0, 0.5d0)
  H(2,2) = (4.0d0, 1.0d0)

  T(1,1) = (2.0d0, 0.0d0)
  T(1,2) = (1.0d0, 1.0d0)
  T(2,2) = (3.0d0, -0.5d0)

  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('schur_2x2')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('Q_col1', Q_r(1), 2*n)
  call print_array('Q_col2', Q_r(2*ldq+1), 2*n)
  call print_array('Z_col1', Z_r(1), 2*n)
  call print_array('Z_col2', Z_r(2*ldz+1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 10: 3x3 with T(2,2)=0 — triggers zero-diagonal T path
  ! ==================================================================
  n = 3
  ilo = 1
  ihi = 3
  lwork = 3

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  H(1,1) = (2.0d0, 1.0d0)
  H(1,2) = (1.0d0, 0.5d0)
  H(1,3) = (0.5d0, -0.5d0)
  H(2,1) = (1.0d0, -1.0d0)
  H(2,2) = (3.0d0, 0.0d0)
  H(2,3) = (1.0d0, 1.0d0)
  H(3,2) = (0.5d0, 0.5d0)
  H(3,3) = (4.0d0, -1.0d0)

  T(1,1) = (3.0d0, 0.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, 0.5d0)
  T(2,2) = (0.0d0, 0.0d0)
  T(2,3) = (1.0d0, 0.0d0)
  T(3,3) = (1.0d0, 0.5d0)

  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('zero_t_diag_3x3')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('H_col3', H_r(4*ldh+1), 2*n)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('T_col3', T_r(4*ldt+1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 11: 3x3 with T(3,3)=0 — triggers T(ILAST,ILAST)=0 path
  ! ==================================================================
  n = 3
  ilo = 1
  ihi = 3
  lwork = 3

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  H(1,1) = (2.0d0, 1.0d0)
  H(1,2) = (1.0d0, 0.5d0)
  H(1,3) = (0.5d0, -0.5d0)
  H(2,1) = (1.0d0, -1.0d0)
  H(2,2) = (3.0d0, 0.0d0)
  H(2,3) = (1.0d0, 1.0d0)
  H(3,2) = (0.5d0, 0.5d0)
  H(3,3) = (4.0d0, -1.0d0)

  T(1,1) = (3.0d0, 0.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, 0.5d0)
  T(2,2) = (2.0d0, 1.0d0)
  T(2,3) = (1.0d0, 0.0d0)
  T(3,3) = (0.0d0, 0.0d0)

  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('zero_t_last_3x3')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('H_col3', H_r(4*ldh+1), 2*n)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('T_col3', T_r(4*ldt+1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 12: Already diagonal pair — immediate deflation
  ! ==================================================================
  n = 3
  ilo = 1
  ihi = 3
  lwork = 3

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  H(1,1) = (1.0d0, 2.0d0)
  H(1,2) = (0.5d0, 0.5d0)
  H(1,3) = (0.0d0, 1.0d0)
  H(2,2) = (3.0d0, -1.0d0)
  H(2,3) = (1.0d0, 0.0d0)
  H(3,3) = (2.0d0, 0.5d0)

  T(1,1) = (1.0d0, 0.0d0)
  T(1,2) = (0.5d0, 0.0d0)
  T(1,3) = (0.0d0, 0.5d0)
  T(2,2) = (2.0d0, 0.0d0)
  T(2,3) = (1.0d0, 0.0d0)
  T(3,3) = (3.0d0, 0.0d0)

  call ZHGEQZ('E', 'N', 'N', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('diagonal_3x3')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call end_test()

  ! ==================================================================
  ! Test 13: COMPQ='V', COMPZ='V' — accumulate into existing Q,Z
  ! ==================================================================
  n = 3
  ilo = 1
  ihi = 3
  lwork = 3

  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)

  H(1,1) = (2.0d0, 1.0d0)
  H(1,2) = (1.0d0, 0.5d0)
  H(1,3) = (0.5d0, -0.5d0)
  H(2,1) = (1.0d0, -1.0d0)
  H(2,2) = (3.0d0, 0.0d0)
  H(2,3) = (1.0d0, 1.0d0)
  H(3,2) = (0.5d0, 0.5d0)
  H(3,3) = (4.0d0, -1.0d0)

  T(1,1) = (3.0d0, 0.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, 0.5d0)
  T(2,2) = (2.0d0, 1.0d0)
  T(2,3) = (1.0d0, 0.0d0)
  T(3,3) = (1.0d0, 0.5d0)

  ! Initialize Q,Z to identity
  do i = 1, n
    Q(i,i) = (1.0d0, 0.0d0)
    Z(i,i) = (1.0d0, 0.0d0)
  end do

  call ZHGEQZ('S', 'V', 'V', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)

  call begin_test('accumulate_qz')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('Q_col1', Q_r(1), 2*n)
  call print_array('Q_col2', Q_r(2*ldq+1), 2*n)
  call print_array('Q_col3', Q_r(4*ldq+1), 2*n)
  call print_array('Z_col1', Z_r(1), 2*n)
  call print_array('Z_col2', Z_r(2*ldz+1), 2*n)
  call print_array('Z_col3', Z_r(4*ldz+1), 2*n)
  call end_test()

  ! ==================================================================
  ! exceptional_shift_5x5: reaches the exceptional shift at IITER = 20 (ESHIFT += (ASCALE*H(ILAST,ILAST))/(BSCALE*T(ILAST,ILAST)))
  ! ==================================================================
  n = 5
  ilo = 1
  ihi = 5
  lwork = 5
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)
  H(1,1) = (0.4d0, 0.3d0)
  H(2,1) = (1.2d0, 0.9d0)
  H(1,2) = (-0.8d0, -0.6d0)
  H(2,2) = (0.4d0, 0.3d0)
  H(3,2) = (0.4d0, 0.3d0)
  H(2,3) = (0.4d0, 0.3d0)
  H(4,3) = (1.6d0, 1.2d0)
  H(2,4) = (-0.4d0, -0.3d0)
  H(3,4) = (0.4d0, 0.3d0)
  H(4,4) = (-0.4d0, -0.3d0)
  H(5,4) = (-0.8d0, -0.6d0)
  H(1,5) = (1.2d0, 0.9d0)
  H(2,5) = (0.8d0, 0.6d0)
  H(3,5) = (0.8d0, 0.6d0)
  H(5,5) = (0.8d0, 0.6d0)
  T(1,1) = (-0.5d0, 0.0d0)
  T(1,2) = (1.5d0, 0.0d0)
  T(2,2) = (-0.5d0, 0.0d0)
  T(1,3) = (-1.0d0, 0.0d0)
  T(2,3) = (2.0d0, 0.0d0)
  T(3,3) = (0.5d0, 0.0d0)
  T(1,4) = (-1.0d0, 0.0d0)
  T(3,4) = (2.0d0, 0.0d0)
  T(4,4) = (0.5d0, 0.0d0)
  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)
  call begin_test('exceptional_shift_5x5')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('H_col3', H_r(4*ldh+1), 2*n)
  call print_array('H_col4', H_r(6*ldh+1), 2*n)
  call print_array('H_col5', H_r(8*ldh+1), 2*n)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('T_col3', T_r(4*ldt+1), 2*n)
  call print_array('T_col4', T_r(6*ldt+1), 2*n)
  call print_array('T_col5', T_r(8*ldt+1), 2*n)
  call print_array('Q_col1', Q_r(1), 2*n)
  call print_array('Q_col2', Q_r(2*ldq+1), 2*n)
  call print_array('Q_col3', Q_r(4*ldq+1), 2*n)
  call print_array('Q_col4', Q_r(6*ldq+1), 2*n)
  call print_array('Q_col5', Q_r(8*ldq+1), 2*n)
  call print_array('Z_col1', Z_r(1), 2*n)
  call print_array('Z_col2', Z_r(2*ldz+1), 2*n)
  call print_array('Z_col3', Z_r(4*ldz+1), 2*n)
  call print_array('Z_col4', Z_r(6*ldz+1), 2*n)
  call print_array('Z_col5', Z_r(8*ldz+1), 2*n)
  call end_test()

  ! ==================================================================
  ! shift_sign_3x3: reaches the sign test on DBLE(X/TEMP2)*DBLE(Y) + DIMAG(X/TEMP2)*DIMAG(Y), with TEMP > TEMP2
  ! ==================================================================
  n = 3
  ilo = 1
  ihi = 3
  lwork = 3
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)
  H(1,1) = (1.2d0, 0.8d0)
  H(2,1) = (-2.0d0, 1.3d0)
  H(1,2) = (-0.8d0, -1.1d0)
  H(2,2) = (1.2d0, 1.1d0)
  H(3,2) = (1.2d0, -0.9d0)
  H(1,3) = (-0.7d0, -0.8d0)
  H(2,3) = (-1.1d0, -1.3d0)
  H(3,3) = (-0.8d0, -0.5d0)
  T(1,1) = (-0.6d0, 1.6d0)
  T(1,2) = (0.2d0, -0.7d0)
  T(2,2) = (-0.8d0, -2.0d0)
  T(1,3) = (-2.0d0, 0.4d0)
  T(2,3) = (-1.8d0, -1.3d0)
  T(3,3) = (-1.1d0, -1.1d0)
  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)
  call begin_test('shift_sign_3x3')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('H_col3', H_r(4*ldh+1), 2*n)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('T_col3', T_r(4*ldt+1), 2*n)
  call print_array('Q_col1', Q_r(1), 2*n)
  call print_array('Q_col2', Q_r(2*ldq+1), 2*n)
  call print_array('Q_col3', Q_r(4*ldq+1), 2*n)
  call print_array('Z_col1', Z_r(1), 2*n)
  call print_array('Z_col2', Z_r(2*ldz+1), 2*n)
  call print_array('Z_col3', Z_r(4*ldz+1), 2*n)
  call end_test()

  ! ==================================================================
  ! shift_sign_2x2: reaches the sign test on DBLE(X/TEMP2)*DBLE(Y) + DIMAG(X/TEMP2)*DIMAG(Y), with TEMP > TEMP2
  ! ==================================================================
  n = 2
  ilo = 1
  ihi = 2
  lwork = 2
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)
  H(1,1) = (1.1d0, 1.1d0)
  H(2,1) = (-0.8d0, -0.9d0)
  H(1,2) = (-0.7d0, 0.3d0)
  H(2,2) = (-0.8d0, 0.3d0)
  T(1,1) = (-0.7d0, 1.1d0)
  T(1,2) = (-1.0d0, -0.6d0)
  T(2,2) = (-0.7d0, -1.7d0)
  call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
               ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)
  call begin_test('shift_sign_2x2')
  call print_int('info', info)
  call print_scalar('work1', dble(WORK(1)))
  call print_array('alpha', ALPHA_r(1), 2*n)
  call print_array('beta', BETA_r(1), 2*n)
  call print_array('H_col1', H_r(1), 2*n)
  call print_array('H_col2', H_r(2*ldh+1), 2*n)
  call print_array('T_col1', T_r(1), 2*n)
  call print_array('T_col2', T_r(2*ldt+1), 2*n)
  call print_array('Q_col1', Q_r(1), 2*n)
  call print_array('Q_col2', Q_r(2*ldq+1), 2*n)
  call print_array('Z_col1', Z_r(1), 2*n)
  call print_array('Z_col2', Z_r(2*ldz+1), 2*n)
  call end_test()

  ! ==================================================================
  ! sqrt_signed_zero_2x2 (ticket 0149): a real pencil whose only negative
  ! zero is the imaginary part of T(1,1) = (-4,-0). AD21 = H(2,1)/T(1,1) is
  ! then a negative real with a -0 imaginary part, and so is the argument
  ! of Y = TEMP*SQRT( ( X / TEMP )**2+( CTEMP / TEMP )**2 ); SQRT follows the
  ! sign of that zero (SQRT((-a,-0)) = (0,-sqrt(a))), which picks which
  ! conjugate eigenvalue deflates first. Outputs are printed as hex bit
  ! patterns so -0 survives.
  ! ==================================================================
  negz = sign(0.0d0, -1.0d0)
  n = 2
  ilo = 1
  ihi = 2
  lwork = 2
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  Q = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  ALPHA = (0.0d0, 0.0d0)
  BETA = (0.0d0, 0.0d0)
  H(1,1) = (2.0d0, 0.0d0)
  H(2,1) = (1.0d0, 0.0d0)
  H(1,2) = (-1.0d0, 0.0d0)
  H(2,2) = (-2.0d0, 0.0d0)
  T(1,1) = dcmplx(-4.0d0, negz)
  T(1,2) = (4.0d0, 0.0d0)
  T(2,2) = (4.0d0, 0.0d0)
  call run_hex_case('sqrt_signed_zero_2x2')

  ! ==================================================================
  ! mixed_arith_complex_2x2 (ticket 0152): a complex pencil. The QZ sweep's
  ! inline rotations (C*H(J,JC) + S*H(J+1,JC), -DCONJG(S)*H(J,JC) + C*H(J+1,JC))
  ! sum two complex products; evaluated in another order they round
  ! differently in the last bit.
  ! ==================================================================
  n = 2
  ilo = 1
  ihi = 2
  lwork = 2
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  H(1,1) = (-2.0d0, -4.0d0)
  H(2,1) = (2.0d0, -3.0d0)
  H(1,2) = (1.0d0, 0.5d0)
  H(2,2) = (2.0d0, -4.0d0)
  T(1,1) = (2.0d0, -1.0d0)
  T(1,2) = (-3.0d0, -4.0d0)
  T(2,2) = (-0.5d0, 2.0d0)
  call run_hex_case('mixed_arith_complex_2x2')

  ! ==================================================================
  ! mixed_arith_signed_zero_2x2 (ticket 0152): a real pencil with signed-zero
  ! imaginary parts. gfortran multiplies a real by a complex as a full complex
  ! multiply by (r, +0) (so ASCALE*(x,-0) has imaginary part +0), and parses
  ! -DCONJG(S)*H as -(DCONJG(S)*H); with the zero signs of a componentwise
  ! multiply the shift's SQRT takes the other branch.
  ! ==================================================================
  n = 2
  ilo = 1
  ihi = 2
  lwork = 2
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  H(1,1) = dcmplx(1.0d0, negz)
  H(2,1) = dcmplx(-0.5d0, negz)
  H(1,2) = (-4.0d0, 0.0d0)
  H(2,2) = (-2.0d0, 0.0d0)
  T(1,1) = dcmplx(0.5d0, negz)
  T(1,2) = dcmplx(-0.5d0, negz)
  T(2,2) = dcmplx(-1.0d0, negz)
  call run_hex_case('mixed_arith_signed_zero_2x2')

  ! ==================================================================
  ! ilazr2_scale_3x3 (value-mutant gate): T(2,2) = 0 and two consecutive
  ! small subdiagonals, |H(2,1)|*|H(3,2)| <= |H(2,2)|*ATOL, so the zero is
  ! split off from the top (ILAZR2) and H(JCH,JCH-1) = H(JCH,JCH-1)*C runs.
  ! ==================================================================
  n = 3
  ilo = 1
  ihi = 3
  lwork = 3
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  H(1,1) = (-2.0d0, -3.0d0)
  H(2,1) = (1.0d-12, -1.0d-12)
  H(1,2) = (-1.0d0, -2.0d0)
  H(2,2) = (1.0d0, -3.0d0)
  H(3,2) = (1.0d-7, -2.0d-7)
  H(1,3) = (0.5d0, -2.0d0)
  H(2,3) = (-0.5d0, 0.5d0)
  H(3,3) = (-0.5d0, 1.0d0)
  T(1,1) = (-3.0d0, 1.0d0)
  T(1,2) = (1.0d0, 2.0d0)
  T(2,2) = dcmplx(0.0d0, negz)
  T(1,3) = (-2.0d0, 1.0d0)
  T(2,3) = (3.0d0, -3.0d0)
  T(3,3) = (3.0d0, -2.0d0)
  call run_hex_case('ilazr2_scale_3x3')

  ! ==================================================================
  ! exceptional_shift_5x5_bits (value-mutant gate): the exceptional_shift_5x5
  ! pencil, outputs as hex bit patterns. It takes exceptional shifts at
  ! IITER = 10 (ESHIFT += (ASCALE*H(ILAST,ILAST-1))/(BSCALE*T(ILAST-1,ILAST-1)))
  ! and IITER = 20; a shift that differs in the last bit changes the outputs
  ! in the last bits.
  ! ==================================================================
  n = 5
  ilo = 1
  ihi = 5
  lwork = 5
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  H(1,1) = (0.4d0, 0.3d0)
  H(2,1) = (1.2d0, 0.9d0)
  H(1,2) = (-0.8d0, -0.6d0)
  H(2,2) = (0.4d0, 0.3d0)
  H(3,2) = (0.4d0, 0.3d0)
  H(2,3) = (0.4d0, 0.3d0)
  H(4,3) = (1.6d0, 1.2d0)
  H(2,4) = (-0.4d0, -0.3d0)
  H(3,4) = (0.4d0, 0.3d0)
  H(4,4) = (-0.4d0, -0.3d0)
  H(5,4) = (-0.8d0, -0.6d0)
  H(1,5) = (1.2d0, 0.9d0)
  H(2,5) = (0.8d0, 0.6d0)
  H(3,5) = (0.8d0, 0.6d0)
  H(5,5) = (0.8d0, 0.6d0)
  T(1,1) = (-0.5d0, 0.0d0)
  T(1,2) = (1.5d0, 0.0d0)
  T(2,2) = (-0.5d0, 0.0d0)
  T(1,3) = (-1.0d0, 0.0d0)
  T(2,3) = (2.0d0, 0.0d0)
  T(3,3) = (0.5d0, 0.0d0)
  T(1,4) = (-1.0d0, 0.0d0)
  T(3,4) = (2.0d0, 0.0d0)
  T(4,4) = (0.5d0, 0.0d0)
  call run_hex_case('exceptional_shift_5x5_bits')

  ! ==================================================================
  ! deflate_ilast_tie, deflate_interior_tie (ticket 0058): ABS1( H(J,J-1) )
  ! = SAFMIN with H(J,J) = H(J-1,J-1) = 0 equals MAX( SAFMIN, ULP*0 ), and
  ! the .LE. deflates it (J = ILAST, then J inside the DO 40 scan).
  ! ==================================================================
  n = 3
  ilo = 1
  ihi = 3
  lwork = 3
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  H(1,1) = (1.0d0, 0.5d0)
  H(2,1) = (1.0d0, -1.0d0)
  H(1,2) = (1.0d0, 0.0d0)
  H(3,2) = (2.2250738585072014d-308, 0.0d0)
  H(1,3) = (1.0d0, 1.0d0)
  H(2,3) = (1.0d0, 0.0d0)
  T(1,1) = (1.0d0, 0.0d0)
  T(1,2) = (0.5d0, 0.0d0)
  T(2,2) = (1.0d0, 0.0d0)
  T(1,3) = (0.25d0, 0.0d0)
  T(2,3) = (0.5d0, 0.0d0)
  T(3,3) = (1.0d0, 0.0d0)
  call run_hex_case('deflate_ilast_tie')

  n = 4
  ilo = 1
  ihi = 4
  lwork = 4
  H = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  H(1,1) = (1.0d0, 1.0d0)
  H(2,1) = (2.0d0, -1.0d0)
  H(1,2) = (2.0d0, -3.0d0)
  H(3,2) = (2.2250738585072014d-308, 0.0d0)
  H(1,3) = (-1.0d0, 3.0d0)
  H(2,3) = (0.0d0, 3.0d0)
  H(4,3) = (3.0d0, -1.0d0)
  H(1,4) = (1.0d0, 2.0d0)
  H(2,4) = (0.0d0, 1.0d0)
  H(4,4) = (3.0d0, -1.0d0)
  T(1,1) = (4.0d0, 0.0d0)
  T(1,2) = (2.0d0, -3.0d0)
  T(2,2) = (3.0d0, 0.0d0)
  T(1,3) = (0.0d0, -2.0d0)
  T(2,3) = (-2.0d0, 1.0d0)
  T(3,3) = (3.0d0, 0.0d0)
  T(1,4) = (2.0d0, 1.0d0)
  T(2,4) = (0.0d0, -1.0d0)
  T(3,4) = (3.0d0, 0.0d0)
  T(4,4) = (3.0d0, 0.0d0)
  call run_hex_case('deflate_interior_tie')

contains

  ! Runs ZHGEQZ('S', 'I', 'I') on the leading n-by-n pencil (H, T) and prints
  ! every output as hex bit patterns, so signed zeros survive.
  subroutine run_hex_case(name)
    character(*), intent(in) :: name
    character(len=16) :: cname
    Q = (0.0d0, 0.0d0)
    Z = (0.0d0, 0.0d0)
    ALPHA = (0.0d0, 0.0d0)
    BETA = (0.0d0, 0.0d0)
    call ZHGEQZ('S', 'I', 'I', n, ilo, ihi, H, ldh, T, ldt, &
                 ALPHA, BETA, Q, ldq, Z, ldz, WORK, lwork, RWORK, info)
    call begin_test(name)
    call print_int('info', info)
    call print_scalar('work1', dble(WORK(1)))
    call print_hex('alpha', ALPHA_r(1), 2*n)
    call print_hex('beta', BETA_r(1), 2*n)
    do j = 1, n
      write(cname, '(A,I0)') 'H_col', j
      call print_hex(cname, H_r(2*ldh*(j-1)+1), 2*n)
      write(cname, '(A,I0)') 'T_col', j
      call print_hex(cname, T_r(2*ldt*(j-1)+1), 2*n)
      write(cname, '(A,I0)') 'Q_col', j
      call print_hex(cname, Q_r(2*ldq*(j-1)+1), 2*n)
      write(cname, '(A,I0)') 'Z_col', j
      call print_hex(cname, Z_r(2*ldz*(j-1)+1), 2*n)
    end do
    call end_test()
  end subroutine

  ! Prints a double array as hex bit patterns ("0123456789ABCDEF"), so signed zeros survive.
  subroutine print_hex(name, arr, m)
    character(*), intent(in) :: name
    integer, intent(in) :: m
    double precision, intent(in) :: arr(m)
    integer :: k
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do k = 1, m
      if (k > 1) write(*, '(A)', advance='no') ','
      write(*, '(A,Z16.16,A)', advance='no') '"', transfer(arr(k), 0_8), '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

end program
