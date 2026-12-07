program test_zlar1v
  use test_utils
  implicit none

  integer, parameter :: NMAX = 10
  integer :: N, B1, BN, R, NEGCNT, ISUPPZ(2), I
  double precision :: LAMBDA, PIVMIN, GAPTOL, ZTZ, MINGMA, NRMINV, RESID, RQCORR
  double precision :: D(NMAX), L(NMAX), LD(NMAX), LLD(NMAX)
  complex*16 :: Z(NMAX)
  double precision :: Z_r(2*NMAX)
  equivalence (Z, Z_r)
  double precision :: WORK(4*NMAX)
  double precision :: TD(NMAX), TE(NMAX)
  logical :: WANTNC
  double precision :: DLAMCH
  external :: ZLAR1V, DLAMCH

  ! ============================================================
  ! Test 1: 5x5 tridiag, T = tridiag(1, 4, 1), lambda near eigenvalue
  ! ============================================================
  N = 5
  TD(1) = 4.0d0
  TD(2) = 4.0d0
  TD(3) = 4.0d0
  TD(4) = 4.0d0
  TD(5) = 4.0d0
  TE(1) = 1.0d0
  TE(2) = 1.0d0
  TE(3) = 1.0d0
  TE(4) = 1.0d0
  call build_ldl(N, TD, TE, D, L, LD, LLD)

  B1 = 1
  BN = 5
  LAMBDA = 2.2679491924311229d0
  PIVMIN = DLAMCH('S')
  GAPTOL = 0.0d0
  WANTNC = .true.
  R = 0
  do I = 1, N
    Z(I) = (0.0d0, 0.0d0)
  end do
  do I = 1, 4*N
    WORK(I) = 0.0d0
  end do

  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)

  call begin_test('tridiag5_smallest')
  call print_array('z', Z_r, 2*N)
  call print_scalar('ztz', ZTZ)
  call print_scalar('mingma', MINGMA)
  call print_int('r', R)
  call print_int('negcnt', NEGCNT)
  call print_int('isuppz1', ISUPPZ(1))
  call print_int('isuppz2', ISUPPZ(2))
  call end_test()

  ! ============================================================
  ! Test 2: tridiag3, T diag=[2,3,2] off=[1,1], eigenvalues 1,2,4
  ! ============================================================
  N = 3
  TD(1) = 2.0d0
  TD(2) = 3.0d0
  TD(3) = 2.0d0
  TE(1) = 1.0d0
  TE(2) = 1.0d0
  call build_ldl(N, TD, TE, D, L, LD, LLD)

  B1 = 1
  BN = 3
  LAMBDA = 4.0d0
  PIVMIN = DLAMCH('S')
  GAPTOL = 0.0d0
  WANTNC = .true.
  R = 0
  do I = 1, N
    Z(I) = (0.0d0, 0.0d0)
  end do

  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)

  call begin_test('tridiag3_largest')
  call print_array('z', Z_r, 2*N)
  call print_scalar('ztz', ZTZ)
  call print_int('r', R)
  call print_int('negcnt', NEGCNT)
  call print_int('isuppz1', ISUPPZ(1))
  call print_int('isuppz2', ISUPPZ(2))
  call end_test()

  ! ============================================================
  ! Test 3: preset twist r=3 with middle lambda
  ! ============================================================
  N = 5
  TD(1) = 4.0d0
  TD(2) = 4.0d0
  TD(3) = 4.0d0
  TD(4) = 4.0d0
  TD(5) = 4.0d0
  TE(1) = 1.0d0
  TE(2) = 1.0d0
  TE(3) = 1.0d0
  TE(4) = 1.0d0
  call build_ldl(N, TD, TE, D, L, LD, LLD)
  B1 = 1
  BN = 5
  LAMBDA = 4.0d0
  PIVMIN = DLAMCH('S')
  GAPTOL = 0.0d0
  WANTNC = .true.
  R = 3
  do I = 1, N
    Z(I) = (0.0d0, 0.0d0)
  end do

  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)

  call begin_test('tridiag5_twist3')
  call print_array('z', Z_r, 2*N)
  call print_scalar('ztz', ZTZ)
  call print_int('r', R)
  call end_test()

  ! ============================================================
  ! Signed zeros (ticket 0152): Z(I) = -( WORK*Z(I+1) ) is a real
  ! times a complex value, so each imaginary part is the sign of
  ! -( w*0 + 0*z ); printed as bits. Same input as test 1 with
  ! PIVMIN = 1d-300, and the middle eigenvector (lambda = 4).
  ! ============================================================
  N = 5
  do I = 1, N
    TD(I) = 4.0d0
  end do
  do I = 1, N - 1
    TE(I) = 1.0d0
  end do
  call build_ldl(N, TD, TE, D, L, LD, LLD)
  B1 = 1
  BN = 5
  LAMBDA = 2.2679491924311229d0
  PIVMIN = 1.0d-300
  GAPTOL = 0.0d0
  WANTNC = .true.
  R = 0
  Z = (0.0d0, 0.0d0)
  WORK = 0.0d0
  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)
  call begin_test('zlar1v_signed_zeros')
  call print_bits('z', Z_r, 2*N)
  call print_int('r', R)
  call end_test()

  LAMBDA = 4.0d0
  R = 0
  Z = (0.0d0, 0.0d0)
  WORK = 0.0d0
  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)
  call begin_test('zlar1v_signed_zeros_middle')
  call print_bits('z', Z_r, 2*N)
  call print_int('r', R)
  call end_test()

  ! NaN path (sawnan): lambda = 4 makes a pivot zero; with the twist preset
  ! at R = 3 the eigenvector ( 1, 0, -1, 0, 1 ) has zero entries, so both
  ! sweeps take the Z = 0 branch, Z = -( ( LD/LD )*Z ), a real times a complex value
  LAMBDA = 4.0d0
  R = 3
  Z = (0.0d0, 0.0d0)
  WORK = 0.0d0
  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)
  call begin_test('zlar1v_signed_zeros_nan_path')
  call print_bits('z', Z_r, 2*N)
  call print_int('r', R)
  call print_bits('ztz', (/ ZTZ /), 1)
  call end_test()

  ! NaN path with an entry that underflows to zero, so the next one takes the
  ! Z = 0 branch: Z = -( ( LD/LD )*Z ), backward sweep then forward sweep

  N = 7
  do I = 1, N
    TD(I) = 4.0d0
  end do
  TE(1) = 1.0d0
  TE(2) = 3.0d-200
  TE(3) = 2.0d-200
  TE(4) = 1.0d-200
  TE(5) = 1.0d0
  TE(6) = 1.0d0
  call build_ldl(N, TD, TE, D, L, LD, LLD)
  B1 = 1
  BN = 7
  LAMBDA = 4.0d0
  R = 5
  Z = (0.25d0, 0.25d0)
  WORK = 0.0d0
  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)
  call begin_test('zlar1v_nan_path_zero_backward')
  call print_bits('z', Z_r, 2*N)
  call print_int('r', R)
  call print_bits('ztz', (/ ZTZ /), 1)
  call end_test()

  N = 7
  do I = 1, N
    TD(I) = 4.0d0
  end do
  TE(1) = 1.0d0
  TE(2) = 1.0d0
  TE(3) = 1.0d-200
  TE(4) = 2.0d-200
  TE(5) = 3.0d-200
  TE(6) = 1.0d0
  call build_ldl(N, TD, TE, D, L, LD, LLD)
  B1 = 1
  BN = 7
  LAMBDA = 4.0d0
  R = 3
  Z = (0.25d0, 0.25d0)
  WORK = 0.0d0
  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)
  call begin_test('zlar1v_nan_path_zero_forward')
  call print_bits('z', Z_r, 2*N)
  call print_int('r', R)
  call print_bits('ztz', (/ ZTZ /), 1)
  call end_test()

  ! NaN path where LD(2) = LD(5) = 0: the gaptol test (|Z(I)|+|Z(I+1)|)*|LD(I)| < GAPTOL
  ! is 0 < 0 with GAPTOL = 0 and truncates with GAPTOL = 1d-300

  N = 7
  do I = 1, N
    TD(I) = 4.0d0
  end do
  TE(1) = 1.0d0; TE(2) = 0.0d0; TE(3) = 1.0d0; TE(4) = 1.0d0; TE(5) = 0.0d0; TE(6) = 1.0d0
  call build_ldl(N, TD, TE, D, L, LD, LLD)
  B1 = 1
  BN = 7
  LAMBDA = 4.0d0
  R = 4
  GAPTOL = 0.0d0
  Z = (0.25d0, 0.25d0)
  WORK = 0.0d0
  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)
  call begin_test('zlar1v_nan_path_ld_zero_gaptol0')
  call print_bits('z', Z_r, 2*N)
  call print_int('r', R)
  call print_int('isuppz1', ISUPPZ(1))
  call print_int('isuppz2', ISUPPZ(2))
  call end_test()

  N = 7
  do I = 1, N
    TD(I) = 4.0d0
  end do
  TE(1) = 1.0d0; TE(2) = 0.0d0; TE(3) = 1.0d0; TE(4) = 1.0d0; TE(5) = 0.0d0; TE(6) = 1.0d0
  call build_ldl(N, TD, TE, D, L, LD, LLD)
  B1 = 1
  BN = 7
  LAMBDA = 4.0d0
  R = 4
  GAPTOL = 1.0d-300
  Z = (0.25d0, 0.25d0)
  WORK = 0.0d0
  call ZLAR1V(N, B1, BN, LAMBDA, D, L, LD, LLD, PIVMIN, GAPTOL, &
              Z, WANTNC, NEGCNT, ZTZ, MINGMA, R, ISUPPZ, NRMINV, &
              RESID, RQCORR, WORK)
  call begin_test('zlar1v_nan_path_ld_zero_gaptol_tiny')
  call print_bits('z', Z_r, 2*N)
  call print_int('r', R)
  call print_int('isuppz1', ISUPPZ(1))
  call print_int('isuppz2', ISUPPZ(2))
  call end_test()
  GAPTOL = 0.0d0

contains

  subroutine print_bits(name, arr, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    integer(8) :: b
    integer :: k
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do k = 1, n
      if (k > 1) write(*, '(A)', advance='no') ','
      b = transfer(arr(k), b)
      write(*, '(A,Z16.16,A)', advance='no') '"', b, '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

  subroutine build_ldl(n, td, te, d, l, ld, lld)
    integer, intent(in) :: n
    double precision, intent(in) :: td(*), te(*)
    double precision, intent(out) :: d(*), l(*), ld(*), lld(*)
    integer :: k
    d(1) = td(1)
    do k = 1, n - 1
      l(k) = te(k) / d(k)
      d(k+1) = td(k+1) - l(k) * te(k)
      ld(k) = l(k) * d(k)
      lld(k) = l(k) * l(k) * d(k)
    end do
    l(n) = 0.0d0
    ld(n) = 0.0d0
    lld(n) = 0.0d0
  end subroutine build_ldl

end program
