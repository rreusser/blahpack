program test_dlasy2
  use test_utils
  implicit none

  double precision :: TL(2,2), TR(2,2), B(2,2), X(2,2), SCALE, XNORM
  integer :: INFO
  double precision :: ep
  integer :: iseed, ic, fam, irep, itl, itr, isg, ik
  integer, parameter :: nreps(8) = (/ 2, 3, 2, 2, 3, 8, 4, 2 /)
  integer, parameter :: n1s(4) = (/ 1, 1, 2, 2 /)
  integer, parameter :: n2s(4) = (/ 1, 2, 1, 2 /)

  ! Test 1: N1=1, N2=1
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 3.0d0
  TR(1,1) = 2.0d0
  B(1,1) = 10.0d0
  call DLASY2(.false., .false., 1, 1, 1, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=1 n2=1 basic')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 2: N1=1, N2=2
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 2.0d0
  TR(1,1) = 1.0d0; TR(1,2) = 0.5d0; TR(2,1) = -0.5d0; TR(2,2) = 1.0d0
  B(1,1) = 3.0d0; B(1,2) = 4.0d0
  call DLASY2(.false., .false., 1, 1, 2, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=1 n2=2')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 3: N1=2, N2=1
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 2.0d0; TL(1,2) = 0.5d0; TL(2,1) = -0.5d0; TL(2,2) = 2.0d0
  TR(1,1) = 1.0d0
  B(1,1) = 3.0d0; B(2,1) = 4.0d0
  call DLASY2(.false., .false., 1, 2, 1, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=2 n2=1')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 4: N1=2, N2=2
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 1.0d0; TL(1,2) = 0.5d0; TL(2,1) = -0.5d0; TL(2,2) = 1.0d0
  TR(1,1) = 2.0d0; TR(1,2) = 0.3d0; TR(2,1) = -0.3d0; TR(2,2) = 2.0d0
  B(1,1) = 1.0d0; B(1,2) = 2.0d0; B(2,1) = 3.0d0; B(2,2) = 4.0d0
  call DLASY2(.false., .false., 1, 2, 2, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=2 n2=2')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! ---------- NEW TESTS ----------

  ! Test 5: N1=1 N2=1 ltranl=true ltranr=true isgn=-1
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 3.0d0
  TR(1,1) = 2.0d0
  B(1,1) = 10.0d0
  call DLASY2(.true., .true., -1, 1, 1, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=1 n2=1 ltranl=T ltranr=T isgn=-1')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 6: N1=1 N2=2 ltranr=true
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 2.0d0
  TR(1,1) = 1.0d0; TR(1,2) = 0.5d0; TR(2,1) = -0.5d0; TR(2,2) = 1.0d0
  B(1,1) = 3.0d0; B(1,2) = 4.0d0
  call DLASY2(.false., .true., 1, 1, 2, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=1 n2=2 ltranr=T')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 7: N1=2 N2=1 ltranl=true
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 2.0d0; TL(1,2) = 0.5d0; TL(2,1) = -0.5d0; TL(2,2) = 2.0d0
  TR(1,1) = 1.0d0
  B(1,1) = 3.0d0; B(2,1) = 4.0d0
  call DLASY2(.true., .false., 1, 2, 1, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=2 n2=1 ltranl=T')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 8: N1=2 N2=2 ltranl=true ltranr=true
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 1.0d0; TL(1,2) = 0.5d0; TL(2,1) = -0.5d0; TL(2,2) = 1.0d0
  TR(1,1) = 2.0d0; TR(1,2) = 0.3d0; TR(2,1) = -0.3d0; TR(2,2) = 2.0d0
  B(1,1) = 1.0d0; B(1,2) = 2.0d0; B(2,1) = 3.0d0; B(2,2) = 4.0d0
  call DLASY2(.true., .true., 1, 2, 2, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=2 n2=2 ltranl=T ltranr=T')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 9: N1=2 N2=2 ltranl=true ltranr=false isgn=-1
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 1.0d0; TL(1,2) = 0.5d0; TL(2,1) = -0.5d0; TL(2,2) = 1.0d0
  TR(1,1) = 2.0d0; TR(1,2) = 0.3d0; TR(2,1) = -0.3d0; TR(2,2) = 2.0d0
  B(1,1) = 5.0d0; B(1,2) = 6.0d0; B(2,1) = 7.0d0; B(2,2) = 8.0d0
  call DLASY2(.true., .false., -1, 2, 2, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=2 n2=2 ltranl=T isgn=-1')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 10: N1=2 N2=2 ltranl=false ltranr=true isgn=-1
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 1.0d0; TL(1,2) = 0.5d0; TL(2,1) = -0.5d0; TL(2,2) = 1.0d0
  TR(1,1) = 2.0d0; TR(1,2) = 0.3d0; TR(2,1) = -0.3d0; TR(2,2) = 2.0d0
  B(1,1) = 5.0d0; B(1,2) = 6.0d0; B(2,1) = 7.0d0; B(2,2) = 8.0d0
  call DLASY2(.false., .true., -1, 2, 2, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=2 n2=2 ltranr=T isgn=-1')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 11: N1=1 N2=1 isgn=-1
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 3.0d0
  TR(1,1) = 2.0d0
  B(1,1) = 10.0d0
  call DLASY2(.false., .false., -1, 1, 1, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=1 n2=1 isgn=-1')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 12: N1=1 N2=2 isgn=-1
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 2.0d0
  TR(1,1) = 1.0d0; TR(1,2) = 0.5d0; TR(2,1) = -0.5d0; TR(2,2) = 1.0d0
  B(1,1) = 3.0d0; B(1,2) = 4.0d0
  call DLASY2(.false., .false., -1, 1, 2, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=1 n2=2 isgn=-1')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 13: N1=2 N2=1 isgn=-1
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 2.0d0; TL(1,2) = 0.5d0; TL(2,1) = -0.5d0; TL(2,2) = 2.0d0
  TR(1,1) = 1.0d0
  B(1,1) = 3.0d0; B(2,1) = 4.0d0
  call DLASY2(.false., .false., -1, 2, 1, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=2 n2=1 isgn=-1')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! Test 14: N1=1 N2=1 near-singular (TL + sgn*TR ~ 0), triggers bet<=SMLNUM
  TL = 0.0d0; TR = 0.0d0; B = 0.0d0; X = 0.0d0
  TL(1,1) = 1.0d-300
  TR(1,1) = -1.0d-300
  B(1,1) = 1.0d0
  call DLASY2(.false., .false., 1, 1, 1, TL, 2, TR, 2, B, 2, SCALE, X, 2, XNORM, INFO)
  call begin_test('n1=1 n2=1 near-singular')
  call print_scalar('scale', SCALE)
  call print_scalar('xnorm', XNORM)
  call print_array('X', X, 4)
  call print_int('info', INFO)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): every LTRANL x LTRANR x ISGN x (N1, N2) over
  ! input families. Inputs are printed with the outputs, each matrix packed
  ! column-major with leading dimension its row count. Families:
  ! 1 well conditioned; 2 nearly singular (an eigenvalue of TL equals
  ! -ISGN times one of TR, exactly as constructed or perturbed by a few ulps
  ! or by 1e-10, so the SMIN perturbation fires); 3 B near BIGNUM (SCALE < 1);
  ! 4 every entry tiny (SMIN = SMLNUM); 5 log-uniform magnitudes; 6 one
  ! entry of TL or TR dominant (REP picks which of the eight), so each entry
  ! of the 4x4 system takes its turn as the first pivot; 7 small integers
  ! (ties in the pivot search, exact singularity); 8 nearly singular with B
  ! near BIGNUM.
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 8
    do itl = 1, 2
      do itr = 1, 2
        do isg = 1, 2
          do ik = 1, 4
            do irep = 1, nreps(fam)
              call run_case(fam, irep, itl == 2, itr == 2, 3 - 2 * isg, n1s(ik), n2s(ik))
            end do
          end do
        end do
      end do
    end do
  end do

  ! Quick return: N1 = 0 or N2 = 0 leaves SCALE, XNORM and X alone.
  call run_given('quick-n1', .false., .false., 1, 0, 2, &
    (/ 0.0d0 /), (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0 /), (/ 0.0d0 /))
  call run_given('quick-n2', .true., .false., -1, 2, 0, &
    (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0 /), (/ 0.0d0 /), (/ 0.0d0 /))

  ! GIVEN CASES
  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant (base.js line, operator) from the code. EPS = 2**-52 and
  ! SMLNUM = 2**-970 are DLAMCH's; the thresholds are met exactly.
  ep = epsilon(1.0d0)
  ! TL + TR = SMLNUM exactly: BET <= SMLNUM perturbs (INFO = 1).
  call run_given('92-bnd', .false., .false., 1, 1, 1, &
    (/ 2.0d0**(-970) /), (/ 0.0d0 /), (/ 1.0d0 /))
  ! SMLNUM*|B| = BET exactly: no scaling.
  call run_given('99-bnd', .false., .false., 1, 1, 1, &
    (/ 1.0d0 /), (/ 0.0d0 /), (/ 2.0d0**970 /))
  ! Pivots 1, 1, EPS, EPS with SMIN = EPS: no pivot is below SMIN (INFO = 0).
  call run_given('218-bnd_230-bnd', .false., .false., 1, 2, 2, &
    (/ 1.0d0, 0.0d0, 0.0d0, ep /), (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0 /))
  ! The third pivot 0.75*EPS is perturbed to SMIN = EPS; the last pivot then
  ! grows to 1.3125*EPS, so only the in-loop test sets INFO = 1.
  call run_given('219-del', .false., .false., 1, 2, 2, &
    (/ 0.75d0 * ep, -0.75d0 * ep, 0.75d0 * ep, 0.75d0 * ep /), &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.0d0 /), (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0 /))
  ! T16 = I, so the pivoting gives BTMP = (B22, B11, B21, B12); one entry
  ! of 2**967 meets 8*SMLNUM*|BTMP(k)| = |T16(k,k)| exactly: no scaling.
  call run_given('236-bnd', .false., .false., 1, 2, 2, &
    (/ 1.0d0, 0.0d0, 0.0d0, 1.0d0 /), (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 1.0d0, 1.0d0, 1.0d0, 2.0d0**967 /))
  call run_given('237-bnd', .false., .false., 1, 2, 2, &
    (/ 1.0d0, 0.0d0, 0.0d0, 1.0d0 /), (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 2.0d0**967, 1.0d0, 1.0d0, 1.0d0 /))
  call run_given('238-bnd', .false., .false., 1, 2, 2, &
    (/ 1.0d0, 0.0d0, 0.0d0, 1.0d0 /), (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 1.0d0, 2.0d0**967, 1.0d0, 1.0d0 /))
  call run_given('239-bnd', .false., .false., 1, 2, 2, &
    (/ 1.0d0, 0.0d0, 0.0d0, 1.0d0 /), (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 1.0d0, 1.0d0, 2.0d0**967, 1.0d0 /))
  ! TMP = [EPS EPS; -EPS EPS]: U11 = SMIN = EPS exactly (INFO = 1), and
  ! U22 = 2*EPS is not perturbed.
  call run_given('300-bnd_301-del', .false., .false., 1, 1, 2, &
    (/ 1.0d0 /), (/ ep - 1.0d0, ep, -ep, ep - 1.0d0 /), (/ 1.0d0, 2.0d0 /))
  ! TMP = diag(1, EPS): U22 = SMIN = EPS exactly (INFO = 1).
  call run_given('309-bnd', .false., .false., 1, 1, 2, &
    (/ 1.0d0 /), (/ 0.0d0, 0.0d0, 0.0d0, ep - 1.0d0 /), (/ 1.0d0, 2.0d0 /))
  ! TMP = I: 2*SMLNUM*|BTMP(k)| = |U| exactly for one k: no scaling.
  call run_given('321-bnd', .false., .false., 1, 1, 2, &
    (/ 1.0d0 /), (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), (/ 1.0d0, 2.0d0**969 /))
  call run_given('322-bnd', .false., .false., 1, 1, 2, &
    (/ 1.0d0 /), (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), (/ 2.0d0**969, 1.0d0 /))

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  double precision function sgnrand(lo, hi)
    ! Random sign times 10**U(lo, hi), at most HUGE.
    double precision, intent(in) :: lo, hi
    double precision :: e
    e = lo + (hi - lo) * urand()
    if (e > 308.25d0) e = 308.25d0
    sgnrand = 10.0d0**e
    if (sgnrand > huge(sgnrand)) sgnrand = huge(sgnrand)
    if (urand() < 0.5d0) sgnrand = -sgnrand
  end function

  double precision function uni()
    uni = 2.0d0 * urand() - 1.0d0
  end function

  subroutine fill_rand(m, n)
    ! Uniform (-1, 1) entries in the leading M-by-N block of M.
    double precision, intent(inout) :: m(2, 2)
    integer, intent(in) :: n
    integer :: i, j
    m = 0.0d0
    do j = 1, n
      do i = 1, n
        m(i, j) = uni()
      end do
    end do
  end subroutine

  subroutine shifted_rank1(m, n, lam)
    ! M = LAM*I + u*v**T (N = 2), so LAM is an eigenvalue; M = LAM (N = 1).
    double precision, intent(out) :: m(2, 2)
    integer, intent(in) :: n
    double precision, intent(in) :: lam
    double precision :: u(2), v(2)
    m = 0.0d0
    if (n == 1) then
      m(1, 1) = lam
      return
    end if
    u(1) = uni(); u(2) = uni(); v(1) = uni(); v(2) = uni()
    m(1, 1) = lam + u(1) * v(1)
    m(2, 1) = u(2) * v(1)
    m(1, 2) = u(1) * v(2)
    m(2, 2) = lam + u(2) * v(2)
  end subroutine

  subroutine run_case(f, rep, ltl, ltr, isgn, n1, n2)
    integer, intent(in) :: f, rep, isgn, n1, n2
    logical, intent(in) :: ltl, ltr
    double precision :: tl(2, 2), tr(2, 2), b(2, 2), lam, dlt
    integer :: i, j
    character(len=64) :: nm
    call fill_rand(tl, n1)
    call fill_rand(tr, n2)
    b = 0.0d0
    do j = 1, n2
      do i = 1, n1
        b(i, j) = uni()
      end do
    end do
    select case (f)
    case (1)
      ! Shift TL's diagonal away from -ISGN times TR's.
      do i = 1, n1
        tl(i, i) = tl(i, i) + 3.0d0 * isgn
      end do
    case (2, 8)
      dlt = 0.0d0
      if (rep == 2) dlt = dble(1 + int(4.0d0 * urand())) * epsilon(dlt)
      if (rep == 3) dlt = 1.0d-10 * uni()
      lam = 2.0d0 * uni()
      if (n1 == 2 .and. n2 == 2 .and. urand() < 0.5d0) then
        ! TL = -ISGN * TR**T: every eigenvalue shared.
        do j = 1, 2
          do i = 1, 2
            tl(i, j) = -isgn * tr(j, i) * (1.0d0 + dlt)
          end do
        end do
      else
        call shifted_rank1(tl, n1, lam * (1.0d0 + dlt))
        call shifted_rank1(tr, n2, -isgn * lam)
      end if
      if (f == 8) then
        do j = 1, n2
          do i = 1, n1
            b(i, j) = sgnrand(250.0d0, 308.2d0)
          end do
        end do
      end if
    case (3)
      do j = 1, n2
        do i = 1, n1
          b(i, j) = sgnrand(300.0d0, 308.25d0)
        end do
      end do
      if (rep == 2) then
        do i = 1, n1
          tl(i, i) = tl(i, i) + 3.0d0 * isgn
        end do
      end if
    case (4)
      do j = 1, 2
        do i = 1, 2
          if (i <= n1 .and. j <= n1) tl(i, j) = sgnrand(-307.0d0, -295.0d0)
          if (i <= n2 .and. j <= n2) tr(i, j) = sgnrand(-307.0d0, -295.0d0)
          if (i <= n1 .and. j <= n2) then
            if (rep == 1) then
              b(i, j) = sgnrand(-307.0d0, -290.0d0)
            else
              b(i, j) = sgnrand(-5.0d0, 5.0d0)
            end if
          end if
        end do
      end do
    case (5)
      do j = 1, 2
        do i = 1, 2
          if (i <= n1 .and. j <= n1) tl(i, j) = sgnrand(-300.0d0, 300.0d0)
          if (i <= n2 .and. j <= n2) tr(i, j) = sgnrand(-300.0d0, 300.0d0)
          if (i <= n1 .and. j <= n2) b(i, j) = sgnrand(-300.0d0, 300.0d0)
        end do
      end do
    case (6)
      ! REP 1..4: TL(1,1), TL(2,1), TL(1,2), TL(2,2); 5..8: the same of TR.
      i = 1 + mod(rep - 1, 2)
      j = 1 + mod((rep - 1) / 2, 2)
      if (rep <= 4) then
        tl(i, j) = sgnrand(0.5d0, 2.0d0)
      else
        tr(i, j) = sgnrand(0.5d0, 2.0d0)
      end if
      if (i > n1 .or. j > n1) tl(i, j) = 0.0d0
      if (i > n2 .or. j > n2) tr(i, j) = 0.0d0
    case (7)
      do j = 1, 2
        do i = 1, 2
          if (i <= n1 .and. j <= n1) tl(i, j) = dble(int(5.0d0 * urand()) - 2)
          if (i <= n2 .and. j <= n2) tr(i, j) = dble(int(5.0d0 * urand()) - 2)
          if (i <= n1 .and. j <= n2) b(i, j) = dble(int(5.0d0 * urand()) - 2)
        end do
      end do
    end select
    write(nm, '(A,I0,A,I0,A,L1,L1,A,I0,A,I0,I0)') '_f', f, 'r', rep, '_', ltl, ltr, '_s', isgn, '_n', n1, n2
    call finish(nm, ltl, ltr, isgn, n1, n2, tl, tr, b)
  end subroutine

  subroutine print_vals(name, arr, n)
    ! print_array, with an infinity written as 1e999 (JSON.parse reads it
    ! back as Infinity) and a NaN as the string "NaN".
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(*)
    integer :: i
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do i = 1, n
      if (i > 1) write(*, '(A)', advance='no') ','
      if (arr(i) /= arr(i)) then
        write(*, '(A)', advance='no') '"NaN"'
      else if (arr(i) > huge(arr(i))) then
        write(*, '(A)', advance='no') '1e999'
      else if (arr(i) < -huge(arr(i))) then
        write(*, '(A)', advance='no') '-1e999'
      else
        write(*, '(ES25.17E3)', advance='no') arr(i)
      end if
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

  subroutine finish(tag, ltl, ltr, isgn, n1, n2, tl, tr, b)
    ! Solve and print; matrices packed with leading dimension N1 or N2.
    character(*), intent(in) :: tag
    logical, intent(in) :: ltl, ltr
    integer, intent(in) :: isgn, n1, n2
    double precision, intent(in) :: tl(2, 2), tr(2, 2), b(2, 2)
    double precision :: x(2, 2), pk(4), sc(1), xn(1)
    integer :: inf, i, j
    character(len=80) :: nm
    x = 0.0d0
    sc(1) = -1.0d0
    xn(1) = -1.0d0
    call dlasy2(ltl, ltr, isgn, n1, n2, tl, 2, tr, 2, b, 2, sc(1), x, 2, xn(1), inf)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_int('ltranl', merge(1, 0, ltl))
    call print_int('ltranr', merge(1, 0, ltr))
    call print_int('isgn', isgn)
    call print_int('n1', n1)
    call print_int('n2', n2)
    do j = 1, n1
      do i = 1, n1
        pk(i + (j - 1) * n1) = tl(i, j)
      end do
    end do
    call print_vals('TL', pk, n1 * n1)
    do j = 1, n2
      do i = 1, n2
        pk(i + (j - 1) * n2) = tr(i, j)
      end do
    end do
    call print_vals('TR', pk, n2 * n2)
    do j = 1, n2
      do i = 1, n1
        pk(i + (j - 1) * n1) = b(i, j)
      end do
    end do
    call print_vals('B', pk, n1 * n2)
    do j = 1, n2
      do i = 1, n1
        pk(i + (j - 1) * n1) = x(i, j)
      end do
    end do
    call print_vals('X', pk, n1 * n2)
    call print_vals('scale', sc, 1)
    call print_vals('xnorm', xn, 1)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, ltl, ltr, isgn, n1, n2, tlv, trv, bv)
    ! A hand-made case (ticket 0110): TL, TR, B packed column-major with
    ! leading dimension N1, N2, N1.
    character(*), intent(in) :: tag
    logical, intent(in) :: ltl, ltr
    integer, intent(in) :: isgn, n1, n2
    double precision, intent(in) :: tlv(*), trv(*), bv(*)
    double precision :: tl(2, 2), tr(2, 2), b(2, 2)
    integer :: i, j
    tl = 0.0d0; tr = 0.0d0; b = 0.0d0
    do j = 1, n1
      do i = 1, n1
        tl(i, j) = tlv(i + (j - 1) * n1)
      end do
    end do
    do j = 1, n2
      do i = 1, n2
        tr(i, j) = trv(i + (j - 1) * n2)
      end do
    end do
    do j = 1, n2
      do i = 1, n1
        b(i, j) = bv(i + (j - 1) * n1)
      end do
    end do
    call finish('_' // tag, ltl, ltr, isgn, n1, n2, tl, tr, b)
  end subroutine

end program
