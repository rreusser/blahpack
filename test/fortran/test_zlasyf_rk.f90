program test_zlasyf_rk
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  ! Heavy rook-pivoting case (ticket 0102)
  complex*16 :: AB(40, 40), WB(40, 32), eB(40)
  double precision :: AB_r(3200), eB_r(80)
  equivalence (AB, AB_r)
  equivalence (eB, eB_r)
  integer :: IPIVB(40), ib, jb

  complex*16 :: A6(6, 6), W6(6, 3), e6(6)
  double precision :: A6_r(72), e6_r(12)
  equivalence (A6, A6_r)
  equivalence (e6, e6_r)
  complex*16 :: A4(4, 4), W4(4, 4), e4(4)
  double precision :: A4_r(32), e4_r(8)
  equivalence (A4, A4_r)
  equivalence (e4, e4_r)
  integer :: IPIV(6), INFO, kb
  ! Battery (ticket 0110): every UPLO over input families that reach each
  ! pivot choice of the rook search, with NB below and above N.
  integer :: iseed, fam, ic, iu, ik, irep
  character :: cu
  integer, parameter :: ns(5) = (/ 3, 5, 8, 12, 6 /)
  integer, parameter :: nbs(5) = (/ 2, 3, 3, 4, 7 /)
  integer, parameter :: ldx(5) = (/ 0, 1, 0, 2, 1 /)
  double precision, parameter :: PI2 = 6.283185307179586d0

  ! Test 1: Lower, 6x6 complex symmetric, NB=3 (partial panel)
  A6 = (0.0d0, 0.0d0)
  A6(1,1) = (0.01d0, 0.01d0)
  A6(2,1) = (5.0d0, -1.0d0)
  A6(2,2) = (0.02d0, -0.02d0)
  A6(3,1) = (1.0d0, 1.0d0)
  A6(3,2) = (2.0d0, -1.0d0)
  A6(3,3) = (8.0d0, 0.5d0)
  A6(4,1) = (0.5d0, -0.5d0)
  A6(4,2) = (1.0d0, 1.0d0)
  A6(4,3) = (3.0d0, 0.3d0)
  A6(4,4) = (7.0d0, -0.2d0)
  A6(5,1) = (2.0d0, 0.2d0)
  A6(5,2) = (1.5d0, -0.5d0)
  A6(5,3) = (0.0d0, 2.0d0)
  A6(5,4) = (1.0d0, 0.5d0)
  A6(5,5) = (6.0d0, 0.1d0)
  A6(6,1) = (1.0d0, -1.0d0)
  A6(6,2) = (0.0d0, -3.0d0)
  A6(6,3) = (1.0d0, 0.4d0)
  A6(6,4) = (2.0d0, -2.0d0)
  A6(6,5) = (0.5d0, 1.0d0)
  A6(6,6) = (5.0d0, 0.3d0)
  e6 = (0.0d0, 0.0d0)
  IPIV = 0
  call ZLASYF_RK('L', 6, 3, kb, A6, 6, e6, IPIV, W6, 6, INFO)
  call begin_test('lower_6x6_nb3')
  call print_int('n', 6)
  call print_int('nb', 3)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A6_r, 72)
  call print_array('e', e6_r, 12)
  call print_int_array('ipiv', IPIV, 6)
  call end_test()

  ! Test 2: Upper, 6x6 complex symmetric, NB=3
  A6 = (0.0d0, 0.0d0)
  A6(1,1) = (0.01d0, 0.01d0)
  A6(1,2) = (5.0d0, -1.0d0)
  A6(2,2) = (0.02d0, -0.02d0)
  A6(1,3) = (1.0d0, 1.0d0)
  A6(2,3) = (2.0d0, -1.0d0)
  A6(3,3) = (8.0d0, 0.5d0)
  A6(1,4) = (0.5d0, -0.5d0)
  A6(2,4) = (1.0d0, 1.0d0)
  A6(3,4) = (3.0d0, 0.3d0)
  A6(4,4) = (7.0d0, -0.2d0)
  A6(1,5) = (2.0d0, 0.2d0)
  A6(2,5) = (1.5d0, -0.5d0)
  A6(3,5) = (0.0d0, 2.0d0)
  A6(4,5) = (1.0d0, 0.5d0)
  A6(5,5) = (6.0d0, 0.1d0)
  A6(1,6) = (1.0d0, -1.0d0)
  A6(2,6) = (0.0d0, -3.0d0)
  A6(3,6) = (1.0d0, 0.4d0)
  A6(4,6) = (2.0d0, -2.0d0)
  A6(5,6) = (0.5d0, 1.0d0)
  A6(6,6) = (5.0d0, 0.3d0)
  e6 = (0.0d0, 0.0d0)
  IPIV = 0
  call ZLASYF_RK('U', 6, 3, kb, A6, 6, e6, IPIV, W6, 6, INFO)
  call begin_test('upper_6x6_nb3')
  call print_int('n', 6)
  call print_int('nb', 3)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A6_r, 72)
  call print_array('e', e6_r, 12)
  call print_int_array('ipiv', IPIV, 6)
  call end_test()

  ! Test 3: Lower, 4x4 full factorization
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.2d0)
  A4(2,1) = (1.0d0, 0.5d0)
  A4(2,2) = (3.0d0, -0.1d0)
  A4(3,1) = (2.0d0, -1.0d0)
  A4(3,2) = (0.5d0, -0.2d0)
  A4(3,3) = (5.0d0, 0.3d0)
  A4(4,1) = (0.5d0, 0.1d0)
  A4(4,2) = (1.0d0, 0.3d0)
  A4(4,3) = (0.2d0, -0.4d0)
  A4(4,4) = (6.0d0, -0.25d0)
  e4 = (0.0d0, 0.0d0)
  IPIV = 0
  call ZLASYF_RK('L', 4, 8, kb, A4, 4, e4, IPIV, W4, 4, INFO)
  call begin_test('lower_4x4_full_nb8')
  call print_int('n', 4)
  call print_int('nb', 8)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A4_r, 32)
  call print_array('e', e4_r, 8)
  call print_int_array('ipiv', IPIV, 4)
  call end_test()

  ! Test 4: Upper, 4x4 full factorization
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.2d0)
  A4(1,2) = (1.0d0, 0.5d0)
  A4(2,2) = (3.0d0, -0.1d0)
  A4(1,3) = (2.0d0, -1.0d0)
  A4(2,3) = (0.5d0, -0.2d0)
  A4(3,3) = (5.0d0, 0.3d0)
  A4(1,4) = (0.5d0, 0.1d0)
  A4(2,4) = (1.0d0, 0.3d0)
  A4(3,4) = (0.2d0, -0.4d0)
  A4(4,4) = (6.0d0, -0.25d0)
  e4 = (0.0d0, 0.0d0)
  IPIV = 0
  call ZLASYF_RK('U', 4, 8, kb, A4, 4, e4, IPIV, W4, 4, INFO)
  call begin_test('upper_4x4_full_nb8')
  call print_int('n', 4)
  call print_int('nb', 8)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A4_r, 32)
  call print_array('e', e4_r, 8)
  call print_int_array('ipiv', IPIV, 4)
  call end_test()

  ! 40x40 matrix needing heavy rook pivoting (2x2 pivots with P != K),
  ! a_ij = sin(i*j + i + j - 2) + i*cos(i*j - i - j + 2), NB=32, UPLO='L' (ticket 0102)
  do jb = 1, 40
    do ib = 1, 40
      AB(ib, jb) = dcmplx(sin(dble(ib*jb + ib + jb - 2)), cos(dble(ib*jb - ib - jb + 2)))
    end do
  end do
  WB = (0.0d0, 0.0d0)
  eB = (0.0d0, 0.0d0)
  IPIVB = 0
  kb = 0
  call ZLASYF_RK('L', 40, 32, kb, AB, 40, eB, IPIVB, WB, 40, info)
  call begin_test('lower_40x40_pivot40_nb32')
  call print_int('n', 40)
  call print_int('nb', 32)
  call print_int('kb', kb)
  call print_int('info', info)
  call print_array('A', AB_r, 3200)
  call print_array('e', eB_r, 80)
  call print_int_array('ipiv', IPIVB, 40)
  call end_test()

  ! 40x40 matrix needing heavy rook pivoting (2x2 pivots with P != K),
  ! a_ij = sin(i*j + i + j - 2) + i*cos(i*j - i - j + 2), NB=32, UPLO='U' (ticket 0102)
  do jb = 1, 40
    do ib = 1, 40
      AB(ib, jb) = dcmplx(sin(dble(ib*jb + ib + jb - 2)), cos(dble(ib*jb - ib - jb + 2)))
    end do
  end do
  WB = (0.0d0, 0.0d0)
  eB = (0.0d0, 0.0d0)
  IPIVB = 0
  kb = 0
  call ZLASYF_RK('U', 40, 32, kb, AB, 40, eB, IPIVB, WB, 40, info)
  call begin_test('upper_40x40_pivot40_nb32')
  call print_int('n', 40)
  call print_int('nb', 32)
  call print_int('kb', kb)
  call print_int('info', info)
  call print_array('A', AB_r, 3200)
  call print_array('e', eB_r, 80)
  call print_int_array('ipiv', IPIVB, 40)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs (re/im pairs,
  ! column-major with LDA); the unused triangle and the rows past N are 0
  ! here and poisoned by the JS test. E and IPIV start as NaN and 77777
  ! (entries the panel leaves alone keep them) and W as NaN. NB ranges over
  ! 2, 3, 4 and more than N. Entries have a random modulus and
  ! phase (exactly real or imaginary 30% of the time). Families (entry):
  ! 1 diagonally dominant (1x1, no interchange); 2 zero diagonal (2x2
  ! pivots); 3 tiny diagonal; 4 log-spread off-diagonals and small diagonal
  ! (the rook search loops); 5 one row/column of large entries (the pivot is
  ! the first, middle or last row/column); 6 one zero row/column (INFO > 0);
  ! 7 log-uniform over 1e-8..1e8; 8 small Gaussian integers (exact ties in
  ! CABS1 = |re| + |im| between different re/im splits); 9 every entry below
  ! SFMIN (the divide branch); 10 log-uniform around SFMIN; 11 rank one from
  ! small Gaussian integers (a zero trailing column after the first step);
  ! 12 tiny diagonal and huge off-diagonals (the 2x2 pivot's complex
  ! divisions at extreme magnitudes, ticket 0143); 13 log-uniform over
  ! 1e-300..1e300.
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 13
    do iu = 1, 2
      cu = 'U'; if (iu == 2) cu = 'L'
      do ik = 1, 5
        irep = mod(ik - 1, 3) + 1
        call run_case(fam, irep, cu, ns(ik), nbs(ik), ns(ik) + ldx(ik))
      end do
    end do
  end do
  call run_case(1, 1, 'U', 1, 2, 1)
  call run_case(1, 1, 'L', 1, 1, 2)
  call run_case(6, 1, 'U', 1, 1, 1)
  call run_case(6, 1, 'L', 1, 3, 1)
  call run_case(2, 1, 'U', 2, 2, 3)
  call run_case(2, 1, 'L', 2, 2, 2)
  call run_case(2, 2, 'U', 4, 2, 4)
  call run_case(2, 2, 'L', 4, 2, 4)

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant from the code. Tags give the base.js line and the mutant
  ! (bnd: a comparison made strict or loose; del: a deleted statement).
  ! ALPHA = (1 + SQRT(17)) / 8 = 0.6403882032022076 makes the exact ties in
  ! CABS1, between entries split differently into real and imaginary parts;
  ! 1.668805393880401d-308 + 5.562684646268003d-309 is exactly SFMIN.
  call run_given('140-bnd', 'U', 4, 3, (/ &
    0.0d0, 1.2807764064044151d0, 0.0d0, 1.2807764064044151d0, 2.0d0, 0.0d0, -0.5d0, -0.5d0, &
    0.0d0, 1.2807764064044151d0, 0.0d0, 0.0d0, 0.0d0, 1.2807764064044151d0, 0.6403882032022076d0, 0.0d0, &
    2.0d0, 0.0d0, 0.0d0, 1.2807764064044151d0, -0.3201941016011038d0, 0.3201941016011038d0, 1.0d0, 0.0d0, &
    -0.5d0, -0.5d0, 0.6403882032022076d0, 0.0d0, 1.0d0, 0.0d0, 0.0d0, 0.6403882032022076d0 /))
  call run_given('163-bnd', 'U', 5, 5, (/ &
    0.0d0, -0.6403882032022076d0, 0.0d0, 0.0d0, -1.0d0, 0.0d0, 3.0d0, 0.0d0, -0.3201941016011038d0, 0.3201941016011038d0, &
    0.0d0, 0.0d0, -0.6403882032022076d0, 0.0d0, 2.0d0, -2.0d0, 0.3201941016011038d0, 0.3201941016011038d0, 0.0d0, 1.2807764064044151d0, &
    -1.0d0, 0.0d0, 2.0d0, -2.0d0, -0.5d0, -0.5d0, 0.0d0, 4.0d0, 0.0d0, 2.0d0, &
    3.0d0, 0.0d0, 0.3201941016011038d0, 0.3201941016011038d0, 0.0d0, 4.0d0, 2.0d0, -2.0d0, -0.25d0, 0.0d0, &
    -0.3201941016011038d0, 0.3201941016011038d0, 0.0d0, 1.2807764064044151d0, 0.0d0, 2.0d0, -0.25d0, 0.0d0, 0.0d0, -0.5d0 /))
  call run_given('169-bnd', 'U', 4, 2, (/ &
    -0.5d0, 0.0d0, -1.0d0, -1.0d0, 0.0d0, 0.0d0, -0.25d0, -0.25d0, &
    -1.0d0, -1.0d0, 0.0d0, -4.0d0, 0.0d0, -0.25d0, -0.25d0, 0.25d0, &
    0.0d0, 0.0d0, 0.0d0, -0.25d0, 1.2807764064044151d0, 0.0d0, -1.0d0, -1.0d0, &
    -0.25d0, -0.25d0, -0.25d0, 0.25d0, -1.0d0, -1.0d0, 0.0d0, -1.0d0 /))
  call run_given('179-del', 'U', 5, 3, (/ &
    0.0d0, -1.0d0, 0.0d0, 0.6403882032022076d0, 2.0d0, -2.0d0, -1.5d0, -1.5d0, 1.0d0, -1.0d0, &
    0.0d0, 0.6403882032022076d0, 0.6403882032022076d0, 0.0d0, 4.0d0, 0.0d0, -0.125d0, -0.125d0, -1.0d0, 1.0d0, &
    2.0d0, -2.0d0, 4.0d0, 0.0d0, 1.0d0, 1.0d0, 4.0d0, 0.0d0, 0.5d0, 0.0d0, &
    -1.5d0, -1.5d0, -0.125d0, -0.125d0, 4.0d0, 0.0d0, 0.0d0, 0.6403882032022076d0, 0.0d0, 0.0d0, &
    1.0d0, -1.0d0, -1.0d0, 1.0d0, 0.5d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, -0.6403882032022076d0 /))
  call run_given('389-bnd', 'L', 2, 2, (/ &
    0.0d0, 0.6403882032022076d0, 1.0d0, 0.0d0, &
    1.0d0, 0.0d0, 0.25d0, 0.0d0 /))
  call run_given('412-bnd', 'L', 4, 4, (/ &
    0.5d0, -0.5d0, 0.0d0, -0.25d0, -1.0d0, 1.0d0, -1.0d0, 0.0d0, &
    0.0d0, -0.25d0, -0.25d0, 0.0d0, -1.5d0, 1.5d0, 1.0d0, 1.0d0, &
    -1.0d0, 1.0d0, -1.5d0, 1.5d0, 0.0d0, 0.0d0, 0.0d0, -3.0d0, &
    -1.0d0, 0.0d0, 1.0d0, 1.0d0, 0.0d0, -3.0d0, 0.0d0, -2.0d0 /))
  call run_given('418-bnd', 'L', 2, 3, (/ &
    0.6403882032022076d0, 0.0d0, -1.0d0, 1.0d0, &
    -1.0d0, 1.0d0, -1.2807764064044151d0, 0.0d0 /))
  call run_given('422-bnd', 'L', 5, 2, (/ &
    -0.25d0, 0.25d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, -0.25d0, 0.0d0, -1.0d0, -1.0d0, &
    0.0d0, 0.0d0, 1.0d0, -1.0d0, -1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.5d0, -0.5d0, &
    0.0d0, 0.0d0, -1.0d0, 0.0d0, -0.6403882032022076d0, 0.0d0, -2.0d0, -2.0d0, 0.0d0, 4.0d0, &
    -0.25d0, 0.0d0, 0.0d0, 0.0d0, -2.0d0, -2.0d0, 0.0d0, -2.0d0, -3.0d0, 0.0d0, &
    -1.0d0, -1.0d0, 0.5d0, -0.5d0, 0.0d0, 4.0d0, -3.0d0, 0.0d0, 0.6403882032022076d0, 0.0d0 /))
  call run_given('428-del', 'L', 4, 5, (/ &
    0.25d0, 0.0d0, 0.0d0, 2.0d0, 0.0d0, 0.6403882032022076d0, 0.0d0, 3.0d0, &
    0.0d0, 2.0d0, 0.25d0, 0.0d0, -4.0d0, 0.0d0, 0.5d0, -0.5d0, &
    0.0d0, 0.6403882032022076d0, -4.0d0, 0.0d0, 0.6403882032022076d0, 0.0d0, 0.0d0, 4.0d0, &
    0.0d0, 3.0d0, 0.5d0, -0.5d0, 0.0d0, 4.0d0, -0.25d0, 0.0d0 /))
  call run_given('220-bnd', 'U', 2, 2, (/ &
    1.0d0, 0.5d0, 3d-309, 2.1d-309, &
    3d-309, 2.1d-309, 1.668805393880401d-308, 5.562684646268003d-309 /))
  call run_given('466-bnd', 'L', 2, 2, (/ &
    1.668805393880401d-308, 5.562684646268003d-309, 3d-309, 2.1d-309, &
    3d-309, 2.1d-309, 1.0d0, 0.5d0 /))

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  double precision function sgnrand(lo, hi)
    ! Random sign times 10**U(lo, hi).
    double precision, intent(in) :: lo, hi
    double precision :: ex
    ex = lo + (hi - lo) * urand()
    sgnrand = 10.0d0**ex
    if (urand() < 0.5d0) sgnrand = -sgnrand
  end function

  double precision function moder()
    moder = 2.0d0 * urand() - 1.0d0
  end function

  complex*16 function phased(m)
    ! Modulus |m| with a random phase: exactly real or imaginary 30% of the time.
    double precision, intent(in) :: m
    double precision :: u, th
    u = urand()
    th = PI2 * urand()
    if (u < 0.15d0) then
      phased = dcmplx(m, 0.0d0)
    else if (u < 0.3d0) then
      phased = dcmplx(0.0d0, m)
    else
      phased = dcmplx(abs(m) * cos(th), abs(m) * sin(th))
    end if
  end function

  complex*16 function gint(lo, hi)
    ! A Gaussian integer with both parts in lo..hi.
    integer, intent(in) :: lo, hi
    double precision :: re
    re = dble(lo + int((hi - lo + 1) * urand()))
    gint = dcmplx(re, dble(lo + int((hi - lo + 1) * urand())))
  end function

  complex*16 function entry(f, isdiag, sp)
    ! sp: this entry is in the family's special row/column.
    integer, intent(in) :: f
    logical, intent(in) :: isdiag, sp
    double precision :: m
    m = moder()
    select case (f)
    case (1)
      if (isdiag) m = 13.0d0 + urand()
    case (2)
      if (isdiag) m = 0.0d0
    case (3)
      if (isdiag) m = 1.0d-3 * moder()
    case (4)
      if (isdiag) then
        m = sgnrand(-3.0d0, -1.0d0)
      else
        m = sgnrand(-3.0d0, 3.0d0)
      end if
    case (5)
      if (isdiag) then
        m = 0.1d0 * moder()
        if (sp) m = 0.01d0 * moder()
      else if (sp) then
        m = sgnrand(2.0d0, 3.0d0)
      end if
    case (6)
      if (sp) m = 0.0d0
    case (7)
      m = sgnrand(-8.0d0, 8.0d0)
    case (8)
      if (isdiag) then
        entry = gint(-1, 1)
      else
        entry = gint(-2, 2)
      end if
      return
    case (9)
      m = sgnrand(-312.0d0, -308.0d0)
    case (10)
      m = sgnrand(-312.0d0, -300.0d0)
    case (12)
      if (isdiag) then
        m = sgnrand(-300.0d0, -150.0d0)
      else
        m = sgnrand(150.0d0, 307.0d0)
      end if
    case (13)
      m = sgnrand(-300.0d0, 300.0d0)
    end select
    entry = phased(m)
  end function

  subroutine run_case(f, rep, cu, n, nb, lda)
    integer, intent(in) :: f, rep, n, nb, lda
    character, intent(in) :: cu
    complex*16 :: s(12, 12), v(12)
    integer :: i, j, jsp
    character(len=64) :: nm
    jsp = 1
    if (rep == 2) jsp = (n + 1) / 2
    if (rep == 3) jsp = n
    s = (0.0d0, 0.0d0)
    if (f == 11) then
      do i = 1, n
        v(i) = gint(-3, 3)
      end do
      do j = 1, n
        do i = 1, n
          s(i, j) = v(i) * v(j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          s(i, j) = entry(f, i == j, i == jsp .or. j == jsp)
          s(j, i) = s(i, j)
        end do
      end do
    end if
    write(nm, '(A,I0,A,I0,A,A,A,I0)') '_f', f, 'r', rep, '_', cu, '_nb', nb
    call finish(nm, cu, n, nb, lda, s)
  end subroutine

  subroutine print_vals(name, arr, n)
    ! print_array, with an infinity written as 1e999 (JSON.parse reads it
    ! back as Infinity) and a NaN as the string "NaN".
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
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

  subroutine finish(tag, cu, n, nb, lda, s)
    ! Store the UPLO triangle of S with leading dimension LDA, factor one
    ! panel of at most NB columns (W is N x NB), print.
    character(*), intent(in) :: tag
    integer, intent(in) :: n, nb, lda
    character, intent(in) :: cu
    complex*16, intent(in) :: s(12, 12)
    complex*16 :: a0(196), af(196), ef(14), wk(196)
    double precision :: qnan
    double precision :: a0r(392), afr(392), efr(28)
    integer :: i, j, inf, ip(14), kbo
    character(len=80) :: nm
    a0 = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          a0(i + (j - 1) * lda) = s(i, j)
        end if
      end do
    end do
    af = a0
    qnan = ieee_value(qnan, ieee_quiet_nan)
    ef = dcmplx(qnan, qnan)
    wk = dcmplx(qnan, qnan)
    ip = 77777
    kbo = -1
    call zlasyf_rk(cu, n, nb, kbo, af, lda, ef, ip, wk, n, inf)
    do i = 1, lda * n
      a0r(2 * i - 1) = dble(a0(i))
      a0r(2 * i) = dimag(a0(i))
      afr(2 * i - 1) = dble(af(i))
      afr(2 * i) = dimag(af(i))
    end do
    do i = 1, n
      efr(2 * i - 1) = dble(ef(i))
      efr(2 * i) = dimag(ef(i))
    end do
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_int('N', n)
    call print_int('nb', nb)
    call print_int('lda', lda)
    call print_vals('A0', a0r, 2 * lda * n)
    call print_vals('A', afr, 2 * lda * n)
    call print_vals('e', efr, 2 * n)
    call print_int_array('ipiv', ip, n)
    call print_int('kb', kbo)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, n, nb, av)
    ! A case found by mutating base.js (ticket 0110): the symmetric A as N*N
    ! re/im pairs, column-major (only the UPLO triangle is used; stored with
    ! LDA = N + 1).
    character(*), intent(in) :: tag
    integer, intent(in) :: n, nb
    character, intent(in) :: cu
    double precision, intent(in) :: av(*)
    complex*16 :: s(12, 12)
    integer :: i, j
    s = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        s(i, j) = dcmplx(av(2 * (i + (j - 1) * n) - 1), av(2 * (i + (j - 1) * n)))
      end do
    end do
    call finish('_' // tag // '_' // cu, cu, n, nb, n + 1, s)
  end subroutine

end program
