program test_dlasyf_rk
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  ! Heavy rook-pivoting case (ticket 0102)
  double precision :: AB(40, 40), WB(40, 32), eB(40)
  integer :: IPIVB(40), ib, jb
  double precision :: a(100), w(100), e(10)
  integer :: ipiv(10), info, kb
  ! Battery (ticket 0110): every UPLO over input families that reach each
  ! pivot choice of the rook search, with NB below and above N.
  integer :: iseed, fam, ic, iu, ik, irep
  character :: cu
  integer, parameter :: ns(5) = (/ 3, 5, 8, 12, 6 /)
  integer, parameter :: nbs(5) = (/ 2, 3, 3, 4, 7 /)
  integer, parameter :: ldx(5) = (/ 0, 1, 0, 2, 1 /)

  ! Test 1: 6x6 symmetric indefinite, UPLO='L', NB=3 (partial panel)
  a = 0.0d0
  ! col 1
  a(1) = 2.0d0; a(2) = -1.0d0; a(3) = 0.0d0; a(4) = 1.0d0; a(5) = 0.0d0; a(6) = 0.0d0
  ! col 2
  a(7) = 0.0d0; a(8) = 3.0d0; a(9) = -1.0d0; a(10) = 0.0d0; a(11) = 1.0d0; a(12) = 0.0d0
  ! col 3
  a(13) = 0.0d0; a(14) = 0.0d0; a(15) = 2.0d0; a(16) = -1.0d0; a(17) = 0.0d0; a(18) = 1.0d0
  ! col 4
  a(19) = 0.0d0; a(20) = 0.0d0; a(21) = 0.0d0; a(22) = 4.0d0; a(23) = -1.0d0; a(24) = 0.0d0
  ! col 5
  a(25) = 0.0d0; a(26) = 0.0d0; a(27) = 0.0d0; a(28) = 0.0d0; a(29) = 3.0d0; a(30) = -1.0d0
  ! col 6
  a(31) = 0.0d0; a(32) = 0.0d0; a(33) = 0.0d0; a(34) = 0.0d0; a(35) = 0.0d0; a(36) = 2.0d0
  w = 0.0d0
  e = 0.0d0
  ipiv = 0
  kb = 0
  call dlasyf_rk('L', 6, 3, kb, a, 6, e, ipiv, w, 6, info)
  call begin_test('6x6_lower_nb3')
  call print_array('a', a, 36)
  call print_array('e', e, 6)
  call print_int_array('ipiv', ipiv, 6)
  call print_int('kb', kb)
  call print_int('info', info)
  call end_test()

  ! Test 2: 6x6 symmetric indefinite, UPLO='U', NB=3
  a = 0.0d0
  a(1) = 2.0d0
  a(7) = -1.0d0; a(8) = 3.0d0
  a(14) = -1.0d0; a(15) = 2.0d0
  a(19) = 1.0d0; a(22) = 4.0d0
  a(26) = 1.0d0; a(28) = -1.0d0; a(29) = 3.0d0
  a(33) = 1.0d0; a(35) = -1.0d0; a(36) = 2.0d0
  w = 0.0d0
  e = 0.0d0
  ipiv = 0
  kb = 0
  call dlasyf_rk('U', 6, 3, kb, a, 6, e, ipiv, w, 6, info)
  call begin_test('6x6_upper_nb3')
  call print_array('a', a, 36)
  call print_array('e', e, 6)
  call print_int_array('ipiv', ipiv, 6)
  call print_int('kb', kb)
  call print_int('info', info)
  call end_test()

  ! Test 3: 6x6 with zero diagonal (forces 2x2 pivots), UPLO='L', NB=3
  a = 0.0d0
  a(1) = 0.0d0; a(2) = 3.0d0; a(3) = 1.0d0; a(4) = 2.0d0; a(5) = 0.0d0; a(6) = 1.0d0
  a(8) = 0.0d0; a(9) = 2.0d0; a(10) = 1.0d0; a(11) = 3.0d0; a(12) = 0.0d0
  a(15) = 0.0d0; a(16) = 1.0d0; a(17) = 2.0d0; a(18) = 3.0d0
  a(22) = 5.0d0; a(23) = 1.0d0; a(24) = 2.0d0
  a(29) = 0.0d0; a(30) = 1.0d0
  a(36) = 0.0d0
  w = 0.0d0
  e = 0.0d0
  ipiv = 0
  kb = 0
  call dlasyf_rk('L', 6, 3, kb, a, 6, e, ipiv, w, 6, info)
  call begin_test('6x6_indef_lower_nb3')
  call print_array('a', a, 36)
  call print_array('e', e, 6)
  call print_int_array('ipiv', ipiv, 6)
  call print_int('kb', kb)
  call print_int('info', info)
  call end_test()

  ! Test 4: 6x6 with zero diagonal, UPLO='U', NB=3
  a = 0.0d0
  a(1) = 0.0d0
  a(7) = 3.0d0; a(8) = 0.0d0
  a(13) = 1.0d0; a(14) = 2.0d0; a(15) = 0.0d0
  a(19) = 2.0d0; a(20) = 1.0d0; a(21) = 1.0d0; a(22) = 5.0d0
  a(25) = 0.0d0; a(26) = 3.0d0; a(27) = 2.0d0; a(28) = 1.0d0; a(29) = 0.0d0
  a(31) = 1.0d0; a(32) = 0.0d0; a(33) = 3.0d0; a(34) = 2.0d0; a(35) = 1.0d0; a(36) = 0.0d0
  w = 0.0d0
  e = 0.0d0
  ipiv = 0
  kb = 0
  call dlasyf_rk('U', 6, 3, kb, a, 6, e, ipiv, w, 6, info)
  call begin_test('6x6_indef_upper_nb3')
  call print_array('a', a, 36)
  call print_array('e', e, 6)
  call print_int_array('ipiv', ipiv, 6)
  call print_int('kb', kb)
  call print_int('info', info)
  call end_test()

  ! Test 5: NB >= N (full factorization), UPLO='L'
  a = 0.0d0
  a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 2.0d0; a(4) = 0.5d0
  a(6) = 3.0d0; a(7) = 0.5d0; a(8) = 1.0d0
  a(11) = 5.0d0; a(12) = 0.2d0
  a(16) = 6.0d0
  w = 0.0d0
  e = 0.0d0
  ipiv = 0
  kb = 0
  call dlasyf_rk('L', 4, 8, kb, a, 4, e, ipiv, w, 4, info)
  call begin_test('4x4_lower_full_nb8')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('kb', kb)
  call print_int('info', info)
  call end_test()

  ! Test 6: NB >= N (full factorization), UPLO='U'
  a = 0.0d0
  a(1) = 4.0d0
  a(5) = 1.0d0; a(6) = 3.0d0
  a(9) = 2.0d0; a(10) = 0.5d0; a(11) = 5.0d0
  a(13) = 0.5d0; a(14) = 1.0d0; a(15) = 0.2d0; a(16) = 6.0d0
  w = 0.0d0
  e = 0.0d0
  ipiv = 0
  kb = 0
  call dlasyf_rk('U', 4, 8, kb, a, 4, e, ipiv, w, 4, info)
  call begin_test('4x4_upper_full_nb8')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('kb', kb)
  call print_int('info', info)
  call end_test()

  ! 40x40 matrix needing heavy rook pivoting (2x2 pivots with P != K),
  ! a_ij = sin(i*j + i + j - 2), NB=32, UPLO='L' (ticket 0102)
  do jb = 1, 40
    do ib = 1, 40
      AB(ib, jb) = sin(dble(ib*jb + ib + jb - 2))
    end do
  end do
  WB = 0.0d0
  eB = 0.0d0
  IPIVB = 0
  kb = 0
  call dlasyf_rk('L', 40, 32, kb, AB, 40, eB, IPIVB, WB, 40, info)
  call begin_test('lower_40x40_pivot40_nb32')
  call print_array('a', AB, 1600)
  call print_array('e', eB, 40)
  call print_int_array('ipiv', IPIVB, 40)
  call print_int('kb', kb)
  call print_int('info', info)
  call end_test()

  ! 40x40 matrix needing heavy rook pivoting (2x2 pivots with P != K),
  ! a_ij = sin(i*j + i + j - 2), NB=32, UPLO='U' (ticket 0102)
  do jb = 1, 40
    do ib = 1, 40
      AB(ib, jb) = sin(dble(ib*jb + ib + jb - 2))
    end do
  end do
  WB = 0.0d0
  eB = 0.0d0
  IPIVB = 0
  kb = 0
  call dlasyf_rk('U', 40, 32, kb, AB, 40, eB, IPIVB, WB, 40, info)
  call begin_test('upper_40x40_pivot40_nb32')
  call print_array('a', AB, 1600)
  call print_array('e', eB, 40)
  call print_int_array('ipiv', IPIVB, 40)
  call print_int('kb', kb)
  call print_int('info', info)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs; the unused
  ! triangle and the rows past N are 0 here and poisoned by the JS test.
  ! E and IPIV start as NaN and 77777 (entries the panel leaves alone keep
  ! them) and W as NaN. NB ranges over 2, 3, 4 and more than N.
  ! Families (entry): 1 diagonally dominant (1x1, no interchange); 2 zero
  ! diagonal (2x2 pivots); 3 tiny diagonal; 4 log-spread off-diagonals and
  ! small diagonal (the rook search loops); 5 one row/column of large
  ! entries (the pivot is the first, middle or last row/column); 6 one zero
  ! row/column (INFO > 0); 7 log-uniform over 1e-8..1e8; 8 small integers
  ! (exact ties in |a_ij|); 9 every entry below SFMIN (the divide branch);
  ! 10 log-uniform around SFMIN; 11 rank one from small integers (a zero
  ! trailing column after the first step).
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 11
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
  ! named mutant from the code. Tags give base.js line and mutant.
  ! ALPHA = (1 + SQRT(17)) / 8 = 0.6403882032022076 makes the exact ties.
  call run_given('122-bnd', 'U', 4, 3, (/ &
    0.5d0, -2.0d0, -2.0d0, &
    -1.0d0, -2.0d0, 0.5d0, &
    -3.0d0, 0.0d0, -2.0d0, &
    -3.0d0, -1.2807764064044151d0, 1.0d0, &
    -1.0d0, 0.0d0, 1.0d0, &
    -0.6403882032022076d0 /))
  call run_given('149-bnd', 'U', 5, 5, (/ &
    -2.2250738585072014d-308, 2.892596016059362d-308, 0.0d0, &
    1.557551700955041d-308, 1.1125369292536007d-308, 2.892596016059362d-308, &
    0.0d0, 2.892596016059362d-308, 2.2250738585072014d-308, &
    0.0d0, 0.0d0, 2.892596016059362d-308, &
    2.2250738585072014d-308, 1.1125369292536007d-308, 1.557551700955041d-308, &
    1.557551700955041d-308, 2.2250738585072014d-308, 1.1125369292536007d-308, &
    1.557551700955041d-308, 1.557551700955041d-308, 1.1125369292536007d-308, &
    0.0d0, 1.557551700955041d-308, 1.557551700955041d-308, &
    1.1125369292536007d-308 /))
  call run_given('156-bnd', 'U', 3, 2, (/ &
    1.9211646096066226d0, 0.0d0, -3.0d0, &
    0.0d0, 0.0d0, -3.0d0, &
    -3.0d0, -3.0d0, -1.2807764064044151d0 /))
  call run_given('171-del', 'U', 6, 3, (/ &
    0.5d0, 2.0d0, 3.0d0, &
    0.0d0, 3.0d0, -1.0d0, &
    2.0d0, 0.6403882032022076d0, 3.0d0, &
    1.0d0, 2.0d0, -1.0d0, &
    3.0d0, 3.0d0, 1.9211646096066226d0, &
    1.0d0, 1.0d0, -1.0d0, &
    0.0d0, 1.0d0, 1.0d0, &
    -0.6403882032022076d0, -3.0d0, 2.0d0, &
    3.0d0, 2.0d0, 1.0d0, &
    -3.0d0, 0.6403882032022076d0, 1.0d0, &
    -1.0d0, -1.0d0, -1.0d0, &
    2.0d0, 1.0d0, 0.0d0 /))
  call run_given('335-bnd', 'L', 4, 4, (/ &
    1.9211646096066226d0, -3.0d0, 2.0d0, &
    1.0d0, -3.0d0, 1.0d0, &
    2.0d0, 2.0d0, 2.0d0, &
    2.0d0, 0.0d0, -3.0d0, &
    1.0d0, 2.0d0, -3.0d0, &
    0.6403882032022076d0 /))
  call run_given('360-bnd', 'L', 6, 3, (/ &
    2.892596016059362d-308, 1.1125369292536007d-308, 2.892596016059362d-308, &
    1.557551700955041d-308, 1.557551700955041d-308, 2.892596016059362d-308, &
    1.1125369292536007d-308, 0.0d0, 1.557551700955041d-308, &
    -2.2250738585072014d-308, 0.0d0, 2.2250738585072014d-308, &
    2.892596016059362d-308, 1.557551700955041d-308, 1.1125369292536007d-308, &
    -2.2250738585072014d-308, 0.0d0, 0.0d0, &
    1.557551700955041d-308, -2.2250738585072014d-308, -2.2250738585072014d-308, &
    2.2250738585072014d-308, 1.557551700955041d-308, -2.2250738585072014d-308, &
    1.557551700955041d-308, 0.0d0, 0.0d0, &
    1.557551700955041d-308, 2.2250738585072014d-308, 0.0d0, &
    2.892596016059362d-308, 2.2250738585072014d-308, 0.0d0, &
    -2.2250738585072014d-308, 0.0d0, 1.1125369292536007d-308 /))
  call run_given('367-bnd', 'L', 2, 3, (/ &
    0.0d0, 1.0d0, 1.0d0, &
    -0.6403882032022076d0 /))
  call run_given('374-bnd', 'L', 4, 4, (/ &
    0.0d0, -1.0d0, -1.0d0, &
    2.0d0, -1.0d0, 0.5d0, &
    -3.0d0, 2.0d0, -1.0d0, &
    -3.0d0, 1.2807764064044151d0, 3.0d0, &
    2.0d0, 2.0d0, 3.0d0, &
    1.0d0 /))
  call run_given('381-del', 'L', 4, 4, (/ &
    0.0d0, -1.0d0, -1.0d0, &
    2.0d0, -1.0d0, 0.5d0, &
    -3.0d0, 2.0d0, -1.0d0, &
    -3.0d0, 1.2807764064044151d0, 3.0d0, &
    2.0d0, 2.0d0, 3.0d0, &
    1.0d0 /))

  ! The rook search cycling back to IMAX = K (the IMAX = K branch): column
  ! K and row IMAX are updated by different DGEMV calls, so two copies of one
  ! symmetric entry round differently (two 1x1 pivots first, then near-ties
  ! of magnitude 1). Found by a search over such matrices.
  call run_given('reach140', 'U', 5, 5, (/ &
    0.11829318396166573d0, -0.8318703644734186d0, -1.0874590599724392d0, &
    -0.5926655240322769d0, 0.1644427418543224d0, -0.8318703644734186d0, &
    0.28326552522111165d0, -1.1664182065464648d0, -0.9294624104767397d0, &
    -0.21083765440193825d0, -1.0874590599724392d0, -1.1664182065464648d0, &
    0.11140600968466913d0, 0.5252671174357026d0, 0.4515424666234955d0, &
    -0.5926655240322769d0, -0.9294624104767397d0, 0.5252671174357026d0, &
    3.18559135272428d0, 0.0d0, 0.1644427418543224d0, &
    -0.21083765440193825d0, 0.4515424666234955d0, 0.0d0, &
    7.233865236972396d0 /))
  call run_given('reach351', 'L', 6, 6, (/ &
    3.7972994729863943d0, 0.0d0, 0.7218406506450106d0, &
    -0.024184609308924854d0, -0.47072865509927675d0, 0.4634937464555231d0, &
    0.0d0, 3.2122424823289d0, -0.060603322023806805d0, &
    -0.5600332541205144d0, -0.4789020034851982d0, -0.9059725757250434d0, &
    0.7218406506450106d0, -0.060603322023806805d0, 0.13699793530309665d0, &
    0.5059684600292886d0, 0.919552840594119d0, 1.1051993946815752d0, &
    -0.024184609308924854d0, -0.5600332541205144d0, 0.5059684600292886d0, &
    0.09550423703059195d0, -0.4135085773764692d0, -0.8450016109523616d0, &
    -0.47072865509927675d0, -0.4789020034851982d0, 0.919552840594119d0, &
    -0.4135085773764692d0, 0.12992773028292603d0, 1.0776117185080452d0, &
    0.4634937464555231d0, -0.9059725757250434d0, 1.1051993946815752d0, &
    -0.8450016109523616d0, 1.0776117185080452d0, 0.32105846397151505d0 /))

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

  double precision function entry(f, isdiag, sp)
    ! sp: this entry is in the family's special row/column.
    integer, intent(in) :: f
    logical, intent(in) :: isdiag, sp
    entry = moder()
    select case (f)
    case (1)
      if (isdiag) entry = sign(13.0d0 + urand(), urand() - 0.5d0)
    case (2)
      if (isdiag) entry = 0.0d0
    case (3)
      if (isdiag) entry = 1.0d-3 * moder()
    case (4)
      if (isdiag) then
        entry = sgnrand(-3.0d0, -1.0d0)
      else
        entry = sgnrand(-3.0d0, 3.0d0)
      end if
    case (5)
      if (isdiag) then
        entry = 0.1d0 * moder()
        if (sp) entry = 0.01d0 * moder()
      else if (sp) then
        entry = sgnrand(2.0d0, 3.0d0)
      end if
    case (6)
      if (sp) entry = 0.0d0
    case (7)
      entry = sgnrand(-8.0d0, 8.0d0)
    case (8)
      entry = dble(nint(5.0d0 * urand() - 2.5d0))
      if (isdiag) entry = dble(nint(3.0d0 * urand() - 1.5d0))
    case (9)
      entry = sgnrand(-312.0d0, -308.0d0)
    case (10)
      entry = sgnrand(-312.0d0, -300.0d0)
    end select
  end function

  subroutine run_case(f, rep, cu, n, nb, lda)
    integer, intent(in) :: f, rep, n, nb, lda
    character, intent(in) :: cu
    double precision :: s(12, 12), v(12)
    integer :: i, j, jsp
    character(len=64) :: nm
    jsp = 1
    if (rep == 2) jsp = (n + 1) / 2
    if (rep == 3) jsp = n
    s = 0.0d0
    if (f == 11) then
      do i = 1, n
        v(i) = dble(nint(6.0d0 * urand() - 3.0d0))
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
    double precision, intent(in) :: s(12, 12)
    double precision :: a0(196), af(196), ef(14), wk(196), qnan
    integer :: i, j, inf, ip(14), kbo
    character(len=80) :: nm
    a0 = 0.0d0
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          a0(i + (j - 1) * lda) = s(i, j)
        end if
      end do
    end do
    af = a0
    qnan = ieee_value(qnan, ieee_quiet_nan)
    ef = qnan
    wk = qnan
    ip = 77777
    kbo = -1
    call dlasyf_rk(cu, n, nb, kbo, af, lda, ef, ip, wk, n, inf)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_int('N', n)
    call print_int('nb', nb)
    call print_int('lda', lda)
    call print_vals('A0', a0, lda * n)
    call print_vals('A', af, lda * n)
    call print_vals('e', ef, n)
    call print_int_array('ipiv', ip, n)
    call print_int('kb', kbo)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, n, nb, av)
    ! A case found by mutating base.js (ticket 0110): the symmetric A as N*N,
    ! column-major (only the UPLO triangle is used; stored with LDA = N + 1).
    character(*), intent(in) :: tag
    integer, intent(in) :: n, nb
    character, intent(in) :: cu
    double precision, intent(in) :: av(*)
    double precision :: s(12, 12)
    integer :: i, j
    s = 0.0d0
    do j = 1, n
      do i = 1, n
        s(i, j) = av(i + (j - 1) * n)
      end do
    end do
    call finish('_' // tag // '_' // cu, cu, n, nb, n + 1, s)
  end subroutine

end program
