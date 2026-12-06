program test_zsytrf_rk
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none

  ! Use distinctly sized fixed arrays so LDA == N for each test (avoids the
  ! LDA/EQUIVALENCE stride-mismatch bug). Declared sizes match the test sizes
  ! used in the corresponding call.
  complex*16 :: A4(4,4), A5(5,5), A2(2,2), A1(1,1)
  complex*16 :: A33(33,33), A50(50,50)
  complex*16 :: E4(4), E5(5), E2(2), E1(1)
  complex*16 :: E33(33), E50(50)
  complex*16 :: WORK(2000)
  double precision :: A4_r(32), A5_r(50), A2_r(8), A1_r(2)
  double precision :: A33_r(33*33*2), A50_r(50*50*2)
  double precision :: E4_r(8), E5_r(10), E2_r(4), E1_r(2)
  double precision :: E33_r(66), E50_r(100)
  equivalence (A4, A4_r)
  equivalence (A5, A5_r)
  equivalence (A2, A2_r)
  equivalence (A1, A1_r)
  equivalence (A33, A33_r)
  equivalence (A50, A50_r)
  equivalence (E4, E4_r)
  equivalence (E5, E5_r)
  equivalence (E2, E2_r)
  equivalence (E1, E1_r)
  equivalence (E33, E33_r)
  equivalence (E50, E50_r)
  integer :: ipiv4(4), ipiv5(5), ipiv2(2), ipiv1(1)
  integer :: ipiv33(33), ipiv50(50)
  integer :: info, i, j
  ! Battery (ticket 0110): every UPLO over input families that reach each
  ! pivot choice of the rook search, unblocked and blocked.
  integer :: iseed, fam, ic, iu, ik, irep
  character :: cu
  integer, parameter :: ns(3) = (/ 6, 9, 11 /)
  integer, parameter :: ldx(3) = (/ 0, 1, 0 /)
  integer, parameter :: lws(3) = (/ 1, 72, 2000 /)
  double precision, parameter :: PI2 = 6.283185307179586d0
  complex*16 :: ab(70, 70)

  ! Test 1: 4x4 complex symmetric, UPLO='L', diagonally dominant (1x1 pivots)
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.5d0)
  A4(2,1) = (1.0d0, 2.0d0); A4(2,2) = (5.0d0, -0.5d0)
  A4(3,1) = (3.0d0, -1.0d0); A4(3,2) = (2.0d0, 1.0d0); A4(3,3) = (7.0d0, 1.0d0)
  A4(4,1) = (0.5d0, 0.5d0); A4(4,2) = (1.0d0, -2.0d0); A4(4,3) = (3.0d0, 0.0d0); A4(4,4) = (6.0d0, -1.0d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zsytrf_rk('L', 4, A4, 4, E4, ipiv4, WORK, 2000, info)
  call begin_test('4x4_lower')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 2: 4x4 complex symmetric, UPLO='U', same matrix
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.5d0)
  A4(1,2) = (1.0d0, 2.0d0); A4(2,2) = (5.0d0, -0.5d0)
  A4(1,3) = (3.0d0, -1.0d0); A4(2,3) = (2.0d0, 1.0d0); A4(3,3) = (7.0d0, 1.0d0)
  A4(1,4) = (0.5d0, 0.5d0); A4(2,4) = (1.0d0, -2.0d0); A4(3,4) = (3.0d0, 0.0d0); A4(4,4) = (6.0d0, -1.0d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zsytrf_rk('U', 4, A4, 4, E4, ipiv4, WORK, 2000, info)
  call begin_test('4x4_upper')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 3: 4x4 truly indefinite (zero diagonal), UPLO='L' — forces 2x2 pivots
  A4 = (0.0d0, 0.0d0)
  A4(2,1) = (1.0d0, 1.0d0)
  A4(3,1) = (2.0d0, -1.0d0); A4(3,2) = (4.0d0, 2.0d0)
  A4(4,1) = (3.0d0, 0.5d0); A4(4,2) = (5.0d0, -1.0d0); A4(4,3) = (6.0d0, 1.5d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zsytrf_rk('L', 4, A4, 4, E4, ipiv4, WORK, 2000, info)
  call begin_test('4x4_indef_lower')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 4: 4x4 indefinite, UPLO='U'
  A4 = (0.0d0, 0.0d0)
  A4(1,2) = (1.0d0, 1.0d0)
  A4(1,3) = (2.0d0, -1.0d0); A4(2,3) = (4.0d0, 2.0d0)
  A4(1,4) = (3.0d0, 0.5d0); A4(2,4) = (5.0d0, -1.0d0); A4(3,4) = (6.0d0, 1.5d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zsytrf_rk('U', 4, A4, 4, E4, ipiv4, WORK, 2000, info)
  call begin_test('4x4_indef_upper')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 5: N=0 quick return
  ipiv4 = 0; E4 = (0.0d0, 0.0d0)
  call zsytrf_rk('L', 0, A1, 1, E1, ipiv1, WORK, 2000, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call end_test()

  ! Test 6: N=1
  A1 = (0.0d0, 0.0d0); E1 = (0.0d0, 0.0d0); ipiv1 = 0
  A1(1,1) = (7.0d0, 2.0d0)
  call zsytrf_rk('L', 1, A1, 1, E1, ipiv1, WORK, 2000, info)
  call begin_test('n_one')
  call print_array('a', A1_r, 2)
  call print_array('e', E1_r, 2)
  call print_int_array('ipiv', ipiv1, 1)
  call print_int('info', info)
  call end_test()

  ! Test 7: 2x2 singular (info > 0)
  A2 = (0.0d0, 0.0d0); E2 = (0.0d0, 0.0d0); ipiv2 = 0
  call zsytrf_rk('L', 2, A2, 2, E2, ipiv2, WORK, 2000, info)
  call begin_test('singular_lower')
  call print_array('a', A2_r, 8)
  call print_array('e', E2_r, 4)
  call print_int_array('ipiv', ipiv2, 2)
  call print_int('info', info)
  call end_test()

  ! Test 8: 5x5 mixed 1x1 + 2x2 pivots, UPLO='L', diagonally dominant
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (4.0d0, 0.2d0)
  A5(2,1) = (1.0d0, -0.3d0); A5(2,2) = (-3.0d0, 0.5d0)
  A5(3,1) = (-2.0d0, 0.1d0); A5(3,2) = (1.0d0, 0.4d0); A5(3,3) = (5.0d0, -0.2d0)
  A5(4,1) = (0.5d0, 0.0d0); A5(4,2) = (2.0d0, -0.1d0); A5(4,3) = (-1.0d0, 0.3d0); A5(4,4) = (2.0d0, 0.5d0)
  A5(5,1) = (1.5d0, 0.2d0); A5(5,2) = (0.0d0, 0.3d0); A5(5,3) = (0.5d0, 0.1d0); A5(5,4) = (1.0d0, -0.1d0); A5(5,5) = (-4.0d0, 0.0d0)
  E5 = (0.0d0, 0.0d0); ipiv5 = 0
  call zsytrf_rk('L', 5, A5, 5, E5, ipiv5, WORK, 2000, info)
  call begin_test('5x5_lower')
  call print_array('a', A5_r, 50)
  call print_array('e', E5_r, 10)
  call print_int_array('ipiv', ipiv5, 5)
  call print_int('info', info)
  call end_test()

  ! Test 9: 5x5 same matrix, UPLO='U'
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (4.0d0, 0.2d0)
  A5(1,2) = (1.0d0, -0.3d0); A5(2,2) = (-3.0d0, 0.5d0)
  A5(1,3) = (-2.0d0, 0.1d0); A5(2,3) = (1.0d0, 0.4d0); A5(3,3) = (5.0d0, -0.2d0)
  A5(1,4) = (0.5d0, 0.0d0); A5(2,4) = (2.0d0, -0.1d0); A5(3,4) = (-1.0d0, 0.3d0); A5(4,4) = (2.0d0, 0.5d0)
  A5(1,5) = (1.5d0, 0.2d0); A5(2,5) = (0.0d0, 0.3d0); A5(3,5) = (0.5d0, 0.1d0); A5(4,5) = (1.0d0, -0.1d0); A5(5,5) = (-4.0d0, 0.0d0)
  E5 = (0.0d0, 0.0d0); ipiv5 = 0
  call zsytrf_rk('U', 5, A5, 5, E5, ipiv5, WORK, 2000, info)
  call begin_test('5x5_upper')
  call print_array('a', A5_r, 50)
  call print_array('e', E5_r, 10)
  call print_int_array('ipiv', ipiv5, 5)
  call print_int('info', info)
  call end_test()

  ! Test 10: 50x50 well-conditioned (forces blocked path with NB=32), UPLO='L'
  A50 = (0.0d0, 0.0d0); E50 = (0.0d0, 0.0d0); ipiv50 = 0
  do j = 1, 50
    do i = j, 50
      A50(i,j) = cmplx( sin(dble(i)*0.7d0)*cos(dble(j)*0.3d0) + 0.5d0*sin(dble(i+j)*0.13d0), &
                        0.2d0*cos(dble(i)*0.4d0) - 0.1d0*sin(dble(j)*0.5d0), kind=8 )
    end do
    A50(j,j) = cmplx( 50.0d0 + dble(j)*0.1d0, 0.05d0*dble(j), kind=8 )
  end do
  call zsytrf_rk('L', 50, A50, 50, E50, ipiv50, WORK, 2000, info)
  call begin_test('50x50_lower_blocked')
  call print_array('a', A50_r, 5000)
  call print_array('e', E50_r, 100)
  call print_int_array('ipiv', ipiv50, 50)
  call print_int('info', info)
  call end_test()

  ! Test 11: 50x50 well-conditioned, UPLO='U'
  A50 = (0.0d0, 0.0d0); E50 = (0.0d0, 0.0d0); ipiv50 = 0
  do j = 1, 50
    do i = 1, j
      A50(i,j) = cmplx( sin(dble(i)*0.7d0)*cos(dble(j)*0.3d0) + 0.5d0*sin(dble(i+j)*0.13d0), &
                        0.2d0*cos(dble(i)*0.4d0) - 0.1d0*sin(dble(j)*0.5d0), kind=8 )
    end do
    A50(j,j) = cmplx( 50.0d0 + dble(j)*0.1d0, 0.05d0*dble(j), kind=8 )
  end do
  call zsytrf_rk('U', 50, A50, 50, E50, ipiv50, WORK, 2000, info)
  call begin_test('50x50_upper_blocked')
  call print_array('a', A50_r, 5000)
  call print_array('e', E50_r, 100)
  call print_int_array('ipiv', ipiv50, 50)
  call print_int('info', info)
  call end_test()

  ! Test 12: 33x33 well-conditioned (NB=32 + 1-row tail), UPLO='L'
  A33 = (0.0d0, 0.0d0); E33 = (0.0d0, 0.0d0); ipiv33 = 0
  do j = 1, 33
    do i = j, 33
      A33(i,j) = cmplx( sin(dble(i)*1.1d0)*cos(dble(j)*0.5d0) + 0.3d0*sin(dble(i*j)*0.07d0), &
                        0.15d0*cos(dble(i+j)*0.2d0) - 0.07d0*sin(dble(i)*0.6d0), kind=8 )
    end do
    A33(j,j) = cmplx( 33.0d0 + dble(j)*0.05d0, 0.04d0*dble(j), kind=8 )
  end do
  call zsytrf_rk('L', 33, A33, 33, E33, ipiv33, WORK, 2000, info)
  call begin_test('33x33_lower_blocked')
  call print_array('a', A33_r, 33*33*2)
  call print_array('e', E33_r, 66)
  call print_int_array('ipiv', ipiv33, 33)
  call print_int('info', info)
  call end_test()

  ! Test 13: 33x33 same matrix, UPLO='U'
  A33 = (0.0d0, 0.0d0); E33 = (0.0d0, 0.0d0); ipiv33 = 0
  do j = 1, 33
    do i = 1, j
      A33(i,j) = cmplx( sin(dble(i)*1.1d0)*cos(dble(j)*0.5d0) + 0.3d0*sin(dble(i*j)*0.07d0), &
                        0.15d0*cos(dble(i+j)*0.2d0) - 0.07d0*sin(dble(i)*0.6d0), kind=8 )
    end do
    A33(j,j) = cmplx( 33.0d0 + dble(j)*0.05d0, 0.04d0*dble(j), kind=8 )
  end do
  call zsytrf_rk('U', 33, A33, 33, E33, ipiv33, WORK, 2000, info)
  call begin_test('33x33_upper_blocked')
  call print_array('a', A33_r, 33*33*2)
  call print_array('e', E33_r, 66)
  call print_int_array('ipiv', ipiv33, 33)
  call print_int('info', info)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs (re/im pairs,
  ! column-major with LDA); the unused triangle and the rows past N are 0
  ! here and poisoned by the JS test. E starts as NaN. ILAENV gives NB = 64
  ! and NBMIN = 8 for ZSYTRF_RK, and the driver shrinks NB to LWORK / N
  ! only when NB < N, so every order up to 64 runs the unblocked kernel
  ! whatever LWORK is: these cases do. The blocked cases follow
  ! (run_blocked). Entries have a random modulus and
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
      do ik = 1, 3
        irep = mod(fam + ik, 3) + 1
        call run_case(fam, irep, cu, ns(ik), ns(ik) + ldx(ik), lws(ik))
      end do
    end do
  end do
  ! The smallest orders.
  call run_case(1, 1, 'U', 1, 1, 1)
  call run_case(1, 1, 'L', 1, 2, 1)
  call run_case(6, 1, 'U', 1, 1, 1)
  call run_case(6, 1, 'L', 1, 1, 1)
  call run_case(2, 1, 'U', 2, 3, 1)
  call run_case(2, 1, 'L', 2, 2, 1)

  ! Blocked (ticket 0110): N > 64 with LWORK = NB * N, NB = 8 .. 12, so
  ! several ZLASYF_RK panels run before ZSYTF2_RK finishes; N = 64, where
  ! NB = 64 is not below N and the unblocked kernel runs whatever LWORK is;
  ! and N = 70 with LWORK below NBMIN * N (unblocked). A is too large to
  ! print, so it comes from an exact formula the JS test repeats (genSym):
  ! a Park-Miller stream gives two integers in -3..3 (the real and the
  ! imaginary part) for each entry of the upper triangle, column by column;
  ! family 1 uses them as they are (exact ties in CABS1, zero and tiny
  ! pivots), 2 scales both by 2**e with e in -20..20 from the next draw, 3 by
  ! 2**-1060 (below SFMIN), 4 multiplies the diagonal by ALPHA; row and
  ! column ZC (when not 0) are zero (INFO > 0 in the first panel). The output
  ! A is printed as its UPLO triangle, column by column (re/im pairs), and
  ! WUSED counts the entries of WORK(2:LWORK) the call wrote.
  call run_blocked(1, 1079, 0, 'U', 64, 64, 512)
  call run_blocked(1, 1079, 0, 'L', 64, 65, 512)
  call run_blocked(1, 1080, 64, 'U', 65, 65, 520)
  call run_blocked(1, 1080, 0, 'L', 65, 65, 520)
  call run_blocked(1, 1080, 2, 'L', 65, 66, 520)
  call run_blocked(2, 1088, 0, 'U', 66, 66, 594)
  call run_blocked(2, 1088, 0, 'L', 66, 67, 594)
  call run_blocked(4, 1101, 0, 'U', 67, 67, 670)
  call run_blocked(4, 1101, 0, 'L', 67, 67, 670)
  call run_blocked(3, 1213, 0, 'U', 70, 70, 840)
  call run_blocked(3, 1213, 0, 'L', 70, 70, 560)
  call run_blocked(1, 1300, 0, 'U', 70, 70, 1)
  call run_blocked(1, 1300, 0, 'L', 70, 71, 490)
  ! Found by mutating base.js (ticket 0110): the lower loop's last panel
  ! starts exactly at K = N - NB (NB = 520 / 65 = 8), so `K <= N - NB` ->
  ! `K < N - NB` runs ZSYTF2_RK there instead of ZLASYF_RK.
  call run_blocked(1, 1005, 0, 'L', 65, 65, 520)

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

  subroutine run_case(f, rep, cu, n, lda, lw)
    integer, intent(in) :: f, rep, n, lda, lw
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
    write(nm, '(A,I0,A,I0,A,A,A,I0,A,I0)') '_f', f, 'r', rep, '_', cu, '_n', n, '_lw', lw
    call finish(nm, cu, n, lda, lw, s)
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

  subroutine finish(tag, cu, n, lda, lw, s)
    ! Store the UPLO triangle of S with leading dimension LDA, factor with
    ! LWORK = LW, print.
    character(*), intent(in) :: tag
    integer, intent(in) :: n, lda, lw
    character, intent(in) :: cu
    complex*16, intent(in) :: s(12, 12)
    complex*16 :: a0(196), af(196), ef(14), wk(2000)
    double precision :: qnan
    double precision :: a0r(392), afr(392), efr(28)
    integer :: i, j, inf, ip(14), wused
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
    call zsytrf_rk(cu, n, af, lda, ef, ip, wk, lw, inf)
    wused = 0
    do i = 2, lw
      if (dble(wk(i)) == dble(wk(i)) .or. dimag(wk(i)) == dimag(wk(i))) wused = wused + 1
    end do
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
    call print_int('lda', lda)
    call print_int('lwork', lw)
    call print_vals('A0', a0r, 2 * lda * n)
    call print_vals('A', afr, 2 * lda * n)
    call print_vals('e', efr, 2 * n)
    call print_int_array('ipiv', ip, n)
    call print_int('info', inf)
    call print_int('wused', wused)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, n, lw, av)
    ! A case found by mutating base.js (ticket 0110): the symmetric A as N*N
    ! re/im pairs, column-major (only the UPLO triangle is used; stored with
    ! LDA = N + 1).
    character(*), intent(in) :: tag
    integer, intent(in) :: n, lw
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
    call finish('_' // tag // '_' // cu, cu, n, n + 1, lw, s)
  end subroutine

  subroutine run_blocked(fam, seed, zc, cu, n, lda, lw)
    ! A formula input (see the blocked cases above), factored with LWORK =
    ! LW; prints the generator, the output UPLO triangle, E, IPIV, INFO and
    ! WUSED.
    integer, intent(in) :: fam, seed, zc, n, lda, lw
    character, intent(in) :: cu
    integer(8) :: st
    integer :: i, j, c1, c2, ex, inf, ip(70), wused, np
    complex*16 :: af(70 * 71), ef(70), wk(2000), v
    double precision :: apr(4970), efr(140), qnan, alph
    character(len=80) :: nm
    alph = (1.0d0 + sqrt(17.0d0)) / 8.0d0
    st = seed
    ab = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, j
        st = mod(st * 16807_8, 2147483647_8)
        c1 = int(mod(st, 7_8)) - 3
        st = mod(st * 16807_8, 2147483647_8)
        c2 = int(mod(st, 7_8)) - 3
        v = dcmplx(dble(c1), dble(c2))
        if (fam == 2) then
          st = mod(st * 16807_8, 2147483647_8)
          ex = int(mod(st, 41_8)) - 20
          v = dcmplx(scale(dble(c1), ex), scale(dble(c2), ex))
        else if (fam == 3) then
          v = dcmplx(scale(dble(c1), -1060), scale(dble(c2), -1060))
        else if (fam == 4 .and. i == j) then
          v = dcmplx(dble(c1) * alph, dble(c2) * alph)
        end if
        if (i == zc .or. j == zc) v = (0.0d0, 0.0d0)
        ab(i, j) = v
        ab(j, i) = v
      end do
    end do
    af = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          af(i + (j - 1) * lda) = ab(i, j)
        end if
      end do
    end do
    qnan = ieee_value(qnan, ieee_quiet_nan)
    ef = dcmplx(qnan, qnan)
    wk = dcmplx(qnan, qnan)
    ip = 77777
    call zsytrf_rk(cu, n, af, lda, ef, ip, wk, lw, inf)
    wused = 0
    do i = 2, lw
      if (dble(wk(i)) == dble(wk(i)) .or. dimag(wk(i)) == dimag(wk(i))) wused = wused + 1
    end do
    np = 0
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          np = np + 1
          apr(2 * np - 1) = dble(af(i + (j - 1) * lda))
          apr(2 * np) = dimag(af(i + (j - 1) * lda))
        end if
      end do
    end do
    do i = 1, n
      efr(2 * i - 1) = dble(ef(i))
      efr(2 * i) = dimag(ef(i))
    end do
    ic = ic + 1
    write(nm, '(A,I0,A,I0,A,A,A,I0,A,I0)') 'battery_', ic, '_gen', fam, '_', cu, '_n', n, '_lw', lw
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_int('N', n)
    call print_int('lda', lda)
    call print_int('lwork', lw)
    call print_int('fam', fam)
    call print_int('seed', seed)
    call print_int('zc', zc)
    call print_vals('Ap', apr, 2 * np)
    call print_vals('e', efr, 2 * n)
    call print_int_array('ipiv', ip, n)
    call print_int('info', inf)
    call print_int('wused', wused)
    call end_test()
  end subroutine

end program test_zsytrf_rk
