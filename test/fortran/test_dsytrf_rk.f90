program test_dsytrf_rk
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  double precision :: a(2500), e(50), work(2000)
  integer :: ipiv(50), info, i, j
  ! Battery (ticket 0110): every UPLO over input families that reach each
  ! pivot choice of the rook search, blocked (several panels) and unblocked.
  integer :: iseed, fam, ic, iu, ik, irep
  character :: cu
  integer, parameter :: ns(3) = (/ 6, 9, 11 /)
  integer, parameter :: ldx(3) = (/ 0, 1, 0 /)
  integer, parameter :: lws(3) = (/ 1, 72, 2000 /)
  double precision :: ab(70, 70)

  ! Test 1: 4x4 symmetric positive definite, UPLO='L'
  ! A = [ 4  2  1  0;
  !       2  5  2  1;
  !       1  2  6  3;
  !       0  1  3  8 ]
  a = 0.0d0; e = 0.0d0; ipiv = 0
  a(1) = 4.0d0; a(2) = 2.0d0; a(3) = 1.0d0; a(4) = 0.0d0
  a(5) = 0.0d0; a(6) = 5.0d0; a(7) = 2.0d0; a(8) = 1.0d0
  a(9) = 0.0d0; a(10) = 0.0d0; a(11) = 6.0d0; a(12) = 3.0d0
  a(13) = 0.0d0; a(14) = 0.0d0; a(15) = 0.0d0; a(16) = 8.0d0
  call dsytrf_rk('L', 4, a, 4, e, ipiv, work, 2000, info)
  call begin_test('4x4_lower')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 2: 4x4 symmetric positive definite, UPLO='U'
  a = 0.0d0; e = 0.0d0; ipiv = 0
  a(1) = 4.0d0
  a(5) = 2.0d0; a(6) = 5.0d0
  a(9) = 1.0d0; a(10) = 2.0d0; a(11) = 6.0d0
  a(13) = 0.0d0; a(14) = 1.0d0; a(15) = 3.0d0; a(16) = 8.0d0
  call dsytrf_rk('U', 4, a, 4, e, ipiv, work, 2000, info)
  call begin_test('4x4_upper')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 3: 4x4 truly indefinite (forces 2x2 pivots), UPLO='L'
  a = 0.0d0; e = 0.0d0; ipiv = 0
  a(1) = 0.0d0; a(2) = 1.0d0; a(3) = 2.0d0; a(4) = 3.0d0
  a(5) = 0.0d0; a(6) = 0.0d0; a(7) = 4.0d0; a(8) = 5.0d0
  a(9) = 0.0d0; a(10) = 0.0d0; a(11) = 0.0d0; a(12) = 6.0d0
  a(13) = 0.0d0; a(14) = 0.0d0; a(15) = 0.0d0; a(16) = 0.0d0
  call dsytrf_rk('L', 4, a, 4, e, ipiv, work, 2000, info)
  call begin_test('4x4_indef_lower')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 4: 4x4 truly indefinite, UPLO='U'
  a = 0.0d0; e = 0.0d0; ipiv = 0
  a(1) = 0.0d0
  a(5) = 1.0d0; a(6) = 0.0d0
  a(9) = 2.0d0; a(10) = 4.0d0; a(11) = 0.0d0
  a(13) = 3.0d0; a(14) = 5.0d0; a(15) = 6.0d0; a(16) = 0.0d0
  call dsytrf_rk('U', 4, a, 4, e, ipiv, work, 2000, info)
  call begin_test('4x4_indef_upper')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 5: N=0 — quick return
  a = 0.0d0; e = 0.0d0; ipiv = 0
  call dsytrf_rk('L', 0, a, 1, e, ipiv, work, 2000, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call end_test()

  ! Test 6: N=1
  a = 0.0d0; e = 0.0d0; ipiv = 0
  a(1) = 7.0d0
  call dsytrf_rk('L', 1, a, 1, e, ipiv, work, 2000, info)
  call begin_test('n_one')
  call print_array('a', a, 1)
  call print_array('e', e, 1)
  call print_int_array('ipiv', ipiv, 1)
  call print_int('info', info)
  call end_test()

  ! Test 7: singular (zero block)
  a = 0.0d0; e = 0.0d0; ipiv = 0
  call dsytrf_rk('L', 2, a, 2, e, ipiv, work, 2000, info)
  call begin_test('singular_lower')
  call print_array('a', a, 4)
  call print_array('e', e, 2)
  call print_int_array('ipiv', ipiv, 2)
  call print_int('info', info)
  call end_test()

  ! Test 8: 5x5 mixed 1x1 and 2x2 pivots, UPLO='L' (diagonally dominant for stability)
  a = 0.0d0; e = 0.0d0; ipiv = 0
  a(1)=4.0d0;  a(2)=1.0d0;  a(3)=-2.0d0; a(4)=0.5d0; a(5)=1.5d0
  a(6)=0.0d0;  a(7)=-3.0d0; a(8)=1.0d0;  a(9)=2.0d0; a(10)=0.0d0
  a(11)=0.0d0; a(12)=0.0d0; a(13)=5.0d0; a(14)=-1.0d0; a(15)=0.5d0
  a(16)=0.0d0; a(17)=0.0d0; a(18)=0.0d0; a(19)=2.0d0; a(20)=1.0d0
  a(21)=0.0d0; a(22)=0.0d0; a(23)=0.0d0; a(24)=0.0d0; a(25)=-4.0d0
  call dsytrf_rk('L', 5, a, 5, e, ipiv, work, 2000, info)
  call begin_test('5x5_lower')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 9: 5x5 same matrix, UPLO='U'
  a = 0.0d0; e = 0.0d0; ipiv = 0
  a(1) = 4.0d0
  a(6) = 1.0d0; a(7) = -3.0d0
  a(11) = -2.0d0; a(12) = 1.0d0; a(13) = 5.0d0
  a(16) = 0.5d0; a(17) = 2.0d0; a(18) = -1.0d0; a(19) = 2.0d0
  a(21) = 1.5d0; a(22) = 0.0d0; a(23) = 0.5d0; a(24) = 1.0d0; a(25) = -4.0d0
  call dsytrf_rk('U', 5, a, 5, e, ipiv, work, 2000, info)
  call begin_test('5x5_upper')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 10: 50x50 well-conditioned (forces blocked path with NB=32)
  ! Use deterministic transcendental fill with diagonal boost.
  ! NMAX in our local arrays is 50, so declare A(50,50). Pack into 2500 entries.
  a = 0.0d0; e = 0.0d0; ipiv = 0
  do j = 1, 50
    do i = 1, 50
      if (i.ge.j) then
        a((j-1)*50 + i) = sin(dble(i)*0.7d0) * cos(dble(j)*0.3d0) + &
                          0.5d0 * sin(dble(i+j)*0.13d0)
      end if
    end do
    ! Diagonal boost for well-conditioning
    a((j-1)*50 + j) = 50.0d0 + dble(j) * 0.1d0
  end do
  call dsytrf_rk('L', 50, a, 50, e, ipiv, work, 2000, info)
  call begin_test('50x50_lower_blocked')
  call print_array('a', a, 2500)
  call print_array('e', e, 50)
  call print_int_array('ipiv', ipiv, 50)
  call print_int('info', info)
  call end_test()

  ! Test 11: 50x50 upper blocked
  a = 0.0d0; e = 0.0d0; ipiv = 0
  do j = 1, 50
    do i = 1, j
      a((j-1)*50 + i) = sin(dble(i)*0.7d0) * cos(dble(j)*0.3d0) + &
                        0.5d0 * sin(dble(i+j)*0.13d0)
    end do
    a((j-1)*50 + j) = 50.0d0 + dble(j) * 0.1d0
  end do
  call dsytrf_rk('U', 50, a, 50, e, ipiv, work, 2000, info)
  call begin_test('50x50_upper_blocked')
  call print_array('a', a, 2500)
  call print_array('e', e, 50)
  call print_int_array('ipiv', ipiv, 50)
  call print_int('info', info)
  call end_test()

  ! Test 12: 33x33 lower (just over NB=32 — exercises one blocked panel + small unblocked tail)
  a = 0.0d0; e = 0.0d0; ipiv = 0
  do j = 1, 33
    do i = j, 33
      a((j-1)*33 + i) = sin(dble(i)*1.1d0) * cos(dble(j)*0.5d0) + &
                        0.3d0 * sin(dble(i*j)*0.07d0)
    end do
    a((j-1)*33 + j) = 33.0d0 + dble(j) * 0.05d0
  end do
  call dsytrf_rk('L', 33, a, 33, e, ipiv, work, 2000, info)
  call begin_test('33x33_lower_blocked')
  call print_array('a', a, 33*33)
  call print_array('e', e, 33)
  call print_int_array('ipiv', ipiv, 33)
  call print_int('info', info)
  call end_test()

  ! Test 13: 33x33 upper
  a = 0.0d0; e = 0.0d0; ipiv = 0
  do j = 1, 33
    do i = 1, j
      a((j-1)*33 + i) = sin(dble(i)*1.1d0) * cos(dble(j)*0.5d0) + &
                        0.3d0 * sin(dble(i*j)*0.07d0)
    end do
    a((j-1)*33 + j) = 33.0d0 + dble(j) * 0.05d0
  end do
  call dsytrf_rk('U', 33, a, 33, e, ipiv, work, 2000, info)
  call begin_test('33x33_upper_blocked')
  call print_array('a', a, 33*33)
  call print_array('e', e, 33)
  call print_int_array('ipiv', ipiv, 33)
  call print_int('info', info)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs; the unused
  ! triangle and the rows past N are 0 here and poisoned by the JS test.
  ! E starts as NaN. ILAENV gives NB = 64 and NBMIN = 8 for DSYTRF_RK, and
  ! the driver shrinks NB to LWORK / N only when NB < N, so every order up
  ! to 64 runs the unblocked kernel whatever LWORK is: these cases do. The
  ! blocked cases follow (run_blocked).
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
      do ik = 1, 3
        irep = mod(fam + ik, 3) + 1
        call run_case(fam, irep, cu, ns(ik), ns(ik) + ldx(ik), lws(ik))
      end do
    end do
  end do
  ! The smallest orders.
  call run_case(1, 1, 'U', 1, 1, 1)
  call run_case(6, 1, 'L', 1, 1, 1)
  call run_case(2, 1, 'U', 2, 3, 1)
  call run_case(2, 1, 'L', 2, 2, 1)

  ! Blocked (ticket 0110): N > 64 with LWORK = NB * N, NB = 8 .. 12, so
  ! several DLASYF_RK panels run before DSYTF2_RK finishes; N = 64, where
  ! NB = 64 is not below N and the unblocked kernel runs whatever LWORK is;
  ! and N = 70 with LWORK below NBMIN * N (unblocked). A is too large to
  ! print, so it comes from an exact formula the JS test repeats (gen_sym):
  ! a Park-Miller stream gives c in -3..3 for each entry of the upper
  ! triangle, column by column; family 1 uses c (exact ties, zero and tiny
  ! pivots), 2 c * 2**e with e in -20..20 from the next draw, 3 c * 2**-1060
  ! (below SFMIN), 4 c on the off-diagonal and c * ALPHA on the diagonal;
  ! row and column ZC (when not 0) are zero (INFO > 0 in the first panel).
  ! The output A is printed as its UPLO triangle, column by column, and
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
  ! starts exactly at K = N - NB, so `K <= N - NB` -> `K < N - NB` runs
  ! DSYTF2_RK there instead of DLASYF_RK; with entries below SFMIN the JS
  ! matches the reference bit for bit, which makes the difference visible.
  call run_blocked(3, 5259, 0, 'L', 65, 65, 520)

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

  subroutine run_case(f, rep, cu, n, lda, lw)
    integer, intent(in) :: f, rep, n, lda, lw
    character, intent(in) :: cu
    double precision :: s(20, 20), v(20)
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
    double precision, intent(in) :: s(20, 20)
    double precision :: a0(441), af(441), ef(21), wk(2000), qnan
    integer :: i, j, inf, ip(21), wused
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
    call dsytrf_rk(cu, n, af, lda, ef, ip, wk, lw, inf)
    wused = 0
    do i = 2, lw
      if (wk(i) == wk(i)) wused = wused + 1
    end do
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_int('N', n)
    call print_int('lda', lda)
    call print_int('lwork', lw)
    call print_vals('A0', a0, lda * n)
    call print_vals('A', af, lda * n)
    call print_vals('e', ef, n)
    call print_int_array('ipiv', ip, n)
    call print_int('info', inf)
    call print_int('wused', wused)
    call end_test()
  end subroutine

  subroutine run_blocked(fam, seed, zc, cu, n, lda, lw)
    ! A formula input (see the blocked cases above), factored with LWORK =
    ! LW; prints the generator, the output UPLO triangle, E, IPIV, INFO and
    ! WUSED.
    integer, intent(in) :: fam, seed, zc, n, lda, lw
    character, intent(in) :: cu
    integer(8) :: st
    integer :: i, j, c, ex, inf, ip(70), wused, np
    double precision :: af(70 * 71), ef(70), wk(2000), ap(2485), v, qnan, alph
    character(len=80) :: nm
    alph = (1.0d0 + sqrt(17.0d0)) / 8.0d0
    st = seed
    ab = 0.0d0
    do j = 1, n
      do i = 1, j
        st = mod(st * 16807_8, 2147483647_8)
        c = int(mod(st, 7_8)) - 3
        v = dble(c)
        if (fam == 2) then
          st = mod(st * 16807_8, 2147483647_8)
          ex = int(mod(st, 41_8)) - 20
          v = scale(dble(c), ex)
        else if (fam == 3) then
          v = scale(dble(c), -1060)
        else if (fam == 4 .and. i == j) then
          v = dble(c) * alph
        end if
        if (i == zc .or. j == zc) v = 0.0d0
        ab(i, j) = v
        ab(j, i) = v
      end do
    end do
    af = 0.0d0
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          af(i + (j - 1) * lda) = ab(i, j)
        end if
      end do
    end do
    qnan = ieee_value(qnan, ieee_quiet_nan)
    ef = qnan
    wk = qnan
    ip = 77777
    call dsytrf_rk(cu, n, af, lda, ef, ip, wk, lw, inf)
    wused = 0
    do i = 2, lw
      if (wk(i) == wk(i)) wused = wused + 1
    end do
    np = 0
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          np = np + 1
          ap(np) = af(i + (j - 1) * lda)
        end if
      end do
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
    call print_vals('Ap', ap, np)
    call print_vals('e', ef, n)
    call print_int_array('ipiv', ip, n)
    call print_int('info', inf)
    call print_int('wused', wused)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, n, lw, av)
    ! A case found by mutating base.js (ticket 0110): the symmetric A as N*N,
    ! column-major (only the UPLO triangle is used; stored with LDA = N + 1).
    character(*), intent(in) :: tag
    integer, intent(in) :: n, lw
    character, intent(in) :: cu
    double precision, intent(in) :: av(*)
    double precision :: s(20, 20)
    integer :: i, j
    s = 0.0d0
    do j = 1, n
      do i = 1, n
        s(i, j) = av(i + (j - 1) * n)
      end do
    end do
    call finish('_' // tag // '_' // cu, cu, n, n + 1, lw, s)
  end subroutine

end program test_dsytrf_rk
