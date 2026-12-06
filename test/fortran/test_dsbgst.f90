program test_dsbgst
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  ! Battery (ticket 0110): every UPLO x VECT over (N, KA, KB) chosen to reach
  ! both phases, the KA1/KB1 boundaries and the X updates.
  integer :: iseed, ic, iu, iv, ik, ir, nb, kab, kbb
  character :: cu, cv
  double precision :: qnan
  integer, parameter :: ncases = 22
  integer, parameter :: cn(ncases) = (/ 1, 2, 2, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 9, 10, 11, 12, 13, 14, 16, 3, 6 /)
  integer, parameter :: cka(ncases) = (/ 0, 1, 1, 2, 1, 3, 2, 4, 2, 3, 2, 5, 3, 4, 6, 3, 2, 8, 4, 5, 6, 9 /)
  integer, parameter :: ckb(ncases) = (/ 0, 0, 1, 2, 1, 1, 1, 4, 0, 3, 2, 2, 2, 1, 4, 3, 1, 8, 3, 2, 4, 3 /)

  integer :: INFO, N, KA, KB, LDAB, LDBB, LDX, I
  double precision :: AB(200), BB(200), X(400), WORK(200)
  double precision :: AB_save(200)

  ! =====================================================================
  ! Test 1: UPLO='U', N=5, KA=2, KB=1, VECT='N'
  ! =====================================================================
  N = 5; KA = 2; KB = 1; LDAB = 3; LDBB = 2; LDX = 1
  AB = 0.0d0; BB = 0.0d0; X = 0.0d0; WORK = 0.0d0

  ! Diagonal of A (row KA+1 = row 3 in band storage)
  AB(3)=10.0d0; AB(6)=8.0d0; AB(9)=6.0d0; AB(12)=9.0d0; AB(15)=7.0d0
  ! Superdiagonal 1 (row KA = row 2)
  AB(5)=1.0d0; AB(8)=2.0d0; AB(11)=1.5d0; AB(14)=1.0d0
  ! Superdiagonal 2 (row KA-1 = row 1)
  AB(7)=0.5d0; AB(10)=0.3d0; AB(13)=0.4d0

  ! B diagonal (row KB+1 = row 2)
  BB(2)=4.0d0; BB(4)=5.0d0; BB(6)=3.0d0; BB(8)=6.0d0; BB(10)=4.0d0
  ! B superdiagonal 1 (row 1)
  BB(3)=0.2d0; BB(5)=0.3d0; BB(7)=0.1d0; BB(9)=0.2d0

  call DPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call DSBGST('N', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, INFO)
  call begin_test('upper_n5_ka2_kb1_none')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save, N * LDAB)
  call print_array('BB', BB, N * LDBB)
  call print_array('AB', AB, N * LDAB)
  call end_test()

  ! =====================================================================
  ! Test 2: UPLO='L', N=5, KA=2, KB=1, VECT='N'
  ! =====================================================================
  N = 5; KA = 2; KB = 1; LDAB = 3; LDBB = 2; LDX = 1
  AB = 0.0d0; BB = 0.0d0; X = 0.0d0; WORK = 0.0d0

  ! Diagonal of A (row 1 in lower band storage)
  AB(1)=10.0d0; AB(4)=8.0d0; AB(7)=6.0d0; AB(10)=9.0d0; AB(13)=7.0d0
  ! Subdiagonal 1 (row 2)
  AB(2)=1.0d0; AB(5)=2.0d0; AB(8)=1.5d0; AB(11)=1.0d0
  ! Subdiagonal 2 (row 3)
  AB(3)=0.5d0; AB(6)=0.3d0; AB(9)=0.4d0

  ! B diagonal (row 1 in lower band storage)
  BB(1)=4.0d0; BB(3)=5.0d0; BB(5)=3.0d0; BB(7)=6.0d0; BB(9)=4.0d0
  ! B subdiagonal 1 (row 2)
  BB(2)=0.2d0; BB(4)=0.3d0; BB(6)=0.1d0; BB(8)=0.2d0

  call DPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call DSBGST('N', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, INFO)
  call begin_test('lower_n5_ka2_kb1_none')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save, N * LDAB)
  call print_array('BB', BB, N * LDBB)
  call print_array('AB', AB, N * LDAB)
  call end_test()

  ! =====================================================================
  ! Test 3: UPLO='U', N=5, KA=2, KB=1, VECT='V'
  ! =====================================================================
  N = 5; KA = 2; KB = 1; LDAB = 3; LDBB = 2; LDX = 5
  AB = 0.0d0; BB = 0.0d0; X = 0.0d0; WORK = 0.0d0

  AB(3)=10.0d0; AB(6)=8.0d0; AB(9)=6.0d0; AB(12)=9.0d0; AB(15)=7.0d0
  AB(5)=1.0d0; AB(8)=2.0d0; AB(11)=1.5d0; AB(14)=1.0d0
  AB(7)=0.5d0; AB(10)=0.3d0; AB(13)=0.4d0

  BB(2)=4.0d0; BB(4)=5.0d0; BB(6)=3.0d0; BB(8)=6.0d0; BB(10)=4.0d0
  BB(3)=0.2d0; BB(5)=0.3d0; BB(7)=0.1d0; BB(9)=0.2d0

  call DPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call DSBGST('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, INFO)
  call begin_test('upper_n5_ka2_kb1_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save, N * LDAB)
  call print_array('BB', BB, N * LDBB)
  call print_array('AB', AB, N * LDAB)
  call print_array('X', X, N * LDX)
  call end_test()

  ! =====================================================================
  ! Test 4: UPLO='L', N=5, KA=2, KB=1, VECT='V'
  ! =====================================================================
  N = 5; KA = 2; KB = 1; LDAB = 3; LDBB = 2; LDX = 5
  AB = 0.0d0; BB = 0.0d0; X = 0.0d0; WORK = 0.0d0

  AB(1)=10.0d0; AB(4)=8.0d0; AB(7)=6.0d0; AB(10)=9.0d0; AB(13)=7.0d0
  AB(2)=1.0d0; AB(5)=2.0d0; AB(8)=1.5d0; AB(11)=1.0d0
  AB(3)=0.5d0; AB(6)=0.3d0; AB(9)=0.4d0

  BB(1)=4.0d0; BB(3)=5.0d0; BB(5)=3.0d0; BB(7)=6.0d0; BB(9)=4.0d0
  BB(2)=0.2d0; BB(4)=0.3d0; BB(6)=0.1d0; BB(8)=0.2d0

  call DPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call DSBGST('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, INFO)
  call begin_test('lower_n5_ka2_kb1_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save, N * LDAB)
  call print_array('BB', BB, N * LDBB)
  call print_array('AB', AB, N * LDAB)
  call print_array('X', X, N * LDX)
  call end_test()

  ! =====================================================================
  ! Test 5: N=0 quick return
  ! =====================================================================
  call DSBGST('N', 'U', 0, 1, 0, AB, 2, BB, 1, X, 1, WORK, INFO)
  call begin_test('n_zero')
  call print_int('info', INFO)
  call end_test()

  ! =====================================================================
  ! Test 6: KA=KB=1, N=4, UPLO='U'
  ! =====================================================================
  N = 4; KA = 1; KB = 1; LDAB = 2; LDBB = 2; LDX = 1
  AB = 0.0d0; BB = 0.0d0; X = 0.0d0; WORK = 0.0d0

  AB(2)=5.0d0; AB(4)=6.0d0; AB(6)=7.0d0; AB(8)=8.0d0
  AB(3)=1.0d0; AB(5)=0.5d0; AB(7)=1.0d0

  BB(2)=3.0d0; BB(4)=4.0d0; BB(6)=5.0d0; BB(8)=3.0d0
  BB(3)=0.1d0; BB(5)=0.2d0; BB(7)=0.1d0

  call DPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call DSBGST('N', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, INFO)
  call begin_test('upper_n4_ka1_kb1')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save, N * LDAB)
  call print_array('BB', BB, N * LDBB)
  call print_array('AB', AB, N * LDAB)
  call end_test()

  ! =====================================================================
  ! Test 7: KA=0, KB=0 (diagonal)
  ! =====================================================================
  N = 3; KA = 0; KB = 0; LDAB = 1; LDBB = 1; LDX = 1
  AB = 0.0d0; BB = 0.0d0; WORK = 0.0d0

  AB(1)=5.0d0; AB(2)=6.0d0; AB(3)=7.0d0
  BB(1)=2.0d0; BB(2)=3.0d0; BB(3)=4.0d0

  call DPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call DSBGST('N', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, INFO)
  call begin_test('upper_n3_ka0_kb0')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save, N * LDAB)
  call print_array('BB', BB, N * LDAB)
  call print_array('AB', AB, N * LDAB)
  call end_test()

  ! =====================================================================
  ! Test 8: Larger - UPLO='U', N=8, KA=3, KB=2, VECT='V'
  ! =====================================================================
  N = 8; KA = 3; KB = 2; LDAB = 4; LDBB = 3; LDX = 8
  AB = 0.0d0; BB = 0.0d0; X = 0.0d0; WORK = 0.0d0

  do I = 1, N
    AB(4 + (I-1)*LDAB) = dble(10+I)
  end do
  do I = 1, N-1
    AB(3 + I*LDAB) = 0.5d0*dble(I)
  end do
  do I = 1, N-2
    AB(2 + (I+1)*LDAB) = 0.2d0*dble(I)
  end do
  do I = 1, N-3
    AB(1 + (I+2)*LDAB) = 0.1d0*dble(I)
  end do

  do I = 1, N
    BB(3 + (I-1)*LDBB) = dble(5+I)
  end do
  do I = 1, N-1
    BB(2 + I*LDBB) = 0.1d0*dble(I)
  end do
  do I = 1, N-2
    BB(1 + (I+1)*LDBB) = 0.05d0*dble(I)
  end do

  call DPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call DSBGST('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, INFO)
  call begin_test('upper_n8_ka3_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save, N * LDAB)
  call print_array('BB', BB, N * LDBB)
  call print_array('AB', AB, N * LDAB)
  call print_array('X', X, N * LDX)
  call end_test()

  ! =====================================================================
  ! Test 9: Larger - UPLO='L', N=8, KA=3, KB=2, VECT='V'
  ! =====================================================================
  N = 8; KA = 3; KB = 2; LDAB = 4; LDBB = 3; LDX = 8
  AB = 0.0d0; BB = 0.0d0; X = 0.0d0; WORK = 0.0d0

  do I = 1, N
    AB(1 + (I-1)*LDAB) = dble(10+I)
  end do
  do I = 1, N-1
    AB(2 + (I-1)*LDAB) = 0.5d0*dble(I)
  end do
  do I = 1, N-2
    AB(3 + (I-1)*LDAB) = 0.2d0*dble(I)
  end do
  do I = 1, N-3
    AB(4 + (I-1)*LDAB) = 0.1d0*dble(I)
  end do

  do I = 1, N
    BB(1 + (I-1)*LDBB) = dble(5+I)
  end do
  do I = 1, N-1
    BB(2 + (I-1)*LDBB) = 0.1d0*dble(I)
  end do
  do I = 1, N-2
    BB(3 + (I-1)*LDBB) = 0.05d0*dble(I)
  end do

  call DPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call DSBGST('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, INFO)
  call begin_test('lower_n8_ka3_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save, N * LDAB)
  call print_array('BB', BB, N * LDBB)
  call print_array('AB', AB, N * LDAB)
  call print_array('X', X, N * LDX)
  call end_test()

  ! =====================================================================
  ! Battery (ticket 0110): random symmetric band A, B = SPD band factored by
  ! DPBSTF. The unused triangle and padding rows of AB and BB, the padding
  ! rows of X and WORK are NaN, so a read of any of them shows.
  ! =====================================================================
  qnan = ieee_value(0.0d0, ieee_quiet_nan)
  iseed = 20261206
  ic = 0
  do iu = 1, 2
    do iv = 1, 2
      cu = 'U'; if (iu == 2) cu = 'L'
      cv = 'N'; if (iv == 2) cv = 'V'
      do ik = 1, ncases
        call run_case(cu, cv, cn(ik), cka(ik), ckb(ik), mod(ik, 2), mod(ik / 2, 2), mod(ik / 4, 2))
      end do
      do ir = 1, 6
        nb = 1 + int(18.0d0 * urand())
        kab = int(dble(min(nb + 2, 9)) * urand())
        kbb = int(dble(kab + 1) * urand())
        call run_case(cu, cv, nb, kab, kbb, mod(ir, 2), mod(ir / 2, 2), 1)
      end do
    end do
    ! Large N, VECT = 'N' (X is large).
    call run_case(cu, 'N', 24, 6, 4, 1, 0, 0)
    call run_case(cu, 'N', 30, 9, 5, 0, 1, 0)
    call run_case(cu, 'N', 30, 3, 3, 0, 0, 0)
    call run_case(cu, 'V', 20, 7, 5, 1, 1, 1)
    ! N >= 4*KA with KB >= 2: the 1st-set rotations of phase 1 are generated
    ! during the update (NRT > 0 with J2T > J2).
    call run_case(cu, 'V', 14, 2, 2, 0, 1, 1)
    call run_case(cu, 'V', 17, 3, 2, 1, 0, 0)
    call run_case(cu, 'N', 20, 4, 4, 0, 0, 0)
    call run_case(cu, 'N', 26, 2, 2, 1, 1, 0)
  end do

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  subroutine run_case(cu, cv, n, ka, kb, pa, pb, px)
    ! pa, pb, px: pad LDAB by two, LDBB and LDX by one.
    character, intent(in) :: cu, cv
    integer, intent(in) :: n, ka, kb, pa, pb, px
    double precision :: ab(12, 30), bb(12, 30), x(32, 30), ab0(12, 30), wk(60)
    integer :: i, j, ldab, ldbb, ldx, inf, linf
    character(len=80) :: nm
    ldab = ka + 1 + 2 * pa
    ldbb = kb + 1 + pb
    ldx = 1
    if (cv == 'V') ldx = n + px
    ab = qnan
    bb = 0.0d0
    do j = 1, n
      do i = 1, n
        if (cu == 'U' .and. i <= j .and. j - i <= ka) then
          ab(ka + 1 + i - j, j) = 2.0d0 * urand() - 1.0d0
        else if (cu == 'L' .and. i >= j .and. i - j <= ka) then
          ab(1 + i - j, j) = 2.0d0 * urand() - 1.0d0
        end if
        if (cu == 'U' .and. i <= j .and. j - i <= kb) then
          bb(kb + 1 + i - j, j) = 2.0d0 * urand() - 1.0d0
          if (i == j) bb(kb + 1, j) = dble(2 * kb + 1) + urand()
        else if (cu == 'L' .and. i >= j .and. i - j <= kb) then
          bb(1 + i - j, j) = 2.0d0 * urand() - 1.0d0
          if (i == j) bb(1, j) = dble(2 * kb + 1) + urand()
        end if
      end do
    end do
    call dpbstf(cu, n, kb, bb, 12, linf)
    do j = 1, n
      do i = 1, 12
        if (i > kb + 1 .or. (cu == 'U' .and. i < kb + 2 - j) .or. &
            (cu == 'L' .and. i > n + 1 - j)) bb(i, j) = qnan
      end do
    end do
    ab0 = ab
    x = qnan
    wk = qnan
    call run_dsbgst(cv, cu, n, ka, kb, ab, ldab, bb, ldbb, x, ldx, wk, inf)
    ic = ic + 1
    write(nm, '(A,I0,A,A,A,I0,A,I0,A,I0)') 'battery_', ic, '_', cu, cv, n, '_', ka, '_', kb
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_char('vect', cv)
    call print_int('N', n)
    call print_int('ka', ka)
    call print_int('kb', kb)
    call print_int('LDAB', ldab)
    call print_int('LDBB', ldbb)
    call print_int('LDX', ldx)
    call print_int('dpbstf_info', linf)
    call print_packed('AB0', ab0, ldab, n)
    call print_packed('BB', bb, ldbb, n)
    call print_packed('AB', ab, ldab, n)
    if (cv == 'V') call print_packed('X', x, ldx, n)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_dsbgst(cv, cu, n, ka, kb, ab, ldab, bb, ldbb, x, ldx, wk, inf)
    ! Packs the fixed-size arrays to the given leading dimensions and back.
    character, intent(in) :: cu, cv
    integer, intent(in) :: n, ka, kb, ldab, ldbb, ldx
    double precision, intent(inout) :: ab(12, 30), bb(12, 30), x(32, 30), wk(60)
    integer, intent(out) :: inf
    double precision :: abp(12 * 30), bbp(12 * 30), xp(32 * 30)
    integer :: i, j
    do j = 1, n
      do i = 1, ldab
        abp(i + (j - 1) * ldab) = ab(i, j)
      end do
      do i = 1, ldbb
        bbp(i + (j - 1) * ldbb) = bb(i, j)
      end do
      do i = 1, ldx
        xp(i + (j - 1) * ldx) = x(i, j)
      end do
    end do
    call dsbgst(cv, cu, n, ka, kb, abp, ldab, bbp, ldbb, xp, ldx, wk, inf)
    do j = 1, n
      do i = 1, ldab
        ab(i, j) = abp(i + (j - 1) * ldab)
      end do
      do i = 1, ldx
        x(i, j) = xp(i + (j - 1) * ldx)
      end do
    end do
  end subroutine

  subroutine print_packed(name, a, ld, n)
    character(*), intent(in) :: name
    integer, intent(in) :: ld, n
    double precision, intent(in) :: a(:, :)
    double precision :: p(32 * 30)
    integer :: i, j
    do j = 1, n
      do i = 1, ld
        p(i + (j - 1) * ld) = a(i, j)
      end do
    end do
    call print_array(name, p, ld * n)
  end subroutine

end program
