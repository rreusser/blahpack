program test_dlanv2
  use test_utils
  implicit none
  double precision :: a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn
  double precision :: hg, u1
  integer :: iseed, ic, fam, irep

  ! Test 1: C=0, already in Schur form
  a = 1.0d0; b = 2.0d0; c = 0.0d0; d = 3.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('c_zero')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 2: B=0, swap rows and columns
  a = 3.0d0; b = 0.0d0; c = 4.0d0; d = 1.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('b_zero')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 3: A=D and sign(B) != sign(C), already Schur form
  a = 2.0d0; b = 3.0d0; c = -1.0d0; d = 2.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('a_eq_d_diff_sign')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 4: Real eigenvalues (Z >= MULTPL*EPS)
  a = 4.0d0; b = 1.0d0; c = 2.0d0; d = 3.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('real_eigenvalues')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 5: Complex conjugate eigenvalues
  a = 1.0d0; b = -5.0d0; c = 1.0d0; d = 1.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('complex_eigenvalues')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 6: Zero matrix
  a = 0.0d0; b = 0.0d0; c = 0.0d0; d = 0.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('zero_matrix')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 7: Identity matrix
  a = 1.0d0; b = 0.0d0; c = 0.0d0; d = 1.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('identity')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 8: Diagonal, distinct eigenvalues
  a = 5.0d0; b = 0.0d0; c = 0.0d0; d = 2.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('diagonal')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 9: Real eigenvalues with negative entries
  a = -1.0d0; b = 3.0d0; c = 2.0d0; d = 4.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('real_negative')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 10: Complex eigenvalues, equal diag, B*C<0
  a = 3.0d0; b = -4.0d0; c = 2.0d0; d = 3.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('complex_equal_diag')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 11: Near-equal eigenvalues (small Z)
  a = 1.0d0; b = 1.0d-15; c = 1.0d-15; d = 1.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('near_equal')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 12: Large values
  a = 1.0d150; b = 2.0d150; c = 3.0d150; d = 4.0d150
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('large_values')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 13: Complex eigenvalues path with sign(B) == sign(C) (real reduction sub-path)
  a = 2.0d0; b = 3.0d0; c = 3.0d0; d = 2.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('same_sign_bc')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! Test 14: B=0, C!=0 triggers the ELSE (B==-C, swap CS/SN)
  a = 2.0d0; b = 1.0d-16; c = 1.0d-16; d = 2.0d0
  call dlanv2(a, b, c, d, rt1r, rt1i, rt2r, rt2i, cs, sn)
  call begin_test('tiny_bc')
  call print_scalar('a', a)
  call print_scalar('b', b)
  call print_scalar('c', c)
  call print_scalar('d', d)
  call print_scalar('rt1r', rt1r)
  call print_scalar('rt1i', rt1i)
  call print_scalar('rt2r', rt2r)
  call print_scalar('rt2i', rt2i)
  call print_scalar('cs', cs)
  call print_scalar('sn', sn)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): the inputs A, B, C, D are printed with every
  ! output; the outputs start as a sentinel (-7), so an output the code
  ! fails to write shows. Families: 1 C = 0; 2 B = 0; 3 A = D, sign(B) /=
  ! sign(C); 4 A = D, sign(B) = sign(C); 5 real eigenvalues; 6 complex
  ! eigenvalues; 7 nearly equal real eigenvalues (Z within a few hundred
  ! ulps of zero, either side of the MULTPL*EPS threshold); 8 B and C near
  ! SAFMAX (the SAFMN2 scaling loop); 9 every entry near SAFMIN, subnormals
  ! included (the SAFMX2 loop); 10 log-uniform magnitudes; 11 small integers.
  ! ========================================================================
  iseed = 20261207
  ic = 0
  do fam = 1, 11
    do irep = 1, 40
      call run_case(fam, irep)
    end do
  end do

  ! GIVEN CASES
  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant (base.js line, operator) from the code. SAFMN2 = 2**-485,
  ! SAFMX2 = 2**485; U1 = 2**-1074 is the smallest subnormal.
  u1 = tiny(1.0d0) * 2.0d0**(-52)
  hg = huge(1.0d0)
  ! A - D = -0, so P = -0 and the real-eigenvalue branch takes
  ! SIGN(SQRT(SCALE)*SQRT(Z), -0) = -1 (the sign of a zero counts).
  call finish('_46-bnd', -0.0d0, 1.0d0, 1.0d0, 0.0d0)
  ! SIGMA = 2**970 needs two SAFMN2 passes; TEMP*2**-970 = 2.75*U1 rounds.
  call finish('_128-del', 11.0d0 * 2.0d0**(-106), 2.0d0**971, -(2.0d0**970), 0.0d0)
  ! SIGMA = SAFMX2 exactly: scaled down, and TEMP*SAFMN2 = 2.75*U1 rounds.
  call finish('_135-bnd', 11.0d0 * 2.0d0**(-591), 2.0d0**486, -(2.0d0**485), 0.0d0)
  ! SIGMA = SAFMN2 exactly: scaled up, so P = TEMP/2 = 1.5*U1 does not round.
  call finish('_142-bnd', 3.0d0 * u1, 2.0d0**(-484), -(2.0d0**(-485)), 0.0d0)
  ! The rotation leaves B = 0 and C /= 0: swap to B = -C, C = 0.
  call finish('_179-del_180-del_181-del_182-del_183-del', -0.125d0, 0.0625d0, -4.0d0, 0.875d0)
  call finish('_179-del-b', 16.0d0, -0.25d0, 4.0d0, 14.0d0)
  ! A - D overflows: the SAFMN2 loop runs its full 21 passes.
  call finish('_temp-overflow', 1.5d308, 1.0d0, -1.0d0, -1.5d308)
  ! Signed zeros in C and B.
  call finish('_c-negzero', 1.0d0, 2.0d0, -0.0d0, 3.0d0)
  call finish('_b-negzero', 1.0d0, -0.0d0, 2.0d0, 3.0d0)
  call finish('_huge', hg, hg, -hg, -hg)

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

  subroutine run_case(f, rep)
    integer, intent(in) :: f, rep
    double precision :: a0, b0, c0, d0, p, dlt
    character(len=32) :: nm
    a0 = uni(); b0 = uni(); c0 = uni(); d0 = uni()
    select case (f)
    case (1)
      c0 = 0.0d0
    case (2)
      b0 = 0.0d0
    case (3)
      d0 = a0
      c0 = -sign(abs(c0), b0)
    case (4)
      d0 = a0
      c0 = sign(abs(c0), b0)
    case (5)
      c0 = sign(abs(c0), b0)
    case (6)
      c0 = -sign(abs(c0), b0)
      d0 = a0 + 0.1d0 * uni()
    case (7)
      ! B*C = -P**2 * (1 + DLT): Z = P**2 + B*C = -P**2 * DLT, up to rounding.
      p = 0.5d0 * (a0 - d0)
      dlt = dble(int(400.0d0 * urand()) - 200) * epsilon(dlt)
      if (mod(rep, 4) == 0) dlt = 1.0d-12 * uni()
      c0 = -(p * p / b0) * (1.0d0 + dlt)
    case (8)
      b0 = sgnrand(295.0d0, 308.2d0)
      c0 = -sign(1.0d0, b0) * sgnrand(295.0d0, 308.2d0)
      if (mod(rep, 2) == 0) then
        a0 = sgnrand(-5.0d0, 300.0d0)
        d0 = sgnrand(-5.0d0, 300.0d0)
      end if
    case (9)
      a0 = sgnrand(-322.0d0, -290.0d0)
      b0 = sgnrand(-322.0d0, -290.0d0)
      c0 = sgnrand(-322.0d0, -290.0d0)
      d0 = sgnrand(-322.0d0, -290.0d0)
      if (mod(rep, 2) == 0) c0 = -sign(abs(c0), b0)
    case (10)
      a0 = sgnrand(-300.0d0, 300.0d0)
      b0 = sgnrand(-300.0d0, 300.0d0)
      c0 = sgnrand(-300.0d0, 300.0d0)
      d0 = sgnrand(-300.0d0, 300.0d0)
    case (11)
      a0 = dble(int(7.0d0 * urand()) - 3)
      b0 = dble(int(7.0d0 * urand()) - 3)
      c0 = dble(int(7.0d0 * urand()) - 3)
      d0 = dble(int(7.0d0 * urand()) - 3)
    end select
    write(nm, '(A,I0,A,I0)') '_f', f, 'r', rep
    call finish(nm, a0, b0, c0, d0)
  end subroutine

  subroutine print_val(name, v)
    ! print_scalar, with an infinity written as 1e999 (JSON.parse reads it
    ! back as Infinity) and a NaN as the string "NaN".
    character(*), intent(in) :: name
    double precision, intent(in) :: v
    if (v /= v) then
      write(*, '(A,A,A)', advance='no') ',"', trim(name), '":"NaN"'
    else if (v > huge(v)) then
      write(*, '(A,A,A)', advance='no') ',"', trim(name), '":1e999'
    else if (v < -huge(v)) then
      write(*, '(A,A,A)', advance='no') ',"', trim(name), '":-1e999'
    else
      call print_scalar(name, v)
    end if
  end subroutine

  subroutine finish(tag, a0, b0, c0, d0)
    character(*), intent(in) :: tag
    double precision, intent(in) :: a0, b0, c0, d0
    double precision :: a, b, c, d, r1r, r1i, r2r, r2i, cs, sn
    character(len=64) :: nm
    a = a0; b = b0; c = c0; d = d0
    r1r = -7.0d0; r1i = -7.0d0; r2r = -7.0d0; r2i = -7.0d0
    cs = -7.0d0; sn = -7.0d0
    call dlanv2(a, b, c, d, r1r, r1i, r2r, r2i, cs, sn)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_val('a0', a0)
    call print_val('b0', b0)
    call print_val('c0', c0)
    call print_val('d0', d0)
    call print_val('a', a)
    call print_val('b', b)
    call print_val('c', c)
    call print_val('d', d)
    call print_val('rt1r', r1r)
    call print_val('rt1i', r1i)
    call print_val('rt2r', r2r)
    call print_val('rt2i', r2i)
    call print_val('cs', cs)
    call print_val('sn', sn)
    call end_test()
  end subroutine

end program
