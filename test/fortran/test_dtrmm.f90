program test_dtrmm
  use test_utils
  implicit none
  double precision :: a(16), b(16)
  ! Zero-skip cases (ticket 0156):
  double precision :: za(25), zb(25), pinf, dnan, nz, zalpha
  character(1) :: sides(2), uplos(2), transs(2), diags(2)
  character(5) :: snames(2), unames(2)
  character(60) :: cname
  integer :: is, iu, it, id, kind, mm, nn, zi, zj
  ! Reference order (ticket 0133):
  integer(8) :: seed

  ! Test 1: left, upper, no-trans, non-unit, 3x2
  ! A (upper tri 3x3): [2 3 4; 0 5 6; 0 0 7]
  ! B (3x2): [1 4; 2 5; 3 6]
  ! B := 1.0 * A * B
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('L', 'U', 'N', 'N', 3, 2, 1.0d0, a, 3, b, 3)
  call begin_test('left_upper_n')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 2: left, lower, no-trans, non-unit, 3x2
  ! A (lower tri 3x3): [2 0 0; 3 5 0; 4 6 7]
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(9) = 7.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('L', 'L', 'N', 'N', 3, 2, 1.0d0, a, 3, b, 3)
  call begin_test('left_lower_n')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 3: left, upper, transpose, non-unit, 3x2
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('L', 'U', 'T', 'N', 3, 2, 1.0d0, a, 3, b, 3)
  call begin_test('left_upper_t')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 4: left, lower, transpose, non-unit, 3x2
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(9) = 7.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('L', 'L', 'T', 'N', 3, 2, 1.0d0, a, 3, b, 3)
  call begin_test('left_lower_t')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 5: right, upper, no-trans, non-unit, 3x2
  ! A (upper tri 2x2): [2 3; 0 5]
  ! B (3x2): [1 4; 2 5; 3 6]
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(3) = 3.0d0
  a(4) = 5.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('R', 'U', 'N', 'N', 3, 2, 1.0d0, a, 2, b, 3)
  call begin_test('right_upper_n')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 6: right, lower, no-trans, non-unit, 3x2
  ! A (lower tri 2x2): [2 0; 3 5]
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0
  a(4) = 5.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('R', 'L', 'N', 'N', 3, 2, 1.0d0, a, 2, b, 3)
  call begin_test('right_lower_n')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 7: right, upper, transpose, non-unit, 3x2
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(3) = 3.0d0
  a(4) = 5.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('R', 'U', 'T', 'N', 3, 2, 1.0d0, a, 2, b, 3)
  call begin_test('right_upper_t')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 8: right, lower, transpose, non-unit, 3x2
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0
  a(4) = 5.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('R', 'L', 'T', 'N', 3, 2, 1.0d0, a, 2, b, 3)
  call begin_test('right_lower_t')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 9: alpha=0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('L', 'U', 'N', 'N', 3, 2, 0.0d0, a, 3, b, 3)
  call begin_test('alpha_zero')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 10: M=0 quick return
  b(1) = 99.0d0
  call dtrmm('L', 'U', 'N', 'N', 0, 2, 1.0d0, a, 1, b, 1)
  call begin_test('m_zero')
  call print_array('b', b, 1)
  call end_test()

  ! Test 11: unit diag, left, upper, no-trans
  a = 0.0d0; b = 0.0d0
  a(1) = 99.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 99.0d0; a(8) = 6.0d0
  a(9) = 99.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('L', 'U', 'N', 'U', 3, 2, 1.0d0, a, 3, b, 3)
  call begin_test('unit_diag')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 12: alpha=2, left, upper, no-trans
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('L', 'U', 'N', 'N', 3, 2, 2.0d0, a, 3, b, 3)
  call begin_test('alpha_two')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 13: alpha=2, left, lower, no-trans
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(9) = 7.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('L', 'L', 'N', 'N', 3, 2, 2.0d0, a, 3, b, 3)
  call begin_test('alpha_two_left_lower')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 14: alpha=2, right, upper, no-trans
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(3) = 3.0d0
  a(4) = 5.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('R', 'U', 'N', 'N', 3, 2, 2.0d0, a, 2, b, 3)
  call begin_test('alpha_two_right_upper')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 15: alpha=2, right, lower, no-trans
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0
  a(4) = 5.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('R', 'L', 'N', 'N', 3, 2, 2.0d0, a, 2, b, 3)
  call begin_test('alpha_two_right_lower')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 16: alpha=2, right, upper, transpose
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(3) = 3.0d0
  a(4) = 5.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('R', 'U', 'T', 'N', 3, 2, 2.0d0, a, 2, b, 3)
  call begin_test('alpha_two_right_upper_t')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Test 17: alpha=2, right, lower, transpose
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0
  a(4) = 5.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0
  call dtrmm('R', 'L', 'T', 'N', 3, 2, 2.0d0, a, 2, b, 3)
  call begin_test('alpha_two_right_lower_t')
  call print_matrix('b', b, 3, 3, 2)
  call end_test()

  ! Zero skips (ticket 0156). The reference skips an update whose multiplier
  ! is zero: IF (B(K,J).NE.ZERO) on the left with no transpose, IF (A(K,J)
  ! .NE.ZERO) on the right. Every combination of side, uplo, transa and diag
  ! on a 5x5 A and B (left: M=5, N=4; right: M=4, N=5), with values assigned at
  ! run time so nothing is constant-folded. Printed as IEEE bit patterns.
  !   nonfinite: an Inf and a NaN in both triangles of A, zero columns of B
  !   b_inf:     finite A with zeros in both triangles, an Inf in B (non-unit only)
  !   alpha_inf: finite A, alpha = Inf (non-unit only)
  pinf = huge(1.0d0)
  pinf = pinf * 2.0d0
  dnan = pinf - pinf
  nz = -0.0d0
  sides = (/ 'L', 'R' /)
  snames = (/ 'left ', 'right' /)
  uplos = (/ 'U', 'L' /)
  unames = (/ 'upper', 'lower' /)
  transs = (/ 'N', 'T' /)
  diags = (/ 'N', 'U' /)
  do kind = 1, 4
    do is = 1, 2
      do iu = 1, 2
        do it = 1, 2
          do id = 1, 2
            if (kind == 2) cycle
            if (kind > 1 .and. id == 2) cycle
            call setup_zero_skip(kind, za, zb, pinf, dnan, nz)
            if (is == 1) then
              mm = 5
              nn = 4
            else
              mm = 4
              nn = 5
            end if
            zalpha = 1.0d0
            if (id == 2) zalpha = -2.0d0
            if (kind == 4) zalpha = pinf
            call dtrmm(sides(is), uplos(iu), transs(it), diags(id), mm, nn, zalpha, za, 5, zb, 5)
            select case (kind)
            case (1)
              cname = 'nonfinite_'
            case (2)
              cname = 'zero_diag_'
            case (3)
              cname = 'b_inf_'
            case default
              cname = 'alpha_inf_'
            end select
            cname = trim(cname) // trim(snames(is)) // '_' // trim(unames(iu)) // '_' // &
              achar(iachar(transs(it)) + 32) // '_' // achar(iachar(diags(id)) + 32)
            call begin_test(trim(cname))
            call print_bits('B', zb, 25)
            call end_test()
          end do
        end do
      end do
    end do
  end do

  ! finite_b: the right side with finite A holding zeros in its strict triangle
  ! (so the reference's IF (A(K,J).NE.ZERO) skips run) and a finite B of
  ! inexact values and signed zeros, M = 3, N = 5. No Inf or NaN: the JS takes
  ! its tiled path, which agrees with the reference to rounding.
  do iu = 1, 2
    do it = 1, 2
      do id = 1, 2
        call setup_zero_skip(5, za, zb, pinf, dnan, nz)
        do zj = 1, 5
          do zi = 1, 3
            zb(zi + 5*(zj-1)) = dble(7*zi + 3*zj) / dble(9 + zi + zj)
          end do
        end do
        zb(2) = nz
        zb(11) = nz
        zalpha = 1.0d0
        if (id == 2) zalpha = -2.0d0
        call dtrmm('R', uplos(iu), transs(it), diags(id), 3, 5, zalpha, za, 5, zb, 5)
        cname = 'finite_b_right_' // trim(unames(iu)) // '_' // &
          achar(iachar(transs(it)) + 32) // '_' // achar(iachar(diags(id)) + 32)
        call begin_test(trim(cname))
        call print_bits('B', zb, 25)
        call end_test()
      end do
    end do
  end do

  ! a_inf: the zero-skip A with one Inf, at (1,5) and (5,1): the far corner of
  ! the strict triangle, the last entry of its first row and the first of its
  ! last column, so a scan of A that missed it would send the left side with
  ! no transpose to the tiled path, whose 0*Inf the reference skips.
  ! Left M = 5, N = 4; right M = 4, N = 5.
  do is = 1, 2
    do iu = 1, 2
      do it = 1, 2
        do id = 1, 2
          call setup_zero_skip(6, za, zb, pinf, dnan, nz)
          if (is == 1) then
            mm = 5
            nn = 4
          else
            mm = 4
            nn = 5
          end if
          zalpha = 1.0d0
          if (id == 2) zalpha = -2.0d0
          call dtrmm(sides(is), uplos(iu), transs(it), diags(id), mm, nn, zalpha, za, 5, zb, 5)
          cname = 'a_inf_' // trim(snames(is)) // '_' // trim(unames(iu)) // '_' // &
            achar(iachar(transs(it)) + 32) // '_' // achar(iachar(diags(id)) + 32)
          call begin_test(trim(cname))
          call print_bits('B', zb, 25)
          call end_test()
        end do
      end do
    end do
  end do

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Every side, uplo, transa and diag; left M = 11, N = 6,
  ! right M = 6, N = 11, so the triangle's order 11 has two 4-row tiles, a
  ! nonempty uniform part and three remainder rows, and the other dimension
  ! one 4-wide block and two edge columns. Two data classes: 'mixed'
  ! (magnitudes 1e-4..1e4, alpha = 0.7) and 'cancel' (near-equal entries of
  ! both signs and magnitudes 1 and 1e8, alpha = 1), so any other order of
  ! summation shows in the last bits. Two more classes pin the sign of zero
  ! results, which the reference's zero skips decide: 'zeros' (entries in
  ! {0, -0, 1, -1, 2, -2}, 80% zeros, alpha = -1) and 'tiny' (entries
  ! +-2**-1074, +-0 and +-1, alpha = 0.5, so alpha times an entry can round to
  ! a zero the reference does not skip). The unread triangle, and the diagonal
  ! when unit, are NaN. Values are assigned at run time and printed as bits.
  seed = 4242_8
  do is = 1, 2
    do iu = 1, 2
      do it = 1, 2
        do id = 1, 2
          call ro_case(sides(is), uplos(iu), transs(it), diags(id), 'mixed', seed, 11, '')
          call ro_case(sides(is), uplos(iu), transs(it), diags(id), 'cancel', seed, 11, '')
          call ro_case(sides(is), uplos(iu), transs(it), diags(id), 'zeros', seed, 11, '')
          call ro_case(sides(is), uplos(iu), transs(it), diags(id), 'tiny', seed, 11, '')
        end do
      end do
    end do
  end do

  ! The left side without a transpose at order 17, where the JS kernel scales
  ! B by alpha in place before the tiles (below order 16 it scales where it
  ! reads): signed zeros with a negative alpha, and entries whose product
  ! with alpha underflows to a zero the reference does not skip.
  do iu = 1, 2
    do id = 1, 2
      call ro_case('L', uplos(iu), 'N', diags(id), 'zeros', seed, 17, '17')
      call ro_case('L', uplos(iu), 'N', diags(id), 'tiny', seed, 17, '17')
    end do
  end do

  ! refOrder_pre_*: the left side without a transpose at order 130, where the
  ! JS kernel scales B by alpha in place before the tiles, N = 10, with alpha
  ! in {0.5, -0.5, -1}.
  ! A and B are mostly signed zeros and small integers (so many results are
  ! exact zeros whose sign the reference's skips decide); column 6 of B also
  ! holds +-2**-1074, whose product with alpha = +-0.5 underflows to a zero
  ! the reference does not skip (columns 1-5 then take the tiles, 6-10 not). Entries come from integer formulas the JS test
  ! repeats exactly; only B is printed.
  do iu = 1, 2
    do id = 1, 2
      call ro_pre(uplos(iu), diags(id), 0.5d0, 'p')
      call ro_pre(uplos(iu), diags(id), -0.5d0, 'm')
      call ro_pre(uplos(iu), diags(id), -1.0d0, 'n')
    end do
  end do

  ! refOrder_big_*: the right side with a triangle of order 4105, longer than
  ! the JS kernel's strip of alpha*A (4096 entries), M = 5, alpha = 0.7. A and
  ! B come from integer formulas (one correctly rounded division and a power of
  ! two per entry), which the JS test repeats exactly; only B is printed.
  call ro_big('U', 'N')
  call ro_big('U', 'T')
  call ro_big('L', 'T')

contains

  double precision function ro_rnd(seed)
    integer(8), intent(inout) :: seed
    seed = mod(seed*16807_8, 2147483647_8)
    ro_rnd = dble(seed) / 2147483647d0
  end function

  double precision function ro_sgn(seed)
    integer(8), intent(inout) :: seed
    ro_sgn = 1d0
    if (ro_rnd(seed) < 0.5d0) ro_sgn = -1d0
  end function

  double precision function ro_a(kind, seed)
    character(*), intent(in) :: kind
    integer(8), intent(inout) :: seed
    double precision :: s
    s = ro_sgn(seed)
    if (kind == 'zeros' .or. kind == 'tiny') then
      ro_a = ro_pick(kind, seed)
    else if (kind == 'mixed') then
      ro_a = s * 10d0**(8d0*ro_rnd(seed) - 4d0)
    else
      ro_a = s * (1d0 + 1d-3*ro_rnd(seed))
    end if
  end function

  ! A signed zero (80%), else +-1 or +-2 ('zeros'); +-2**-1074 (40%), a signed
  ! zero (40%), else +-1 ('tiny').
  double precision function ro_pick(kind, seed)
    character(*), intent(in) :: kind
    integer(8), intent(inout) :: seed
    double precision :: u, s
    s = ro_sgn(seed)
    u = ro_rnd(seed)
    if (kind == 'zeros') then
      if (u < 0.8d0) then
        ro_pick = s * 0d0
      else if (u < 0.9d0) then
        ro_pick = s
      else
        ro_pick = 2d0 * s
      end if
    else
      if (u < 0.4d0) then
        ro_pick = s * tiny(1d0) * 2d0**(-52)
      else if (u < 0.8d0) then
        ro_pick = s * 0d0
      else
        ro_pick = s
      end if
    end if
  end function

  double precision function ro_b(kind, seed)
    character(*), intent(in) :: kind
    integer(8), intent(inout) :: seed
    double precision :: s, m
    s = ro_sgn(seed)
    if (kind == 'zeros' .or. kind == 'tiny') then
      ro_b = ro_pick(kind, seed)
    else if (kind == 'mixed') then
      ro_b = s * 10d0**(8d0*ro_rnd(seed) - 4d0)
    else
      m = 1d0
      if (ro_rnd(seed) < 0.5d0) m = 1d8
      ro_b = s * m * (1d0 + ro_rnd(seed))
    end if
  end function

  subroutine ro_case(side, uplo, trans, diag, kind, seed, ord, sfx)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    character, intent(in) :: side, uplo, trans, diag
    character(*), intent(in) :: kind
    integer(8), intent(inout) :: seed
    integer, intent(in) :: ord
    character(*), intent(in) :: sfx
    double precision, allocatable :: a(:,:), b(:,:), b0(:,:)
    double precision :: qnan, alpha(1)
    integer :: i, j, m, n, k
    qnan = ieee_value(qnan, ieee_quiet_nan)
    if (side == 'L') then
      m = ord
      n = 6
      k = m
    else
      m = 6
      n = ord
      k = n
    end if
    allocate(a(k,k), b(m,n), b0(m,n))
    do j = 1, k
      do i = 1, k
        if ((uplo == 'U' .and. i > j) .or. (uplo == 'L' .and. i < j) .or. &
            (i == j .and. diag == 'U')) then
          a(i,j) = qnan
        else
          a(i,j) = ro_a(kind, seed)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, m
        b(i,j) = ro_b(kind, seed)
      end do
    end do
    b0 = b
    alpha(1) = 0.7d0
    if (kind == 'cancel') alpha(1) = 1.0d0
    if (kind == 'zeros') alpha(1) = -1.0d0
    if (kind == 'tiny') alpha(1) = 0.5d0
    call dtrmm(side, uplo, trans, diag, m, n, alpha(1), a, k, b, m)
    call begin_test('refOrder_' // achar(iachar(side)+32) // '_' // achar(iachar(uplo)+32) // &
      '_' // achar(iachar(trans)+32) // '_' // achar(iachar(diag)+32) // '_' // kind // sfx)
    call print_int('M', m)
    call print_int('N', n)
    call print_bits('alpha', alpha, 1)
    call print_bits('A', a, k*k)
    call print_bits('B0', b0, m*n)
    call print_bits('B', b, m*n)
    call end_test()
    deallocate(a, b, b0)
  end subroutine

  subroutine ro_pre(uplo, diag, alpha, aname)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    character, intent(in) :: uplo, diag
    double precision, intent(in) :: alpha
    character, intent(in) :: aname
    integer, parameter :: m = 130, n = 10
    double precision, allocatable :: a(:,:), b(:,:)
    double precision :: qnan, s, tny
    integer :: i, j
    qnan = ieee_value(qnan, ieee_quiet_nan)
    tny = tiny(1d0) * 2d0**(-52)
    allocate(a(m,m), b(m,n))
    do j = 1, m
      do i = 1, m
        s = dble(1 - 2*mod(i + 2*j, 2))
        if ((uplo == 'U' .and. i > j) .or. (uplo == 'L' .and. i < j) .or. &
            (i == j .and. diag == 'U')) then
          a(i,j) = qnan
        else if (mod(3*i + 5*j, 4) == 0) then
          a(i,j) = dble(mod(i + j, 5) - 2)
        else
          a(i,j) = s * 0d0
        end if
      end do
    end do
    do j = 1, n
      do i = 1, m
        s = dble(1 - 2*mod(i + j, 2))
        if (j == 6 .and. mod(i, 7) == 3) then
          b(i,j) = s * tny
        else if (mod(2*i + j, 3) == 0) then
          b(i,j) = s
        else
          b(i,j) = s * 0d0
        end if
      end do
    end do
    call dtrmm('L', uplo, 'N', diag, m, n, alpha, a, m, b, m)
    call begin_test('refOrder_pre_' // achar(iachar(uplo)+32) // '_' // achar(iachar(diag)+32) // '_' // aname)
    call print_bits('B', b, m*n)
    call end_test()
    deallocate(a, b)
  end subroutine

  subroutine ro_big(uplo, trans)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    character, intent(in) :: uplo, trans
    integer, parameter :: m = 5, n = 4105
    double precision, allocatable :: a(:,:), b(:,:)
    double precision :: qnan
    integer :: i, j
    qnan = ieee_value(qnan, ieee_quiet_nan)
    allocate(a(n,n), b(m,n))
    do j = 1, n
      do i = 1, n
        if ((uplo == 'U' .and. i > j) .or. (uplo == 'L' .and. i < j)) then
          a(i,j) = qnan
        else
          a(i,j) = (dble(mod(37*i + 91*j, 1001) - 500) / dble(mod(13*i + 7*j, 97) + 1)) * &
            2d0**(mod(i + 3*j, 17) - 8)
        end if
      end do
    end do
    do j = 1, n
      do i = 1, m
        b(i,j) = (dble(mod(11*i + 29*j, 503) - 251) / dble(mod(5*i + 17*j, 89) + 3)) * &
          2d0**(mod(2*i + j, 21) - 10)
      end do
    end do
    call dtrmm('R', uplo, trans, 'N', m, n, 0.7d0, a, n, b, m)
    call begin_test('refOrder_big_r_' // achar(iachar(uplo)+32) // '_' // achar(iachar(trans)+32))
    call print_bits('B', b, m*n)
    call end_test()
    deallocate(a, b)
  end subroutine

  subroutine setup_zero_skip(kind, a, b, pinf, dnan, nz)
    integer, intent(in) :: kind
    double precision, intent(out) :: a(5, 5), b(5, 5)
    double precision, intent(in) :: pinf, dnan, nz
    a = 0.0d0
    a(1, 1) = 2.0d0
    a(2, 2) = -1.0d0
    a(3, 3) = 4.0d0
    a(4, 4) = 0.5d0
    a(5, 5) = -3.0d0
    call sym(a, 1, 2, 0.0d0)
    call sym(a, 1, 3, 1.25d0)
    call sym(a, 1, 4, 1.5d0)
    call sym(a, 1, 5, -2.0d0)
    call sym(a, 2, 3, 0.25d0)
    call sym(a, 2, 4, 0.0d0)
    call sym(a, 2, 5, -0.75d0)
    call sym(a, 3, 4, 3.0d0)
    call sym(a, 3, 5, -0.5d0)
    call sym(a, 4, 5, 0.0d0)
    if (kind == 1) then
      call sym(a, 1, 3, pinf)
      call sym(a, 2, 5, dnan)
    end if
    b(:, 1) = (/ 0.0d0, nz, 0.0d0, 0.0d0, nz /)
    b(:, 2) = (/ 1.0d0, nz, 0.0d0, 0.0d0, 0.0d0 /)
    b(:, 3) = (/ nz, 2.0d0, 0.0d0, 1.0d0, 0.0d0 /)
    b(:, 4) = (/ 3.0d0, -1.0d0, 0.5d0, 2.0d0, -4.0d0 /)
    b(:, 5) = (/ 0.0d0, 0.0d0, nz, 0.0d0, 1.0d0 /)
    if (kind == 3) b(3, 4) = pinf
    if (kind == 6) call sym(a, 1, 5, pinf)
  end subroutine

  subroutine sym(a, i, j, v)
    double precision, intent(inout) :: a(5, 5)
    integer, intent(in) :: i, j
    double precision, intent(in) :: v
    a(i, j) = v
    a(j, i) = v
  end subroutine

  subroutine print_bits(name, arr, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    integer(8) :: bits
    integer :: k
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do k = 1, n
      if (k > 1) write(*, '(A)', advance='no') ','
      bits = transfer(arr(k), bits)
      write(*, '(A,Z16.16,A)', advance='no') '"', bits, '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

end program
