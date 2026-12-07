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

contains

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
