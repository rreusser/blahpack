program test_dtrsm
  use test_utils
  implicit none
  double precision :: a(20), b(20)
  ! Zero-skip cases (ticket 0156):
  double precision :: za(25), zb(25), pinf, dnan, nz, zalpha
  character(1) :: sides(2), uplos(2), transs(2), diags(2)
  character(5) :: snames(2), unames(2)
  character(60) :: cname
  integer :: is, iu, it, id, kind, mm, nn
  double precision :: ga(289), gb(289)

  ! Test 1: Left, Upper, No-trans, Non-unit diagonal — basic 2x2
  ! Solve A*X = alpha*B where A is upper triangular
  ! A = [2 3; 0 4] (col-major: 2, 0, 3, 4), B = [8 10; 4 12]
  ! alpha = 1.0
  ! Solution: from A*X = B
  ! Row 2: 4*x21 = 4 => x21 = 1; 4*x22 = 12 => x22 = 3
  ! Row 1: 2*x11 + 3*x21 = 8 => x11 = (8-3)/2 = 2.5; 2*x12 + 3*x22 = 10 => x12 = (10-9)/2 = 0.5
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 0.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 8.0d0; b(2) = 4.0d0; b(3) = 10.0d0; b(4) = 12.0d0
  call dtrsm('L', 'U', 'N', 'N', 2, 2, 1.0d0, a, 2, b, 2)
  call begin_test('left_upper_n_n')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 2: Left, Lower, No-trans, Non-unit
  ! A = [3 0; 2 5] (col-major: 3, 2, 0, 5), B = [6 9; 14 25]
  ! Solve A*X = B
  ! Row 1: 3*x11 = 6 => x11 = 2; 3*x12 = 9 => x12 = 3
  ! Row 2: 2*x11 + 5*x21 = 14 => x21 = (14-4)/5 = 2; 2*x12 + 5*x22 = 25 => x22 = (25-6)/5 = 3.8
  a = 0.0d0; b = 0.0d0
  a(1) = 3.0d0; a(2) = 2.0d0; a(3) = 0.0d0; a(4) = 5.0d0
  b(1) = 6.0d0; b(2) = 14.0d0; b(3) = 9.0d0; b(4) = 25.0d0
  call dtrsm('L', 'L', 'N', 'N', 2, 2, 1.0d0, a, 2, b, 2)
  call begin_test('left_lower_n_n')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 3: Right, Upper, No-trans, Non-unit
  ! Solve X*A = alpha*B where A is upper triangular
  ! A = [2 3; 0 4], B = [4 11; 6 15]
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 0.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 4.0d0; b(2) = 6.0d0; b(3) = 11.0d0; b(4) = 15.0d0
  call dtrsm('R', 'U', 'N', 'N', 2, 2, 1.0d0, a, 2, b, 2)
  call begin_test('right_upper_n_n')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 4: Unit diagonal — Left, Upper, No-trans, Unit
  ! A = [1 3; 0 1] (diag='U' means diagonal treated as 1)
  ! Actual stored: [99 0; 3 99] but diag elements ignored
  ! Solve A*X = B where A = [1 3; 0 1]
  ! B = [7 10; 1 2]
  ! Row 2: x21 = 1; x22 = 2
  ! Row 1: x11 + 3*1 = 7 => x11 = 4; x12 + 3*2 = 10 => x12 = 4
  a = 0.0d0; b = 0.0d0
  a(1) = 99.0d0; a(2) = 0.0d0; a(3) = 3.0d0; a(4) = 99.0d0
  b(1) = 7.0d0; b(2) = 1.0d0; b(3) = 10.0d0; b(4) = 2.0d0
  call dtrsm('L', 'U', 'N', 'U', 2, 2, 1.0d0, a, 2, b, 2)
  call begin_test('unit_diag')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 5: Alpha scaling
  ! Same as test 1 but alpha=2.0
  ! Solve A*X = 2*B
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 0.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 8.0d0; b(2) = 4.0d0; b(3) = 10.0d0; b(4) = 12.0d0
  call dtrsm('L', 'U', 'N', 'N', 2, 2, 2.0d0, a, 2, b, 2)
  call begin_test('alpha_scale')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 6: alpha=0 — B should be zeroed
  b = 0.0d0
  b(1) = 5.0d0; b(2) = 6.0d0; b(3) = 7.0d0; b(4) = 8.0d0
  call dtrsm('L', 'U', 'N', 'N', 2, 2, 0.0d0, a, 2, b, 2)
  call begin_test('alpha_zero')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 7: Left, Upper, Transpose, Non-unit
  ! Solve A^T*X = B
  ! A = [2 3; 0 4], A^T = [2 0; 3 4]
  ! B = [4 2; 11 14]
  ! Row 1: 2*x11 = 4 => x11 = 2; 2*x12 = 2 => x12 = 1
  ! Row 2: 3*x11 + 4*x21 = 11 => x21 = (11-6)/4 = 1.25
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 0.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 4.0d0; b(2) = 11.0d0; b(3) = 2.0d0; b(4) = 14.0d0
  call dtrsm('L', 'U', 'T', 'N', 2, 2, 1.0d0, a, 2, b, 2)
  call begin_test('left_upper_t_n')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 8: Left, Lower, Transpose, Non-unit
  ! A = [3 0; 2 5], A^T = [3 2; 0 5]
  ! Solve A^T*X = B
  ! B = [9 15; 10 19]
  a = 0.0d0; b = 0.0d0
  a(1) = 3.0d0; a(2) = 2.0d0; a(3) = 0.0d0; a(4) = 5.0d0
  b(1) = 9.0d0; b(2) = 10.0d0; b(3) = 15.0d0; b(4) = 19.0d0
  call dtrsm('L', 'L', 'T', 'N', 2, 2, 1.0d0, a, 2, b, 2)
  call begin_test('left_lower_t_n')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 9: Right, Lower, No-trans, Non-unit
  ! Solve X*A = B where A is lower triangular
  ! A = [3 0; 2 5], B = [3 10; 6 22]
  a = 0.0d0; b = 0.0d0
  a(1) = 3.0d0; a(2) = 2.0d0; a(3) = 0.0d0; a(4) = 5.0d0
  b(1) = 3.0d0; b(2) = 6.0d0; b(3) = 10.0d0; b(4) = 22.0d0
  call dtrsm('R', 'L', 'N', 'N', 2, 2, 1.0d0, a, 2, b, 2)
  call begin_test('right_lower_n_n')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 10: Right, Upper, Transpose, Non-unit
  ! Solve X*A^T = B where A is upper triangular
  ! A = [2 3; 0 4], A^T = [2 0; 3 4]
  a = 0.0d0; b = 0.0d0
  a(1) = 2.0d0; a(2) = 0.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 4.0d0; b(2) = 6.0d0; b(3) = 14.0d0; b(4) = 22.0d0
  call dtrsm('R', 'U', 'T', 'N', 2, 2, 1.0d0, a, 2, b, 2)
  call begin_test('right_upper_t_n')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 11: Right, Lower, Transpose, Non-unit
  ! Solve X*A^T = B where A is lower triangular
  ! A = [3 0; 2 5], A^T = [3 2; 0 5]
  a = 0.0d0; b = 0.0d0
  a(1) = 3.0d0; a(2) = 2.0d0; a(3) = 0.0d0; a(4) = 5.0d0
  b(1) = 6.0d0; b(2) = 9.0d0; b(3) = 10.0d0; b(4) = 25.0d0
  call dtrsm('R', 'L', 'T', 'N', 2, 2, 1.0d0, a, 2, b, 2)
  call begin_test('right_lower_t_n')
  call print_matrix('B', b, 2, 2, 2)
  call end_test()

  ! Test 12: M=0 quick return
  b(1) = 99.0d0
  call dtrsm('L', 'U', 'N', 'N', 0, 2, 1.0d0, a, 1, b, 1)
  call begin_test('m_zero')
  call print_matrix('B', b, 1, 1, 1)
  call end_test()

  ! Zero skips (ticket 0156). The reference skips an update whose multiplier
  ! is zero: IF (B(K,J).NE.ZERO) on the left with no transpose, IF (A(K,J)
  ! .NE.ZERO) on the right. Every combination of side, uplo, transa and diag
  ! on a 5x5 A and B (left: M=5, N=4; right: M=4, N=5), with values assigned at
  ! run time so nothing is constant-folded. Printed as IEEE bit patterns.
  !   nonfinite: an Inf and a NaN in both triangles of A, zero columns of B
  !   zero_diag: finite A with zeros on the diagonal (non-unit only)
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
            call dtrsm(sides(is), uplos(iu), transs(it), diags(id), mm, nn, zalpha, za, 5, zb, 5)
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


  ! Order-17 zero-skip cases (ticket 0156), past the tiled kernel's small-size
  ! scan: A(i,j) = (mod(3*min+5*max, 7) - 3)/16 off the diagonal (with zeros),
  ! 2 + mod(i, 3) on it. big_nonfinite: an Inf at (2,9)/(9,2) and a NaN at
  ! (5,14)/(14,5); B has a zero column, a column zero from row 9 down and one
  ! zero in rows 1-2 (left: M=17, N=5, or N=2; right: M=5, N=17).
  ! big_b_inf: finite A, an Inf in B(3,1) (left also with N=2).
  ! big_zero_{last,first,corner} (right only): A(i,j) = 1/(4(i+j)) off the
  ! diagonal but one zero at (16,17)/(17,16), (1,2)/(2,1) or (1,17)/(17,1),
  ! and an Inf in row 1 of B in the two columns of that zero.
  ! big_diag_inf: big_nonfinite's finite A, but an Inf at (9,9) and a -Inf at
  ! (3,3) on the diagonal (non-unit), which the first block's result need not
  ! show (x/Inf = 0).
  do kind = 1, 8
    do is = 1, 2
      do iu = 1, 2
        do it = 1, 2
          if ((kind == 3 .or. kind == 4) .and. is == 2) cycle
          if (kind >= 5 .and. kind <= 7 .and. is == 1) cycle
          call setup_big(kind, ga, gb, pinf, dnan, nz)
          if (is == 1) then
            mm = 17
            nn = 5
            if (kind == 3 .or. kind == 4) nn = 2
          else
            mm = 5
            nn = 17
          end if
          call dtrsm(sides(is), uplos(iu), transs(it), 'N', mm, nn, 1.0d0, ga, 17, gb, 17)
          select case (kind)
          case (1)
            cname = 'big_nonfinite_'
          case (2)
            cname = 'big_b_inf_'
          case (3)
            cname = 'big_nonfinite_n2_'
          case (4)
            cname = 'big_b_inf_n2_'
          case (5)
            cname = 'big_zero_last_'
          case (6)
            cname = 'big_zero_first_'
          case (7)
            cname = 'big_zero_corner_'
          case default
            cname = 'big_diag_inf_'
          end select
          cname = trim(cname) // trim(snames(is)) // '_' // trim(unames(iu)) // '_' // &
            achar(iachar(transs(it)) + 32) // '_n'
          call begin_test(trim(cname))
          call print_bits('B', gb, 289)
          call end_test()
        end do
      end do
    end do
  end do


contains

  subroutine setup_big(kind, a, b, pinf, dnan, nz)
    integer, intent(in) :: kind
    double precision, intent(out) :: a(17, 17), b(17, 17)
    double precision, intent(in) :: pinf, dnan, nz
    integer :: i, j
    do j = 1, 17
      do i = 1, 17
        if (i == j) then
          a(i, j) = 2.0d0 + dble(mod(i, 3))
        else if (kind >= 5 .and. kind <= 7) then
          a(i, j) = 1.0d0 / dble(4*(i + j))
        else
          a(i, j) = dble(mod(3*min(i, j) + 5*max(i, j), 7) - 3) / 16.0d0
        end if
        b(i, j) = dble(mod(i + 2*j, 5) - 2)
      end do
    end do
    if (kind == 1 .or. kind == 3) then
      call symbig(a, 2, 9, pinf)
      call symbig(a, 5, 14, dnan)
    end if
    do i = 1, 17
      b(i, 1) = 0.0d0
      if (mod(i, 2) == 1) b(i, 1) = nz
    end do
    do i = 9, 17
      b(i, 2) = 0.0d0
    end do
    b(12, 2) = nz
    b(1, 3) = 0.0d0
    b(2, 3) = nz
    if (kind == 2 .or. kind == 4) b(3, 1) = pinf
    if (kind == 5) call zero_edge(a, b, 16, 17, pinf)
    if (kind == 6) call zero_edge(a, b, 1, 2, pinf)
    if (kind == 7) call zero_edge(a, b, 1, 17, pinf)
    if (kind == 8) then
      a(9, 9) = pinf
      a(3, 3) = -pinf
    end if
  end subroutine

  subroutine zero_edge(a, b, i, j, pinf)
    double precision, intent(inout) :: a(17, 17), b(17, 17)
    integer, intent(in) :: i, j
    double precision, intent(in) :: pinf
    call symbig(a, i, j, 0.0d0)
    b(1, i) = pinf
    b(1, j) = pinf
  end subroutine

  subroutine symbig(a, i, j, v)
    double precision, intent(inout) :: a(17, 17)
    integer, intent(in) :: i, j
    double precision, intent(in) :: v
    a(i, j) = v
    a(j, i) = v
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
    else if (kind == 2) then
      a(2, 2) = 0.0d0
      a(4, 4) = 0.0d0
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
