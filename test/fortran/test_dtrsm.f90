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


  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Every side x uplo x transa, non-unit and unit. The order
  ! of the triangle (M on the left, N on the right) reaches the 4x4 row tiles
  ! and every count (0-3) of remainder rows, and orders 16 and up the saved
  ! first block; the other dimension reaches the 4-column blocks and every
  ! count (0-3) of remainder columns. A is diagonally dominant:
  ! fill*2^-10 off the diagonal, +-(8 + fill*2^-12) on it; B is fill, which
  ! mixes magnitudes 2^-12..2^12 with near-cancelling +-(1 + k*2^-30). Inputs
  ! are generated at run time from `seed` (printed as IEEE bits for the
  ! small cases); the result is printed as IEEE bits.
  call run_case('refOrder_lunn_7x9', 'L', 'U', 'N', 'N', 7, 9, 0.7d0, 101, 0)
  call run_case('refOrder_lunn_10x11', 'L', 'U', 'N', 'N', 10, 11, 1.0d0, 138, 0)
  call run_case('refOrder_lunn_33x17', 'L', 'U', 'N', 'N', 33, 17, -1.25d0, 175, 0)
  call run_case('refOrder_lunn_16x6', 'L', 'U', 'N', 'N', 16, 6, 0.5d0, 212, 0)
  call run_case('refOrder_lunu_6x13', 'L', 'U', 'N', 'U', 6, 13, 0.375d0, 249, 0)
  call run_case('refOrder_lunu_20x5', 'L', 'U', 'N', 'U', 20, 5, 1.0d0, 286, 0)
  call run_case('refOrder_lutn_7x9', 'L', 'U', 'T', 'N', 7, 9, 0.7d0, 323, 0)
  call run_case('refOrder_lutn_10x11', 'L', 'U', 'T', 'N', 10, 11, 1.0d0, 360, 0)
  call run_case('refOrder_lutn_33x17', 'L', 'U', 'T', 'N', 33, 17, -1.25d0, 397, 0)
  call run_case('refOrder_lutn_16x6', 'L', 'U', 'T', 'N', 16, 6, 0.5d0, 434, 0)
  call run_case('refOrder_lutu_6x13', 'L', 'U', 'T', 'U', 6, 13, 0.375d0, 471, 0)
  call run_case('refOrder_lutu_20x5', 'L', 'U', 'T', 'U', 20, 5, 1.0d0, 508, 0)
  call run_case('refOrder_llnn_7x9', 'L', 'L', 'N', 'N', 7, 9, 0.7d0, 545, 0)
  call run_case('refOrder_llnn_10x11', 'L', 'L', 'N', 'N', 10, 11, 1.0d0, 582, 0)
  call run_case('refOrder_llnn_33x17', 'L', 'L', 'N', 'N', 33, 17, -1.25d0, 619, 0)
  call run_case('refOrder_llnn_16x6', 'L', 'L', 'N', 'N', 16, 6, 0.5d0, 656, 0)
  call run_case('refOrder_llnu_6x13', 'L', 'L', 'N', 'U', 6, 13, 0.375d0, 693, 0)
  call run_case('refOrder_llnu_20x5', 'L', 'L', 'N', 'U', 20, 5, 1.0d0, 730, 0)
  call run_case('refOrder_lltn_7x9', 'L', 'L', 'T', 'N', 7, 9, 0.7d0, 767, 0)
  call run_case('refOrder_lltn_10x11', 'L', 'L', 'T', 'N', 10, 11, 1.0d0, 804, 0)
  call run_case('refOrder_lltn_33x17', 'L', 'L', 'T', 'N', 33, 17, -1.25d0, 841, 0)
  call run_case('refOrder_lltn_16x6', 'L', 'L', 'T', 'N', 16, 6, 0.5d0, 878, 0)
  call run_case('refOrder_lltu_6x13', 'L', 'L', 'T', 'U', 6, 13, 0.375d0, 915, 0)
  call run_case('refOrder_lltu_20x5', 'L', 'L', 'T', 'U', 20, 5, 1.0d0, 952, 0)
  call run_case('refOrder_runn_9x7', 'R', 'U', 'N', 'N', 9, 7, 0.7d0, 989, 0)
  call run_case('refOrder_runn_11x10', 'R', 'U', 'N', 'N', 11, 10, 1.0d0, 1026, 0)
  call run_case('refOrder_runn_17x33', 'R', 'U', 'N', 'N', 17, 33, -1.25d0, 1063, 0)
  call run_case('refOrder_runn_6x16', 'R', 'U', 'N', 'N', 6, 16, 0.5d0, 1100, 0)
  call run_case('refOrder_runu_13x6', 'R', 'U', 'N', 'U', 13, 6, 0.375d0, 1137, 0)
  call run_case('refOrder_runu_5x20', 'R', 'U', 'N', 'U', 5, 20, 1.0d0, 1174, 0)
  call run_case('refOrder_rutn_9x7', 'R', 'U', 'T', 'N', 9, 7, 0.7d0, 1211, 0)
  call run_case('refOrder_rutn_11x10', 'R', 'U', 'T', 'N', 11, 10, 1.0d0, 1248, 0)
  call run_case('refOrder_rutn_17x33', 'R', 'U', 'T', 'N', 17, 33, -1.25d0, 1285, 0)
  call run_case('refOrder_rutn_6x16', 'R', 'U', 'T', 'N', 6, 16, 0.5d0, 1322, 0)
  call run_case('refOrder_rutu_13x6', 'R', 'U', 'T', 'U', 13, 6, 0.375d0, 1359, 0)
  call run_case('refOrder_rutu_5x20', 'R', 'U', 'T', 'U', 5, 20, 1.0d0, 1396, 0)
  call run_case('refOrder_rlnn_9x7', 'R', 'L', 'N', 'N', 9, 7, 0.7d0, 1433, 0)
  call run_case('refOrder_rlnn_11x10', 'R', 'L', 'N', 'N', 11, 10, 1.0d0, 1470, 0)
  call run_case('refOrder_rlnn_17x33', 'R', 'L', 'N', 'N', 17, 33, -1.25d0, 1507, 0)
  call run_case('refOrder_rlnn_6x16', 'R', 'L', 'N', 'N', 6, 16, 0.5d0, 1544, 0)
  call run_case('refOrder_rlnu_13x6', 'R', 'L', 'N', 'U', 13, 6, 0.375d0, 1581, 0)
  call run_case('refOrder_rlnu_5x20', 'R', 'L', 'N', 'U', 5, 20, 1.0d0, 1618, 0)
  call run_case('refOrder_rltn_9x7', 'R', 'L', 'T', 'N', 9, 7, 0.7d0, 1655, 0)
  call run_case('refOrder_rltn_11x10', 'R', 'L', 'T', 'N', 11, 10, 1.0d0, 1692, 0)
  call run_case('refOrder_rltn_17x33', 'R', 'L', 'T', 'N', 17, 33, -1.25d0, 1729, 0)
  call run_case('refOrder_rltn_6x16', 'R', 'L', 'T', 'N', 6, 16, 0.5d0, 1766, 0)
  call run_case('refOrder_rltu_13x6', 'R', 'L', 'T', 'U', 13, 6, 0.375d0, 1803, 0)
  call run_case('refOrder_rltu_5x20', 'R', 'L', 'T', 'U', 5, 20, 1.0d0, 1840, 0)
  call run_case('refOrder_lltn_1x3', 'L', 'L', 'T', 'N', 1, 3, 0.7d0, 1877, 0)
  call run_case('refOrder_lltn_3x1', 'L', 'L', 'T', 'N', 3, 1, -1.25d0, 1914, 0)
  call run_case('refOrder_lltn_2x5', 'L', 'L', 'T', 'N', 2, 5, 1.0d0, 1951, 0)
  call run_case('refOrder_rlnn_3x1', 'R', 'L', 'N', 'N', 3, 1, 0.7d0, 1988, 0)
  call run_case('refOrder_rlnn_1x3', 'R', 'L', 'N', 'N', 1, 3, -1.25d0, 2025, 0)
  call run_case('refOrder_rlnn_5x2', 'R', 'L', 'N', 'N', 5, 2, 1.0d0, 2062, 0)
  call run_case('refOrder_lunn_1x3', 'L', 'U', 'N', 'N', 1, 3, 0.7d0, 2099, 0)
  call run_case('refOrder_lunn_3x1', 'L', 'U', 'N', 'N', 3, 1, -1.25d0, 2136, 0)
  call run_case('refOrder_lunn_2x5', 'L', 'U', 'N', 'N', 2, 5, 1.0d0, 2173, 0)
  call run_case('refOrder_rutn_3x1', 'R', 'U', 'T', 'N', 3, 1, 0.7d0, 2210, 0)
  call run_case('refOrder_rutn_1x3', 'R', 'U', 'T', 'N', 1, 3, -1.25d0, 2247, 0)
  call run_case('refOrder_rutn_5x2', 'R', 'U', 'T', 'N', 5, 2, 1.0d0, 2284, 0)

  ! zeros (zmode 2): three in five values +-0, the rest +-1..3, a diagonal of
  ! +-1 and +-2, so every result is exact and many are zeros whose signs the
  ! reference's skips and its order decide. Every branch, the triangle of
  ! order 9 (two 4-row tiles and a remainder row) and, non-unit, of order 18
  ! (the saved first block); zmode 1 (two in five values +-0 among the mixed
  ! magnitudes) on the unit-diagonal branches.
  call run_case('refOrder_lunn_zeros_9x6', 'L', 'U', 'N', 'N', 9, 6, 1.0d0, 3001, 2)
  call run_case('refOrder_lunu_zeros_9x6', 'L', 'U', 'N', 'U', 9, 6, -2.0d0, 3038, 2)
  call run_case('refOrder_lutn_zeros_9x6', 'L', 'U', 'T', 'N', 9, 6, 1.0d0, 3075, 2)
  call run_case('refOrder_lutu_zeros_9x6', 'L', 'U', 'T', 'U', 9, 6, -2.0d0, 3119, 2)
  call run_case('refOrder_llnn_zeros_9x6', 'L', 'L', 'N', 'N', 9, 6, 1.0d0, 3149, 2)
  call run_case('refOrder_llnu_zeros_9x6', 'L', 'L', 'N', 'U', 9, 6, -2.0d0, 3193, 2)
  call run_case('refOrder_lltn_zeros_9x6', 'L', 'L', 'T', 'N', 9, 6, 1.0d0, 3230, 2)
  call run_case('refOrder_lltu_zeros_9x6', 'L', 'L', 'T', 'U', 9, 6, -2.0d0, 3323, 2)
  call run_case('refOrder_runn_zeros_6x9', 'R', 'U', 'N', 'N', 6, 9, 1.0d0, 3297, 2)
  call run_case('refOrder_runu_zeros_6x9', 'R', 'U', 'N', 'U', 6, 9, -2.0d0, 3334, 2)
  call run_case('refOrder_rutn_zeros_6x9', 'R', 'U', 'T', 'N', 6, 9, 1.0d0, 3371, 2)
  call run_case('refOrder_rutu_zeros_6x9', 'R', 'U', 'T', 'U', 6, 9, -2.0d0, 3408, 2)
  call run_case('refOrder_rlnn_zeros_6x9', 'R', 'L', 'N', 'N', 6, 9, 1.0d0, 3445, 2)
  call run_case('refOrder_rlnu_zeros_6x9', 'R', 'L', 'N', 'U', 6, 9, -2.0d0, 3489, 2)
  call run_case('refOrder_rltn_zeros_6x9', 'R', 'L', 'T', 'N', 6, 9, 1.0d0, 3519, 2)
  call run_case('refOrder_rltu_zeros_6x9', 'R', 'L', 'T', 'U', 6, 9, -2.0d0, 3556, 2)
  call run_case('refOrder_lunn_zeros_18x7', 'L', 'U', 'N', 'N', 18, 7, 0.5d0, 3593, 2)
  call run_case('refOrder_lutn_zeros_18x7', 'L', 'U', 'T', 'N', 18, 7, 0.5d0, 3630, 2)
  call run_case('refOrder_llnn_zeros_18x7', 'L', 'L', 'N', 'N', 18, 7, 0.5d0, 3667, 2)
  call run_case('refOrder_lltn_zeros_18x7', 'L', 'L', 'T', 'N', 18, 7, 0.5d0, 3704, 2)
  call run_case('refOrder_runn_zeros_7x18', 'R', 'U', 'N', 'N', 7, 18, 0.5d0, 3741, 2)
  call run_case('refOrder_rutn_zeros_7x18', 'R', 'U', 'T', 'N', 7, 18, 0.5d0, 3778, 2)
  call run_case('refOrder_rlnn_zeros_7x18', 'R', 'L', 'N', 'N', 7, 18, 0.5d0, 3815, 2)
  call run_case('refOrder_rltn_zeros_7x18', 'R', 'L', 'T', 'N', 7, 18, 0.5d0, 3852, 2)
  call run_case('refOrder_lunu_zeros1_7x5', 'L', 'U', 'N', 'U', 7, 5, 0.75d0, 3889, 1)
  call run_case('refOrder_lutu_zeros1_7x5', 'L', 'U', 'T', 'U', 7, 5, 0.75d0, 3926, 1)
  call run_case('refOrder_llnu_zeros1_7x5', 'L', 'L', 'N', 'U', 7, 5, 0.75d0, 3963, 1)
  call run_case('refOrder_lltu_zeros1_7x5', 'L', 'L', 'T', 'U', 7, 5, 0.75d0, 4000, 1)
  call run_case('refOrder_runu_zeros1_5x7', 'R', 'U', 'N', 'U', 5, 7, 0.75d0, 4037, 1)
  call run_case('refOrder_rutu_zeros1_5x7', 'R', 'U', 'T', 'U', 5, 7, 0.75d0, 4074, 1)
  call run_case('refOrder_rlnu_zeros1_5x7', 'R', 'L', 'N', 'U', 5, 7, 0.75d0, 4111, 1)
  call run_case('refOrder_rltu_zeros1_5x7', 'R', 'L', 'T', 'U', 5, 7, 0.75d0, 4148, 1)

  ! tiny (zmode 3): two in five values +-0, one in five +-(1..3)*2^-1074 (the least
  ! subnormal), the rest +-1..3, a diagonal of +-1024 and +-2048, so solved entries
  ! underflow to zero in the division. The reference tests B(K,J) before dividing
  ! (left, no transpose), so such a zero is not skipped. Every side x uplo x
  ! transa, alpha 1 and 0.5, the triangle of order 9 and 18.
  call run_case('refOrder_lunn_tiny_9x6', 'L', 'U', 'N', 'N', 9, 6, 1.0d0, 5001, 3)
  call run_case('refOrder_lunn_tinyh_9x6', 'L', 'U', 'N', 'N', 9, 6, 0.5d0, 5038, 3)
  call run_case('refOrder_lunn_tiny_18x7', 'L', 'U', 'N', 'N', 18, 7, 1.0d0, 5075, 3)
  call run_case('refOrder_lutn_tiny_9x6', 'L', 'U', 'T', 'N', 9, 6, 1.0d0, 5112, 3)
  call run_case('refOrder_lutn_tinyh_9x6', 'L', 'U', 'T', 'N', 9, 6, 0.5d0, 5149, 3)
  call run_case('refOrder_lutn_tiny_18x7', 'L', 'U', 'T', 'N', 18, 7, 1.0d0, 5186, 3)
  call run_case('refOrder_llnn_tiny_9x6', 'L', 'L', 'N', 'N', 9, 6, 1.0d0, 5223, 3)
  call run_case('refOrder_llnn_tinyh_9x6', 'L', 'L', 'N', 'N', 9, 6, 0.5d0, 5260, 3)
  call run_case('refOrder_llnn_tiny_18x7', 'L', 'L', 'N', 'N', 18, 7, 1.0d0, 5297, 3)
  call run_case('refOrder_lltn_tiny_9x6', 'L', 'L', 'T', 'N', 9, 6, 1.0d0, 5334, 3)
  call run_case('refOrder_lltn_tinyh_9x6', 'L', 'L', 'T', 'N', 9, 6, 0.5d0, 5371, 3)
  call run_case('refOrder_lltn_tiny_18x7', 'L', 'L', 'T', 'N', 18, 7, 1.0d0, 5408, 3)
  call run_case('refOrder_runn_tiny_6x9', 'R', 'U', 'N', 'N', 6, 9, 1.0d0, 5445, 3)
  call run_case('refOrder_runn_tinyh_6x9', 'R', 'U', 'N', 'N', 6, 9, 0.5d0, 5482, 3)
  call run_case('refOrder_runn_tiny_7x18', 'R', 'U', 'N', 'N', 7, 18, 1.0d0, 5519, 3)
  call run_case('refOrder_rutn_tiny_6x9', 'R', 'U', 'T', 'N', 6, 9, 1.0d0, 5556, 3)
  call run_case('refOrder_rutn_tinyh_6x9', 'R', 'U', 'T', 'N', 6, 9, 0.5d0, 5593, 3)
  call run_case('refOrder_rutn_tiny_7x18', 'R', 'U', 'T', 'N', 7, 18, 1.0d0, 5630, 3)
  call run_case('refOrder_rlnn_tiny_6x9', 'R', 'L', 'N', 'N', 6, 9, 1.0d0, 5667, 3)
  call run_case('refOrder_rlnn_tinyh_6x9', 'R', 'L', 'N', 'N', 6, 9, 0.5d0, 5704, 3)
  call run_case('refOrder_rlnn_tiny_7x18', 'R', 'L', 'N', 'N', 7, 18, 1.0d0, 5741, 3)
  call run_case('refOrder_rltn_tiny_6x9', 'R', 'L', 'T', 'N', 6, 9, 1.0d0, 5778, 3)
  call run_case('refOrder_rltn_tinyh_6x9', 'R', 'L', 'T', 'N', 6, 9, 0.5d0, 5815, 3)
  call run_case('refOrder_rltn_tiny_7x18', 'R', 'L', 'T', 'N', 7, 18, 1.0d0, 5852, 3)
  ! An underflow in the top remainder rows (order 5) with columns after it in the block.
  call run_case('refOrder_lunn_tiny_5x4', 'L', 'U', 'N', 'N', 5, 4, 1.0d0, 7155, 3)

contains

  subroutine fill(arr, n, seed, zmode)
    integer, intent(in) :: n, zmode
    double precision, intent(out) :: arr(n)
    integer, intent(inout) :: seed
    integer :: k, e
    double precision :: u, tiny1
    tiny1 = 2.0d0**(-1022)
    tiny1 = tiny1 * 2.0d0**(-52)
    do k = 1, n
      seed = int(mod(int(seed, 8) * 16807_8, 2147483647_8))
      u = dble(seed) / 2147483647.0d0
      if ((zmode == 1 .and. mod(seed / 5, 5) < 2) .or. (zmode == 2 .and. mod(seed / 5, 5) < 3) .or. &
          (zmode == 3 .and. mod(seed / 5, 5) < 2)) then
        if (mod(seed, 2) == 0) then
          arr(k) = 0.0d0
        else
          arr(k) = -0.0d0
        end if
        cycle
      end if
      if (zmode == 3 .and. mod(seed / 5, 5) == 2) then
        ! +-1, 2 or 3 times the least subnormal
        arr(k) = dble(1 + mod(seed / 7, 3)) * tiny1
        if (mod(seed / 3, 2) == 1) arr(k) = -arr(k)
        cycle
      end if
      if (zmode >= 2) then
        arr(k) = dble(1 + mod(seed / 7, 3))
        if (mod(seed / 3, 2) == 1) arr(k) = -arr(k)
        cycle
      end if
      select case (mod(seed / 3, 4))
      case (0)
        e = mod(seed / 7, 25) - 12
        arr(k) = (u - 0.5d0) * 2.0d0**e
      case (1)
        arr(k) = 1.0d0 + dble(mod(seed, 97)) * 2.0d0**(-30)
      case (2)
        arr(k) = -(1.0d0 + dble(mod(seed, 89)) * 2.0d0**(-30))
      case default
        arr(k) = u - 0.5d0
      end select
    end do
  end subroutine

  ! Fills A (K-by-K, lda = K + 1, K = M on the left, N on the right) and then
  ! B (M-by-N, ldb = M) from `seed`, scales A as described above, runs DTRSM
  ! and prints all of B.
  subroutine run_case(name, side, uplo, transa, diag, m, n, alpha, seed0, zmode)
    character(*), intent(in) :: name
    character, intent(in) :: side, uplo, transa, diag
    integer, intent(in) :: m, n, seed0, zmode
    double precision, intent(in) :: alpha
    double precision, allocatable :: aa(:), bb(:)
    double precision :: al(1)
    integer :: k, lda, i, j, p, seed
    seed = seed0
    k = merge(m, n, side == 'L')
    lda = k + 1
    allocate(aa(lda * k), bb(m * n))
    call fill(aa, lda * k, seed, zmode)
    call fill(bb, m * n, seed, zmode)
    do j = 1, k
      do i = 1, lda
        p = i + (j - 1) * lda
        if (i == j) then
          if (zmode == 2) then
            aa(p) = dble(1 + mod(i, 2))
          else if (zmode == 3) then
            aa(p) = 1024.0d0 * dble(1 + mod(i, 2))
          else
            aa(p) = 8.0d0 + aa(p) * 2.0d0**(-12)
          end if
          if (mod(i, 2) == 0 .or. mod(i, 3) == 0) aa(p) = -aa(p)
        else if (zmode < 2) then
          aa(p) = aa(p) * 2.0d0**(-10)
        end if
      end do
    end do
    al(1) = alpha
    call begin_test(name)
    call print_char('side', side)
    call print_char('uplo', uplo)
    call print_char('transa', transa)
    call print_char('diag', diag)
    call print_int('M', m)
    call print_int('N', n)
    call print_int('lda', lda)
    call print_int('seed', seed0)
    call print_int('zmode', zmode)
    call print_bits('alpha', al, 1)
    if (lda * k + m * n <= 200) then
      call print_bits('A', aa, lda * k)
      call print_bits('B0', bb, m * n)
    end if
    call dtrsm(side, uplo, transa, diag, m, n, al(1), aa, lda, bb, m)
    call print_bits('B', bb, m * n)
    call end_test()
    deallocate(aa, bb)
  end subroutine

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
