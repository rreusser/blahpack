program test_dlag2
  use test_utils
  implicit none

  double precision :: A(2,2), B(2,2)
  double precision :: SAFMIN, SCALE1, SCALE2, WR1, WR2, WI
  double precision :: NZ
  double precision, parameter :: ZERO = 0.0d0

  SAFMIN = 2.2250738585072014D-308

  ! Test 1: Real eigenvalues, basic case
  ! A = [4 1; 2 3], B = I
  A(1,1) = 4.0d0; A(2,1) = 2.0d0; A(1,2) = 1.0d0; A(2,2) = 3.0d0
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('real_eigenvalues_identity_B')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 2: Complex eigenvalues
  ! A = [1 -5; 2 1], B = I
  A(1,1) = 1.0d0; A(2,1) = 2.0d0; A(1,2) = -5.0d0; A(2,2) = 1.0d0
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('complex_eigenvalues')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 3: Diagonal A and B
  ! A = [5 0; 0 3], B = [2 0; 0 1]
  A(1,1) = 5.0d0; A(2,1) = 0.0d0; A(1,2) = 0.0d0; A(2,2) = 3.0d0
  B(1,1) = 2.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('diagonal')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 4: Non-trivial B (upper triangular)
  ! A = [3 1; 1 2], B = [2 1; 0 3]
  A(1,1) = 3.0d0; A(2,1) = 1.0d0; A(1,2) = 1.0d0; A(2,2) = 2.0d0
  B(1,1) = 2.0d0; B(2,1) = 0.0d0; B(1,2) = 1.0d0; B(2,2) = 3.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('upper_tri_B')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 5: B with very small diagonal (triggers perturbation)
  A(1,1) = 1.0d0; A(2,1) = 1.0d0; A(1,2) = 1.0d0; A(2,2) = 1.0d0
  B(1,1) = 1.0d-200; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('small_B_diagonal')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 6: |s1| <= |s2| branch (s1 closer to zero)
  ! A = [0.1 3; 2 5], B = I
  A(1,1) = 0.1d0; A(2,1) = 2.0d0; A(1,2) = 3.0d0; A(2,2) = 5.0d0
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('s1_leq_s2')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 7: |s1| > |s2| branch
  ! A = [10 1; 1 0.5], B = I
  A(1,1) = 10.0d0; A(2,1) = 1.0d0; A(1,2) = 1.0d0; A(2,2) = 0.5d0
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('s1_gt_s2')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 8: Large A values (tests scaling)
  A(1,1) = 1.0d100; A(2,1) = 2.0d100; A(1,2) = 3.0d100; A(2,2) = 4.0d100
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('large_A')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 9: Negative eigenvalues
  ! A = [-2 1; 1 -3], B = I
  A(1,1) = -2.0d0; A(2,1) = 1.0d0; A(1,2) = 1.0d0; A(2,2) = -3.0d0
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('negative_eigenvalues')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 10: pp > abi22 branch (WR1 = min, WR2 = max)
  ! A = [6 1; 0.1 2], B = I
  A(1,1) = 6.0d0; A(2,1) = 0.1d0; A(1,2) = 1.0d0; A(2,2) = 2.0d0
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('pp_gt_abi22')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 11: Very small A values (tests underflow scaling)
  A(1,1) = 1.0d-200; A(2,1) = 2.0d-200; A(1,2) = 3.0d-200; A(2,2) = 4.0d-200
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('small_A')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 12: Both B diagonals small (triggers both perturbations)
  A(1,1) = 1.0d0; A(2,1) = 0.5d0; A(1,2) = 0.5d0; A(2,2) = 1.0d0
  B(1,1) = 1.0d-200; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d-200
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('both_B_diag_small')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 13: B with off-diagonal element
  ! A = [2 0; 0 3], B = [1 0.5; 0 1]
  A(1,1) = 2.0d0; A(2,1) = 0.0d0; A(1,2) = 0.0d0; A(2,2) = 3.0d0
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.5d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('B_offdiag')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 14: wsize != 1 branch, wsize > 1
  ! Large eigenvalue scaling
  A(1,1) = 1.0d150; A(2,1) = 0.0d0; A(1,2) = 0.0d0; A(2,2) = 2.0d150
  B(1,1) = 1.0d-10; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d-10
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('large_eigenvalue_scaling')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 15: Complex eigenvalues with non-trivial B
  A(1,1) = 1.0d0; A(2,1) = 3.0d0; A(1,2) = -2.0d0; A(2,2) = 1.0d0
  B(1,1) = 2.0d0; B(2,1) = 0.0d0; B(1,2) = 1.0d0; B(2,2) = 2.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('complex_nontrivial_B')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 16: Negative B diagonal (sign perturbation)
  A(1,1) = 3.0d0; A(2,1) = 1.0d0; A(1,2) = 1.0d0; A(2,2) = 2.0d0
  B(1,1) = -1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('negative_B_diag')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 17: b22 small (triggers b22 perturbation, b11 is large)
  A(1,1) = 2.0d0; A(2,1) = 1.0d0; A(1,2) = 1.0d0; A(2,2) = 3.0d0
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d-200
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('b22_small')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 18: Very large pp (triggers |pp*rtmin| >= 1 branch)
  ! Need large a11/b11 ratio (ascale * A entries large) and small b22
  A(1,1) = 1.0d0; A(2,1) = 0.0d0; A(1,2) = 0.0d0; A(2,2) = 1.0d0
  B(1,1) = 1.0d-155; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d-155
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('large_pp')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 19: Very small pp and qq (triggers pp^2+|qq| <= safmin branch)
  A(1,1) = 1.0d-200; A(2,1) = 1.0d-200; A(1,2) = 1.0d-200; A(2,2) = 1.0d-200
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 1.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('tiny_pp_qq')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 20: wsize == 1 (ascale * bsize == 1 naturally)
  ! A = I, B = I => ascale = 0.5, bsize = 1 => eigenvalues are 1
  A(1,1) = 1.0d0; A(2,1) = 0.0d0; A(1,2) = 0.0d0; A(2,2) = 1.0d0
  B(1,1) = 1.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('identity')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 21: ascale > 1 and bsize > 1 (c5 = 1 branch)
  ! Large A values with large B values
  A(1,1) = 0.4d0; A(2,1) = 0.0d0; A(1,2) = 0.0d0; A(2,2) = 0.3d0
  B(1,1) = 2.0d0; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 3.0d0
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('ascale_gt1_bsize_gt1')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Test 22: wsize > 1 for first eigenvalue (large wabs*c2)
  A(1,1) = 1.0d0; A(2,1) = 0.0d0; A(1,2) = 0.0d0; A(2,2) = 0.5d0
  B(1,1) = 1.0d-100; B(2,1) = 0.0d0; B(1,2) = 0.0d0; B(2,2) = 1.0d-100
  call DLAG2(A, 2, B, 2, SAFMIN, SCALE1, SCALE2, WR1, WR2, WI)
  call begin_test('wsize_gt1_eigenvalue1')
  call print_scalar('scale1', SCALE1)
  call print_scalar('scale2', SCALE2)
  call print_scalar('wr1', WR1)
  call print_scalar('wr2', WR2)
  call print_scalar('wi', WI)
  call end_test()

  ! Tests 23-24 (ticket 0153): B11 = SIGN( BMIN, B11 ) and B22 = SIGN( BMIN, B22 )
  ! follow the sign bit of a zero diagonal entry of B, so -0 perturbs it to -BMIN.
  ! Inputs and outputs are printed as hex bit patterns so -0 survives; -0 is made
  ! at run time so the compiler cannot fold it.
  NZ = -ZERO
  call bits_case('b11_neg_zero', (/ 4.0d0, 2.0d0, 1.0d0, 3.0d0 /), (/ NZ, ZERO, 1.0d0, 1.0d0 /))
  call bits_case('b22_neg_zero', (/ 4.0d0, 2.0d0, 1.0d0, 3.0d0 /), (/ 1.0d0, ZERO, 1.0d0, NZ /))

  ! Test 25 (ticket 0153): SUM = PP + SIGN( R, PP ) and DIFF = PP - SIGN( R, PP ) with
  ! PP = -0: B = -I makes ABI22 = AS22*BINV22 = (+0)*(-1) = -0 while SHIFT = -0.5, so
  ! WBIG = SHIFT - R and the WDET branch recomputes WSMALL from it.
  call bits_case('pp_neg_zero', (/ 2.0d0, 1.0d0, 2.0d0, 2.0d0 /), (/ -1.0d0, ZERO, ZERO, -1.0d0 /))

  ! Test 26: HALF*ABS( WBIG ) equals ABS( WSMALL ) exactly (eigenvalues -4 and -2), so
  ! the strict .GT. keeps WSMALL = SHIFT + DIFF instead of recomputing WDET / WBIG.
  call bits_case('wsmall_half_wbig', (/ 8.0d0, -2.0d0, -8.0d0, 3.0d0 /), (/ -4.0d0, ZERO, ZERO, 1.0d0 /))

  ! Tests 27-28: B = diag( 1e160, 0 ) perturbs B22 to BMIN, so one eigenvalue is ~1/RTMIN
  ! and FUZZY1*( WABS*C2+C3 ) > 1: WSIZE > 1 for WR1 (test 27) or for the real WR2 (test 28).
  call bits_case('wsize_gt1_scale1', (/ 1.0d0, ZERO, ZERO, 2.0d0 /), (/ 1.0d160, ZERO, ZERO, ZERO /))
  call bits_case('wsize_gt1_scale2', (/ 1.0d0, ZERO, ZERO, 2.0d0 /), (/ ZERO, ZERO, ZERO, 1.0d160 /))

contains

  subroutine bits_case(name, AV, BV)
    character(*), intent(in) :: name
    double precision, intent(in) :: AV(4), BV(4)
    double precision :: AA(2,2), BB(2,2), S1, S2, R1, R2, W
    integer(8) :: bits(13)
    integer :: k
    AA = reshape(AV, (/ 2, 2 /))
    BB = reshape(BV, (/ 2, 2 /))
    S1 = 12345.0d0
    S2 = S1
    R1 = S1
    R2 = S1
    W = S1
    call DLAG2(AA, 2, BB, 2, SAFMIN, S1, S2, R1, R2, W)
    do k = 1, 4
      bits(k) = transfer(AV(k), bits(1))
      bits(4+k) = transfer(BV(k), bits(1))
    end do
    bits(9) = transfer(S1, bits(1))
    bits(10) = transfer(S2, bits(1))
    bits(11) = transfer(R1, bits(1))
    bits(12) = transfer(R2, bits(1))
    bits(13) = transfer(W, bits(1))
    write(*,'(A,A,A,12(A,Z16.16,A,","),A,Z16.16,A,A)') '{"name":"', trim(name), '","bits":[', &
      ('"', bits(k), '"', k = 1, 12), '"', bits(13), '"', ']}'
  end subroutine

end program
