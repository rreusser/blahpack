program test_dlaln2
  use test_utils
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  double precision :: A(2,2), B(2,2), X(2,2), SCALE, XNORM, SMIN, CA
  double precision :: D1, D2, WR, WI
  double precision :: NANV
  integer :: INFO, NA, NW
  logical :: LTRANS
  ! Battery (ticket 0110): every LTRANS x NA x NW over input families chosen
  ! to reach each perturbation and scaling branch.
  integer :: iseed, fam, ic, itr, ina, inw, irep, nrep
  double precision, parameter :: P1020 = 2.0d0**1020, P1021 = 2.0d0**1021
  double precision, parameter :: P1022 = 2.0d0**1022, P1023 = 2.0d0**1023

  ! Test 1: 1x1 real system (na=1, nw=1, ltrans=false)
  ! (ca*A(1,1) - wr*d1) * x = scale * b
  ! (2*3 - 1*1) * x = scale * 10  => 5*x = 10 => x=2
  NA = 1; NW = 1; LTRANS = .FALSE.
  CA = 2.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 3.0d0
  D1 = 1.0d0; D2 = 0.0d0
  B = 0.0d0; B(1,1) = 10.0d0
  WR = 1.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('1x1_real_basic')
  call print_scalar('X11', X(1,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 2: 1x1 complex system (na=1, nw=2)
  NA = 1; NW = 2; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 2.0d0
  D1 = 1.0d0; D2 = 0.0d0
  B = 0.0d0; B(1,1) = 1.0d0; B(1,2) = 0.0d0
  WR = 1.0d0; WI = 1.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('1x1_complex_basic')
  call print_scalar('Xre', X(1,1))
  call print_scalar('Xim', X(1,2))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 3: 2x2 real system, no transpose (na=2, nw=1)
  NA = 2; NW = 1; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 2.0d0; A(1,2) = 1.0d0; A(2,2) = 3.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 7.0d0; B(2,1) = 6.0d0
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_notrans')
  call print_scalar('X1', X(1,1))
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 4: 2x2 real system, transposed
  NA = 2; NW = 1; LTRANS = .TRUE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 2.0d0; A(2,1) = 1.0d0; A(2,2) = 3.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 5.0d0; B(2,1) = 9.0d0
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_trans')
  call print_scalar('X1', X(1,1))
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 5: 1x1 near-singular
  NA = 1; NW = 1; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d0
  D1 = 1.0d0; D2 = 0.0d0
  B = 0.0d0; B(1,1) = 1.0d0
  WR = 1.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('1x1_real_singular')
  call print_scalar('X11', X(1,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 6: 2x2 complex system (na=2, nw=2, ltrans=false)
  NA = 2; NW = 2; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 4.0d0; A(1,2) = 1.0d0; A(2,2) = 3.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 1.0d0; B(2,1) = 2.0d0; B(1,2) = 0.5d0; B(2,2) = 1.0d0
  WR = 1.0d0; WI = 2.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_complex_notrans')
  call print_scalar('X1re', X(1,1))
  call print_scalar('X2re', X(2,1))
  call print_scalar('X1im', X(1,2))
  call print_scalar('X2im', X(2,2))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 7: 2x2 complex system, transposed
  NA = 2; NW = 2; LTRANS = .TRUE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 4.0d0; A(2,1) = 1.0d0; A(2,2) = 3.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 1.0d0; B(2,1) = 2.0d0; B(1,2) = 0.5d0; B(2,2) = 1.0d0
  WR = 1.0d0; WI = 2.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_complex_trans')
  call print_scalar('X1re', X(1,1))
  call print_scalar('X2re', X(2,1))
  call print_scalar('X1im', X(1,2))
  call print_scalar('X2im', X(2,2))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 8: 1x1 real with non-trivial ca and d1
  NA = 1; NW = 1; LTRANS = .FALSE.
  CA = 3.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 5.0d0
  D1 = 4.0d0; D2 = 0.0d0
  B = 0.0d0; B(1,1) = 7.0d0
  WR = 2.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('1x1_real_nontrivial_ca_d1')
  call print_scalar('X11', X(1,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 9: 2x2 real with wr shift
  NA = 2; NW = 1; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 2.0d0; A(1,2) = 1.0d0; A(2,2) = 3.0d0
  D1 = 1.0d0; D2 = 2.0d0
  B = 0.0d0; B(1,1) = 5.0d0; B(2,1) = 9.0d0
  WR = 3.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_wr_shift')
  call print_scalar('X1', X(1,1))
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 10: 1x1 complex near-singular
  NA = 1; NW = 2; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d0
  D1 = 1.0d0; D2 = 0.0d0
  B = 0.0d0; B(1,1) = 1.0d0; B(1,2) = 0.0d0
  WR = 1.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('1x1_complex_singular')
  call print_scalar('Xre', X(1,1))
  call print_scalar('Xim', X(1,2))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 11: 2x2 real with smin > 0
  NA = 2; NW = 1; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 1.0d0
  A = 0.0d0; A(1,1) = 2.0d0; A(1,2) = 1.0d0; A(2,2) = 3.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 7.0d0; B(2,1) = 6.0d0
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_smin_positive')
  call print_scalar('X1', X(1,1))
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 12: 2x2 near-singular (all coefficients small)
  NA = 2; NW = 1; LTRANS = .FALSE.
  CA = 1.0d-300; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d0; A(2,2) = 1.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 1.0d0; B(2,1) = 1.0d0
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_all_small')
  call print_scalar('X1', X(1,1))
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 13: 2x2 complex near-singular
  NA = 2; NW = 2; LTRANS = .FALSE.
  CA = 1.0d-300; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d0; A(2,2) = 1.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 1.0d0; B(2,1) = 1.0d0
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_complex_all_small')
  call print_scalar('X1re', X(1,1))
  call print_scalar('X2re', X(2,1))
  call print_scalar('X1im', X(1,2))
  call print_scalar('X2im', X(2,2))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 13b: 2x2 real, C = 0 (CA = 0, WR = 0), so CMAX < SMINI and
  ! BNORM = MAX( ABS( B( 1, 1 ) ), ABS( B( 2, 1 ) ) ) sets XNORM
  NA = 2; NW = 1; LTRANS = .FALSE.
  CA = 0.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d0; A(2,2) = 1.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 0.5d0; B(2,1) = -2.5d0
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_all_small_bnorm')
  call print_scalar('X1', X(1,1))
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 13c (ticket 0058): as 13b with B( 1, 1 ) = NaN. gfortran's MAX returns
  ! the non-NaN operand, so BNORM = 0.75 and XNORM is finite; X1 is NaN
  ! (printed as 0, flagged by X1_nan).
  NANV = ieee_value( 0.0d0, ieee_quiet_nan )
  NA = 2; NW = 1; LTRANS = .FALSE.
  CA = 0.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d0; A(2,2) = 1.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = NANV; B(2,1) = 0.75d0
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_all_small_nan_b')
  if (X(1,1) /= X(1,1)) then
    call print_scalar('X1', 0.0d0)
    call print_int('X1_nan', 1)
  else
    call print_scalar('X1', X(1,1))
    call print_int('X1_nan', 0)
  end if
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 14: 2x2 real with different D values and full A
  NA = 2; NW = 1; LTRANS = .FALSE.
  CA = 2.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 5.0d0; A(1,2) = 3.0d0; A(2,1) = 1.0d0; A(2,2) = 4.0d0
  D1 = 2.0d0; D2 = 3.0d0
  B = 0.0d0; B(1,1) = 10.0d0; B(2,1) = 20.0d0
  WR = 1.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_diff_D')
  call print_scalar('X1', X(1,1))
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 15: 1x1 real scaling trigger (bnorm > BIGNUM * cnorm)
  ! Set up: small coefficient, large B
  NA = 1; NW = 1; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d-305
  D1 = 0.0d0; D2 = 0.0d0
  B = 0.0d0; B(1,1) = 1.0d+300
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('1x1_real_scaling')
  call print_scalar('X11', X(1,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 16: 1x1 complex scaling trigger
  NA = 1; NW = 2; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d-305
  D1 = 0.0d0; D2 = 0.0d0
  B = 0.0d0; B(1,1) = 1.0d+300; B(1,2) = 1.0d+300
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('1x1_complex_scaling')
  call print_scalar('Xre', X(1,1))
  call print_scalar('Xim', X(1,2))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 17: 2x2 real with pivot on off-diagonal (icmax=1 or 2)
  ! Make cr21 the largest element
  NA = 2; NW = 1; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(2,1) = 10.0d0; A(2,2) = 1.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 3.0d0; B(2,1) = 5.0d0
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_offdiag_pivot')
  call print_scalar('X1', X(1,1))
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 18: 2x2 complex with pivot on off-diagonal
  NA = 2; NW = 2; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(2,1) = 10.0d0; A(2,2) = 1.0d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 3.0d0; B(2,1) = 5.0d0; B(1,2) = 1.0d0; B(2,2) = 2.0d0
  WR = 0.0d0; WI = 1.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_complex_offdiag_pivot')
  call print_scalar('X1re', X(1,1))
  call print_scalar('X2re', X(2,1))
  call print_scalar('X1im', X(1,2))
  call print_scalar('X2im', X(2,2))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 19: 1x1 real with ltrans=true (should be same as false for 1x1)
  NA = 1; NW = 1; LTRANS = .TRUE.
  CA = 2.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 3.0d0
  D1 = 1.0d0; D2 = 0.0d0
  B = 0.0d0; B(1,1) = 10.0d0
  WR = 1.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('1x1_real_ltrans')
  call print_scalar('X11', X(1,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 20: 2x2 real where icmax=2 (cr[2] largest: upper-right of coefficient)
  ! Make A(1,2) large so cr[2] = ca*A(1,2) is biggest
  NA = 2; NW = 1; LTRANS = .FALSE.
  CA = 1.0d0; SMIN = 0.0d0
  A = 0.0d0; A(1,1) = 0.1d0; A(1,2) = 20.0d0; A(2,1) = 0.1d0; A(2,2) = 0.2d0
  D1 = 1.0d0; D2 = 1.0d0
  B = 0.0d0; B(1,1) = 4.0d0; B(2,1) = 8.0d0
  WR = 0.0d0; WI = 0.0d0
  X = 0.0d0
  call DLALN2(LTRANS, NA, NW, SMIN, CA, A, 2, D1, D2, B, 2, WR, WI, X, 2, SCALE, XNORM, INFO)
  call begin_test('2x2_real_icmax2')
  call print_scalar('X1', X(1,1))
  call print_scalar('X2', X(2,1))
  call print_scalar('SCALE', SCALE)
  call print_scalar('XNORM', XNORM)
  call print_int('INFO', INFO)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs. A, B and X
  ! are 2x2 (LDA = LDB = LDX = 2); the entries the routine does not read
  ! (NA = 1, NW = 1) are 0 here and poisoned by the JS test. Families:
  ! 1 well conditioned; 2 singular or nearly singular C (so the SMIN
  ! perturbation fires), with the largest entry of the rank-one part at each
  ! of the four positions (REP); 3 small C and B near BIGNUM (SCALE < 1);
  ! 4 every entry near SMLNUM; 5 log-uniform magnitudes over the whole
  ! range; 6 large, nearly singular C and a large B (X rescaled by
  ! CMAX / BIGNUM); 7 one dominant entry of C at each of the four positions,
  ! with a small or a large imaginary shift (the pivot search over CR / CI
  ! and both reciprocal formulas of a complex diagonal pivot).
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 7
    do itr = 1, 2
      do ina = 1, 2
        do inw = 1, 2
          select case (fam)
          case (2)
            nrep = 4
          case (5)
            nrep = 4
          case (7)
            nrep = 8
          case default
            nrep = 3
          end select
          do irep = 1, nrep
            call run_case(fam, irep, itr == 2, ina, inw)
          end do
        end do
      end do
    end do
  end do

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant from the code. Tags give base.js line, occurrence, mutant.
  ! 1x1, real: |C| equal to SMIN; C zero and SMIN > 0; |C| = 1 and B above
  ! BIGNUM; B equal to BIGNUM * |C|.
  call run_given('120-1-bnd', .false., 1, 1, 0.5d0, 1.0d0, &
    (/ 0.5d0, 0.0d0, 0.0d0, 0.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('122-1-del', .false., 1, 1, 1.0d-3, 1.0d0, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), 1.0d0, 1.0d0, &
    (/ 2.0d0, 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('127-1-bnd', .false., 1, 1, 0.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d308, 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('128-1-bnd', .false., 1, 1, 0.0d0, 1.0d0, &
    (/ 0.5d0, 0.0d0, 0.0d0, 0.0d0 /), 1.0d0, 1.0d0, &
    (/ P1020, 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  ! 1x1, complex: the same thresholds, and a perturbed C with CSI /= 0.
  call run_given('141-1-bnd', .false., 1, 2, 0.5d0, 1.0d0, &
    (/ 0.5d0, 0.0d0, 0.0d0, 0.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 1.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('143-1-del', .false., 1, 2, 1.0d0, 1.0d0, &
    (/ 0.3d0, 0.0d0, 0.0d0, 0.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 1.0d0, 0.0d0 /), 0.0d0, -0.5d0)
  call run_given('144-1-del', .false., 1, 2, 1.0d-3, 1.0d0, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), 1.0d0, 1.0d0, &
    (/ 2.0d0, 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('149-1-bnd', .false., 1, 2, 0.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d308, 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('150-1-bnd', .false., 1, 2, 0.0d0, 1.0d0, &
    (/ 0.5d0, 0.0d0, 0.0d0, 0.0d0 /), 1.0d0, 1.0d0, &
    (/ 2.0d0**1019, 0.0d0, 2.0d0**1019, 0.0d0 /), 0.0d0, 0.0d0)
  ! 2x2, real: ties in the pivot search; CMAX equal to SMIN; SMIN = 1 and B
  ! above BIGNUM; B equal to BIGNUM * SMIN; U22 equal to SMIN; exactly
  ! singular C; |U22| = 1 and B above BIGNUM; BBND equal to BIGNUM * |U22|;
  ! |X| = 1 with CMAX > BIGNUM; CMAX = 1 and X above BIGNUM; XNORM equal to
  ! BIGNUM / CMAX.
  call run_given('182-1-bnd', .false., 2, 1, 0.0d0, 1.0d0, &
    (/ 3.0d0, 0.7d0, 1.0d0, 3.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 0.3d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('182-1-bnd', .true., 2, 1, 0.0d0, 1.0d0, &
    (/ 0.3d0, 3.0d0, -3.0d0, 0.7d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 0.3d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('189-1-bnd', .false., 2, 1, 0.5d0, 1.0d0, &
    (/ 0.5d0, 0.0d0, 0.0d0, 0.5d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('191-1-bnd', .false., 2, 1, 1.0d0, 1.0d0, &
    (/ 0.5d0, 0.0d0, 0.0d0, 0.5d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d308, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('192-1-bnd', .false., 2, 1, 0.5d0, 1.0d0, &
    (/ 0.25d0, 0.0d0, 0.0d0, 0.25d0 /), 1.0d0, 1.0d0, &
    (/ P1020, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('213-1-bnd', .false., 2, 1, 0.5d0, 1.0d0, &
    (/ 2.0d0, 0.0d0, 0.0d0, -0.5d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('214-1-del_215-1-del', .false., 2, 1, 1.0d-3, 1.0d0, &
    (/ 1.0d0, 2.0d0, 2.0d0, 4.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('226-2-bnd', .false., 2, 1, 0.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 0.0d0, 1.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 1.0d308, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('227-1-bnd', .false., 2, 1, 0.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.5d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, P1020, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('244-1-bnd', .false., 2, 1, 0.0d0, 1.0d0, &
    (/ P1023, 0.0d0, 0.0d0, P1023 /), 1.0d0, 1.0d0, &
    (/ P1023, P1023, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('244-2-bnd', .false., 2, 1, 0.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 0.0d0, 1.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d308, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('245-1-bnd', .false., 2, 1, 0.0d0, 1.0d0, &
    (/ 2.0d0, 0.0d0, 0.0d0, 2.0d0 /), 1.0d0, 1.0d0, &
    (/ P1021, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  ! 2x2, complex: the same thresholds; a diagonal pivot with |CI| > |CR|;
  ! a perturbed U22 with UI22 /= 0; pivots at CR(1,2) and CR(2,2) (the
  ! swapped store); X rescaled with nonzero imaginary parts.
  call run_given('273-1-bnd', .false., 2, 2, 0.5d0, 1.0d0, &
    (/ 0.5d0, 0.0d0, 0.0d0, 0.5d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 1.0d0, 1.0d0, -1.0d0 /), 0.0d0, 0.0d0)
  call run_given('275-1-bnd', .false., 2, 2, 1.0d0, 1.0d0, &
    (/ 0.5d0, 0.0d0, 0.0d0, 0.5d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d308, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('276-1-bnd', .false., 2, 2, 0.5d0, 1.0d0, &
    (/ 0.25d0, 0.0d0, 0.0d0, 0.25d0 /), 1.0d0, 1.0d0, &
    (/ 2.0d0**1019, 1.0d0, -2.0d0**1019, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('307-1-del_308-1-del_309-1-del', .false., 2, 2, 0.0d0, 1.0d0, &
    (/ 1.0d0, 0.25d0, -0.5d0, 0.5d0 /), 1.0d0, 2.0d0, &
    (/ 1.0d0, -2.0d0, 0.5d0, 3.0d0 /), 0.0d0, 5.0d0)
  call run_given('331-1-bnd', .false., 2, 2, 0.5d0, 1.0d0, &
    (/ 2.0d0, 0.0d0, 0.0d0, -0.5d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 1.0d0, 0.0d0, 1.0d0 /), 0.0d0, 0.0d0)
  call run_given('333-1-del', .false., 2, 2, 1.0d-3, 1.0d0, &
    (/ 1.0d0, 1.0d0, 1.0d0, 1.0d0 /), 1.0d0, 3.0d0, &
    (/ 1.0d0, 2.0d0, 0.5d0, -1.0d0 /), 0.0d0, 1.0d-4)
  call run_given('350-2-bnd', .false., 2, 2, 0.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 0.0d0, 1.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, 1.0d308, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('351-1-bnd', .false., 2, 2, 0.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.5d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, P1020, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('366-369-del', .false., 2, 2, 0.0d0, 1.0d0, &
    (/ 0.5d0, 0.25d0, -0.75d0, 3.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, -2.0d0, 0.5d0, 3.0d0 /), 0.0d0, 0.25d0)
  call run_given('366-369-del', .true., 2, 2, 0.0d0, 1.0d0, &
    (/ 0.5d0, 3.0d0, 0.25d0, -0.75d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d0, -2.0d0, 0.5d0, 3.0d0 /), 0.0d0, 0.25d0)
  call run_given('379-1-bnd', .false., 2, 2, 0.0d0, 1.0d0, &
    (/ P1023, 0.0d0, 0.0d0, P1023 /), 1.0d0, 1.0d0, &
    (/ P1023, P1023, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('379-2-bnd', .false., 2, 2, 0.0d0, 1.0d0, &
    (/ 1.0d0, 0.0d0, 0.0d0, 1.0d0 /), 1.0d0, 1.0d0, &
    (/ 1.0d308, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('380-1-bnd', .false., 2, 2, 0.0d0, 1.0d0, &
    (/ 2.0d0, 0.0d0, 0.0d0, 2.0d0 /), 1.0d0, 1.0d0, &
    (/ P1021, 1.0d0, 0.0d0, 0.0d0 /), 0.0d0, 0.0d0)
  call run_given('384-1-del_385-1-del', .false., 2, 2, 0.0d0, 1.0d0, &
    (/ 2.0d0, 0.0d0, 0.0d0, 2.0d0 /), 1.0d0, 1.0d0, &
    (/ P1022, 1.0d0, P1021, 1.0d0 /), 0.0d0, 0.0d0)

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  double precision function sgnrand(lo, hi)
    ! Random sign times 10**U(lo, hi).
    double precision, intent(in) :: lo, hi
    double precision :: e
    e = lo + (hi - lo) * urand()
    sgnrand = 10.0d0**e
    if (urand() < 0.5d0) sgnrand = -sgnrand
  end function

  double precision function sym()
    ! Uniform in (-1, 1).
    sym = 2.0d0 * urand() - 1.0d0
  end function

  subroutine rank1(p, eta, a)
    ! A = u * v**T + eta * E, with the largest entry of u * v**T at
    ! position P (column-major 1..4) and E uniform in (-1, 1).
    integer, intent(in) :: p
    double precision, intent(in) :: eta
    double precision, intent(out) :: a(2, 2)
    double precision :: u(2), v(2)
    integer :: i, j
    u = (/ sym(), sym() /)
    v = (/ sym(), sym() /)
    u(mod(p - 1, 2) + 1) = sign(1.0d0 + urand(), urand() - 0.5d0)
    v((p - 1) / 2 + 1) = sign(1.0d0 + urand(), urand() - 0.5d0)
    do j = 1, 2
      do i = 1, 2
        a(i, j) = u(i) * v(j) + eta * sym()
      end do
    end do
  end subroutine

  subroutine run_case(f, rep, ltr, na, nw)
    integer, intent(in) :: f, rep, na, nw
    logical, intent(in) :: ltr
    double precision :: a(2, 2), b(2, 2), sm, c, d1v, d2v, wrv, wiv, eta
    integer :: i, j, p
    character(len=64) :: nm
    a = 0.0d0
    b = 0.0d0
    sm = 0.0d0
    c = 1.0d0
    d1v = 1.0d0
    d2v = 1.0d0
    wrv = 0.0d0
    wiv = 0.0d0
    select case (f)
    case (1)
      do j = 1, 2
        do i = 1, 2
          a(i, j) = sym()
        end do
        a(j, j) = a(j, j) + sign(2.0d0 + urand(), urand() - 0.5d0)
      end do
      c = 0.5d0 + urand()
      d1v = 0.5d0 + urand()
      d2v = 0.5d0 + urand()
      wrv = sym()
      wiv = sym()
      sm = 10.0d0**(-20.0d0 + 19.0d0 * urand())
      do j = 1, 2
        do i = 1, 2
          b(i, j) = sym()
        end do
      end do
    case (2)
      eta = 0.0d0
      if (rep > 1) eta = 10.0d0**(-20.0d0 + 12.0d0 * urand())
      if (na == 1) then
        wrv = sym()
        d1v = 0.5d0 + urand()
        c = 0.5d0 + urand()
        a(1, 1) = (wrv * d1v / c) * (1.0d0 + eta * sym())
      else
        call rank1(rep, eta, a)
        d1v = 0.5d0 + urand()
        d2v = 0.5d0 + urand()
      end if
      if (nw == 2) wiv = sgnrand(-20.0d0, -8.0d0)
      select case (rep)
      case (1)
        sm = 0.0d0
      case (2)
        sm = 1.0d-300
      case default
        sm = 10.0d0**(-12.0d0 + 8.0d0 * urand())
      end select
      do j = 1, 2
        do i = 1, 2
          b(i, j) = sym()
        end do
      end do
    case (3)
      do j = 1, 2
        do i = 1, 2
          a(i, j) = sgnrand(-8.0d0, -1.0d0)
          b(i, j) = sgnrand(300.0d0, 308.2d0)
        end do
      end do
      wiv = sgnrand(-8.0d0, -1.0d0)
      if (rep == 2) sm = 1.0d-300
      if (rep == 3) sm = 10.0d0**(-8.0d0 * urand())
    case (4)
      do j = 1, 2
        do i = 1, 2
          a(i, j) = sgnrand(-308.0d0, -290.0d0)
          b(i, j) = sgnrand(-308.0d0, -290.0d0)
        end do
      end do
      wrv = sgnrand(-308.0d0, -290.0d0)
      wiv = sgnrand(-308.0d0, -290.0d0)
      if (rep == 2) sm = 1.0d-307
      if (rep == 3) sm = sgnrand(-310.0d0, -300.0d0)
      sm = abs(sm)
    case (5)
      do j = 1, 2
        do i = 1, 2
          a(i, j) = sgnrand(-300.0d0, 300.0d0)
          b(i, j) = sgnrand(-300.0d0, 300.0d0)
        end do
      end do
      c = sgnrand(-3.0d0, 3.0d0)
      d1v = sgnrand(-3.0d0, 3.0d0)
      d2v = sgnrand(-3.0d0, 3.0d0)
      wrv = sgnrand(-300.0d0, 300.0d0)
      wiv = sgnrand(-300.0d0, 300.0d0)
      sm = abs(sgnrand(-320.0d0, 0.0d0))
    case (6)
      eta = 10.0d0**(-12.0d0 + 6.0d0 * urand())
      if (na == 1) then
        a(1, 1) = sgnrand(1.0d0, 10.0d0) * eta
      else
        p = mod(rep - 1, 4) + 1
        call rank1(p, eta, a)
        a = a * 10.0d0**(1.0d0 + 9.0d0 * urand())
      end if
      wiv = sgnrand(-1.0d0, 3.0d0) * eta
      do j = 1, 2
        do i = 1, 2
          b(i, j) = sgnrand(290.0d0, 305.0d0)
        end do
      end do
    case (7)
      p = mod(rep - 1, 4) + 1
      do j = 1, 2
        do i = 1, 2
          a(i, j) = sym()
        end do
      end do
      a(mod(p - 1, 2) + 1, (p - 1) / 2 + 1) = sign(3.0d0 + urand(), urand() - 0.5d0)
      d1v = 0.5d0 + urand()
      d2v = 0.5d0 + urand()
      wrv = 0.5d0 * sym()
      if (rep > 4) then
        wiv = sgnrand(0.7d0, 1.0d0)
      else
        wiv = 0.5d0 * sym()
      end if
      sm = 1.0d-10
      do j = 1, 2
        do i = 1, 2
          b(i, j) = sym()
        end do
      end do
    end select
    if (nw == 1) wiv = 0.0d0
    if (na == 1) then
      a(2, 1) = 0.0d0
      a(1, 2) = 0.0d0
      a(2, 2) = 0.0d0
      b(2, 1) = 0.0d0
      b(2, 2) = 0.0d0
      d2v = 0.0d0
    end if
    if (nw == 1) then
      b(1, 2) = 0.0d0
      b(2, 2) = 0.0d0
    end if
    write(nm, '(A,I0,A,I0,A,L1,I0,I0)') '_f', f, 'r', rep, '_', ltr, na, nw
    call finish(nm, ltr, na, nw, sm, c, a, d1v, d2v, b, wrv, wiv)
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

  subroutine finish(tag, ltr, na, nw, sm, c, a, d1v, d2v, b, wrv, wiv)
    ! Solve and print the inputs and the outputs X (2x2, column-major; the
    ! entries outside NA x NW are not written), SCALE, XNORM and INFO.
    character(*), intent(in) :: tag
    logical, intent(in) :: ltr
    integer, intent(in) :: na, nw
    double precision, intent(in) :: sm, c, a(2, 2), d1v, d2v, b(2, 2), wrv, wiv
    double precision :: ab(2, 2), bb(2, 2), xb(2, 2), sc, xn
    integer :: inf
    character(len=80) :: nm
    ab = a
    bb = b
    xb = 0.0d0
    sc = -1.0d0
    xn = -1.0d0
    call DLALN2(ltr, na, nw, sm, c, ab, 2, d1v, d2v, bb, 2, wrv, wiv, xb, 2, sc, xn, inf)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    if (ltr) then
      call print_char('ltrans', 'T')
    else
      call print_char('ltrans', 'N')
    end if
    call print_int('na', na)
    call print_int('nw', nw)
    call print_vals('smin', (/ sm /), 1)
    call print_vals('ca', (/ c /), 1)
    call print_vals('A', a, 4)
    call print_vals('d1', (/ d1v /), 1)
    call print_vals('d2', (/ d2v /), 1)
    call print_vals('B', b, 4)
    call print_vals('wr', (/ wrv /), 1)
    call print_vals('wi', (/ wiv /), 1)
    call print_vals('X', xb, 4)
    call print_vals('scale', (/ sc /), 1)
    call print_vals('xnorm', (/ xn /), 1)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, ltr, na, nw, sm, c, av, d1v, d2v, bv, wrv, wiv)
    ! A case found by mutating base.js (ticket 0110): A and B as 4 entries,
    ! column-major.
    character(*), intent(in) :: tag
    logical, intent(in) :: ltr
    integer, intent(in) :: na, nw
    double precision, intent(in) :: sm, c, av(4), d1v, d2v, bv(4), wrv, wiv
    call finish('_' // tag, ltr, na, nw, sm, c, reshape(av, (/ 2, 2 /)), d1v, d2v, &
      reshape(bv, (/ 2, 2 /)), wrv, wiv)
  end subroutine

end program
