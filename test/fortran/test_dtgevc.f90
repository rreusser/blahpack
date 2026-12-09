program test_dtgevc
  use test_utils
  implicit none

  integer, parameter :: MAXN = 6
  double precision :: S(MAXN, MAXN), P(MAXN, MAXN)
  double precision :: VL(MAXN, MAXN), VR(MAXN, MAXN)
  double precision :: WORK(6*MAXN)
  logical :: SELEC(MAXN)
  integer :: INFO, M, N, I

  ! ============================================================
  ! Test 1: SIDE='R', HOWMNY='A', 4x4 with 2 real + 1 complex pair
  ! S is quasi-triangular, P is upper triangular
  ! ============================================================
  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  ! S: quasi-triangular with 1x1 blocks at (1,1),(2,2) and 2x2 block at (3:4,3:4)
  S(1,1) = 1.0d0; S(1,2) = 0.5d0; S(1,3) = 0.2d0; S(1,4) = 0.1d0
  S(2,2) = 2.0d0; S(2,3) = 0.3d0; S(2,4) = 0.15d0
  S(3,3) = 4.0d0; S(3,4) = -2.0d0
  S(4,3) = 1.0d0; S(4,4) = 4.0d0
  ! P: upper triangular (diagonal for 2x2 block)
  P(1,1) = 1.0d0; P(1,2) = 0.1d0; P(1,3) = 0.05d0; P(1,4) = 0.02d0
  P(2,2) = 2.0d0; P(2,3) = 0.15d0; P(2,4) = 0.08d0
  P(3,3) = 1.0d0; P(3,4) = 0.0d0
  P(4,4) = 1.0d0

  call DTGEVC('R', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('right all 4x4')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 2: SIDE='L', HOWMNY='A', same matrices
  ! ============================================================
  VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  call DTGEVC('L', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('left all 4x4')
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 3: SIDE='B', HOWMNY='A', same matrices
  ! ============================================================
  VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('both all 4x4')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 4: SIDE='R', HOWMNY='S', select eigenvalues 1 and 3 (complex pair)
  ! ============================================================
  VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  SELEC = .FALSE.
  SELEC(1) = .TRUE.
  SELEC(3) = .TRUE.
  call DTGEVC('R', 'S', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('right selected 4x4')
  call print_matrix('VR', VR, MAXN, N, M)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 5: 3x3 all real eigenvalues
  ! ============================================================
  N = 3
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1.0d0; S(1,2) = 0.3d0; S(1,3) = 0.2d0
  S(2,2) = 2.0d0; S(2,3) = 0.4d0
  S(3,3) = 3.0d0
  P(1,1) = 1.0d0; P(1,2) = 0.1d0; P(1,3) = 0.05d0
  P(2,2) = 1.0d0; P(2,3) = 0.1d0
  P(3,3) = 1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('both all 3x3 real')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 6: 2x2 complex pair only
  ! ============================================================
  N = 2
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1.0d0; S(1,2) = -2.0d0
  S(2,1) = 3.0d0; S(2,2) = 1.0d0
  P(1,1) = 1.0d0; P(1,2) = 0.0d0
  P(2,2) = 1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('both all 2x2 complex')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 7: SIDE='L', HOWMNY='S', select only eigenvalue 2
  ! ============================================================
  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1.0d0; S(1,2) = 0.5d0; S(1,3) = 0.2d0; S(1,4) = 0.1d0
  S(2,2) = 2.0d0; S(2,3) = 0.3d0; S(2,4) = 0.15d0
  S(3,3) = 4.0d0; S(3,4) = -2.0d0
  S(4,3) = 1.0d0; S(4,4) = 4.0d0
  P(1,1) = 1.0d0; P(1,2) = 0.1d0; P(1,3) = 0.05d0; P(1,4) = 0.02d0
  P(2,2) = 2.0d0; P(2,3) = 0.15d0; P(2,4) = 0.08d0
  P(3,3) = 1.0d0; P(3,4) = 0.0d0
  P(4,4) = 1.0d0
  SELEC = .FALSE.
  SELEC(2) = .TRUE.
  call DTGEVC('L', 'S', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('left selected eig2 4x4')
  call print_matrix('VL', VL, MAXN, N, M)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 8: N=1 trivial case
  ! ============================================================
  N = 1
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 5.0d0
  P(1,1) = 2.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('both all 1x1')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 9: HOWMNY='B' (backtransform) with right eigenvectors
  ! Start with identity VR, then backtransform
  ! ============================================================
  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1.0d0; S(1,2) = 0.5d0; S(1,3) = 0.2d0; S(1,4) = 0.1d0
  S(2,2) = 2.0d0; S(2,3) = 0.3d0; S(2,4) = 0.15d0
  S(3,3) = 4.0d0; S(3,4) = -2.0d0
  S(4,3) = 1.0d0; S(4,4) = 4.0d0
  P(1,1) = 1.0d0; P(1,2) = 0.1d0; P(1,3) = 0.05d0; P(1,4) = 0.02d0
  P(2,2) = 2.0d0; P(2,3) = 0.15d0; P(2,4) = 0.08d0
  P(3,3) = 1.0d0; P(3,4) = 0.0d0
  P(4,4) = 1.0d0
  ! Set VR to identity for backtransform
  do I = 1, N
    VR(I,I) = 1.0d0
  end do
  call DTGEVC('R', 'B', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('right backtransform 4x4')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 10: HOWMNY='B' (backtransform) with left eigenvectors
  ! ============================================================
  VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  do I = 1, N
    VL(I,I) = 1.0d0
  end do
  call DTGEVC('L', 'B', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('left backtransform 4x4')
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 11: 4x4 with complex pair at top (rows 1-2)
  ! Tests complex forward substitution in left eigenvectors
  ! ============================================================
  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  ! 2x2 complex block at top
  S(1,1) = 2.0d0; S(1,2) = -1.0d0
  S(2,1) = 3.0d0; S(2,2) = 2.0d0
  S(1,3) = 0.3d0; S(1,4) = 0.1d0
  S(2,3) = 0.2d0; S(2,4) = 0.15d0
  S(3,3) = 5.0d0; S(3,4) = 0.4d0
  S(4,4) = 7.0d0
  P(1,1) = 1.0d0; P(1,2) = 0.0d0; P(1,3) = 0.1d0; P(1,4) = 0.05d0
  P(2,2) = 1.0d0; P(2,3) = 0.08d0; P(2,4) = 0.04d0
  P(3,3) = 1.0d0; P(3,4) = 0.1d0
  P(4,4) = 1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('both all 4x4 cpx top')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 12: 5x5 with complex pair in middle
  ! ============================================================
  N = 5
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1.0d0; S(1,2) = 0.5d0; S(1,3) = 0.2d0; S(1,4) = 0.1d0; S(1,5) = 0.05d0
  S(2,2) = 3.0d0; S(2,3) = -1.5d0
  S(3,2) = 2.0d0; S(3,3) = 3.0d0
  S(2,4) = 0.3d0; S(2,5) = 0.15d0
  S(3,4) = 0.2d0; S(3,5) = 0.1d0
  S(4,4) = 6.0d0; S(4,5) = 0.4d0
  S(5,5) = 8.0d0
  P(1,1) = 1.0d0; P(1,2) = 0.1d0; P(1,3) = 0.05d0; P(1,4) = 0.02d0; P(1,5) = 0.01d0
  P(2,2) = 1.0d0; P(2,3) = 0.0d0; P(2,4) = 0.1d0; P(2,5) = 0.05d0
  P(3,3) = 1.0d0; P(3,4) = 0.08d0; P(3,5) = 0.04d0
  P(4,4) = 1.0d0; P(4,5) = 0.1d0
  P(5,5) = 1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('both all 5x5 cpx mid')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 13: Degenerate eigenvector case (near-zero S and P diagonal)
  ! ============================================================
  N = 3
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1.0d-320; S(1,2) = 0.5d0; S(1,3) = 0.2d0
  S(2,2) = 2.0d0; S(2,3) = 0.3d0
  S(3,3) = 3.0d0
  P(1,1) = 1.0d-320; P(1,2) = 0.1d0; P(1,3) = 0.05d0
  P(2,2) = 1.0d0; P(2,3) = 0.1d0
  P(3,3) = 1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('both all degenerate')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 14: SIDE='L', HOWMNY='S', select complex pair at top
  ! ============================================================
  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 2.0d0; S(1,2) = -1.0d0
  S(2,1) = 3.0d0; S(2,2) = 2.0d0
  S(1,3) = 0.3d0; S(1,4) = 0.1d0
  S(2,3) = 0.2d0; S(2,4) = 0.15d0
  S(3,3) = 5.0d0; S(3,4) = 0.4d0
  S(4,4) = 7.0d0
  P(1,1) = 1.0d0; P(1,2) = 0.0d0; P(1,3) = 0.1d0; P(1,4) = 0.05d0
  P(2,2) = 1.0d0; P(2,3) = 0.08d0; P(2,4) = 0.04d0
  P(3,3) = 1.0d0; P(3,4) = 0.1d0
  P(4,4) = 1.0d0
  SELEC = .FALSE.
  SELEC(1) = .TRUE.
  call DTGEVC('L', 'S', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('left sel cpx top 4x4')
  call print_matrix('VL', VL, MAXN, N, M)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Badly scaled pencils (SIDE='B', HOWMNY='A') whose eigenvector
  ! computation runs through DTGEVC's under/overflow scalings: the
  ! SAFMIN*|BCOEF| > BSCALE and LSA/LSB scalings, the XMAX bound of a
  ! complex pair's initial vector, and the BIGNUM*XSCALE overflow check
  ! of a 2x2 diagonal block of S. S and P are printed so the JS test
  ! runs on exactly these inputs.
  ! ============================================================
  N = 3
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1d+300
  S(1,2) = 1.0d0
  S(1,3) = 1.0d0
  S(2,2) = 2.0d0
  S(2,3) = 1.0d0
  S(3,3) = 1.5d+300
  P(1,1) = 1d-310
  P(2,2) = 1d-10
  P(3,3) = 1d-310
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: LSA/LSB scale bound with subnormal P diagonal, 3x3')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1d-306
  S(1,2) = 1.0d0
  S(2,2) = 0.0001d0
  S(2,4) = 1.0d0
  S(3,3) = 1.0d0
  S(3,4) = 1.0d0
  S(4,3) = -1.0d0
  S(4,4) = 1.0d0
  P(1,1) = 1d+290
  P(2,2) = 1.0d0
  P(3,3) = 1.0d0
  P(4,4) = 1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: left 2x2 block overflow check via ACOEFA*S column, 4x4')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1d+290
  S(2,2) = 1.0d0
  S(3,3) = 1.0d0
  S(3,4) = 1.0d0
  S(4,3) = -1.0d0
  S(4,4) = 1.0d0
  P(1,1) = 1d-306
  P(1,2) = 1.0d0
  P(2,2) = 0.0001d0
  P(2,4) = 1.0d0
  P(3,3) = 1.0d0
  P(4,4) = 1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: left 2x2 block overflow check via BCOEFA*P column, 4x4')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 5
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1.5d0
  S(1,2) = 0.25d0
  S(1,3) = 1.5d0
  S(1,4) = -0.5d0
  S(2,1) = -1.5d0
  S(2,2) = 1.5d0
  S(3,3) = 1.0d0
  S(4,4) = 0.75d0
  S(4,5) = 1.5d+305
  S(5,5) = 2.0d0
  P(1,1) = 1.0d0
  P(2,2) = 1.0d0
  P(2,4) = -1.5d0
  P(2,5) = 250.0d0
  P(3,3) = 1.0d0
  P(3,4) = -0.001d0
  P(4,4) = -5d+307
  P(5,5) = -1.5d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: SAFMIN*|BCOEF| > BSCALE and LSB scaling, 5x5')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 0.5d0
  S(1,2) = 2.0d0
  S(1,3) = 1.75d0
  S(1,4) = 7.5d-101
  S(2,1) = -0.25d0
  S(2,2) = 0.5d0
  S(2,3) = 1.5d-100
  S(3,3) = 0.75d0
  S(4,4) = 2.0d0
  P(1,1) = 0.25d0
  P(1,3) = -0.75d0
  P(1,4) = -1.5d+308
  P(2,2) = 1.25d0
  P(2,4) = 0.5d0
  P(3,3) = -0.5d0
  P(4,4) = 1.7500000000000002d-290
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: left complex pair BSCALE bound and XMAX, 4x4')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 3
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 0.75d0
  S(1,2) = 1.5d0
  S(2,1) = -1500.0d0
  S(2,2) = 0.75d0
  S(3,3) = 2.0d0
  P(1,1) = 0.5d0
  P(1,3) = 2d-300
  P(2,2) = 1250.0d0
  P(2,3) = -1d+307
  P(3,3) = 0.25d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: left complex pair XMAX, 3x3')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1.0d0
  S(1,2) = 1.75d+305
  S(2,2) = 1.001d0
  S(2,3) = 250.0d0
  S(2,4) = 5d+299
  S(3,3) = 2.5d-51
  S(3,4) = 2.0d0
  S(4,3) = -0.5d0
  S(4,4) = 5d-51
  P(1,1) = 1.0d0
  P(1,3) = -1500.0d0
  P(2,2) = 1.0d0
  P(3,3) = 0.75d0
  P(4,4) = 2.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: LSB scaling and left 2x2 block overflow check, 4x4')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1.25d0
  S(1,3) = -0.5d0
  S(1,4) = 0.75d0
  S(2,2) = 2d-100
  S(2,4) = 0.5d0
  S(3,3) = 1.5d-305
  S(3,4) = 1.5d-305
  S(4,3) = -1.5d-305
  S(4,4) = 3d-305
  P(1,1) = 2.5d-51
  P(2,2) = -1.0d0
  P(2,3) = 2.0d0
  P(3,3) = 1.0d0
  P(4,4) = 1.75d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: right overflow check bounded by ACOEFA, BCOEFA, 4x4')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 5
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 0.002d0
  S(1,3) = 1.2499999999999998d-307
  S(2,2) = 1.0d0
  S(2,5) = -2.0d0
  S(3,3) = -1.5d-300
  S(3,4) = 7.5d-301
  S(4,3) = -5d-301
  S(4,4) = -1.5d-300
  S(5,5) = -1.0d0
  P(1,1) = 7.5d-101
  P(1,2) = -2.0d0
  P(1,4) = 1.5d0
  P(1,5) = 0.75d0
  P(2,2) = 1.0d0
  P(2,5) = 1.0d0
  P(3,3) = 1.0d0
  P(3,5) = 1.0d0
  P(4,4) = 1.25d0
  P(5,5) = -1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: complex pair XMAX left and right, 5x5')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = -2d-150
  S(1,2) = -5d+289
  S(1,4) = 5d+289
  S(2,2) = 1.75d0
  S(2,3) = -1.5d0
  S(2,4) = 0.25d0
  S(3,3) = 2.0d0
  S(3,4) = 1d+300
  S(4,3) = -1.5d+308
  S(4,4) = 1.0d0
  P(1,1) = -7.500000000000001d-291
  P(1,2) = 1.25d+308
  P(1,3) = -0.75d0
  P(1,4) = 0.5d0
  P(2,2) = 1.25d-150
  P(2,3) = -2.0d0
  P(2,4) = 1.75d+305
  P(3,3) = 5d+149
  P(4,4) = 2.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: left 2x2 block overflow check via P column, 4x4')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 5
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 5d+289
  S(1,2) = 5d-301
  S(1,3) = -1.0d0
  S(1,4) = 1.0d0
  S(1,5) = -1.0d0
  S(2,2) = 1.0d0
  S(2,4) = -1.5d-307
  S(2,5) = -2.0d0
  S(3,3) = 7.500000000000001d+49
  S(3,4) = 0.25d0
  S(3,5) = 2d+150
  S(4,3) = -2.0d0
  S(4,4) = 3.7500000000000003d+49
  S(5,5) = -0.75d0
  P(1,1) = -5d+306
  P(1,2) = 1.25d+308
  P(1,3) = -7.499999999999999d+149
  P(1,4) = -2.0d0
  P(1,5) = 0.25d0
  P(2,2) = 1.0d0
  P(2,3) = -1d-100
  P(2,4) = 2.5d+49
  P(2,5) = -1.5000000000000001d+100
  P(3,3) = 1.0d0
  P(3,5) = 0.5d0
  P(4,4) = 0.5d0
  P(4,5) = 1.5d+305
  P(5,5) = 1d+50
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: right complex pair XMAX, real part, 5x5')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 2d+200
  S(1,2) = -5d+307
  S(2,2) = 5d-301
  S(2,4) = 0.25d0
  S(3,3) = 2d-50
  S(3,4) = 0.75d0
  S(4,3) = -5d-11
  S(4,4) = 4d-50
  P(1,1) = 1.0d0
  P(1,2) = -2.0d0
  P(2,2) = -1d+308
  P(2,3) = 1.7499999999999999d-307
  P(2,4) = -0.5d0
  P(3,3) = 1.0d0
  P(4,4) = 1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: right complex pair XMAX, imaginary part, 4x4')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 4
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 0.5d0
  S(1,2) = 1.5d0
  S(1,3) = 2.5d+306
  S(2,2) = -1d-200
  S(2,3) = 7.499999999999999d+104
  S(3,2) = -5d-201
  S(3,3) = -1d-200
  S(3,4) = 1.75d+300
  S(4,4) = -750.0d0
  P(1,1) = 1.75d0
  P(1,2) = 0.25d0
  P(1,3) = 2d+150
  P(1,4) = 0.5d0
  P(2,2) = 1d+50
  P(2,4) = 0.75d0
  P(3,3) = 2.5d-201
  P(3,4) = 1.5d0
  P(4,4) = 7.5d+304
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: right 2x2 block overflow check via S column, 4x4')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 5
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = -1.0d0
  S(1,2) = 2.0d0
  S(1,3) = -2.0d0
  S(1,4) = 1.25d-150
  S(1,5) = 0.25d0
  S(2,2) = 7.5d-308
  S(2,3) = 0.25d0
  S(2,4) = 2.0d0
  S(2,5) = 2.5d+199
  S(3,2) = -0.25d0
  S(3,3) = 7.5d-308
  S(3,4) = -1.5d0
  S(3,5) = 1.5d+305
  S(4,4) = 5d-11
  S(4,5) = 1.5d-10
  S(5,4) = -5d-11
  S(5,5) = 2.5d-11
  P(1,1) = -1d-100
  P(1,2) = 0.75d0
  P(1,3) = 2.5d+304
  P(1,4) = 1.25d0
  P(1,5) = -1.5d0
  P(2,2) = 1.0d0
  P(2,4) = 500.0d0
  P(2,5) = -2d-305
  P(3,3) = 1.0d0
  P(3,4) = -5d+307
  P(3,5) = 1.25d0
  P(4,4) = -2.0d0
  P(5,5) = -1.0d0
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: right 2x2 block overflow check via P column, 5x5')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! Complex pair whose DLAG2 coefficients have ACOEF ~ 1/SAFMIN and
  ! BCOEFA just below SAFMIN/ULP: SCALE = MAX( SCALE, (SAFMIN/ULP)/BCOEFA )
  ! binds (Fortran lines 639 and 977; S block 1e-300, P block 1e+300).
  N = 3
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1d-300
  S(1,2) = 1d-300
  S(1,3) = 1d-300
  S(2,1) = -1d-300
  S(2,2) = 1d-300
  S(2,3) = 1d-300
  S(3,3) = 1d-300
  P(1,1) = 1d+300
  P(1,3) = 1d+300
  P(2,2) = 1d+300
  P(2,3) = 1d+300
  P(3,3) = 1d+300
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: complex pair BCOEFA underflow scaling (top), 3x3')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  N = 3
  S = 0.0d0; P = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  S(1,1) = 1d-300
  S(1,2) = 1d-300
  S(1,3) = 1d-300
  S(2,2) = 1d-300
  S(2,3) = 1d-300
  S(3,2) = -1d-300
  S(3,3) = 1d-300
  P(1,1) = 1d+300
  P(1,2) = 1d+300
  P(1,3) = 1d+300
  P(2,2) = 1d+300
  P(3,3) = 1d+300
  call DTGEVC('B', 'A', SELEC, N, S, MAXN, P, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, INFO)
  call begin_test('scaled pencil: complex pair BCOEFA underflow scaling (bottom), 3x3')
  call print_matrix('S', S, MAXN, N, N)
  call print_matrix('P', P, MAXN, N, N)
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()
end program test_dtgevc
