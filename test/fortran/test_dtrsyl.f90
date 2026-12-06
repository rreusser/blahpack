program test_dtrsyl
  use test_utils
  implicit none

  integer, parameter :: LDA = 4
  double precision :: A(LDA,LDA), B(LDA,LDA), C(LDA,LDA), SCALE
  double precision :: Cpacked(16)
  integer :: INFO, i, j, idx
  ! Battery (ticket 0110): every TRANA x TRANB x ISGN over input families
  ! chosen to reach each block-size branch, the SMIN perturbation and the
  ! scaling of every block solve.
  integer :: iseed, ic, fam, ita, itb, isg, irep, pa, pb
  character :: cta, ctb

  ! Test 1: NN, M=2, N=2, scalar blocks
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 2.0d0
  A(2,2) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 1.0d0
  B(2,2) = 4.0d0
  C(1,1) = 5.0d0; C(1,2) = 6.0d0
  C(2,1) = 7.0d0; C(2,2) = 8.0d0
  call DTRSYL('N', 'N', 1, 2, 2, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NN basic 2x2')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 2: NN with isgn=-1
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 2.0d0
  A(2,2) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 1.0d0
  B(2,2) = 4.0d0
  C(1,1) = 5.0d0; C(1,2) = 6.0d0
  C(2,1) = 7.0d0; C(2,2) = 8.0d0
  call DTRSYL('N', 'N', -1, 2, 2, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NN isgn=-1')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 3: TN (transpose A)
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 2.0d0
  A(2,2) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 1.0d0
  B(2,2) = 4.0d0
  C(1,1) = 5.0d0; C(1,2) = 6.0d0
  C(2,1) = 7.0d0; C(2,2) = 8.0d0
  call DTRSYL('T', 'N', 1, 2, 2, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TN basic')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 4: TT (transpose both)
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 2.0d0
  A(2,2) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 1.0d0
  B(2,2) = 4.0d0
  C(1,1) = 5.0d0; C(1,2) = 6.0d0
  C(2,1) = 7.0d0; C(2,2) = 8.0d0
  call DTRSYL('T', 'T', 1, 2, 2, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TT basic')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 5: NT (transpose B)
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 2.0d0
  A(2,2) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 1.0d0
  B(2,2) = 4.0d0
  C(1,1) = 5.0d0; C(1,2) = 6.0d0
  C(2,1) = 7.0d0; C(2,2) = 8.0d0
  call DTRSYL('N', 'T', 1, 2, 2, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NT basic')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 6: M=0 quick return
  call DTRSYL('N', 'N', 1, 0, 2, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('M=0')
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 7: N=0 quick return
  call DTRSYL('N', 'N', 1, 2, 0, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('N=0')
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 8: 3x3 with 2x2 block (quasi-triangular A)
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0
  A(2,2) = 2.0d0; A(2,3) = 0.4d0
  A(3,2) = -0.5d0; A(3,3) = 2.0d0
  B(1,1) = 3.0d0; B(1,2) = 0.2d0; B(1,3) = 0.1d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0
  B(3,2) = -0.3d0; B(3,3) = 4.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0
  C(2,1) = 4.0d0; C(2,2) = 5.0d0; C(2,3) = 6.0d0
  C(3,1) = 7.0d0; C(3,2) = 8.0d0; C(3,3) = 9.0d0
  call DTRSYL('N', 'N', 1, 3, 3, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NN 3x3 quasi-tri')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 9: M=1, N=1
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 2.0d0
  B(1,1) = 3.0d0
  C(1,1) = 10.0d0
  call DTRSYL('N', 'N', 1, 1, 1, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('M=1 N=1')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 10: TN 3x3 quasi-triangular
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0
  A(2,2) = 2.0d0; A(2,3) = 0.4d0
  A(3,2) = -0.5d0; A(3,3) = 2.0d0
  B(1,1) = 3.0d0; B(1,2) = 0.2d0; B(1,3) = 0.1d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0
  B(3,2) = -0.3d0; B(3,3) = 4.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0
  C(2,1) = 4.0d0; C(2,2) = 5.0d0; C(2,3) = 6.0d0
  C(3,1) = 7.0d0; C(3,2) = 8.0d0; C(3,3) = 9.0d0
  call DTRSYL('T', 'N', 1, 3, 3, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TN 3x3 quasi-tri')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 11: TT 3x3 quasi-triangular
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0
  A(2,2) = 2.0d0; A(2,3) = 0.4d0
  A(3,2) = -0.5d0; A(3,3) = 2.0d0
  B(1,1) = 3.0d0; B(1,2) = 0.2d0; B(1,3) = 0.1d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0
  B(3,2) = -0.3d0; B(3,3) = 4.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0
  C(2,1) = 4.0d0; C(2,2) = 5.0d0; C(2,3) = 6.0d0
  C(3,1) = 7.0d0; C(3,2) = 8.0d0; C(3,3) = 9.0d0
  call DTRSYL('T', 'T', 1, 3, 3, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TT 3x3 quasi-tri')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 12: NT 3x3 quasi-triangular
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0
  A(2,2) = 2.0d0; A(2,3) = 0.4d0
  A(3,2) = -0.5d0; A(3,3) = 2.0d0
  B(1,1) = 3.0d0; B(1,2) = 0.2d0; B(1,3) = 0.1d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0
  B(3,2) = -0.3d0; B(3,3) = 4.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0
  C(2,1) = 4.0d0; C(2,2) = 5.0d0; C(2,3) = 6.0d0
  C(3,1) = 7.0d0; C(3,2) = 8.0d0; C(3,3) = 9.0d0
  call DTRSYL('N', 'T', 1, 3, 3, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NT 3x3 quasi-tri')
  call print_array('C', C, 16)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ======================================================================
  ! Tests 13-16: 4x4 with 2x2 blocks in BOTH A and B
  ! A has a 2x2 block at rows/cols 1-2: eigenvalues ~ 1 +/- 0.5i
  !   A = [ 1.0  0.5  0.3  0.1 ]
  !       [-0.5  1.0  0.2  0.05]
  !       [ 0    0    3.0  0.4 ]
  !       [ 0    0   -0.6  3.0 ]
  ! B has a 2x2 block at rows/cols 3-4: eigenvalues ~ 5 +/- 0.7i
  !   B = [ 2.0  0.1  0.2  0.05]
  !       [ 0    4.0  0.3  0.1 ]
  !       [ 0    0    5.0  0.7 ]
  !       [ 0    0   -0.7  5.0 ]
  ! C is 4x4 general. Print only the M*N=16 packed entries.
  ! ======================================================================

  ! Test 13: NN 4x4 quasi-tri both A and B
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0; A(1,4) = 0.1d0
  A(2,1) = -0.5d0; A(2,2) = 1.0d0; A(2,3) = 0.2d0; A(2,4) = 0.05d0
  A(3,3) = 3.0d0; A(3,4) = 0.4d0
  A(4,3) = -0.6d0; A(4,4) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 0.1d0; B(1,3) = 0.2d0; B(1,4) = 0.05d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0; B(2,4) = 0.1d0
  B(3,3) = 5.0d0; B(3,4) = 0.7d0
  B(4,3) = -0.7d0; B(4,4) = 5.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0; C(1,4) = 4.0d0
  C(2,1) = 5.0d0; C(2,2) = 6.0d0; C(2,3) = 7.0d0; C(2,4) = 8.0d0
  C(3,1) = 9.0d0; C(3,2) = 10.0d0; C(3,3) = 11.0d0; C(3,4) = 12.0d0
  C(4,1) = 13.0d0; C(4,2) = 14.0d0; C(4,3) = 15.0d0; C(4,4) = 16.0d0
  call DTRSYL('N', 'N', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NN 4x4 quasi-tri both')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 14: TN 4x4 quasi-tri both A and B
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0; A(1,4) = 0.1d0
  A(2,1) = -0.5d0; A(2,2) = 1.0d0; A(2,3) = 0.2d0; A(2,4) = 0.05d0
  A(3,3) = 3.0d0; A(3,4) = 0.4d0
  A(4,3) = -0.6d0; A(4,4) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 0.1d0; B(1,3) = 0.2d0; B(1,4) = 0.05d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0; B(2,4) = 0.1d0
  B(3,3) = 5.0d0; B(3,4) = 0.7d0
  B(4,3) = -0.7d0; B(4,4) = 5.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0; C(1,4) = 4.0d0
  C(2,1) = 5.0d0; C(2,2) = 6.0d0; C(2,3) = 7.0d0; C(2,4) = 8.0d0
  C(3,1) = 9.0d0; C(3,2) = 10.0d0; C(3,3) = 11.0d0; C(3,4) = 12.0d0
  C(4,1) = 13.0d0; C(4,2) = 14.0d0; C(4,3) = 15.0d0; C(4,4) = 16.0d0
  call DTRSYL('T', 'N', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TN 4x4 quasi-tri both')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 15: TT 4x4 quasi-tri both A and B
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0; A(1,4) = 0.1d0
  A(2,1) = -0.5d0; A(2,2) = 1.0d0; A(2,3) = 0.2d0; A(2,4) = 0.05d0
  A(3,3) = 3.0d0; A(3,4) = 0.4d0
  A(4,3) = -0.6d0; A(4,4) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 0.1d0; B(1,3) = 0.2d0; B(1,4) = 0.05d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0; B(2,4) = 0.1d0
  B(3,3) = 5.0d0; B(3,4) = 0.7d0
  B(4,3) = -0.7d0; B(4,4) = 5.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0; C(1,4) = 4.0d0
  C(2,1) = 5.0d0; C(2,2) = 6.0d0; C(2,3) = 7.0d0; C(2,4) = 8.0d0
  C(3,1) = 9.0d0; C(3,2) = 10.0d0; C(3,3) = 11.0d0; C(3,4) = 12.0d0
  C(4,1) = 13.0d0; C(4,2) = 14.0d0; C(4,3) = 15.0d0; C(4,4) = 16.0d0
  call DTRSYL('T', 'T', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TT 4x4 quasi-tri both')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 16: NT 4x4 quasi-tri both A and B
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0; A(1,4) = 0.1d0
  A(2,1) = -0.5d0; A(2,2) = 1.0d0; A(2,3) = 0.2d0; A(2,4) = 0.05d0
  A(3,3) = 3.0d0; A(3,4) = 0.4d0
  A(4,3) = -0.6d0; A(4,4) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 0.1d0; B(1,3) = 0.2d0; B(1,4) = 0.05d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0; B(2,4) = 0.1d0
  B(3,3) = 5.0d0; B(3,4) = 0.7d0
  B(4,3) = -0.7d0; B(4,4) = 5.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0; C(1,4) = 4.0d0
  C(2,1) = 5.0d0; C(2,2) = 6.0d0; C(2,3) = 7.0d0; C(2,4) = 8.0d0
  C(3,1) = 9.0d0; C(3,2) = 10.0d0; C(3,3) = 11.0d0; C(3,4) = 12.0d0
  C(4,1) = 13.0d0; C(4,2) = 14.0d0; C(4,3) = 15.0d0; C(4,4) = 16.0d0
  call DTRSYL('N', 'T', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NT 4x4 quasi-tri both')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 17: NN 4x4 quasi-tri both isgn=-1
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0; A(1,4) = 0.1d0
  A(2,1) = -0.5d0; A(2,2) = 1.0d0; A(2,3) = 0.2d0; A(2,4) = 0.05d0
  A(3,3) = 3.0d0; A(3,4) = 0.4d0
  A(4,3) = -0.6d0; A(4,4) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 0.1d0; B(1,3) = 0.2d0; B(1,4) = 0.05d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0; B(2,4) = 0.1d0
  B(3,3) = 5.0d0; B(3,4) = 0.7d0
  B(4,3) = -0.7d0; B(4,4) = 5.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0; C(1,4) = 4.0d0
  C(2,1) = 5.0d0; C(2,2) = 6.0d0; C(2,3) = 7.0d0; C(2,4) = 8.0d0
  C(3,1) = 9.0d0; C(3,2) = 10.0d0; C(3,3) = 11.0d0; C(3,4) = 12.0d0
  C(4,1) = 13.0d0; C(4,2) = 14.0d0; C(4,3) = 15.0d0; C(4,4) = 16.0d0
  call DTRSYL('N', 'N', -1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NN 4x4 quasi-tri both isgn=-1')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 18: TN 4x4 quasi-tri both isgn=-1
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0; A(1,4) = 0.1d0
  A(2,1) = -0.5d0; A(2,2) = 1.0d0; A(2,3) = 0.2d0; A(2,4) = 0.05d0
  A(3,3) = 3.0d0; A(3,4) = 0.4d0
  A(4,3) = -0.6d0; A(4,4) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 0.1d0; B(1,3) = 0.2d0; B(1,4) = 0.05d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0; B(2,4) = 0.1d0
  B(3,3) = 5.0d0; B(3,4) = 0.7d0
  B(4,3) = -0.7d0; B(4,4) = 5.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0; C(1,4) = 4.0d0
  C(2,1) = 5.0d0; C(2,2) = 6.0d0; C(2,3) = 7.0d0; C(2,4) = 8.0d0
  C(3,1) = 9.0d0; C(3,2) = 10.0d0; C(3,3) = 11.0d0; C(3,4) = 12.0d0
  C(4,1) = 13.0d0; C(4,2) = 14.0d0; C(4,3) = 15.0d0; C(4,4) = 16.0d0
  call DTRSYL('T', 'N', -1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TN 4x4 quasi-tri both isgn=-1')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 19: TT 4x4 quasi-tri both isgn=-1
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0; A(1,4) = 0.1d0
  A(2,1) = -0.5d0; A(2,2) = 1.0d0; A(2,3) = 0.2d0; A(2,4) = 0.05d0
  A(3,3) = 3.0d0; A(3,4) = 0.4d0
  A(4,3) = -0.6d0; A(4,4) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 0.1d0; B(1,3) = 0.2d0; B(1,4) = 0.05d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0; B(2,4) = 0.1d0
  B(3,3) = 5.0d0; B(3,4) = 0.7d0
  B(4,3) = -0.7d0; B(4,4) = 5.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0; C(1,4) = 4.0d0
  C(2,1) = 5.0d0; C(2,2) = 6.0d0; C(2,3) = 7.0d0; C(2,4) = 8.0d0
  C(3,1) = 9.0d0; C(3,2) = 10.0d0; C(3,3) = 11.0d0; C(3,4) = 12.0d0
  C(4,1) = 13.0d0; C(4,2) = 14.0d0; C(4,3) = 15.0d0; C(4,4) = 16.0d0
  call DTRSYL('T', 'T', -1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TT 4x4 quasi-tri both isgn=-1')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! Test 20: NT 4x4 quasi-tri both isgn=-1
  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1.0d0; A(1,2) = 0.5d0; A(1,3) = 0.3d0; A(1,4) = 0.1d0
  A(2,1) = -0.5d0; A(2,2) = 1.0d0; A(2,3) = 0.2d0; A(2,4) = 0.05d0
  A(3,3) = 3.0d0; A(3,4) = 0.4d0
  A(4,3) = -0.6d0; A(4,4) = 3.0d0
  B(1,1) = 2.0d0; B(1,2) = 0.1d0; B(1,3) = 0.2d0; B(1,4) = 0.05d0
  B(2,2) = 4.0d0; B(2,3) = 0.3d0; B(2,4) = 0.1d0
  B(3,3) = 5.0d0; B(3,4) = 0.7d0
  B(4,3) = -0.7d0; B(4,4) = 5.0d0
  C(1,1) = 1.0d0; C(1,2) = 2.0d0; C(1,3) = 3.0d0; C(1,4) = 4.0d0
  C(2,1) = 5.0d0; C(2,2) = 6.0d0; C(2,3) = 7.0d0; C(2,4) = 8.0d0
  C(3,1) = 9.0d0; C(3,2) = 10.0d0; C(3,3) = 11.0d0; C(3,4) = 12.0d0
  C(4,1) = 13.0d0; C(4,2) = 14.0d0; C(4,3) = 15.0d0; C(4,4) = 16.0d0
  call DTRSYL('N', 'T', -1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NT 4x4 quasi-tri both isgn=-1')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ======================================================================
  ! Overflow scaling (scaloc < 1): AS (1x1, 2x2, 1x1 blocks) and B scaled
  ! by 1e-3, C by 1e300, so every block pairing rescales.
  ! Near-singular: AN, BN with eigenvalues summing to zero (info = 1). C = 0:
  ! a nonzero RHS is amplified by 1/smin, so roundoff differences in DDOT
  ! would dominate the solution; perturbation detection does not depend on C.
  ! Non-standard 2x2 blocks with real eigenvalues are accepted by DTRSYL.
  ! ======================================================================

  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1d0*1.0d-3
  A(1,2) = 0.5d0*1.0d-3
  A(1,3) = 0.3d0*1.0d-3
  A(1,4) = 0.1d0*1.0d-3
  A(2,2) = 2d0*1.0d-3
  A(2,3) = 0.4d0*1.0d-3
  A(2,4) = 0.2d0*1.0d-3
  A(3,2) = -0.6d0*1.0d-3
  A(3,3) = 2d0*1.0d-3
  A(3,4) = 0.3d0*1.0d-3
  A(4,4) = 3d0*1.0d-3
  B(1,1) = 2d0*1.0d-3
  B(1,2) = 0.1d0*1.0d-3
  B(1,3) = 0.2d0*1.0d-3
  B(1,4) = 0.05d0*1.0d-3
  B(2,2) = 4d0*1.0d-3
  B(2,3) = 0.3d0*1.0d-3
  B(2,4) = 0.1d0*1.0d-3
  B(3,3) = 5d0*1.0d-3
  B(3,4) = 0.7d0*1.0d-3
  B(4,3) = -0.7d0*1.0d-3
  B(4,4) = 5d0*1.0d-3
  C(1,1) = 1d0*1.0d300
  C(1,2) = 2d0*1.0d300
  C(1,3) = 3d0*1.0d300
  C(1,4) = 4d0*1.0d300
  C(2,1) = 5d0*1.0d300
  C(2,2) = 6d0*1.0d300
  C(2,3) = 7d0*1.0d300
  C(2,4) = 8d0*1.0d300
  C(3,1) = 9d0*1.0d300
  C(3,2) = 10d0*1.0d300
  C(3,3) = 11d0*1.0d300
  C(3,4) = 12d0*1.0d300
  C(4,1) = 13d0*1.0d300
  C(4,2) = 14d0*1.0d300
  C(4,3) = 15d0*1.0d300
  C(4,4) = 16d0*1.0d300
  call DTRSYL('N', 'N', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NN 4x4 scaled')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,2) = 1d0
  A(1,3) = 0.3d0
  A(1,4) = 0.1d0
  A(2,2) = 1d0
  A(2,3) = 1d0
  A(2,4) = 0.2d0
  A(3,2) = 1d0
  A(3,3) = 1d0
  A(3,4) = 0.4d0
  A(4,4) = 3d0
  B(1,1) = 1d0
  B(1,2) = 1d0
  B(1,3) = 0.2d0
  B(1,4) = 0.1d0
  B(2,1) = 1d0
  B(2,2) = 1d0
  B(2,3) = 0.3d0
  B(2,4) = 0.2d0
  B(3,3) = -2d0
  B(3,4) = 0.5d0
  B(4,4) = -3d0
  call DTRSYL('N', 'N', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NN 4x4 near-singular')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1d0*1.0d-3
  A(1,2) = 0.5d0*1.0d-3
  A(1,3) = 0.3d0*1.0d-3
  A(1,4) = 0.1d0*1.0d-3
  A(2,2) = 2d0*1.0d-3
  A(2,3) = 0.4d0*1.0d-3
  A(2,4) = 0.2d0*1.0d-3
  A(3,2) = -0.6d0*1.0d-3
  A(3,3) = 2d0*1.0d-3
  A(3,4) = 0.3d0*1.0d-3
  A(4,4) = 3d0*1.0d-3
  B(1,1) = 2d0*1.0d-3
  B(1,2) = 0.1d0*1.0d-3
  B(1,3) = 0.2d0*1.0d-3
  B(1,4) = 0.05d0*1.0d-3
  B(2,2) = 4d0*1.0d-3
  B(2,3) = 0.3d0*1.0d-3
  B(2,4) = 0.1d0*1.0d-3
  B(3,3) = 5d0*1.0d-3
  B(3,4) = 0.7d0*1.0d-3
  B(4,3) = -0.7d0*1.0d-3
  B(4,4) = 5d0*1.0d-3
  C(1,1) = 1d0*1.0d300
  C(1,2) = 2d0*1.0d300
  C(1,3) = 3d0*1.0d300
  C(1,4) = 4d0*1.0d300
  C(2,1) = 5d0*1.0d300
  C(2,2) = 6d0*1.0d300
  C(2,3) = 7d0*1.0d300
  C(2,4) = 8d0*1.0d300
  C(3,1) = 9d0*1.0d300
  C(3,2) = 10d0*1.0d300
  C(3,3) = 11d0*1.0d300
  C(3,4) = 12d0*1.0d300
  C(4,1) = 13d0*1.0d300
  C(4,2) = 14d0*1.0d300
  C(4,3) = 15d0*1.0d300
  C(4,4) = 16d0*1.0d300
  call DTRSYL('T', 'N', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TN 4x4 scaled')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,2) = 1d0
  A(1,3) = 0.3d0
  A(1,4) = 0.1d0
  A(2,2) = 1d0
  A(2,3) = 1d0
  A(2,4) = 0.2d0
  A(3,2) = 1d0
  A(3,3) = 1d0
  A(3,4) = 0.4d0
  A(4,4) = 3d0
  B(1,1) = 1d0
  B(1,2) = 1d0
  B(1,3) = 0.2d0
  B(1,4) = 0.1d0
  B(2,1) = 1d0
  B(2,2) = 1d0
  B(2,3) = 0.3d0
  B(2,4) = 0.2d0
  B(3,3) = -2d0
  B(3,4) = 0.5d0
  B(4,4) = -3d0
  call DTRSYL('T', 'N', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TN 4x4 near-singular')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1d0*1.0d-3
  A(1,2) = 0.5d0*1.0d-3
  A(1,3) = 0.3d0*1.0d-3
  A(1,4) = 0.1d0*1.0d-3
  A(2,2) = 2d0*1.0d-3
  A(2,3) = 0.4d0*1.0d-3
  A(2,4) = 0.2d0*1.0d-3
  A(3,2) = -0.6d0*1.0d-3
  A(3,3) = 2d0*1.0d-3
  A(3,4) = 0.3d0*1.0d-3
  A(4,4) = 3d0*1.0d-3
  B(1,1) = 2d0*1.0d-3
  B(1,2) = 0.1d0*1.0d-3
  B(1,3) = 0.2d0*1.0d-3
  B(1,4) = 0.05d0*1.0d-3
  B(2,2) = 4d0*1.0d-3
  B(2,3) = 0.3d0*1.0d-3
  B(2,4) = 0.1d0*1.0d-3
  B(3,3) = 5d0*1.0d-3
  B(3,4) = 0.7d0*1.0d-3
  B(4,3) = -0.7d0*1.0d-3
  B(4,4) = 5d0*1.0d-3
  C(1,1) = 1d0*1.0d300
  C(1,2) = 2d0*1.0d300
  C(1,3) = 3d0*1.0d300
  C(1,4) = 4d0*1.0d300
  C(2,1) = 5d0*1.0d300
  C(2,2) = 6d0*1.0d300
  C(2,3) = 7d0*1.0d300
  C(2,4) = 8d0*1.0d300
  C(3,1) = 9d0*1.0d300
  C(3,2) = 10d0*1.0d300
  C(3,3) = 11d0*1.0d300
  C(3,4) = 12d0*1.0d300
  C(4,1) = 13d0*1.0d300
  C(4,2) = 14d0*1.0d300
  C(4,3) = 15d0*1.0d300
  C(4,4) = 16d0*1.0d300
  call DTRSYL('T', 'T', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TT 4x4 scaled')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,2) = 1d0
  A(1,3) = 0.3d0
  A(1,4) = 0.1d0
  A(2,2) = 1d0
  A(2,3) = 1d0
  A(2,4) = 0.2d0
  A(3,2) = 1d0
  A(3,3) = 1d0
  A(3,4) = 0.4d0
  A(4,4) = 3d0
  B(1,1) = 1d0
  B(1,2) = 1d0
  B(1,3) = 0.2d0
  B(1,4) = 0.1d0
  B(2,1) = 1d0
  B(2,2) = 1d0
  B(2,3) = 0.3d0
  B(2,4) = 0.2d0
  B(3,3) = -2d0
  B(3,4) = 0.5d0
  B(4,4) = -3d0
  call DTRSYL('T', 'T', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('TT 4x4 near-singular')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,1) = 1d0*1.0d-3
  A(1,2) = 0.5d0*1.0d-3
  A(1,3) = 0.3d0*1.0d-3
  A(1,4) = 0.1d0*1.0d-3
  A(2,2) = 2d0*1.0d-3
  A(2,3) = 0.4d0*1.0d-3
  A(2,4) = 0.2d0*1.0d-3
  A(3,2) = -0.6d0*1.0d-3
  A(3,3) = 2d0*1.0d-3
  A(3,4) = 0.3d0*1.0d-3
  A(4,4) = 3d0*1.0d-3
  B(1,1) = 2d0*1.0d-3
  B(1,2) = 0.1d0*1.0d-3
  B(1,3) = 0.2d0*1.0d-3
  B(1,4) = 0.05d0*1.0d-3
  B(2,2) = 4d0*1.0d-3
  B(2,3) = 0.3d0*1.0d-3
  B(2,4) = 0.1d0*1.0d-3
  B(3,3) = 5d0*1.0d-3
  B(3,4) = 0.7d0*1.0d-3
  B(4,3) = -0.7d0*1.0d-3
  B(4,4) = 5d0*1.0d-3
  C(1,1) = 1d0*1.0d300
  C(1,2) = 2d0*1.0d300
  C(1,3) = 3d0*1.0d300
  C(1,4) = 4d0*1.0d300
  C(2,1) = 5d0*1.0d300
  C(2,2) = 6d0*1.0d300
  C(2,3) = 7d0*1.0d300
  C(2,4) = 8d0*1.0d300
  C(3,1) = 9d0*1.0d300
  C(3,2) = 10d0*1.0d300
  C(3,3) = 11d0*1.0d300
  C(3,4) = 12d0*1.0d300
  C(4,1) = 13d0*1.0d300
  C(4,2) = 14d0*1.0d300
  C(4,3) = 15d0*1.0d300
  C(4,4) = 16d0*1.0d300
  call DTRSYL('N', 'T', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NT 4x4 scaled')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  A = 0.0d0; B = 0.0d0; C = 0.0d0
  A(1,2) = 1d0
  A(1,3) = 0.3d0
  A(1,4) = 0.1d0
  A(2,2) = 1d0
  A(2,3) = 1d0
  A(2,4) = 0.2d0
  A(3,2) = 1d0
  A(3,3) = 1d0
  A(3,4) = 0.4d0
  A(4,4) = 3d0
  B(1,1) = 1d0
  B(1,2) = 1d0
  B(1,3) = 0.2d0
  B(1,4) = 0.1d0
  B(2,1) = 1d0
  B(2,2) = 1d0
  B(2,3) = 0.3d0
  B(2,4) = 0.2d0
  B(3,3) = -2d0
  B(3,4) = 0.5d0
  B(4,4) = -3d0
  call DTRSYL('N', 'T', 1, 4, 4, A, 4, B, 4, C, 4, SCALE, INFO)
  call begin_test('NT 4x4 near-singular')
  call print_matrix('C', C, LDA, 4, 4)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()


  ! ========================================================================
  ! Battery (ticket 0110): A (M x M) and B (N x N) in real Schur form, with
  ! 1x1 blocks and standardized 2x2 blocks (equal diagonal, off-diagonals of
  ! opposite sign, as DLANV2 makes them). Block patterns (PA for A, PB for
  ! B): 1 all 1x1; 2 a 2x2 block first; 3 a 2x2 block in the middle; 4 a
  ! 2x2 block last; 5 2x2 blocks first and last. Families: 1 well
  ! conditioned; 2 B's diagonal blocks copied from A's, times -ISGN (common
  ! eigenvalues: SMIN perturbation, INFO = 1), exactly (odd REP) or to a
  ! relative 1e-14 (even REP); 3 small diagonals and a right-hand side near
  ! 1e298 (every block solve rescales, SCALE < 1); 4 every entry of A and B
  ! near 1e-298 (SMIN = SMLNUM); 5 log-uniform magnitudes over 1e-60..1e60;
  ! 6 large off-diagonals (growth); 7 small diagonals and a log-uniform
  ! right-hand side over the whole range; 8 smaller diagonals and a
  ! right-hand side near 1e300..1e307 (the first block solve rescales,
  ! including a 2x2-by-1x1 DLALN2 solve when that block comes first, whose
  ! threshold is near 1e307). Inputs are printed with the
  ! outputs (A, B, C packed column-major, LDA = M, LDB = N, LDC = M).
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 8
    do ita = 1, 2
      do itb = 1, 2
        do isg = 1, 2
          cta = 'N'; if (ita == 2) cta = 'T'
          ctb = 'N'; if (itb == 2) ctb = 'T'
          do irep = 1, 5
            pa = irep
            pb = 1 + mod(irep + fam + ita + 2 * itb + isg, 5)
            call run_case(fam, irep, cta, ctb, 3 - 2 * isg, pa, pb)
          end do
        end do
      end do
    end do
  end do

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant from the code. Tags give base.js line, occurrence, mutant.
  ! M = N = 1 (every TRANA x TRANB), at the thresholds of the 1x1 solve:
  ! da11-le-smin: A + B = 2^-52 = SMIN exactly (EPS * max|A|), perturbed
  ! (INFO = 1) only by `DA11 <= SMIN`; da11-lt-one: DA11 = 1 with C = 1e300
  ! above BIGNUM = 2^970, not rescaled only because `DA11 < ONE` fails;
  ! db-gt-bignum: DA11 = 0.5 and C = 2^969 = BIGNUM * DA11 exactly, not
  ! rescaled only because `DB > BIGNUM*DA11` is strict.
  call run_given('da11-le-smin', 'N', 'N', 1, 1, 1, &
    (/ 1.0d0 /), (/ -0.99999999999999978d0 /), (/ 0.75d0 /))
  call run_given('da11-lt-one', 'N', 'N', 1, 1, 1, &
    (/ 1.0d0 /), (/ 0.0d0 /), (/ 1.0d+300 /))
  call run_given('db-gt-bignum', 'N', 'N', 1, 1, 1, &
    (/ 0.5d0 /), (/ 0.0d0 /), (/ 4.9896007738368d+291 /))
  call run_given('da11-le-smin', 'N', 'T', 1, 1, 1, &
    (/ 1.0d0 /), (/ -0.99999999999999978d0 /), (/ 0.75d0 /))
  call run_given('da11-lt-one', 'N', 'T', 1, 1, 1, &
    (/ 1.0d0 /), (/ 0.0d0 /), (/ 1.0d+300 /))
  call run_given('db-gt-bignum', 'N', 'T', 1, 1, 1, &
    (/ 0.5d0 /), (/ 0.0d0 /), (/ 4.9896007738368d+291 /))
  call run_given('da11-le-smin', 'T', 'N', 1, 1, 1, &
    (/ 1.0d0 /), (/ -0.99999999999999978d0 /), (/ 0.75d0 /))
  call run_given('da11-lt-one', 'T', 'N', 1, 1, 1, &
    (/ 1.0d0 /), (/ 0.0d0 /), (/ 1.0d+300 /))
  call run_given('db-gt-bignum', 'T', 'N', 1, 1, 1, &
    (/ 0.5d0 /), (/ 0.0d0 /), (/ 4.9896007738368d+291 /))
  call run_given('da11-le-smin', 'T', 'T', 1, 1, 1, &
    (/ 1.0d0 /), (/ -0.99999999999999978d0 /), (/ 0.75d0 /))
  call run_given('da11-lt-one', 'T', 'T', 1, 1, 1, &
    (/ 1.0d0 /), (/ 0.0d0 /), (/ 1.0d+300 /))
  call run_given('db-gt-bignum', 'T', 'T', 1, 1, 1, &
    (/ 0.5d0 /), (/ 0.0d0 /), (/ 4.9896007738368d+291 /))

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

  double precision function dval(f)
    ! A diagonal entry (also the magnitude of a 2x2 block's off-diagonals).
    integer, intent(in) :: f
    select case (f)
    case (3)
      dval = sgnrand(-3.0d0, 0.0d0)
    case (4)
      dval = sgnrand(-300.0d0, -295.0d0)
    case (5)
      dval = sgnrand(-60.0d0, 60.0d0)
    case (7)
      dval = sgnrand(-5.0d0, 0.0d0)
    case (8)
      dval = sgnrand(-6.0d0, -2.0d0)
    case default
      dval = sign(1.0d0 + urand(), urand() - 0.5d0)
    end select
  end function

  double precision function oval(f)
    ! An entry above the diagonal blocks.
    integer, intent(in) :: f
    select case (f)
    case (4)
      oval = sgnrand(-300.0d0, -295.0d0)
    case (5)
      oval = sgnrand(-60.0d0, 60.0d0)
    case (6)
      oval = sgnrand(3.0d0, 8.0d0)
    case default
      oval = 2.0d0 * urand() - 1.0d0
    end select
  end function

  double precision function cval(f)
    ! A right-hand-side entry.
    integer, intent(in) :: f
    select case (f)
    case (3)
      cval = sgnrand(295.0d0, 298.0d0)
    case (5)
      cval = sgnrand(-60.0d0, 60.0d0)
    case (7)
      cval = sgnrand(-300.0d0, 300.0d0)
    case (8)
      cval = sgnrand(300.0d0, 307.0d0)
    case default
      cval = 2.0d0 * urand() - 1.0d0
    end select
  end function

  integer function pick_n(pat)
    ! A random order that has room for the block pattern.
    integer, intent(in) :: pat
    integer, parameter :: nmin(5) = (/ 1, 2, 3, 3, 4 /)
    pick_n = nmin(pat) + int(urand() * dble(7 - nmin(pat)))
    if (pick_n > 6) pick_n = 6
  end function

  subroutine starts(pat, n, blk)
    ! blk(i) = 2 where a 2x2 block starts, 1 where a 1x1 block is, 0 inside
    ! a 2x2 block.
    integer, intent(in) :: pat, n
    integer, intent(out) :: blk(6)
    integer :: i
    blk = 1
    select case (pat)
    case (2)
      blk(1) = 2; blk(2) = 0
    case (3)
      i = max(2, n / 2)
      if (i + 1 > n) i = n - 1
      blk(i) = 2; blk(i + 1) = 0
    case (4)
      blk(n - 1) = 2; blk(n) = 0
    case (5)
      blk(1) = 2; blk(2) = 0
      blk(n - 1) = 2; blk(n) = 0
    end select
  end subroutine

  subroutine gen_quasi(f, n, pat, t, blk)
    integer, intent(in) :: f, n, pat
    double precision, intent(out) :: t(6, 6)
    integer, intent(out) :: blk(6)
    integer :: i, j
    double precision :: bb
    t = 0.0d0
    call starts(pat, n, blk)
    do j = 1, n
      do i = 1, j - 1
        t(i, j) = oval(f)
      end do
    end do
    do i = 1, n
      if (blk(i) == 1) then
        t(i, i) = dval(f)
      else if (blk(i) == 2) then
        t(i, i) = dval(f)
        t(i + 1, i + 1) = t(i, i)
        t(i, i + 1) = dval(f)
        bb = dval(f)
        t(i + 1, i) = -sign(bb, t(i, i + 1))
      end if
    end do
  end subroutine

  subroutine run_case(f, rep, cta, ctb, isgn, pa, pb)
    integer, intent(in) :: f, rep, isgn, pa, pb
    character, intent(in) :: cta, ctb
    double precision :: a(6, 6), b(6, 6), c(6, 6), pert
    integer :: blka(6), blkb(6), m, n, i, j, k, ka
    character(len=64) :: nm
    m = pick_n(pa)
    n = pick_n(pb)
    call gen_quasi(f, m, pa, a, blka)
    call gen_quasi(f, n, pb, b, blkb)
    if (f == 2) then
      ! Copy A's diagonal blocks of the same size into B, times -ISGN, so
      ! that A and -ISGN*B share eigenvalues.
      pert = 0.0d0
      if (mod(rep, 2) == 0) pert = 1.0d-14 * urand()
      ka = 0
      do j = 1, n
        if (blkb(j) == 0) cycle
        do k = 1, m
          i = 1 + mod(ka + k - 1, m)
          if (blka(i) == blkb(j)) exit
        end do
        if (blka(i) /= blkb(j)) cycle
        ka = i
        b(j, j) = -isgn * a(i, i) * (1.0d0 + pert)
        if (blkb(j) == 2) then
          b(j + 1, j + 1) = b(j, j)
          b(j, j + 1) = -isgn * a(i, i + 1)
          b(j + 1, j) = -isgn * a(i + 1, i)
        end if
      end do
    end if
    c = 0.0d0
    do j = 1, n
      do i = 1, m
        c(i, j) = cval(f)
      end do
    end do
    write(nm, '(A,I0,A,I0,A,I0,I0,A,A,A,I0)') '_f', f, 'r', rep, '_p', pa, pb, '_', cta, ctb, isgn
    call finish(nm, cta, ctb, isgn, m, n, a, b, c)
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

  subroutine finish(tag, cta, ctb, isgn, m, n, a, b, c0)
    ! Pack A, B and C (leading dimensions M, N, M), solve, print.
    character(*), intent(in) :: tag
    integer, intent(in) :: isgn, m, n
    character, intent(in) :: cta, ctb
    double precision, intent(in) :: a(6, 6), b(6, 6), c0(6, 6)
    double precision :: ap(36), bp(36), cp0(36), cp(36), sc
    integer :: i, j, inf
    character(len=80) :: nm
    do j = 1, m
      do i = 1, m
        ap(i + (j - 1) * m) = a(i, j)
      end do
    end do
    do j = 1, n
      do i = 1, n
        bp(i + (j - 1) * n) = b(i, j)
      end do
      do i = 1, m
        cp0(i + (j - 1) * m) = c0(i, j)
      end do
    end do
    cp = cp0
    sc = -1.0d0
    call dtrsyl(cta, ctb, isgn, m, n, ap, m, bp, n, cp, m, sc, inf)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('trana', cta)
    call print_char('tranb', ctb)
    call print_int('isgn', isgn)
    call print_int('M', m)
    call print_int('N', n)
    call print_vals('A', ap, m * m)
    call print_vals('B', bp, n * n)
    call print_vals('C0', cp0, m * n)
    call print_vals('C', cp, m * n)
    call print_scalar('scale', sc)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cta, ctb, isgn, m, n, av, bv, cv)
    ! A case found by mutating base.js (ticket 0110): A, B and C column-major
    ! (M*M, N*N, M*N).
    character(*), intent(in) :: tag
    integer, intent(in) :: isgn, m, n
    character, intent(in) :: cta, ctb
    double precision, intent(in) :: av(*), bv(*), cv(*)
    double precision :: a(6, 6), b(6, 6), c(6, 6)
    integer :: i, j
    a = 0.0d0
    b = 0.0d0
    c = 0.0d0
    do j = 1, m
      do i = 1, m
        a(i, j) = av(i + (j - 1) * m)
      end do
    end do
    do j = 1, n
      do i = 1, n
        b(i, j) = bv(i + (j - 1) * n)
      end do
      do i = 1, m
        c(i, j) = cv(i + (j - 1) * m)
      end do
    end do
    call finish('_' // tag // '_' // cta // ctb, cta, ctb, isgn, m, n, a, b, c)
  end subroutine

end program
