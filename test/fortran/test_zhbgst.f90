program test_zhbgst
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  ! Signed-zero case (ticket 0152).
  double precision :: nz, szre
  integer :: szrow, szlo, szhi, szk, szb
  character(len=16) :: sznm
  ! Battery (ticket 0110): every UPLO x VECT over (N, KA, KB) chosen to reach
  ! both phases, the KA1/KB1 boundaries and the X updates.
  integer :: iseed, ic, iu, iv, ik, ir, nb, kab, kbb
  character :: cu, cv
  double precision :: qnan
  integer, parameter :: ncases = 22
  integer, parameter :: cn(ncases) = (/ 1, 2, 2, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 9, 10, 11, 12, 13, 14, 16, 3, 6 /)
  integer, parameter :: cka(ncases) = (/ 0, 1, 1, 2, 1, 3, 2, 4, 2, 3, 2, 5, 3, 4, 6, 3, 2, 8, 4, 5, 6, 9 /)
  integer, parameter :: ckb(ncases) = (/ 0, 0, 1, 2, 1, 1, 1, 4, 0, 3, 2, 2, 2, 1, 4, 3, 1, 8, 3, 2, 4, 3 /)

  integer :: INFO, N, KA, KB, LDAB, LDBB, LDX, I, J

  ! Max sizes for our tests
  complex*16 :: AB(200), BB(200), X(400), WORK(100)
  complex*16 :: AB_save(200)
  double precision :: AB_r(400), BB_r(400), X_r(800), WORK_r(200)
  double precision :: AB_save_r(400)
  equivalence (AB, AB_r)
  equivalence (BB, BB_r)
  equivalence (X, X_r)
  equivalence (WORK, WORK_r)
  equivalence (AB_save, AB_save_r)
  double precision :: RWORK(100)

  ! =====================================================================
  ! Test 1: UPLO='U', N=5, KA=2, KB=1, VECT='N'
  ! =====================================================================
  N = 5; KA = 2; KB = 1; LDAB = 3; LDBB = 2; LDX = 1
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  AB(3)=(10,0);AB(6)=(8,0);AB(9)=(6,0);AB(12)=(9,0);AB(15)=(7,0)
  AB(5)=(1,1);AB(8)=(2,-1);AB(11)=(1.5d0,0.5d0);AB(14)=(1,-1)
  AB(7)=(0.5d0,-0.5d0);AB(10)=(0.3d0,0.2d0);AB(13)=(0.4d0,-0.1d0)

  BB(2)=(4,0);BB(4)=(5,0);BB(6)=(3,0);BB(8)=(6,0);BB(10)=(4,0)
  BB(3)=(0.2d0,0.1d0);BB(5)=(0.3d0,-0.1d0);BB(7)=(0.1d0,0.2d0);BB(9)=(0.2d0,-0.1d0)

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('N', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n5_ka2_kb1_none')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call end_test()

  ! =====================================================================
  ! Test 2: UPLO='L', N=5, KA=2, KB=1, VECT='N'
  ! =====================================================================
  N = 5; KA = 2; KB = 1; LDAB = 3; LDBB = 2; LDX = 1
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  AB(1)=(10,0);AB(4)=(8,0);AB(7)=(6,0);AB(10)=(9,0);AB(13)=(7,0)
  AB(2)=(1,-1);AB(5)=(2,1);AB(8)=(1.5d0,-0.5d0);AB(11)=(1,1)
  AB(3)=(0.5d0,0.5d0);AB(6)=(0.3d0,-0.2d0);AB(9)=(0.4d0,0.1d0)

  BB(1)=(4,0);BB(3)=(5,0);BB(5)=(3,0);BB(7)=(6,0);BB(9)=(4,0)
  BB(2)=(0.2d0,-0.1d0);BB(4)=(0.3d0,0.1d0);BB(6)=(0.1d0,-0.2d0);BB(8)=(0.2d0,0.1d0)

  call ZPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('N', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('lower_n5_ka2_kb1_none')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call end_test()

  ! =====================================================================
  ! Test 3: UPLO='U', N=5, KA=2, KB=1, VECT='V'
  ! =====================================================================
  N = 5; KA = 2; KB = 1; LDAB = 3; LDBB = 2; LDX = 5
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  AB(3)=(10,0);AB(6)=(8,0);AB(9)=(6,0);AB(12)=(9,0);AB(15)=(7,0)
  AB(5)=(1,1);AB(8)=(2,-1);AB(11)=(1.5d0,0.5d0);AB(14)=(1,-1)
  AB(7)=(0.5d0,-0.5d0);AB(10)=(0.3d0,0.2d0);AB(13)=(0.4d0,-0.1d0)

  BB(2)=(4,0);BB(4)=(5,0);BB(6)=(3,0);BB(8)=(6,0);BB(10)=(4,0)
  BB(3)=(0.2d0,0.1d0);BB(5)=(0.3d0,-0.1d0);BB(7)=(0.1d0,0.2d0);BB(9)=(0.2d0,-0.1d0)

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n5_ka2_kb1_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 4: UPLO='L', N=5, KA=2, KB=1, VECT='V'
  ! =====================================================================
  N = 5; KA = 2; KB = 1; LDAB = 3; LDBB = 2; LDX = 5
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  AB(1)=(10,0);AB(4)=(8,0);AB(7)=(6,0);AB(10)=(9,0);AB(13)=(7,0)
  AB(2)=(1,-1);AB(5)=(2,1);AB(8)=(1.5d0,-0.5d0);AB(11)=(1,1)
  AB(3)=(0.5d0,0.5d0);AB(6)=(0.3d0,-0.2d0);AB(9)=(0.4d0,0.1d0)

  BB(1)=(4,0);BB(3)=(5,0);BB(5)=(3,0);BB(7)=(6,0);BB(9)=(4,0)
  BB(2)=(0.2d0,-0.1d0);BB(4)=(0.3d0,0.1d0);BB(6)=(0.1d0,-0.2d0);BB(8)=(0.2d0,0.1d0)

  call ZPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('lower_n5_ka2_kb1_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 5: N=0 quick return
  ! =====================================================================
  call ZHBGST('N', 'U', 0, 1, 0, AB, 2, BB, 1, X, 1, WORK, RWORK, INFO)
  call begin_test('n_zero')
  call print_int('info', INFO)
  call end_test()

  ! =====================================================================
  ! Test 6: KA=KB=1, N=4
  ! =====================================================================
  N = 4; KA = 1; KB = 1; LDAB = 2; LDBB = 2; LDX = 1
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  AB(2)=(5,0);AB(4)=(6,0);AB(6)=(7,0);AB(8)=(8,0)
  AB(3)=(1,0.5d0);AB(5)=(0.5d0,-1);AB(7)=(1,1)

  BB(2)=(3,0);BB(4)=(4,0);BB(6)=(5,0);BB(8)=(3,0)
  BB(3)=(0.1d0,0.2d0);BB(5)=(0.2d0,-0.1d0);BB(7)=(0.1d0,0.1d0)

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('N', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n4_ka1_kb1')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call end_test()

  ! =====================================================================
  ! Test 7: KA=0, KB=0 (diagonal)
  ! =====================================================================
  N = 3; KA = 0; KB = 0; LDAB = 1; LDBB = 1; LDX = 1
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  AB(1)=(5,0);AB(2)=(6,0);AB(3)=(7,0)
  BB(1)=(2,0);BB(2)=(3,0);BB(3)=(4,0)

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('N', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n3_ka0_kb0')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call end_test()

  ! =====================================================================
  ! Test 8: Larger - UPLO='U', N=8, KA=3, KB=2, VECT='V'
  ! =====================================================================
  N = 8; KA = 3; KB = 2; LDAB = 4; LDBB = 3; LDX = 8
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(4 + (I-1)*LDAB) = dcmplx(dble(10+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(3 + I*LDAB) = dcmplx(0.5d0*dble(I), 0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(2 + (I+1)*LDAB) = dcmplx(0.2d0*dble(I), -0.1d0*dble(mod(I,2)))
  end do
  do I = 1, N-3
    AB(1 + (I+2)*LDAB) = dcmplx(0.1d0*dble(I), 0.05d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(3 + (I-1)*LDBB) = dcmplx(dble(5+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + I*LDBB) = dcmplx(0.1d0*dble(I), 0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(1 + (I+1)*LDBB) = dcmplx(0.05d0*dble(I), 0.02d0*dble(mod(I,3)-1))
  end do

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n8_ka3_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 9: Larger - UPLO='L', N=8, KA=3, KB=2, VECT='V'
  ! =====================================================================
  N = 8; KA = 3; KB = 2; LDAB = 4; LDBB = 3; LDX = 8
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(1 + (I-1)*LDAB) = dcmplx(dble(10+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(2 + (I-1)*LDAB) = dcmplx(0.5d0*dble(I), -0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(3 + (I-1)*LDAB) = dcmplx(0.2d0*dble(I), 0.1d0*dble(mod(I,2)))
  end do
  do I = 1, N-3
    AB(4 + (I-1)*LDAB) = dcmplx(0.1d0*dble(I), -0.05d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(1 + (I-1)*LDBB) = dcmplx(dble(5+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + (I-1)*LDBB) = dcmplx(0.1d0*dble(I), -0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(3 + (I-1)*LDBB) = dcmplx(0.05d0*dble(I), -0.02d0*dble(mod(I,3)-1))
  end do

  call ZPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('lower_n8_ka3_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 10: UPLO='U', N=6, KA=2, KB=2 (KA == KB) with VECT='V'
  ! =====================================================================
  N = 6; KA = 2; KB = 2; LDAB = 3; LDBB = 3; LDX = 6
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(3 + (I-1)*LDAB) = dcmplx(dble(8+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(2 + I*LDAB) = dcmplx(0.4d0*dble(I), 0.2d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(1 + (I+1)*LDAB) = dcmplx(0.2d0*dble(I), -0.1d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(3 + (I-1)*LDBB) = dcmplx(dble(4+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + I*LDBB) = dcmplx(0.1d0*dble(I), 0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(1 + (I+1)*LDBB) = dcmplx(0.05d0*dble(I), 0.02d0*dble(mod(I,3)-1))
  end do

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n6_ka2_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 11: UPLO='L', N=6, KA=2, KB=2 with VECT='V'
  ! =====================================================================
  N = 6; KA = 2; KB = 2; LDAB = 3; LDBB = 3; LDX = 6
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(1 + (I-1)*LDAB) = dcmplx(dble(8+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(2 + (I-1)*LDAB) = dcmplx(0.4d0*dble(I), -0.2d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(3 + (I-1)*LDAB) = dcmplx(0.2d0*dble(I), 0.1d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(1 + (I-1)*LDBB) = dcmplx(dble(4+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + (I-1)*LDBB) = dcmplx(0.1d0*dble(I), -0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(3 + (I-1)*LDBB) = dcmplx(0.05d0*dble(I), -0.02d0*dble(mod(I,3)-1))
  end do

  call ZPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('lower_n6_ka2_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 12: UPLO='U', N=10, KA=4, KB=1, VECT='V' (very wide A, narrow B)
  ! =====================================================================
  N = 10; KA = 4; KB = 1; LDAB = 5; LDBB = 2; LDX = 10
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(5 + (I-1)*LDAB) = dcmplx(dble(15+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(4 + I*LDAB) = dcmplx(0.5d0*dble(I), 0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(3 + (I+1)*LDAB) = dcmplx(0.3d0*dble(I), -0.1d0*dble(mod(I,2)))
  end do
  do I = 1, N-3
    AB(2 + (I+2)*LDAB) = dcmplx(0.15d0*dble(I), 0.05d0*dble(mod(I,2)))
  end do
  do I = 1, N-4
    AB(1 + (I+3)*LDAB) = dcmplx(0.08d0*dble(I), -0.03d0*dble(mod(I,3)))
  end do

  do I = 1, N
    BB(2 + (I-1)*LDBB) = dcmplx(dble(8+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(1 + I*LDBB) = dcmplx(0.15d0*dble(I), 0.07d0*dble(mod(I,2)-1))
  end do

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n10_ka4_kb1_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 13: UPLO='L', N=10, KA=4, KB=1, VECT='V'
  ! =====================================================================
  N = 10; KA = 4; KB = 1; LDAB = 5; LDBB = 2; LDX = 10
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(1 + (I-1)*LDAB) = dcmplx(dble(15+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(2 + (I-1)*LDAB) = dcmplx(0.5d0*dble(I), -0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(3 + (I-1)*LDAB) = dcmplx(0.3d0*dble(I), 0.1d0*dble(mod(I,2)))
  end do
  do I = 1, N-3
    AB(4 + (I-1)*LDAB) = dcmplx(0.15d0*dble(I), -0.05d0*dble(mod(I,2)))
  end do
  do I = 1, N-4
    AB(5 + (I-1)*LDAB) = dcmplx(0.08d0*dble(I), 0.03d0*dble(mod(I,3)))
  end do

  do I = 1, N
    BB(1 + (I-1)*LDBB) = dcmplx(dble(8+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + (I-1)*LDBB) = dcmplx(0.15d0*dble(I), -0.07d0*dble(mod(I,2)-1))
  end do

  call ZPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('lower_n10_ka4_kb1_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 14a: UPLO='U', N=7, KA=2, KB=2, VECT='V' (smallest that hits inner kb-loop)
  ! =====================================================================
  N = 7; KA = 2; KB = 2; LDAB = 3; LDBB = 3; LDX = 7
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(3 + (I-1)*LDAB) = dcmplx(dble(12+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(2 + I*LDAB) = dcmplx(0.5d0*dble(I), 0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(1 + (I+1)*LDAB) = dcmplx(0.3d0*dble(I), -0.1d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(3 + (I-1)*LDBB) = dcmplx(dble(6+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + I*LDBB) = dcmplx(0.1d0*dble(I), 0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(1 + (I+1)*LDBB) = dcmplx(0.05d0*dble(I), 0.02d0*dble(mod(I,3)-1))
  end do

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n7_ka2_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 14a-L: UPLO='L', N=7, KA=2, KB=2, VECT='V'
  ! =====================================================================
  N = 7; KA = 2; KB = 2; LDAB = 3; LDBB = 3; LDX = 7
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(1 + (I-1)*LDAB) = dcmplx(dble(12+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(2 + (I-1)*LDAB) = dcmplx(0.5d0*dble(I), -0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(3 + (I-1)*LDAB) = dcmplx(0.3d0*dble(I), 0.1d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(1 + (I-1)*LDBB) = dcmplx(dble(6+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + (I-1)*LDBB) = dcmplx(0.1d0*dble(I), -0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(3 + (I-1)*LDBB) = dcmplx(0.05d0*dble(I), -0.02d0*dble(mod(I,3)-1))
  end do

  call ZPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('lower_n7_ka2_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 14b: UPLO='U', N=10, KA=2, KB=2, VECT='V' (hits inner kb-loop)
  ! =====================================================================
  N = 10; KA = 2; KB = 2; LDAB = 3; LDBB = 3; LDX = 10
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(3 + (I-1)*LDAB) = dcmplx(dble(15+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(2 + I*LDAB) = dcmplx(0.5d0*dble(I), 0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(1 + (I+1)*LDAB) = dcmplx(0.3d0*dble(I), -0.1d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(3 + (I-1)*LDBB) = dcmplx(dble(8+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + I*LDBB) = dcmplx(0.1d0*dble(I), 0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(1 + (I+1)*LDBB) = dcmplx(0.05d0*dble(I), 0.02d0*dble(mod(I,3)-1))
  end do

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n10_ka2_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 14c: UPLO='L', N=10, KA=2, KB=2, VECT='V'
  ! =====================================================================
  N = 10; KA = 2; KB = 2; LDAB = 3; LDBB = 3; LDX = 10
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(1 + (I-1)*LDAB) = dcmplx(dble(15+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(2 + (I-1)*LDAB) = dcmplx(0.5d0*dble(I), -0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(3 + (I-1)*LDAB) = dcmplx(0.3d0*dble(I), 0.1d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(1 + (I-1)*LDBB) = dcmplx(dble(8+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + (I-1)*LDBB) = dcmplx(0.1d0*dble(I), -0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(3 + (I-1)*LDBB) = dcmplx(0.05d0*dble(I), -0.02d0*dble(mod(I,3)-1))
  end do

  call ZPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('lower_n10_ka2_kb2_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 14: UPLO='U', N=12, KA=3, KB=3 (KA == KB), VECT='V'
  ! Hits inner `for k=1..kb-1` loop and the `i-k+ka<N && i-k>1` branch
  ! =====================================================================
  N = 12; KA = 3; KB = 3; LDAB = 4; LDBB = 4; LDX = 12
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(4 + (I-1)*LDAB) = dcmplx(dble(20+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(3 + I*LDAB) = dcmplx(0.5d0*dble(I), 0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(2 + (I+1)*LDAB) = dcmplx(0.3d0*dble(I), -0.1d0*dble(mod(I,2)))
  end do
  do I = 1, N-3
    AB(1 + (I+2)*LDAB) = dcmplx(0.15d0*dble(I), 0.07d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(4 + (I-1)*LDBB) = dcmplx(dble(10+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(3 + I*LDBB) = dcmplx(0.1d0*dble(I), 0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(2 + (I+1)*LDBB) = dcmplx(0.05d0*dble(I), 0.02d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-3
    BB(1 + (I+2)*LDBB) = dcmplx(0.025d0*dble(I), -0.01d0*dble(mod(I,2)))
  end do

  call ZPBSTF('U', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'U', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('upper_n12_ka3_kb3_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Test 15: UPLO='L', N=12, KA=3, KB=3 (mirror of test 14)
  ! =====================================================================
  N = 12; KA = 3; KB = 3; LDAB = 4; LDBB = 4; LDX = 12
  AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0); RWORK = 0.0d0

  do I = 1, N
    AB(1 + (I-1)*LDAB) = dcmplx(dble(20+I), 0.0d0)
  end do
  do I = 1, N-1
    AB(2 + (I-1)*LDAB) = dcmplx(0.5d0*dble(I), -0.3d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-2
    AB(3 + (I-1)*LDAB) = dcmplx(0.3d0*dble(I), 0.1d0*dble(mod(I,2)))
  end do
  do I = 1, N-3
    AB(4 + (I-1)*LDAB) = dcmplx(0.15d0*dble(I), -0.07d0*dble(mod(I,2)))
  end do

  do I = 1, N
    BB(1 + (I-1)*LDBB) = dcmplx(dble(10+I), 0.0d0)
  end do
  do I = 1, N-1
    BB(2 + (I-1)*LDBB) = dcmplx(0.1d0*dble(I), -0.05d0*dble(mod(I,2)-1))
  end do
  do I = 1, N-2
    BB(3 + (I-1)*LDBB) = dcmplx(0.05d0*dble(I), -0.02d0*dble(mod(I,3)-1))
  end do
  do I = 1, N-3
    BB(4 + (I-1)*LDBB) = dcmplx(0.025d0*dble(I), 0.01d0*dble(mod(I,2)))
  end do

  call ZPBSTF('L', N, KB, BB, LDBB, INFO)
  AB_save(1:N*LDAB) = AB(1:N*LDAB)

  call ZHBGST('V', 'L', N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
  call begin_test('lower_n12_ka3_kb3_vect')
  call print_int('info', INFO)
  call print_array('AB_in', AB_save_r, N * LDAB * 2)
  call print_array('BB', BB_r, N * LDBB * 2)
  call print_array('AB', AB_r, N * LDAB * 2)
  call print_array('X', X_r, N * LDX * 2)
  call end_test()

  ! =====================================================================
  ! Battery (ticket 0110): random Hermitian band A (complex entries of random
  ! modulus and phase; the diagonal is given a nonzero imaginary part, which
  ! the reference zeroes at the scaled diagonal and carries elsewhere), B =
  ! Hermitian positive definite band factored by ZPBSTF, whose diagonal is
  ! then given a nonzero imaginary part (the reference reads only DBLE of it).
  ! The unused triangle and padding rows of AB and BB, the padding rows of X
  ! and all of WORK and RWORK are NaN, so a read of any of them shows.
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


  ! Signed zeros (ticket 0152): gfortran forms AB/BII, DBLE(AB(KA1,I))*BB,
  ! RWORK*T and RWORK*AB as complex operations with ( r, +0 ). Real band
  ! matrices whose imaginary parts are +0 or -0 (BB is a valid split
  ! Cholesky factor: positive diagonal). Printed as IEEE bit patterns.
  nz = -0.0d0
  N = 8; KA = 3; KB = 2; LDAB = KA + 1; LDBB = KB + 1; LDX = N
  call begin_test('signed_zeros')
  do iu = 1, 2
    cu = 'U'
    if (iu == 2) cu = 'L'
    do iv = 1, 2
      cv = 'N'
      if (iv == 2) cv = 'V'
      AB = (0.0d0, 0.0d0); BB = (0.0d0, 0.0d0); X = (0.0d0, 0.0d0)
      WORK = (0.0d0, 0.0d0); RWORK = 0.0d0
      do szb = 0, 1
        szk = KA
        if (szb == 1) szk = KB
        do J = 1, N
          if (iu == 1) then
            szlo = max(1, J - szk); szhi = J
          else
            szlo = J; szhi = min(N, J + szk)
          end if
          do I = szlo, szhi
            if (iu == 1) then
              szrow = szk + 1 + I - J
            else
              szrow = 1 + I - J
            end if
            if (I == J) then
              if (szb == 1) then
                szre = dble(1 + mod(I, 3))
              else
                szre = dble(mod(5 * I, 7) - 3)
              end if
            else
              szre = dble(mod(4 * I + J + szb, 7) - 3) * 0.5d0
            end if
            if (szb == 0) then
              if (mod(I + 2 * J, 2) == 0) then
                AB(szrow + LDAB * (J - 1)) = dcmplx(szre, nz)
              else
                AB(szrow + LDAB * (J - 1)) = dcmplx(szre, 0.0d0)
              end if
            else
              if (mod(I + 2 * J, 2) == 0) then
                BB(szrow + LDBB * (J - 1)) = dcmplx(szre, nz)
              else
                BB(szrow + LDBB * (J - 1)) = dcmplx(szre, 0.0d0)
              end if
            end if
          end do
        end do
      end do
      call ZHBGST(cv, cu, N, KA, KB, AB, LDAB, BB, LDBB, X, LDX, WORK, RWORK, INFO)
      sznm = 'AB_' // cu // cv
      call print_bits(trim(sznm), AB_r, N * LDAB * 2)
      if (iv == 2) then
        sznm = 'X_' // cu // cv
        call print_bits(trim(sznm), X_r, N * LDX * 2)
      end if
    end do
  end do
  call end_test()

contains

  subroutine print_bits(name, arr, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    integer(8) :: b
    integer :: k
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do k = 1, n
      if (k > 1) write(*, '(A)', advance='no') ','
      b = transfer(arr(k), b)
      write(*, '(A,Z16.16,A)', advance='no') '"', b, '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  complex*16 function crand()
    ! Random modulus in (0, 1) and phase in (0, 2*pi).
    double precision :: r, t
    r = urand()
    t = 6.283185307179586d0 * urand()
    crand = dcmplx(r * cos(t), r * sin(t))
  end function

  subroutine run_case(cu, cv, n, ka, kb, pa, pb, px)
    ! pa, pb, px: pad LDAB by two, LDBB and LDX by one.
    character, intent(in) :: cu, cv
    integer, intent(in) :: n, ka, kb, pa, pb, px
    complex*16 :: ab(12, 30), bb(12, 30), x(32, 30), ab0(12, 30), wk(30)
    double precision :: rwk(30)
    integer :: i, j, ldab, ldbb, ldx, inf, linf
    character(len=80) :: nm
    ldab = ka + 1 + 2 * pa
    ldbb = kb + 1 + pb
    ldx = 1
    if (cv == 'V') ldx = n + px
    ab = dcmplx(qnan, qnan)
    bb = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        if (cu == 'U' .and. i <= j .and. j - i <= ka) then
          ab(ka + 1 + i - j, j) = crand()
          if (i == j) ab(ka + 1, j) = dcmplx(2.0d0 * urand() - 1.0d0, 2.0d0 * urand() - 1.0d0)
        else if (cu == 'L' .and. i >= j .and. i - j <= ka) then
          ab(1 + i - j, j) = crand()
          if (i == j) ab(1, j) = dcmplx(2.0d0 * urand() - 1.0d0, 2.0d0 * urand() - 1.0d0)
        end if
        if (cu == 'U' .and. i <= j .and. j - i <= kb) then
          bb(kb + 1 + i - j, j) = crand()
          if (i == j) bb(kb + 1, j) = dcmplx(dble(2 * kb + 1) + urand(), 0.0d0)
        else if (cu == 'L' .and. i >= j .and. i - j <= kb) then
          bb(1 + i - j, j) = crand()
          if (i == j) bb(1, j) = dcmplx(dble(2 * kb + 1) + urand(), 0.0d0)
        end if
      end do
    end do
    call zpbstf(cu, n, kb, bb, 12, linf)
    do j = 1, n
      if (cu == 'U') bb(kb + 1, j) = dcmplx(dble(bb(kb + 1, j)), 0.25d0 + urand())
      if (cu == 'L') bb(1, j) = dcmplx(dble(bb(1, j)), 0.25d0 + urand())
      do i = 1, 12
        if (i > kb + 1 .or. (cu == 'U' .and. i < kb + 2 - j) .or. &
            (cu == 'L' .and. i > n + 1 - j)) bb(i, j) = dcmplx(qnan, qnan)
      end do
    end do
    ab0 = ab
    x = dcmplx(qnan, qnan)
    wk = dcmplx(qnan, qnan)
    rwk = qnan
    call run_zhbgst(cv, cu, n, ka, kb, ab, ldab, bb, ldbb, x, ldx, wk, rwk, inf)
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
    call print_int('zpbstf_info', linf)
    call print_packed('AB0', ab0, ldab, n)
    call print_packed('BB', bb, ldbb, n)
    call print_packed('AB', ab, ldab, n)
    if (cv == 'V') call print_packed('X', x, ldx, n)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_zhbgst(cv, cu, n, ka, kb, ab, ldab, bb, ldbb, x, ldx, wk, rwk, inf)
    ! Packs the fixed-size arrays to the given leading dimensions and back.
    character, intent(in) :: cu, cv
    integer, intent(in) :: n, ka, kb, ldab, ldbb, ldx
    complex*16, intent(inout) :: ab(12, 30), bb(12, 30), x(32, 30), wk(30)
    double precision, intent(inout) :: rwk(30)
    integer, intent(out) :: inf
    complex*16 :: abp(12 * 30), bbp(12 * 30), xp(32 * 30)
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
    call zhbgst(cv, cu, n, ka, kb, abp, ldab, bbp, ldbb, xp, ldx, wk, rwk, inf)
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
    ! Prints an ld-by-n complex matrix as interleaved (re, im) pairs.
    character(*), intent(in) :: name
    integer, intent(in) :: ld, n
    complex*16, intent(in) :: a(:, :)
    double precision :: p(2 * 32 * 30)
    integer :: i, j, k
    do j = 1, n
      do i = 1, ld
        k = i + (j - 1) * ld
        p(2 * k - 1) = dble(a(i, j))
        p(2 * k) = dimag(a(i, j))
      end do
    end do
    call print_array(name, p, 2 * ld * n)
  end subroutine

end program
