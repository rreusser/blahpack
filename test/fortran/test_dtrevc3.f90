program test_dtrevc3
  use test_utils
  implicit none

  integer, parameter :: MAXN = 6
  double precision :: T(MAXN, MAXN), VL(MAXN, MAXN), VR(MAXN, MAXN)
  double precision :: WORK(3*MAXN)
  logical :: SELEC(MAXN)
  integer :: INFO, M, N, I
  integer :: ISEL(MAXN)
  ! Battery (ticket 0110): every SIDE x HOWMNY over Schur-form inputs from
  ! families chosen to reach the perturbation and scaling branches, and
  ! HOWMNY = 'B' with both the minimal LWORK (NB = 1) and a blocked one.
  integer, parameter :: MB = 24
  integer :: iseed, ic, fam, ipat, inb
  character, parameter :: sides(3) = (/ 'R', 'L', 'B' /)
  character, parameter :: hows(3) = (/ 'A', 'B', 'S' /)
  integer, parameter :: ns(5) = (/ 3, 4, 5, 6, 8 /)
  integer, parameter :: nbs(5) = (/ 8, 9, 10, 13, 130 /)
  integer, parameter :: bigns(3) = (/ 11, 16, 19 /)
  integer, parameter :: bigfams(6) = (/ 1, 2, 3, 5, 7, 8 /)

  ! ============================================================
  ! Test 1: SIDE='R', HOWMNY='A', 4x4 with 2 real + 1 complex pair
  ! ============================================================
  N = 4
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 1.0d0; T(1,2) = 0.5d0; T(1,3) = 0.2d0; T(1,4) = 0.1d0
  T(2,2) = 2.0d0; T(2,3) = 0.3d0; T(2,4) = 0.15d0
  T(3,3) = 3.0d0; T(3,4) = -0.5d0
  T(4,3) = 0.8d0; T(4,4) = 3.0d0
  call DTREVC3('R', 'A', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, 3*MAXN, INFO)
  call begin_test('right all 4x4')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 2: SIDE='L', HOWMNY='A', same matrix
  ! ============================================================
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 1.0d0; T(1,2) = 0.5d0; T(1,3) = 0.2d0; T(1,4) = 0.1d0
  T(2,2) = 2.0d0; T(2,3) = 0.3d0; T(2,4) = 0.15d0
  T(3,3) = 3.0d0; T(3,4) = -0.5d0
  T(4,3) = 0.8d0; T(4,4) = 3.0d0
  call DTREVC3('L', 'A', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, 3*MAXN, INFO)
  call begin_test('left all 4x4')
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 3: SIDE='B', HOWMNY='A', same matrix
  ! ============================================================
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 1.0d0; T(1,2) = 0.5d0; T(1,3) = 0.2d0; T(1,4) = 0.1d0
  T(2,2) = 2.0d0; T(2,3) = 0.3d0; T(2,4) = 0.15d0
  T(3,3) = 3.0d0; T(3,4) = -0.5d0
  T(4,3) = 0.8d0; T(4,4) = 3.0d0
  call DTREVC3('B', 'A', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, 3*MAXN, INFO)
  call begin_test('both all 4x4')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 4: SIDE='R', HOWMNY='S', select only eigenvalue 1 and complex pair
  ! ============================================================
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 1.0d0; T(1,2) = 0.5d0; T(1,3) = 0.2d0; T(1,4) = 0.1d0
  T(2,2) = 2.0d0; T(2,3) = 0.3d0; T(2,4) = 0.15d0
  T(3,3) = 3.0d0; T(3,4) = -0.5d0
  T(4,3) = 0.8d0; T(4,4) = 3.0d0
  SELEC(1) = .TRUE.
  SELEC(2) = .FALSE.
  SELEC(3) = .TRUE.
  SELEC(4) = .TRUE.
  call DTREVC3('R', 'S', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, 3*MAXN, INFO)
  call begin_test('right selected 4x4')
  call print_matrix('VR', VR, MAXN, N, M)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 4b: SIDE='R', HOWMNY='S', only the SECOND column of the complex
  ! pair (3,4) selected: M counts the pair, SELECT is standardized.
  ! ============================================================
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 1.0d0; T(1,2) = 0.5d0; T(1,3) = 0.2d0; T(1,4) = 0.1d0
  T(2,2) = 2.0d0; T(2,3) = 0.3d0; T(2,4) = 0.15d0
  T(3,3) = 3.0d0; T(3,4) = -0.5d0
  T(4,3) = 0.8d0; T(4,4) = 3.0d0
  SELEC(1) = .TRUE.
  SELEC(2) = .FALSE.
  SELEC(3) = .FALSE.
  SELEC(4) = .TRUE.
  call DTREVC3('R', 'S', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, 3*MAXN, INFO)
  do I = 1, N
    ISEL(I) = 0
    if ( SELEC(I) ) ISEL(I) = 1
  end do
  call begin_test('right selected second of pair 4x4')
  call print_matrix('VR', VR, MAXN, N, M)
  call print_int_array('SELECT', ISEL, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 5: SIDE='R', HOWMNY='B' (backtransform), 4x4 with identity as Q
  ! ============================================================
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 1.0d0; T(1,2) = 0.5d0; T(1,3) = 0.2d0; T(1,4) = 0.1d0
  T(2,2) = 2.0d0; T(2,3) = 0.3d0; T(2,4) = 0.15d0
  T(3,3) = 3.0d0; T(3,4) = -0.5d0
  T(4,3) = 0.8d0; T(4,4) = 3.0d0
  do I = 1, N
    VR(I, I) = 1.0d0
  end do
  call DTREVC3('R', 'B', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, 3*MAXN, INFO)
  call begin_test('right backtransform 4x4')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 6: All real eigenvalues (purely upper triangular, no 2x2 blocks)
  ! ============================================================
  N = 4
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 5.0d0; T(1,2) = 1.0d0; T(1,3) = 0.5d0; T(1,4) = 0.2d0
  T(2,2) = 3.0d0; T(2,3) = 0.8d0; T(2,4) = 0.3d0
  T(3,3) = 1.0d0; T(3,4) = 0.6d0
  T(4,4) = -1.0d0
  call DTREVC3('R', 'A', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, 3*MAXN, INFO)
  call begin_test('right all real 4x4')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 7: N=1 trivial
  ! ============================================================
  N = 1
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 7.0d0
  call DTREVC3('R', 'A', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, 1, M, WORK, 3, INFO)
  call begin_test('right N=1')
  call print_matrix('VR', VR, MAXN, 1, 1)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 8: Left eigenvectors, selected (HOWMNY='S', SIDE='L')
  ! Select only the complex pair (3,4) for left eigenvectors
  ! ============================================================
  N = 4
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 1.0d0; T(1,2) = 0.5d0; T(1,3) = 0.2d0; T(1,4) = 0.1d0
  T(2,2) = 2.0d0; T(2,3) = 0.3d0; T(2,4) = 0.15d0
  T(3,3) = 3.0d0; T(3,4) = -0.5d0
  T(4,3) = 0.8d0; T(4,4) = 3.0d0
  SELEC = .FALSE.
  SELEC(3) = .TRUE.
  SELEC(4) = .TRUE.
  call DTREVC3('L', 'S', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, 3*MAXN, INFO)
  call begin_test('left selected complex 4x4')
  call print_matrix('VL', VL, MAXN, N, M)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 9: Left backtransform (HOWMNY='B', SIDE='L')
  ! ============================================================
  N = 4
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  T(1,1) = 1.0d0; T(1,2) = 0.5d0; T(1,3) = 0.2d0; T(1,4) = 0.1d0
  T(2,2) = 2.0d0; T(2,3) = 0.3d0; T(2,4) = 0.15d0
  T(3,3) = 3.0d0; T(3,4) = -0.5d0
  T(4,3) = 0.8d0; T(4,4) = 3.0d0
  do I = 1, N
    VL(I, I) = 1.0d0
  end do
  call DTREVC3('L', 'B', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, WORK, 3*MAXN, INFO)
  call begin_test('left backtransform 4x4')
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 10: 6x6 with multiple complex pairs and real eigenvalues
  ! Structure:
  !   Rows 1-2: complex pair (eigenvalues 1 +/- 0.6i)
  !   Row 3: real eigenvalue (4.0)
  !   Row 4: real eigenvalue (5.0)
  !   Rows 5-6: complex pair (eigenvalues 7 +/- 0.5i)
  ! ============================================================
  N = 6
  T = 0.0d0; VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  ! 2x2 block at (1,1)-(2,2)
  T(1,1) = 1.0d0;  T(1,2) = 0.6d0
  T(2,1) = -0.6d0; T(2,2) = 1.0d0
  ! upper part: T(1,3:6), T(2,3:6)
  T(1,3) = 0.2d0; T(1,4) = 0.1d0; T(1,5) = 0.3d0; T(1,6) = 0.05d0
  T(2,3) = 0.15d0; T(2,4) = 0.08d0; T(2,5) = 0.12d0; T(2,6) = 0.04d0
  ! Real eigenvalue at (3,3)
  T(3,3) = 4.0d0
  T(3,4) = 0.5d0; T(3,5) = 0.2d0; T(3,6) = 0.1d0
  ! Real eigenvalue at (4,4)
  T(4,4) = 5.0d0
  T(4,5) = 0.3d0; T(4,6) = 0.15d0
  ! 2x2 block at (5,5)-(6,6)
  T(5,5) = 7.0d0;  T(5,6) = 0.5d0
  T(6,5) = -0.5d0; T(6,6) = 7.0d0

  call DTREVC3('R', 'A', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, &
               WORK, 3*MAXN, INFO)
  call begin_test('right all 6x6 mixed')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 11: Left eigenvectors for 6x6 (same T matrix)
  ! ============================================================
  VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  call DTREVC3('L', 'A', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, &
               WORK, 3*MAXN, INFO)
  call begin_test('left all 6x6 mixed')
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 12: Both eigenvectors, backtransform, 6x6
  ! ============================================================
  VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  do I = 1, N
    VR(I, I) = 1.0d0
    VL(I, I) = 1.0d0
  end do
  call DTREVC3('B', 'B', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, &
               WORK, 3*MAXN, INFO)
  call begin_test('both backtransform 6x6')
  call print_matrix('VR', VR, MAXN, N, N)
  call print_matrix('VL', VL, MAXN, N, N)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 13: Right selected, only real eigenvalues, 6x6
  ! Select eigenvalue at position 3 (real) and 4 (real)
  ! ============================================================
  VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  SELEC = .FALSE.
  SELEC(3) = .TRUE.
  SELEC(4) = .TRUE.
  call DTREVC3('R', 'S', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, &
               WORK, 3*MAXN, INFO)
  call begin_test('right selected real 6x6')
  call print_matrix('VR', VR, MAXN, N, M)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 14: Left selected, only first complex pair, 6x6
  ! ============================================================
  VR = 0.0d0; VL = 0.0d0; WORK = 0.0d0
  SELEC = .FALSE.
  SELEC(1) = .TRUE.
  SELEC(2) = .TRUE.
  call DTREVC3('L', 'S', SELEC, N, T, MAXN, VL, MAXN, VR, MAXN, N, M, &
               WORK, 3*MAXN, INFO)
  call begin_test('left selected complex first 6x6')
  call print_matrix('VL', VL, MAXN, N, M)
  call print_int('M', M)
  call print_int('info', INFO)
  call end_test()


  ! ========================================================================
  ! Battery (ticket 0110): T in real Schur form (1x1 blocks and standardized
  ! 2x2 blocks: equal diagonal, off-diagonals of opposite sign), with the
  ! block pattern PAT: 1 all 1x1; 2 a 2x2 block first; 3 in the middle; 4
  ! last; 5 blocks of sizes 2,2,1,2,2,1,...; 6 random (a 2x2 block starts
  ! at each column with probability 0.4). Families (diagv/offv/pairbc), as
  ! in dtrevc's battery: 1 well conditioned; 2 clustered eigenvalues (equal
  ! or nearly equal diagonals and repeated 2x2 blocks: SMIN perturbation);
  ! 3 off-diagonals up to 1e300 (the BIGNUM / XNORM rescaling); 4 every
  ! entry below SMLNUM; 5 log-uniform over the whole range; 6 large
  ! off-diagonals (growth); 7 nearly equal diagonals with large
  ! off-diagonals (VMAX / VCRIT rescaling of the left solve); 8 2x2 blocks
  ! with one off-diagonal tiny or huge. Small T (N <= 8) run with every
  ! SIDE x HOWMNY and LWORK = 3*N; HOWMNY = 'B' (random Q) runs a second
  ! time with LWORK = N + 2*N*NBX, NBX cycling through 8, 9, 10, 13, 130
  ! (NB = MIN( NBX, NBMAX = 128 ): the blocked back-transformation). Larger
  ! T (N = 11, 16, 19, patterns 5 and 6) run SIDE = 'R' and 'L' with
  ! HOWMNY = 'B' only, so that
  ! several blocks of NB vectors are flushed, the last one partial, with
  ! complex pairs at the ends of blocks. 'S' uses a random SELECT.
  ! ========================================================================
  iseed = 20261207
  ic = 0
  inb = 0
  call run_family(1, 1, 0, .false.)
  do fam = 1, 8
    do ipat = 1, 5
      call run_family(fam, ipat, ns(mod(3 * fam + ipat, 5) + 1), .false.)
    end do
  end do
  call run_family(1, 1, 1, .false.)
  call run_family(1, 1, 2, .false.)
  call run_family(1, 2, 2, .false.)
  call run_family(4, 2, 2, .false.)
  call run_family(5, 1, 2, .false.)
  call run_family(1, 6, 7, .false.)
  call run_family(3, 6, 8, .false.)
  do fam = 1, 6
    do ipat = 5, 6
      call run_family(bigfams(fam), ipat, bigns(mod(fam + ipat, 3) + 1), .true.)
    end do
  end do

  ! The cases dtrevc's battery found by mutating dtrevc's base.js (tags
  ! 'dtrevc-<line>-<mutant>' name that file's lines): the unblocked code of
  ! dtrevc3 is the same, and they reach the same branches here.
  call run_given('dtrevc-345-m1_358-short_358-p1_and8', 'B', 'A', 5, &
    (/ 8.693924065086415d-93, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.5300181545688224d+267, &
      -3.602558350907784d-64, 1.0137567866457938d-8, 0.0d0, &
      0.0d0, -4.0107298687027734d+52, -1.0494569682199404d+56, &
      -3.602558350907784d-64, 0.0d0, 0.0d0, &
      2.838082343229874d+126, 2.0028348222452976d+266, 2.583690683458338d+82, &
      1.8055291165341544d+55, -1.5237129364248734d+117, -1.9864620049767647d+140, &
      7.2301620161951705d+267, 1.3047793936853085d+100, 5.065749079605119d-41, &
      1.8055291165341544d+55 /), &
    (/ -0.8877270235680044d0, 0.4152664002031088d0, 0.0d0, &
      0.6149808671325445d0, 0.0d0, 0.7687698928639293d0, &
      0.17096356395632029d0, -0.5947786020115018d0, -0.6197788235731423d0, &
      0.0d0, -0.5042998301796615d0, -0.26642960170283914d0, &
      0.2904244433157146d0, 0.0d0, 0.552308480720967d0, &
      0.3584578335285187d0, 0.5641650604084134d0, 0.0d0, &
      1.0d0, 0.39666654355823994d0, -0.45395514788106084d0, &
      -0.764294967520982d0, 0.8154825530946255d0, 0.0d0, &
      1.0d0 /), &
    (/ 0, 1, 1, 0, 1 /))
  call run_given('dtrevc-282-bnd_556-bnd_618-p1', 'B', 'A', 5, &
    (/ -1.0040132499166886d+239, 1.9891485887250765d+117, 0.0d0, &
      0.0d0, 0.0d0, -1.1301830491743215d+28, &
      -1.0040132499166886d+239, 0.0d0, 0.0d0, &
      0.0d0, -1.6242930738930347d+289, -8.659202110509781d+275, &
      -9.63483992848771d-258, 0.0d0, 0.0d0, &
      2.772357008374843d+230, 1.025177139903481d+215, -5.503047077089054d+156, &
      4.132796578236292d+38, 3.0442123062800307d+86, -1.9452197617549797d+95, &
      5.280630914769098d+79, 7.797913858750451d+245, -3.0442123062800307d+86, &
      4.132796578236292d+38 /), &
    (/ 0.48636823426932096d0, 0.0d0, 0.8485777359455824d0, &
      0.6146073285490274d0, 0.10255015408620238d0, 0.07206616457551718d0, &
      0.3114794264547527d0, -0.18819162342697382d0, -0.08231949200853705d0, &
      0.0d0, -0.6751527641899884d0, 0.3174172714352608d0, &
      1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.37353958236053586d0, 0.48161343997344375d0, &
      -0.5242220428772271d0, 0.0d0, 0.47332540340721607d0, &
      0.0d0, -0.7580552254803479d0, -0.22215487249195576d0, &
      0.7388364817015827d0 /), &
    (/ 0, 0, 1, 1, 0 /))
  call run_given('dtrevc-609-short_610-short', 'L', 'A', 4, &
    (/ -1.0643423690926284d0, 0.13154922805011396d0, 0.0d0, &
      0.0d0, -0.11979686919130693d0, -1.0643423690926284d0, &
      0.0d0, 0.0d0, -3.256584482128902d+307, &
      -1.4823798672835187d+256, -1.0643423690926284d0, 0.0d0, &
      6.208861240264203d+296, -7.208144026099958d+248, -5.437979294546737d+224, &
      -1.0932171726662829d-16 /), &
    (/ 1.0d0, 0.0d0, 0.7697570989839733d0, &
      -0.32502048229798675d0, 0.6784355039708316d0, 1.0d0, &
      0.0d0, 0.0d0, -0.4839650485664606d0, &
      0.0d0, 1.0d0, 0.20209890650585294d0, &
      0.14172308752313256d0, 0.0d0, 0.5575351938605309d0, &
      -0.729930420871824d0 /), &
    (/ 0, 0, 1, 1 /))
  call run_given('dtrevc-367-short_369-short', 'B', 'S', 5, &
    (/ -5.8718916290291d-19, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, -2.8297795940727565d+238, &
      -1.519902562489733d0, 0.18640580210680804d0, 0.0d0, &
      0.0d0, 3.483491090346019d+290, -1.7198159120154124d0, &
      -1.519902562489733d0, 0.0d0, 0.0d0, &
      -2.945758036347396d+299, 1.3074337611293954d+266, 4.363468280635077d+210, &
      -1.519902562489733d0, -0.48619262395726764d0, 3.2036310976323364d+271, &
      4.8386944936247757d+294, 3.349765735353487d+299, 0.9930698444882373d0, &
      -1.519902562489733d0 /), &
    (/ -0.7779814950190485d0, 0.31288882391527295d0, 0.4060034188441932d0, &
      0.6689555724151433d0, 0.0d0, 0.15515220537781715d0, &
      -0.8917521848343313d0, -0.19746294524520636d0, -0.20853118179365993d0, &
      -0.13883190508931875d0, -0.4045213917270303d0, 0.9458456411957741d0, &
      1.0d0, 0.24035485880449414d0, -0.0015391027554869652d0, &
      -0.06807799777016044d0, -0.6054581212811172d0, 0.0d0, &
      0.6555271474644542d0, -0.7615838134661317d0, -0.49053065991029143d0, &
      0.7226635194383562d0, 0.9686771142296493d0, 0.0d0, &
      0.7334561757743359d0 /), &
    (/ 0, 1, 1, 1, 1 /))
  call run_given('dtrevc-621-short_622-short', 'L', 'S', 5, &
    (/ -1.118606458650902d0, 6.185182943212229d+180, 0.0d0, &
      0.0d0, 0.0d0, -0.25254226282356407d0, &
      -1.118606458650902d0, 0.0d0, 0.0d0, &
      0.0d0, 9.567300635792628d+211, -3.031330893488757d+206, &
      -1.118606458650902d0, 0.0d0, 0.0d0, &
      3.610276544404944d+236, 1.37418495645861d+284, 2.3695331330358096d+205, &
      2.9560730962373785d-11, -0.10311095886825801d0, 2.975829137631424d+260, &
      -2.4492080694963216d+302, -2.3953619454497943d+212, 0.13312458088945703d0, &
      2.9560730962373785d-11 /), &
    (/ 0.13687412720173597d0, 0.5355573385022581d0, 0.4793503531254828d0, &
      0.0d0, -0.8628488495014608d0, 0.0d0, &
      0.016232137568295002d0, 0.0d0, 0.0d0, &
      -0.06237612944096327d0, -0.06362771755084395d0, 0.18851604918017983d0, &
      0.398050659801811d0, 0.1602364657446742d0, -0.655988366343081d0, &
      -0.23164073331281543d0, 0.17192876571789384d0, -0.8223176603205502d0, &
      1.0d0, 0.1704534413293004d0, 0.23452237946912646d0, &
      0.14144838508218527d0, 0.14246280770748854d0, 0.3876994764432311d0, &
      1.0d0 /), &
    (/ 0, 1, 0, 0, 0 /))
  call run_given('dtrevc-468-bnd', 'L', 'A', 2, &
    (/ -1.8201011216733605d0, 0.0d0, -2.7087558832621397d+296, &
      0.000581376119161616d0 /), &
    (/ 0.8534870608709753d0, -0.36650186823680997d0, -0.9841244760900736d0, &
      -0.5265071941539645d0 /), &
    (/ 1, 1 /))
  call run_given('dtrevc-104-bnd', 'B', 'S', 3, &
    (/ 1.7112163957737266d-261, 0.0d0, 0.0d0, &
      -1.4184949820578735d+158, 1.859622253641044d+106, 0.0d0, &
      3.1510221663075854d+223, 1.4334077171353357d+48, -1.0909543444984397d+277 /), &
    (/ 0.5991679886355996d0, 0.8414595699869096d0, 0.35377957159653306d0, &
      -0.10751153156161308d0, 0.7078451355919242d0, -0.5168025149032474d0, &
      0.0d0, 0.7961930995807052d0, -0.5954190837219357d0 /), &
    (/ 1, 1, 1 /))
  call run_given('dtrevc-497-short', 'B', 'S', 3, &
    (/ 3.7264040768241585d-16, 0.0d0, 0.0d0, &
      -9.974169149726932d+302, 5.176495865084325d-16, 0.0d0, &
      -1.1052000884147914d+276, -3.416414305834932d+254, -0.00011076198079853685d0 /), &
    (/ -0.43353739846497774d0, 0.0d0, 0.16803935822099447d0, &
      0.0d0, 1.0d0, -0.6189328986220062d0, &
      -0.4591388013213873d0, -0.5823851064778864d0, -0.9839107440784574d0 /), &
    (/ 1, 0, 0 /))
  call run_given('dtrevc-217-bnd', 'R', 'A', 3, &
    (/ 100.0d0, 0.0d0, 0.0d0, &
      6.652801031782398d+287, 0.3d0, 0.0d0, &
      1.5d0, 1000.0d0, 0.1d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0, 0, 0 /))
  call run_given('dtrevc-484-bnd', 'L', 'A', 3, &
    (/ 7.0d0, 0.0d0, 0.0d0, &
      -7.0d0, 0.25d0, 0.0d0, &
      3.2076004974665137d+291, 0.0d0, -7.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0, 0, 0 /))
  call run_given('dtrevc-520-short', 'B', 'A', 4, &
    (/ -1.9770808969103744d-228, 0.0d0, 0.0d0, &
      0.0d0, 7.366811107177565d+54, 9.96024484088267d-109, &
      1.3740114203363759d-148, 0.0d0, -2.0236246601504676d+215, &
      -2.4736829005187773d+108, 9.96024484088267d-109, 0.0d0, &
      5.81056611055296d+279, 8.251165234688015d+113, -2.4202471235005736d+98, &
      2.0048416246796893d+31 /), &
    (/ 0.8772353306412697d0, 0.0d0, -0.3252374897710979d0, &
      0.0d0, 0.8133418723009527d0, 0.4167120400816202d0, &
      0.7673367662355304d0, -0.2408891092054546d0, 0.0d0, &
      0.0d0, 1.0d0, -0.3487948547117412d0, &
      0.36527937231585383d0, -0.9552045678719878d0, -0.8611444388516247d0, &
      -0.6375122955068946d0 /), &
    (/ 0, 0, 1, 0 /))
  call run_given('dtrevc-238-bnd', 'R', 'A', 4, &
    (/ 0.1d0, 0.0d0, 0.0d0, &
      0.0d0, 2.217268168920886d+289, -7.0d0, &
      -1.5d0, 0.0d0, 0.1d0, &
      7.0d0, -7.0d0, 0.0d0, &
      1.5d0, 1000.0d0, 1.5d0, &
      0.5d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0 /), &
    (/ 0, 0, 0, 0 /))
  call run_given('dtrevc-321-bnd', 'R', 'A', 4, &
    (/ 100.0d0, 0.0d0, 0.0d0, &
      0.0d0, 2.380633572400144d+290, -10.0d0, &
      0.0d0, 0.0d0, 0.5d0, &
      100.0d0, 1.5d0, -3.0d0, &
      -3.0d0, 0.5d0, 7.0d0, &
      1.5d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0 /), &
    (/ 0, 0, 0, 0 /))
  call run_given('dtrevc-505-bnd', 'L', 'A', 4, &
    (/ -1.25d0, 0.0d0, 0.0d0, &
      0.0d0, 100.0d0, 1.5d0, &
      0.0d0, 0.0d0, 6.860701064025597d+289, &
      0.0d0, 100.0d0, -100.0d0, &
      -1.25d0, 2.5d0, 2.5d0, &
      100.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0 /), &
    (/ 0, 0, 0, 0 /))
  call run_given('dtrevc-593-bnd', 'L', 'A', 4, &
    (/ 0.1d0, -0.3d0, 0.0d0, &
      0.0d0, 10.0d0, 0.1d0, &
      0.0d0, 0.0d0, -3.0d0, &
      -7.0d0, 0.5d0, 0.0d0, &
      6.392669681009882d+290, 0.0d0, 0.0d0, &
      2.5d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0 /), &
    (/ 0, 0, 0, 0 /))
  call run_given('dtrevc-636-short', 'L', 'S', 5, &
    (/ -1.0762315671890974d0, -7.440306056416221d+121, 0.0d0, &
      0.0d0, 0.0d0, 0.25806314760724947d0, &
      -1.0762315671890974d0, 0.0d0, 0.0d0, &
      0.0d0, 4.321721918601369d+97, 1.0615886293844742d+50, &
      -1.8240300612524152d0, 3.605207735688199d+250, 0.0d0, &
      6.166157074817083d+105, 3.5294828671274554d+67, -1.530742202072166d0, &
      -1.8240300612524152d0, 0.0d0, -3.094312363666232d+108, &
      -3.4382065161612d+41, 5.9511006383468105d+97, -9.560143638685496d+77, &
      -1.6688859320711344d0 /), &
    (/ 1.0d0, 0.0d0, 0.7461183913983405d0, &
      0.0d0, 0.8997872327454388d0, 0.6908159721642733d0, &
      0.3011490707285702d0, -0.25353838643059134d0, 0.0d0, &
      0.6427119867876172d0, 0.8172189779579639d0, 0.0d0, &
      1.0d0, 0.0d0, -0.9113366850651801d0, &
      0.0d0, 0.0d0, -0.6312927058897913d0, &
      0.17818890372291207d0, 0.0d0, 0.0d0, &
      -0.44669902231544256d0, -0.550909542478621d0, 0.0d0, &
      -0.16817735927179456d0 /), &
    (/ 0, 1, 1, 1, 0 /))
  call run_given('dtrevc-508-del', 'L', 'S', 5, &
    (/ -1.216746776131913d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 6.33644098048448d+236, &
      -1.6838364934083074d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0797362434050506d+186, 1.1047833482437808d+216, &
      -1.525597523432225d0, -1.0565975064028534d0, 0.0d0, &
      -3.442975209551774d+218, -7.797416672468268d+217, 1.1601746325558357d0, &
      -1.525597523432225d0, 0.0d0, -1.1607373598294415d+251, &
      -3.607675144915028d+166, -7.458426506952275d+237, 7.055232532471133d+268, &
      -1.3092427686788142d0 /), &
    (/ 0.02978781796991825d0, 0.7192684141919017d0, -0.18503937544301152d0, &
      0.846915390342474d0, -0.4762281132861972d0, -0.6583192264661193d0, &
      1.0d0, 0.09773034323006868d0, 0.8451718133874238d0, &
      0.5188199621625245d0, -0.3102470254525542d0, 0.0d0, &
      -0.5196055085398257d0, -0.30205033952370286d0, 0.0d0, &
      0.15358788426965475d0, 0.6177728842012584d0, -0.9620245080441236d0, &
      -0.31408618902787566d0, 0.0d0, -0.21846182877197862d0, &
      0.0d0, 0.60310262395069d0, -0.9466493236832321d0, &
      0.508419647347182d0 /), &
    (/ 1, 0, 0, 1, 0 /))
  call run_given('dtrevc-597-del', 'L', 'S', 5, &
    (/ -4.184052849244415d+120, 1.29355366479218d+140, 0.0d0, &
      0.0d0, 0.0d0, -1.8928628048954854d-92, &
      -4.184052849244415d+120, 0.0d0, 0.0d0, &
      0.0d0, 7.68967688526807d+290, 1.299268315200621d+53, &
      -1264.6277624124068d0, 0.0d0, 0.0d0, &
      -9.031039226021334d+117, 4.584528897503238d+188, 60930288797262960.0d0, &
      1.2352160213349951d-119, 0.0d0, -1.953176189377589d+169, &
      4.111966738237991d+175, 2.0319759153856323d+127, 1.1150857029082104d+114, &
      -1.706902182876617d+272 /), &
    (/ -0.2589872516691685d0, -0.22346738493070006d0, 0.0d0, &
      0.32527094427496195d0, 0.0d0, -0.7222657911479473d0, &
      -0.9808817952871323d0, -0.16810127859935164d0, -0.3936823373660445d0, &
      -0.9468315113335848d0, -0.5256939888931811d0, -0.10436572274193168d0, &
      1.0d0, 0.0d0, 0.46110076550394297d0, &
      0.0d0, -0.2805648138746619d0, 0.23696157336235046d0, &
      -0.3262803633697331d0, -0.8141276761889458d0, 0.0d0, &
      0.61124098720029d0, 0.0d0, -0.42639886448159814d0, &
      1.0d0 /), &
    (/ 0, 1, 0, 1, 1 /))
  call run_given('dtrevc-637-short', 'L', 'S', 5, &
    (/ -0.014264745943080751d0, -0.1776510140356826d0, 0.0d0, &
      0.0d0, 0.0d0, 0.4003636792687301d0, &
      -0.014264745943080751d0, 0.0d0, 0.0d0, &
      0.0d0, 5.186365310858328d+305, -3.1218537482696175d+261, &
      -0.011242141602135072d0, -0.22101537408962832d0, 0.0d0, &
      -6.15710942016136d+307, 3.957389699315934d+287, 0.5254738114315881d0, &
      -0.011242141602135072d0, 0.0d0, 5.012219673357193d+257, &
      7.408958122834785d+293, -1.0579139661608412d+277, -4.06165858727325d+280, &
      -1.7236308872234076d0 /), &
    (/ 1.0d0, 0.5370809673331678d0, -0.3371137958019972d0, &
      0.0d0, -0.4757229881361127d0, 0.2675994336605072d0, &
      1.0d0, -0.3569425465539098d0, 0.0d0, &
      -0.4498714841902256d0, -0.09049168368801475d0, -0.8211949318647385d0, &
      -0.9330320525914431d0, -0.6265428001061082d0, -0.436982290353626d0, &
      0.5667717312462628d0, 0.0d0, 0.5522693186067045d0, &
      1.0d0, -0.06429471168667078d0, -0.24811408389359713d0, &
      -0.6433799006044865d0, 0.83845602767542d0, 0.098053143825382d0, &
      -0.7646689261309803d0 /), &
    (/ 1, 0, 0, 1, 0 /))
  call run_given('dtrevc-346-bnd', 'R', 'A', 5, &
    (/ -10.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 2.3082190864953026d+288, &
      1000.0d0, -3.0d0, 0.0d0, &
      0.0d0, 0.1d0, 100000.0d0, &
      1000.0d0, 0.0d0, 0.0d0, &
      0.1d0, 0.1d0, 0.25d0, &
      -7.0d0, -10.0d0, 0.25d0, &
      -1.25d0, -100000.0d0, 1000.0d0, &
      -7.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0 /), &
    (/ 0, 0, 0, 0, 0 /))
  call run_given('dtrevc-619-bnd', 'L', 'A', 5, &
    (/ -1.25d0, -3.0d0, 0.0d0, &
      0.0d0, 0.0d0, 10.0d0, &
      -1.25d0, 0.0d0, 0.0d0, &
      0.0d0, 0.1d0, 7.0d0, &
      -3.0d0, 0.0d0, 0.0d0, &
      1.7254004515984214d+291, 0.0d0, 0.0d0, &
      100.0d0, -0.1d0, -100000.0d0, &
      1.5d0, 100.0d0, 100.0d0, &
      100.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0 /), &
    (/ 0, 0, 0, 0, 0 /))
  call run_given('dtrevc-378-m1', 'R', 'B', 3, &
    (/ 2.0d0, 0.0d0, 0.0d0, &
      -1.0d0, 1.0d0, -1.0d0, &
      0.5d0, 1.0d0, 1.0d0 /), &
    (/ 1.7d+308, 1.7d+308, 1.7d+308, &
      1.7d+308, 1.7d+308, 1.7d+308, &
      1.0d0, 1.0d0, 1.0d0 /), &
    (/ 0, 0, 0 /))
  ! Found by mutating dtrevc3's base.js (ticket 0110; the tag names its line
  ! and mutant): the right real solve's 2x2 block at rows 2:3 must test the
  ! norm of column 2 (1e291 > BIGNUM / XNORM), not only of column 3.
  call run_given('292-m1', 'R', 'A', 4, &
    (/ 2.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.0d+291, 0.0d0, -1.0d0, 0.0d0, &
      0.5d0, 1.0d0, 0.0d0, 0.0d0, &
      0.25d0, 10.0d0, 10.0d0, 0.5d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0, 0, 0, 0 /))

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function
  double precision function sgnrand(lo, hi)
    ! Random sign times 10**U(lo, hi), clamped to the overflow threshold.
    double precision, intent(in) :: lo, hi
    double precision :: e
    e = lo + (hi - lo) * urand()
    sgnrand = min(10.0d0**e, huge(e))
    if (urand() < 0.5d0) sgnrand = -sgnrand
  end function

  double precision function diagv(f, w)
    ! A diagonal entry (or the diagonal of a 2x2 block); W is the cluster.
    integer, intent(in) :: f
    double precision, intent(in) :: w
    select case (f)
    case (2)
      diagv = w
      if (urand() < 0.5d0) diagv = w * (1.0d0 + (2.0d0 * urand() - 1.0d0) * 4.0d-16)
    case (4)
      diagv = sgnrand(-306.0d0, -296.0d0)
    case (5)
      diagv = sgnrand(-300.0d0, 300.0d0)
    case (7)
      diagv = w + (2.0d0 * urand() - 1.0d0) * 1.0d-10
    case default
      diagv = sign(1.0d0 + urand(), urand() - 0.5d0)
    end select
  end function

  double precision function offv(f)
    ! A strictly upper entry outside the 2x2 blocks.
    integer, intent(in) :: f
    select case (f)
    case (3)
      offv = sgnrand(150.0d0, 300.0d0)
    case (4)
      offv = sgnrand(-306.0d0, -290.0d0)
    case (5)
      offv = sgnrand(-5.0d0, 295.0d0)
    case (6)
      offv = sgnrand(40.0d0, 120.0d0)
    case (7)
      offv = sgnrand(0.0d0, 30.0d0)
    case default
      offv = 2.0d0 * urand() - 1.0d0
    end select
  end function

  subroutine pairbc(f, b0, c0, b, c)
    ! The off-diagonals (B above, C below) of a 2x2 block, opposite signs.
    integer, intent(in) :: f
    double precision, intent(in) :: b0, c0
    double precision, intent(out) :: b, c
    double precision :: sw
    select case (f)
    case (2)
      b = b0; c = c0
      if (urand() < 0.5d0) then
        b = sgnrand(-1.0d0, 0.3d0)
        c = sgnrand(-1.0d0, 0.3d0)
      end if
    case (4)
      b = sgnrand(-306.0d0, -290.0d0)
      c = sgnrand(-306.0d0, -290.0d0)
    case (5)
      b = sgnrand(-150.0d0, 150.0d0)
      c = sgnrand(-150.0d0, 150.0d0)
    case (8)
      b = sgnrand(-1.0d0, 1.0d0)
      if (urand() < 0.5d0) then
        c = sgnrand(-300.0d0, -150.0d0)
      else
        c = sgnrand(150.0d0, 300.0d0)
      end if
      if (urand() < 0.5d0) then
        sw = b; b = c; c = sw
      end if
    case default
      b = sgnrand(-1.0d0, 0.3d0)
      c = sgnrand(-1.0d0, 0.3d0)
    end select
    c = sign(c, -b)
  end subroutine

  subroutine run_family(f, pat, n, big)
    ! One T of family F, pattern PAT, order N: with every SIDE x HOWMNY, or
    ! (BIG) SIDE = 'R' and 'L' with HOWMNY = 'B'.
    integer, intent(in) :: f, pat, n
    logical, intent(in) :: big
    double precision :: t(MB, MB), q(MB, MB), w, b0, c0, b, c
    logical :: blk(MB), sel(MB)
    integer :: i, j, k, mid, is, ih
    character(len=64) :: nm
    blk = .false.
    select case (pat)
    case (2)
      blk(1) = .true.
    case (3)
      mid = max(1, n / 2)
      if (mid + 1 > n) mid = n - 1
      blk(mid) = .true.
    case (4)
      blk(max(1, n - 1)) = .true.
    case (5)
      ! sizes 2, 2, 1 repeating: blocks start at 1, 3, 6, 8, ...
      k = 1
      i = 0
      do while (k <= n)
        if (i < 2 .and. k < n) then
          blk(k) = .true.
          k = k + 2
        else
          k = k + 1
        end if
        i = mod(i + 1, 3)
      end do
    case (6)
      k = 1
      do while (k <= n)
        if (k < n .and. urand() < 0.4d0) then
          blk(k) = .true.
          k = k + 2
        else
          k = k + 1
        end if
      end do
    end select
    w = sign(1.0d0 + urand(), urand() - 0.5d0)
    b0 = sgnrand(-1.0d0, 0.3d0)
    c0 = sign(sgnrand(-1.0d0, 0.3d0), -b0)
    t = 0.0d0
    do j = 1, n
      do i = 1, j - 1
        t(i, j) = offv(f)
      end do
    end do
    j = 1
    do while (j <= n)
      if (blk(j) .and. j < n) then
        t(j, j) = diagv(f, w)
        t(j + 1, j + 1) = t(j, j)
        call pairbc(f, b0, c0, b, c)
        t(j, j + 1) = b
        t(j + 1, j) = c
        j = j + 2
      else
        t(j, j) = diagv(f, w)
        j = j + 1
      end if
    end do
    do is = 1, 3
      do ih = 1, 3
        if (big .and. (ih /= 2 .or. is == 3)) cycle
        q = 0.0d0
        sel = .false.
        do j = 1, n
          do i = 1, n
            q(i, j) = 2.0d0 * urand() - 1.0d0
          end do
          sel(j) = urand() < 0.5d0
        end do
        write(nm, '(A,I0,A,I0,A,A,A)') '_f', f, 'p', pat, '_', sides(is), hows(ih)
        call finish(nm, sides(is), hows(ih), n, t, q, sel)
      end do
    end do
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

  subroutine finish(tag, cs, ch, n, t, q, sel0)
    ! Run DTREVC3 (LDT = LDVL = LDVR = MM = N, LWORK = 3*N) and print inputs
    ! and outputs. VL and VR start as Q when HOWMNY = 'B' and as zero
    ! otherwise; only their first M columns are printed (all N when HOWMNY =
    ! 'B'). HOWMNY = 'B' runs again with LWORK = N + 2*N*NBX (blocked; VRB,
    ! VLB), NBX the next of NBS.
    character(*), intent(in) :: tag
    character, intent(in) :: cs, ch
    integer, intent(in) :: n
    double precision, intent(in) :: t(MB, MB), q(MB, MB)
    logical, intent(in) :: sel0(MB)
    double precision :: tp(MB*MB), vl(MB*MB), vr(MB*MB), qp(MB*MB)
    double precision :: vlb(MB*MB), vrb(MB*MB), wk(6000)
    logical :: sel(MB)
    integer :: i, j, m, inf, isel0(MB), isel(MB), ncol, lwb, mb2, infb
    character(len=80) :: nm
    tp = 0.0d0
    qp = 0.0d0
    vl = 0.0d0
    vr = 0.0d0
    do j = 1, n
      do i = 1, n
        tp(i + (j - 1) * n) = t(i, j)
        qp(i + (j - 1) * n) = q(i, j)
        if (ch == 'B') then
          vl(i + (j - 1) * n) = q(i, j)
          vr(i + (j - 1) * n) = q(i, j)
        end if
      end do
    end do
    vlb = vl
    vrb = vr
    sel = sel0
    wk = 0.0d0
    m = -1
    inf = -1
    call DTREVC3(cs, ch, sel, n, tp, max(1, n), vl, max(1, n), vr, max(1, n), n, m, wk, &
                 max(1, 3 * n), inf)
    lwb = 0
    if (ch == 'B') then
      inb = mod(inb, 5) + 1
      lwb = max(1, n + 2 * n * nbs(inb))
      wk = 0.0d0
      mb2 = -1
      infb = -1
      call DTREVC3(cs, ch, sel, n, tp, max(1, n), vlb, max(1, n), vrb, max(1, n), n, mb2, &
                   wk, lwb, infb)
    end if
    do i = 1, n
      isel0(i) = 0
      if (sel0(i)) isel0(i) = 1
      isel(i) = 0
      if (sel(i)) isel(i) = 1
    end do
    ncol = m
    if (ch == 'B') ncol = n
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('side', cs)
    call print_char('howmny', ch)
    call print_int('N', n)
    call print_vals('T', tp, n * n)
    if (ch == 'B') call print_vals('Q', qp, n * n)
    if (ch == 'S') then
      call print_int_array('select0', isel0, n)
      call print_int_array('select', isel, n)
    end if
    call print_int('M', m)
    call print_int('info', inf)
    if (cs /= 'L') call print_vals('VR', vr, n * ncol)
    if (cs /= 'R') call print_vals('VL', vl, n * ncol)
    if (ch == 'B') then
      call print_int('lworkb', lwb)
      call print_int('Mb', mb2)
      call print_int('infob', infb)
      if (cs /= 'L') call print_vals('VRb', vrb, n * n)
      if (cs /= 'R') call print_vals('VLb', vlb, n * n)
    end if
    call end_test()
  end subroutine

  subroutine run_given(tag, cs, ch, n, tv, qv, sv)
    ! A case found by mutating base.js (ticket 0110): T and Q as N*N,
    ! column-major; SV the input SELECT as 0/1.
    character(*), intent(in) :: tag
    character, intent(in) :: cs, ch
    integer, intent(in) :: n, sv(*)
    double precision, intent(in) :: tv(*), qv(*)
    double precision :: t(MB, MB), q(MB, MB)
    logical :: sel(MB)
    integer :: i, j
    t = 0.0d0
    q = 0.0d0
    sel = .false.
    do j = 1, n
      do i = 1, n
        t(i, j) = tv(i + (j - 1) * n)
        q(i, j) = qv(i + (j - 1) * n)
      end do
      sel(j) = sv(j) /= 0
    end do
    call finish('_' // tag // '_' // cs // ch, cs, ch, n, t, q, sel)
  end subroutine

end program
