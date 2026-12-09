program test_zlatbs
  use test_utils
  implicit none
  ! Signed-zero case (ticket 0152).
  double precision :: nz, di
  integer :: isz
  character(len=8) :: sznm

  integer, parameter :: NMAX = 5, KDMAX = 2
  complex*16 :: AB(KDMAX+1, NMAX), X(NMAX)
  double precision :: CNORM(NMAX), SCALE
  double precision :: X_r(2*NMAX)
  equivalence (X, X_r)
  integer :: INFO, n, kd
  ! Battery (ticket 0110): every UPLO x TRANS x DIAG x NORMIN over input
  ! families chosen to reach each scaling branch of the careful solve.
  integer :: iseed, fam, ic, iu, it, idg, inm, ik, irep, kdb
  character :: cu, ct, cdg, cnm
  integer, parameter :: kds(4) = (/ 0, 1, 3, 8 /)

  ! Test 1: Upper, non-unit, no-transpose, 4x4, kd=2
  n = 4
  kd = 2
  AB = (0.0d0, 0.0d0)
  ! Band storage: AB(kd+1+i-j, j) = A(i,j) for max(1,j-kd)<=i<=j
  ! Diagonal: AB(3, j) = A(j,j)
  AB(3,1) = (2.0d0, 1.0d0)
  AB(3,2) = (3.0d0, -1.0d0)
  AB(3,3) = (4.0d0, 2.0d0)
  AB(3,4) = (5.0d0, 0.0d0)
  ! Superdiag 1: AB(2,j) = A(j-1,j)
  AB(2,2) = (1.0d0, 0.5d0)
  AB(2,3) = (2.0d0, -1.0d0)
  AB(2,4) = (1.5d0, 1.0d0)
  ! Superdiag 2: AB(1,j) = A(j-2,j)
  AB(1,3) = (0.5d0, 0.0d0)
  AB(1,4) = (0.3d0, 0.2d0)

  X(1) = (1.0d0, 0.0d0)
  X(2) = (2.0d0, 1.0d0)
  X(3) = (-1.0d0, 3.0d0)
  X(4) = (0.5d0, -0.5d0)

  CNORM = 0.0d0
  call ZLATBS('U', 'N', 'N', 'N', n, kd, AB, kd+1, X, SCALE, CNORM, INFO)
  call begin_test('upper_notrans_nonunit_4x4')
  call print_int('info', INFO)
  call print_scalar('scale', SCALE)
  call print_array('X', X_r, 2*n)
  call print_array('cnorm', CNORM, n)
  call end_test()

  ! Test 2: Lower, non-unit, no-transpose, 4x4, kd=2
  n = 4
  kd = 2
  AB = (0.0d0, 0.0d0)
  ! Band storage lower: AB(1+i-j, j) = A(i,j) for j<=i<=min(n,j+kd)
  ! Diagonal: AB(1,j) = A(j,j)
  AB(1,1) = (3.0d0, 0.0d0)
  AB(1,2) = (4.0d0, 1.0d0)
  AB(1,3) = (2.0d0, -1.0d0)
  AB(1,4) = (5.0d0, 2.0d0)
  ! Subdiag 1: AB(2,j) = A(j+1,j)
  AB(2,1) = (1.0d0, 1.0d0)
  AB(2,2) = (0.5d0, -0.5d0)
  AB(2,3) = (2.0d0, 0.0d0)
  ! Subdiag 2: AB(3,j) = A(j+2,j)
  AB(3,1) = (0.2d0, 0.1d0)
  AB(3,2) = (0.3d0, -0.2d0)

  X(1) = (1.0d0, 0.0d0)
  X(2) = (0.0d0, 1.0d0)
  X(3) = (2.0d0, -1.0d0)
  X(4) = (-1.0d0, 0.5d0)

  CNORM = 0.0d0
  call ZLATBS('L', 'N', 'N', 'N', n, kd, AB, kd+1, X, SCALE, CNORM, INFO)
  call begin_test('lower_notrans_nonunit_4x4')
  call print_int('info', INFO)
  call print_scalar('scale', SCALE)
  call print_array('X', X_r, 2*n)
  call print_array('cnorm', CNORM, n)
  call end_test()

  ! Test 3: Upper, conjugate-transpose, non-unit, 4x4, kd=2
  n = 4
  kd = 2
  AB = (0.0d0, 0.0d0)
  AB(3,1) = (2.0d0, 1.0d0)
  AB(3,2) = (3.0d0, -1.0d0)
  AB(3,3) = (4.0d0, 2.0d0)
  AB(3,4) = (5.0d0, 0.0d0)
  AB(2,2) = (1.0d0, 0.5d0)
  AB(2,3) = (2.0d0, -1.0d0)
  AB(2,4) = (1.5d0, 1.0d0)
  AB(1,3) = (0.5d0, 0.0d0)
  AB(1,4) = (0.3d0, 0.2d0)

  X(1) = (1.0d0, 2.0d0)
  X(2) = (-1.0d0, 1.0d0)
  X(3) = (0.5d0, -0.5d0)
  X(4) = (3.0d0, 0.0d0)

  CNORM = 0.0d0
  call ZLATBS('U', 'C', 'N', 'N', n, kd, AB, kd+1, X, SCALE, CNORM, INFO)
  call begin_test('upper_conjtrans_nonunit_4x4')
  call print_int('info', INFO)
  call print_scalar('scale', SCALE)
  call print_array('X', X_r, 2*n)
  call print_array('cnorm', CNORM, n)
  call end_test()

  ! Test 4: Upper, transpose, non-unit, 4x4, kd=2
  n = 4
  kd = 2
  AB = (0.0d0, 0.0d0)
  AB(3,1) = (2.0d0, 1.0d0)
  AB(3,2) = (3.0d0, -1.0d0)
  AB(3,3) = (4.0d0, 2.0d0)
  AB(3,4) = (5.0d0, 0.0d0)
  AB(2,2) = (1.0d0, 0.5d0)
  AB(2,3) = (2.0d0, -1.0d0)
  AB(2,4) = (1.5d0, 1.0d0)
  AB(1,3) = (0.5d0, 0.0d0)
  AB(1,4) = (0.3d0, 0.2d0)

  X(1) = (1.0d0, 2.0d0)
  X(2) = (-1.0d0, 1.0d0)
  X(3) = (0.5d0, -0.5d0)
  X(4) = (3.0d0, 0.0d0)

  CNORM = 0.0d0
  call ZLATBS('U', 'T', 'N', 'N', n, kd, AB, kd+1, X, SCALE, CNORM, INFO)
  call begin_test('upper_trans_nonunit_4x4')
  call print_int('info', INFO)
  call print_scalar('scale', SCALE)
  call print_array('X', X_r, 2*n)
  call print_array('cnorm', CNORM, n)
  call end_test()

  ! Test 5: Lower, unit diagonal, no-transpose, 4x4, kd=2 (reuse full AB size)
  n = 4
  kd = 2
  AB = (0.0d0, 0.0d0)
  ! Diagonal ignored for unit
  AB(1,1) = (999.0d0, 999.0d0)
  AB(1,2) = (999.0d0, 999.0d0)
  AB(1,3) = (999.0d0, 999.0d0)
  AB(1,4) = (999.0d0, 999.0d0)
  ! Subdiag 1: AB(2,j) = A(j+1,j)
  AB(2,1) = (0.5d0, 0.5d0)
  AB(2,2) = (1.0d0, -1.0d0)
  AB(2,3) = (-0.5d0, 0.25d0)
  ! Subdiag 2: all zero (already init)

  X(1) = (1.0d0, 0.0d0)
  X(2) = (2.0d0, 1.0d0)
  X(3) = (-1.0d0, 2.0d0)
  X(4) = (0.5d0, -0.5d0)

  CNORM = 0.0d0
  call ZLATBS('L', 'N', 'U', 'N', n, kd, AB, kd+1, X, SCALE, CNORM, INFO)
  call begin_test('lower_notrans_unit_4x4')
  call print_int('info', INFO)
  call print_scalar('scale', SCALE)
  call print_array('X', X_r, 2*n)
  call print_array('cnorm', CNORM, n)
  call end_test()

  ! Test 6: N=0
  call ZLATBS('U', 'N', 'N', 'N', 0, 0, AB, 1, X, SCALE, CNORM, INFO)
  call begin_test('n0')
  call print_int('info', INFO)
  call print_scalar('scale', SCALE)
  call end_test()

  ! Test 7: N=1, upper, non-unit (kd=2 but only 1 element matters)
  n = 1
  kd = 2
  AB = (0.0d0, 0.0d0)
  AB(3,1) = (3.0d0, 4.0d0)
  X(1) = (5.0d0, -2.0d0)
  CNORM = 0.0d0
  call ZLATBS('U', 'N', 'N', 'N', n, kd, AB, kd+1, X, SCALE, CNORM, INFO)
  call begin_test('n1_upper')
  call print_int('info', INFO)
  call print_scalar('scale', SCALE)
  call print_array('X', X_r, 2*n)
  call end_test()

  ! Test 8: Lower, conjugate-transpose, non-unit, 4x4, kd=2
  n = 4
  kd = 2
  AB = (0.0d0, 0.0d0)
  AB(1,1) = (3.0d0, 0.0d0)
  AB(1,2) = (4.0d0, 1.0d0)
  AB(1,3) = (2.0d0, -1.0d0)
  AB(1,4) = (5.0d0, 2.0d0)
  AB(2,1) = (1.0d0, 1.0d0)
  AB(2,2) = (0.5d0, -0.5d0)
  AB(2,3) = (2.0d0, 0.0d0)
  AB(3,1) = (0.2d0, 0.1d0)
  AB(3,2) = (0.3d0, -0.2d0)

  X(1) = (1.0d0, -1.0d0)
  X(2) = (2.0d0, 0.0d0)
  X(3) = (0.0d0, 3.0d0)
  X(4) = (-1.0d0, 1.0d0)

  CNORM = 0.0d0
  call ZLATBS('L', 'C', 'N', 'N', n, kd, AB, kd+1, X, SCALE, CNORM, INFO)
  call begin_test('lower_conjtrans_nonunit_4x4')
  call print_int('info', INFO)
  call print_scalar('scale', SCALE)
  call print_array('X', X_r, 2*n)
  call print_array('cnorm', CNORM, n)
  call end_test()

  ! Test 9: Singular matrix (zero diagonal), upper, non-unit, kd=2
  n = 3
  kd = 2
  AB = (0.0d0, 0.0d0)
  ! Diagonal: AB(kd+1, j) = AB(3, j)
  AB(3,1) = (2.0d0, 0.0d0)
  AB(3,2) = (0.0d0, 0.0d0)  ! Singular!
  AB(3,3) = (3.0d0, 1.0d0)
  ! Superdiag 1: AB(2, j)
  AB(2,2) = (1.0d0, -1.0d0)
  AB(2,3) = (0.5d0, 0.5d0)
  ! Superdiag 2: all zero

  X(1) = (1.0d0, 0.0d0)
  X(2) = (2.0d0, 1.0d0)
  X(3) = (-1.0d0, 0.0d0)

  CNORM = 0.0d0
  call ZLATBS('U', 'N', 'N', 'N', n, kd, AB, kd+1, X, SCALE, CNORM, INFO)
  call begin_test('singular_upper')
  call print_int('info', INFO)
  call print_scalar('scale', SCALE)
  call print_array('X', X_r, 2*n)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs (complex
  ! arrays interleaved re, im), unused band slots are 0 here and poisoned by
  ! the JS test. Entries have the modulus of the dlatbs families and a random
  ! phase (a quarter of them real). Families (entry/xentry): 1 well
  ! conditioned; 2 one diagonal below SMLNUM; 3 one small diagonal and a huge
  ! right-hand side; 4 one column norm above BIGNUM; 5 one column norm and its
  ! diagonal above BIGNUM; 6 one zero diagonal; 7 log-uniform over the whole
  ! range; 8 large off-diagonals (growth); 9 one column of off-diagonals near
  ! BIGNUM / KD; 10 log-uniform over half the range. The special column is
  ! the first, middle or last (REP = 1, 2, 3).
  ! ========================================================================
  iseed = 20261205
  ic = 0
  do fam = 1, 10
    do iu = 1, 2
      do it = 1, 3
        do idg = 1, 2
          do inm = 1, 2
            cu = 'U'; if (iu == 2) cu = 'L'
            ct = 'N'; if (it == 2) ct = 'T'; if (it == 3) ct = 'C'
            cdg = 'N'; if (idg == 2) cdg = 'U'
            cnm = 'N'; if (inm == 2) cnm = 'Y'
            if (fam == 1) then
              do ik = 1, 4
                call run_case(fam, 1, cu, ct, cdg, cnm, 7, kds(ik))
              end do
            else if (fam == 7) then
              do irep = 1, 2
                call run_case(fam, irep, cu, ct, cdg, cnm, 6, 2 + irep)
              end do
            else if (fam == 8) then
              do irep = 1, 3
                kdb = 1 + irep
                call run_case(fam, irep, cu, ct, cdg, cnm, 5, kdb)
              end do
            else
              do irep = 1, 3
                call run_case(fam, irep, cu, ct, cdg, cnm, 5, 2)
              end do
            end if
          end do
        end do
      end do
    end do
  end do

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant from the code. Tags give base.js line, occurrence, mutant.
  call run_given('339-izamax-offset', 'L', 'N', 'U', 'N', 3, 1, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, -1.043475920122125d+292, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('421-izamax-offset', 'L', 'N', 'N', 'Y', 5, 5, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      -1.0020841800044864d-292, 0.0d0, 0.0d0, 0.5d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('206-delete-stmt', 'U', 'N', 'N', 'N', 1, 0, &
    (/ 0.0d0, 1.0d0 /), &
    (/ 0.0d0, 0.0d0 /))
  call run_given('212-boundary', 'L', 'N', 'N', 'Y', 3, 3, &
    (/ 0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.0020841800044864d-292, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('218-boundary', 'L', 'N', 'N', 'Y', 4, 0, &
    (/ -1.0020841800044864d-292, 0.0d0, 1.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 1.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('230-delete-stmt', 'L', 'N', 'U', 'Y', 4, 1, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      -0.7064015869372345d0, -0.25531178235740865d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ -0.5134543271332301d0, 0.0d0, 6.727807494451109d-56, 1.6036383893058695d-55, &
      0.0d0, 0.0d0, 6.191042788873276d+186, -6.931389291144008d+186 /))
  call run_given('262-boundary-1', 'U', 'C', 'N', 'N', 2, 2, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      -1.0020841800044864d-292, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, -1.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('284-boundary', 'U', 'C', 'N', 'Y', 4, 4, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, -9.9792015476736d+291, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('316-boundary', 'U', 'N', 'U', 'Y', 4, 0, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, -9.60010694718581d+298, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('321-boundary', 'L', 'N', 'U', 'N', 5, 0, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      -3.9672661819344063d+291, -9.156705879887742d+291 /))
  call run_given('322-delete-stmt', 'U', 'N', 'U', 'N', 5, 4, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, -1.3557418788703206d+300, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0 /))
  call run_given('322-count-short', 'U', 'N', 'U', 'N', 5, 4, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, -1.3557418788703206d+300, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0 /))
  call run_given('323-delete-stmt', 'L', 'N', 'U', 'Y', 3, 2, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, -1.1797473537605941d+292 /))
  call run_given('331-count-short', 'U', 'N', 'U', 'Y', 5, 5, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      -9.9792015476736d+291, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0 /))
  call run_given('332-delete-stmt', 'U', 'N', 'U', 'N', 3, 2, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 1.0d0, &
      1.720705365509226d+294, 0.0d0 /))
  call run_given('339-plus-one-dropped', 'L', 'N', 'U', 'N', 3, 1, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, -1.043475920122125d+292, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('339-count-short', 'L', 'N', 'U', 'Y', 4, 2, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 1.552123306942005d+292, 0.0d0 /))
  call run_given('339-plus-one-dropped-1', 'L', 'N', 'U', 'N', 3, 1, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, -1.043475920122125d+292, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('347-boundary', 'U', 'N', 'N', 'Y', 5, 4, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, -2.084703396440309d+237, 0.0d0, 1.0020841800044864d-292, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, -1.0d+100, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('349-boundary', 'U', 'N', 'U', 'Y', 4, 2, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, -9.9792015476736d+291, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.5d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('353-delete-stmt', 'U', 'N', 'U', 'Y', 4, 1, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      6.874002082924015d+299, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, -9.802805923256514d+291, -1.8680095181925977d+291 /))
  call run_given('372-delete-stmt-1', 'L', 'N', 'N', 'N', 5, 4, &
    (/ 0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, -4.8770852164047506d+291, 0.0d0, -1.0d-300, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.5d0, 0.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ 1.0d0, 1.0d0, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('390-delete-stmt', 'U', 'N', 'N', 'Y', 4, 4, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.3509828593681092d+236, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, -1.882543886636754d+153, 0.0d0, 0.0d0 /))
  call run_given('392-delete-stmt', 'U', 'N', 'N', 'Y', 4, 4, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, -5.923537993347661d+291, -7.383756979564556d+291, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('403-boundary-1', 'L', 'N', 'N', 'N', 3, 0, &
    (/ 0.0d0, 1.0d0, 1.0d0, 0.0d0, &
      0.0d0, 1.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.1946528703880744d+300, 0.0d0 /))
  call run_given('404-delete-stmt-1', 'L', 'N', 'N', 'N', 4, 3, &
    (/ 0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, -5.814688922862377d+299, 0.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, -9.9792015476736d+291, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('404-count-short-1', 'L', 'N', 'N', 'N', 4, 3, &
    (/ 0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, -5.814688922862377d+299, 0.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, -9.9792015476736d+291, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0 /))
  call run_given('405-delete-stmt-1', 'L', 'N', 'N', 'Y', 5, 2, &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      8.86140143418261d+291, -4.589120629418836d+291, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('413-count-short-1', 'U', 'N', 'N', 'Y', 4, 4, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, -9.707492876324589d+291, 0.0d0, 0.0d0 /))
  call run_given('421-plus-one-dropped-2', 'L', 'N', 'N', 'Y', 5, 5, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      -1.0020841800044864d-292, 0.0d0, 0.0d0, 0.5d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('421-count-short-1', 'L', 'N', 'N', 'Y', 2, 0, &
    (/ 1.970900187720964d-300, 0.0d0, 0.0d0, 1.0d0 /), &
    (/ 1.0d0, 0.42267188328750943d0, 0.0d0, 0.0d0 /))
  call run_given('421-plus-one-dropped-3', 'L', 'N', 'N', 'Y', 5, 5, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      -1.0020841800044864d-292, 0.0d0, 0.0d0, 0.5d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('422-delete-stmt-1', 'L', 'N', 'N', 'Y', 5, 3, &
    (/ 0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, -1.0d+300, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('435-boundary', 'U', 'T', 'U', 'Y', 3, 0, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, -1.0d+300, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('445-boundary', 'L', 'T', 'N', 'Y', 2, 1, &
    (/ 0.0d0, 1.0d0, 0.0d0, 4.142661763963017d+85, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 9.9792015476736d+291, 0.0d0 /))
  call run_given('536-boundary-2', 'U', 'T', 'U', 'Y', 5, 3, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      -9.9792015476736d+291, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.5d0, &
      0.0d0, 0.0d0 /))
  call run_given('555-delete-stmt-3', 'L', 'T', 'N', 'N', 4, 1, &
    (/ 1.0d0, 0.0d0, 0.0d0, -9.430865203377282d+299, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 6.390581640223411d-293, 1.0d0, 0.0d0, &
      -9.7834152694993d-301, -2.069972382551983d-301, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.0d0, 0.0d0 /))
  call run_given('572-delete-stmt-1', 'L', 'T', 'N', 'Y', 5, 3, &
    (/ 0.0d0, 1.0d0, 0.0d0, 9.690345904179588d+299, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 1.2042802099853447d+40, &
      0.0d0, 0.0d0 /))
  call run_given('596-boundary-1', 'U', 'C', 'U', 'Y', 3, 0, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), &
    (/ -9.9792015476736d+291, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('607-boundary-1', 'L', 'C', 'N', 'N', 3, 1, &
    (/ 0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 4.147688570350983d+187, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, -1.3096845817441514d+123, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0 /))
  call run_given('694-boundary-4', 'U', 'C', 'U', 'N', 3, 3, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      -9.9792015476736d+291, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.5d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('713-delete-stmt-5', 'L', 'C', 'N', 'Y', 3, 1, &
    (/ 0.0d0, 1.0d0, 0.0d0, -2.9694532421828376d+289, &
      1.0d-300, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      1.7881380038194525d+292, 0.0d0 /))
  call run_given('730-delete-stmt-2', 'L', 'C', 'N', 'N', 4, 2, &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, -1.5027333666868727d+294, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.8750816807914445d0, 0.6957504512110154d0 /))
  call run_given('734-delete-stmt-1', 'L', 'C', 'N', 'N', 5, 3, &
    (/ 0.0d0, 3.759894062976357d+170, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, -8.483551033821275d+192, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 8.271811260276485d+149, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /))
  call run_given('348-boundary', 'L', 'N', 'N', 'N', 1, 0, &
    (/ 1.0d0, 0.0d0 /), &
    (/ 1.254160315261464d+292, 2.6071900669217874d+292 /))
  call run_given('535-boundary-1', 'U', 'T', 'N', 'N', 2, 1, &
    (/ 0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      -1.3675182149745297d0, 0.0d0, 1.0d0, 0.0d0 /), &
    (/ 4.54534142271943d+291, 0.0d0, 3.763364358826536d+291, 0.0d0 /))
  call run_given('693-boundary-2', 'U', 'C', 'N', 'N', 2, 1, &
    (/ 0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      -0.7067084304314021d0, 0.0d0, 1.0d0, 0.0d0 /), &
    (/ 9.590602765517573d+291, 0.0d0, 3.201441720363612d+291, 0.0d0 /))
  call run_given('365-boundary-1', 'U', 'N', 'N', 'N', 2, 1, &
    (/ 0.0d0, 0.0d0, 1.0d0, 0.0d0, &
      3.0d0, 0.0d0, 1.0020841800044864d-292, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 1.0d0, 0.0d0 /))
  ! NORMIN = 'Y' with a CNORM that understates column 3 (0, while
  ! |A(2,3)| = 2**500) and states 2**480 for column 2: GROW = 1/(1+2**480) >
  ! SMLNUM takes the unscaled solve, which the careful solve would rescale.
  call run_given('231-delete-grow', 'U', 'N', 'U', 'Y', 3, 2, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0, 0.0d0, 1.0d0, 0.0d0, &
      0.0d0, 0.0d0, 2.0d0**500, 0.0d0, 1.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0, 0.0d0 /), (/ 0.0d0, 2.0d0**480, 0.0d0 /))



  ! Signed zeros (ticket 0152): gfortran forms A(J,J)*TSCAL and -X(J)*TSCAL as
  ! complex products with ( TSCAL, +0 ). Off-diagonals near 1e150 force the
  ! careful solve; the diagonal's imaginary part is +0 (_p) or -0 (_m) and x
  ! has -0 imaginary parts. Printed as IEEE bit patterns.
  nz = -0.0d0
  n = 3
  kd = 2
  call begin_test('signed_zeros')
  do isz = 1, 2
    if (isz == 1) then
      di = 0.0d0
    else
      di = nz
    end if
    do iu = 1, 2
      cu = 'U'
      if (iu == 2) cu = 'L'
      do it = 1, 3
        ct = 'N'
        if (it == 2) ct = 'T'
        if (it == 3) ct = 'C'
        do idg = 1, 2
          cdg = 'N'
          if (idg == 2) cdg = 'U'
          AB = (0.0d0, 0.0d0)
          if (iu == 1) then
            AB(3,1) = dcmplx(2.0d0, di)
            AB(3,2) = dcmplx(2.0d0, di)
            AB(3,3) = dcmplx(2.0d0, di)
            AB(2,2) = dcmplx(1.0d150, 0.0d0)
            AB(1,3) = dcmplx(1.0d150, 0.0d0)
            AB(2,3) = dcmplx(-1.0d150, 0.0d0)
          else
            AB(1,1) = dcmplx(2.0d0, di)
            AB(1,2) = dcmplx(2.0d0, di)
            AB(1,3) = dcmplx(2.0d0, di)
            AB(2,1) = dcmplx(1.0d150, 0.0d0)
            AB(3,1) = dcmplx(1.0d150, 0.0d0)
            AB(2,2) = dcmplx(-1.0d150, 0.0d0)
          end if
          x(1) = dcmplx(1.0d0, nz)
          x(2) = dcmplx(2.0d0, nz)
          x(3) = dcmplx(3.0d0, nz)
          cnorm = 0.0d0
          call zlatbs(cu, ct, cdg, 'N', n, kd, AB, KDMAX+1, X, SCALE, CNORM, INFO)
          sznm = 'x_' // cu // ct // cdg // '_p'
          if (isz == 2) sznm = 'x_' // cu // ct // cdg // '_m'
          call print_bits(trim(sznm), X_r, 6)
        end do
      end do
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

  double precision function sgnrand(lo, hi)
    ! Random sign times 10**U(lo, hi).
    double precision, intent(in) :: lo, hi
    double precision :: e
    e = lo + (hi - lo) * urand()
    sgnrand = 10.0d0**e
    if (urand() < 0.5d0) sgnrand = -sgnrand
  end function

  double precision function moder(isdiag)
    logical, intent(in) :: isdiag
    if (isdiag) then
      moder = sign(1.0d0 + urand(), urand() - 0.5d0)
    else
      moder = 2.0d0 * urand() - 1.0d0
    end if
  end function

  complex*16 function phased(m)
    ! Modulus |m| with a random phase; a quarter of the values stay real.
    double precision, intent(in) :: m
    double precision :: th
    if (urand() < 0.25d0) then
      phased = dcmplx(m, 0.0d0)
    else
      th = 6.283185307179586d0 * urand()
      phased = dcmplx(abs(m) * cos(th), abs(m) * sin(th))
    end if
  end function

  complex*16 function entry(f, isdiag, sp)
    ! sp: this entry is in the family's special column.
    integer, intent(in) :: f
    logical, intent(in) :: isdiag, sp
    double precision :: m
    m = moder(isdiag)
    select case (f)
    case (2)
      if (isdiag .and. sp) m = sign(1.0d-300 * (1.0d0 + urand()), urand() - 0.5d0)
    case (3)
      if (isdiag .and. sp) m = sign(1.0d-200 * (1.0d0 + urand()), urand() - 0.5d0)
    case (4)
      if (.not. isdiag .and. sp) m = sgnrand(299.0d0, 300.0d0)
    case (5)
      if (sp) m = sgnrand(299.0d0, 300.0d0)
    case (6)
      if (isdiag .and. sp) m = 0.0d0
    case (7)
      if (isdiag) then
        m = sgnrand(-300.0d0, 300.0d0)
      else
        m = sgnrand(-5.0d0, 295.0d0)
      end if
    case (8)
      if (.not. isdiag) m = sgnrand(40.0d0, 120.0d0)
    case (9)
      if (.not. isdiag .and. sp) m = sgnrand(290.0d0, 291.3d0)
    case (10)
      if (isdiag) then
        m = sgnrand(-150.0d0, 150.0d0)
      else
        m = sgnrand(-5.0d0, 150.0d0)
      end if
    end select
    entry = phased(m)
  end function

  complex*16 function xentry(f)
    integer, intent(in) :: f
    double precision :: m
    select case (f)
    case (3)
      m = sgnrand(149.0d0, 151.0d0)
    case (5, 9)
      m = sgnrand(-1.0d0, 300.0d0)
    case (7)
      m = sgnrand(-5.0d0, 300.0d0)
    case (10)
      m = sgnrand(-5.0d0, 150.0d0)
    case default
      m = 2.0d0 * urand() - 1.0d0
    end select
    xentry = phased(m)
  end function

  subroutine run_case(f, rep, cu, ct, cdg, cnm, n, kd)
    integer, intent(in) :: f, rep, n, kd
    character, intent(in) :: cu, ct, cdg, cnm
    complex*16 :: ab(9, 9), x0(9)
    integer :: i, j, jsp
    character(len=64) :: nm
    jsp = 1
    if (rep == 2) jsp = (n + 1) / 2
    if (rep == 3) jsp = n
    ab = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        if (cu == 'U' .and. i <= j .and. j - i <= kd) then
          ab(kd + 1 + i - j, j) = entry(f, i == j, j == jsp)
        else if (cu == 'L' .and. i >= j .and. i - j <= kd) then
          ab(1 + i - j, j) = entry(f, i == j, j == jsp)
        end if
      end do
    end do
    do i = 1, n
      x0(i) = xentry(f)
    end do
    write(nm, '(A,I0,A,I0,A,A,A,A,A)') '_f', f, 'r', rep, '_', cu, ct, cdg, cnm
    call finish(nm, cu, ct, cdg, cnm, n, kd, ab, x0)
  end subroutine

  subroutine finish(tag, cu, ct, cdg, cnm, n, kd, ab, x0, cnv)
    ! Column norms (NORMIN = 'Y', or CNV when given) or a stale CNORM
    ! (NORMIN = 'N'), solve, print.
    character(*), intent(in) :: tag
    integer, intent(in) :: n, kd
    character, intent(in) :: cu, ct, cdg, cnm
    complex*16, intent(in) :: ab(9, 9), x0(9)
    double precision, intent(in), optional :: cnv(*)
    complex*16 :: abp(81), xb(9)
    double precision :: abr(162), x0r(18), xbr(18), cn0(9), cn(9), sc
    double precision :: dzasum
    external :: dzasum
    integer :: i, j, ldab, inf, jl
    character(len=80) :: nm
    ldab = kd + 1
    cn0 = 3.0d0
    if (present(cnv)) then
      cn0(1:n) = cnv(1:n)
    else if (cnm == 'Y') then
      do j = 1, n
        if (cu == 'U') then
          jl = min(kd, j - 1)
          cn0(j) = dzasum(jl, ab(kd + 1 - jl, j), 1)
        else
          jl = min(kd, n - j)
          cn0(j) = 0.0d0
          if (jl > 0) cn0(j) = dzasum(jl, ab(2, j), 1)
        end if
      end do
    else
      cn0 = 3.0d0
    end if
    do j = 1, n
      do i = 1, ldab
        abp(i + (j - 1) * ldab) = ab(i, j)
      end do
    end do
    do i = 1, ldab * n
      abr(2 * i - 1) = dble(abp(i)); abr(2 * i) = dimag(abp(i))
    end do
    xb = x0
    cn = cn0
    sc = -1.0d0
    call zlatbs(cu, ct, cdg, cnm, n, kd, abp, ldab, xb, sc, cn, inf)
    do i = 1, n
      x0r(2 * i - 1) = dble(x0(i)); x0r(2 * i) = dimag(x0(i))
      xbr(2 * i - 1) = dble(xb(i)); xbr(2 * i) = dimag(xb(i))
    end do
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_char('trans', ct)
    call print_char('diag', cdg)
    call print_char('normin', cnm)
    call print_int('N', n)
    call print_int('kd', kd)
    call print_array('AB', abr, 2 * ldab * n)
    call print_array('x0', x0r, 2 * n)
    call print_array('cnorm0', cn0, n)
    call print_array('x', xbr, 2 * n)
    call print_scalar('scale', sc)
    call print_array('cnorm', cn, n)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, ct, cdg, cnm, n, kd, abv, xv, cnv)
    ! A case found by mutating base.js (ticket 0110): AB as LDAB*N complex
    ! entries, column-major, interleaved (re, im); x likewise. CNV, when
    ! given, is the input CNORM.
    character(*), intent(in) :: tag
    integer, intent(in) :: n, kd
    character, intent(in) :: cu, ct, cdg, cnm
    double precision, intent(in) :: abv(*), xv(*)
    double precision, intent(in), optional :: cnv(*)
    complex*16 :: ab(9, 9), x0(9)
    integer :: i, j, k
    ab = (0.0d0, 0.0d0)
    x0 = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, kd + 1
        k = i + (j - 1) * (kd + 1)
        ab(i, j) = dcmplx(abv(2 * k - 1), abv(2 * k))
      end do
      x0(j) = dcmplx(xv(2 * j - 1), xv(2 * j))
    end do
    call finish('_' // tag // '_' // cu // ct // cdg // cnm, cu, ct, cdg, cnm, n, kd, ab, x0, cnv)
  end subroutine

end program
