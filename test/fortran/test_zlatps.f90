program test_zlatps
  use test_utils
  implicit none
  ! Signed-zero case (ticket 0152).
  double precision :: nz, di
  integer :: isz
  character(len=8) :: sznm
  integer, parameter :: NMAX = 4
  integer, parameter :: APMAX = NMAX*(NMAX+1)/2
  complex*16 :: AP(APMAX), x(NMAX)
  double precision :: x_r(2*NMAX), AP_r(2*APMAX)
  double precision :: scale, cnorm(NMAX)
  integer :: info, n
  equivalence (x, x_r)
  equivalence (AP, AP_r)
  ! Battery (ticket 0110): every UPLO x TRANS x DIAG x NORMIN over input
  ! families chosen to reach each scaling branch of the careful solve.
  integer :: iseed, fam, ic, iu, it, idg, inm, ik, irep
  character :: cu, ct, cdg, cnm
  integer, parameter :: nbs(4) = (/ 1, 2, 4, 7 /)

  ! Test 1: Upper triangular, no transpose, non-unit, 3x3
  ! A = [[2+i, 1+i, 0.5], [0, 3+0.5i, 1-i], [0, 0, 4-i]]
  ! Upper packed: col-major => A(1,1), A(1,2), A(2,2), A(1,3), A(2,3), A(3,3)
  n = 3
  AP = (0.0d0, 0.0d0)
  AP(1) = (2.0d0, 1.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (3.0d0, 0.5d0)
  AP(4) = (0.5d0, 0.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (4.0d0, -1.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('U', 'N', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('upper_N_nonunit')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_array('cnorm', cnorm, n)
  call print_int('info', info)
  call end_test()

  ! Test 2: Lower triangular, no transpose, non-unit, 3x3
  ! A = [[2+i, 0, 0], [1+i, 3+0.5i, 0], [0.5, 1-i, 4-i]]
  ! Lower packed: col-major => A(1,1), A(2,1), A(3,1), A(2,2), A(3,2), A(3,3)
  AP = (0.0d0, 0.0d0)
  AP(1) = (2.0d0, 1.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (0.5d0, 0.0d0)
  AP(4) = (3.0d0, 0.5d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (4.0d0, -1.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('L', 'N', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('lower_N_nonunit')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_array('cnorm', cnorm, n)
  call print_int('info', info)
  call end_test()

  ! Test 3: Upper triangular, conjugate-transpose, non-unit, 3x3
  AP = (0.0d0, 0.0d0)
  AP(1) = (2.0d0, 1.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (3.0d0, 0.5d0)
  AP(4) = (0.5d0, 0.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (4.0d0, -1.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('U', 'C', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('upper_C_nonunit')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 4: Lower triangular, conjugate-transpose, non-unit, 3x3
  AP = (0.0d0, 0.0d0)
  AP(1) = (2.0d0, 1.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (0.5d0, 0.0d0)
  AP(4) = (3.0d0, 0.5d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (4.0d0, -1.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('L', 'C', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('lower_C_nonunit')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 5: Upper triangular, unit diagonal, no transpose
  AP = (0.0d0, 0.0d0)
  AP(1) = (99.0d0, 99.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (99.0d0, 99.0d0)
  AP(4) = (0.5d0, 0.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (99.0d0, 99.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('U', 'N', 'U', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('upper_N_unit')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 6: Lower triangular, unit diagonal, no transpose
  AP = (0.0d0, 0.0d0)
  AP(1) = (99.0d0, 99.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (0.5d0, 0.0d0)
  AP(4) = (99.0d0, 99.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (99.0d0, 99.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('L', 'N', 'U', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('lower_N_unit')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 7: N=0
  scale = 0.0d0
  call zlatps('U', 'N', 'N', 'N', 0, AP, x, scale, cnorm, info)
  call begin_test('n_zero')
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 8: N=1
  AP(1) = (5.0d0, 2.0d0)
  x(1) = (10.0d0, -3.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('U', 'N', 'N', 'N', 1, AP, x, scale, cnorm, info)
  call begin_test('n_one')
  call print_array('x', x_r, 2)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 9: Upper, normin='Y' (pre-computed column norms)
  n = 3
  AP = (0.0d0, 0.0d0)
  AP(1) = (2.0d0, 1.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (3.0d0, 0.5d0)
  AP(4) = (0.5d0, 0.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (4.0d0, -1.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  cnorm(1) = 0.0d0
  cnorm(2) = abs(1.0d0) + abs(1.0d0)
  cnorm(3) = abs(0.5d0) + abs(0.0d0) + abs(1.0d0) + abs(-1.0d0)
  scale = 0.0d0
  call zlatps('U', 'N', 'N', 'Y', n, AP, x, scale, cnorm, info)
  call begin_test('upper_N_normin_Y')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 10: Upper, conjugate transpose, unit diagonal
  AP = (0.0d0, 0.0d0)
  AP(1) = (99.0d0, 99.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (99.0d0, 99.0d0)
  AP(4) = (0.5d0, 0.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (99.0d0, 99.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('U', 'C', 'U', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('upper_C_unit')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 11: Lower, conjugate transpose, unit diagonal
  AP = (0.0d0, 0.0d0)
  AP(1) = (99.0d0, 99.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (0.5d0, 0.0d0)
  AP(4) = (99.0d0, 99.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (99.0d0, 99.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('L', 'C', 'U', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('lower_C_unit')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 12: 4x4 upper, no transpose
  n = 4
  AP = (0.0d0, 0.0d0)
  ! Upper packed col-major for 4x4:
  ! col1: A(1,1) => AP(1)
  ! col2: A(1,2), A(2,2) => AP(2), AP(3)
  ! col3: A(1,3), A(2,3), A(3,3) => AP(4), AP(5), AP(6)
  ! col4: A(1,4), A(2,4), A(3,4), A(4,4) => AP(7), AP(8), AP(9), AP(10)
  AP(1) = (3.0d0, 0.0d0)
  AP(2) = (1.0d0, 0.5d0)
  AP(3) = (4.0d0, 1.0d0)
  AP(4) = (0.0d0, 1.0d0)
  AP(5) = (1.0d0, 0.0d0)
  AP(6) = (2.0d0, -1.0d0)
  AP(7) = (0.5d0, 0.0d0)
  AP(8) = (0.0d0, 0.5d0)
  AP(9) = (1.0d0, 1.0d0)
  AP(10) = (5.0d0, 0.0d0)
  x(1) = (1.0d0, 1.0d0)
  x(2) = (2.0d0, 0.0d0)
  x(3) = (0.0d0, 3.0d0)
  x(4) = (1.0d0, -2.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('U', 'N', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('upper_N_4x4')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 13: Lower, transpose, unit, normin='Y'
  n = 3
  AP = (0.0d0, 0.0d0)
  AP(1) = (99.0d0, 99.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (0.5d0, 0.0d0)
  AP(4) = (99.0d0, 99.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (99.0d0, 99.0d0)
  x(1) = (5.0d0, 1.0d0)
  x(2) = (3.0d0, -2.0d0)
  x(3) = (1.0d0, 0.0d0)
  cnorm(1) = abs(1.0d0)+abs(1.0d0)+abs(0.5d0)+abs(0.0d0)
  cnorm(2) = abs(1.0d0)+abs(-1.0d0)
  cnorm(3) = 0.0d0
  scale = 0.0d0
  call zlatps('L', 'T', 'U', 'Y', n, AP, x, scale, cnorm, info)
  call begin_test('lower_T_unit_norminY')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 14: Careful solve - upper, no-transpose, non-unit (tiny diagonal)
  n = 3
  AP = (0.0d0, 0.0d0)
  AP(1) = (1.0d-300, 0.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (1.0d-300, 0.0d0)
  AP(4) = (0.5d0, 0.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (1.0d-300, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('U', 'N', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('upper_N_careful')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 15: Careful solve - lower, no-transpose, non-unit
  n = 3
  AP = (0.0d0, 0.0d0)
  AP(1) = (1.0d-300, 0.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (0.5d0, 0.0d0)
  AP(4) = (1.0d-300, 0.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (1.0d-300, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('L', 'N', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('lower_N_careful')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 16: Careful solve - upper, conjugate-transpose, non-unit
  n = 3
  AP = (0.0d0, 0.0d0)
  AP(1) = (1.0d-300, 0.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (1.0d-300, 0.0d0)
  AP(4) = (0.5d0, 0.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (1.0d-300, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('U', 'C', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('upper_C_careful')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 17: Careful solve - lower, conjugate-transpose, non-unit
  n = 3
  AP = (0.0d0, 0.0d0)
  AP(1) = (1.0d-300, 0.0d0)
  AP(2) = (1.0d0, 1.0d0)
  AP(3) = (0.5d0, 0.0d0)
  AP(4) = (1.0d-300, 0.0d0)
  AP(5) = (1.0d0, -1.0d0)
  AP(6) = (1.0d-300, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('L', 'C', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('lower_C_careful')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 18: 4x4 lower, conjugate-transpose, non-unit
  n = 4
  AP = (0.0d0, 0.0d0)
  ! Lower packed col-major for 4x4:
  ! col1: A(1,1), A(2,1), A(3,1), A(4,1) => AP(1..4)
  ! col2: A(2,2), A(3,2), A(4,2) => AP(5..7)
  ! col3: A(3,3), A(4,3) => AP(8..9)
  ! col4: A(4,4) => AP(10)
  AP(1) = (3.0d0, 0.0d0)
  AP(2) = (1.0d0, 0.5d0)
  AP(3) = (0.0d0, 1.0d0)
  AP(4) = (0.5d0, 0.0d0)
  AP(5) = (4.0d0, 1.0d0)
  AP(6) = (1.0d0, 0.0d0)
  AP(7) = (0.0d0, 0.5d0)
  AP(8) = (2.0d0, -1.0d0)
  AP(9) = (1.0d0, 1.0d0)
  AP(10) = (5.0d0, 0.0d0)
  x(1) = (1.0d0, 1.0d0)
  x(2) = (2.0d0, 0.0d0)
  x(3) = (0.0d0, 3.0d0)
  x(4) = (1.0d0, -2.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('L', 'C', 'N', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('lower_C_4x4')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 19: Upper, unit, careful solve (large off-diagonal)
  n = 3
  AP = (0.0d0, 0.0d0)
  AP(1) = (99.0d0, 99.0d0)
  AP(2) = (1.0d+150, 1.0d+150)
  AP(3) = (99.0d0, 99.0d0)
  AP(4) = (1.0d+150, 0.0d0)
  AP(5) = (1.0d+150, -1.0d+150)
  AP(6) = (99.0d0, 99.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0)
  scale = 0.0d0
  cnorm = 0.0d0
  call zlatps('U', 'N', 'U', 'N', n, AP, x, scale, cnorm, info)
  call begin_test('upper_N_unit_careful')
  call print_array('x', x_r, 2*n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs. Entries are
  ! complex: a real magnitude family (as in test_dlatbs.f90) times a random
  ! phase (sometimes purely real or purely imaginary). Families
  ! (entry/xentry): 1 well conditioned; 2 one diagonal below SMLNUM; 3 one
  ! small diagonal and a huge right-hand side; 4 one column norm above
  ! BIGNUM; 5 one column norm and its diagonal above BIGNUM; 6 one zero
  ! diagonal; 7 log-uniform over the whole range; 8 large off-diagonals
  ! (growth); 9 one column of off-diagonals near BIGNUM / N; 10 log-uniform
  ! over half the range. The special column is the first, middle or last
  ! (REP = 1, 2, 3).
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
                call run_case(fam, 1, cu, ct, cdg, cnm, nbs(ik))
              end do
            else if (fam == 7) then
              do irep = 1, 2
                call run_case(fam, irep, cu, ct, cdg, cnm, 6)
              end do
            else
              do irep = 1, 3
                call run_case(fam, irep, cu, ct, cdg, cnm, 5)
              end do
            end if
          end do
        end do
      end do
    end do
  end do

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant from the code. Tags give base.js line, occurrence, mutant.
  call run_given('273-5c795cf0-del', 'L', 'N', 'N', 'N', 2, &
    (/ -0.22775347111336583d0, 0.14881861233956445d0, -0.23597813012822444d0, &
      -0.23597813012822444d0, -8.994085022521127d+116, -7.819517258103125d+117 /), &
    (/ 0.0d0, 0.0d0, 5.010420900022432d-293, 5.010420900022432d-293 /))
  call run_given('287-dea1a05f-bd', 'U', 'N', 'N', 'Y', 2, &
    (/ -4.6995136967039223d+291, -1.6765103330325837d+291, 0.0d0, 0.0d0, 0.0d0, &
      1.0020841800044864d-292 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('293-1cfb37a0-bd', 'U', 'N', 'N', 'Y', 2, &
    (/ -4.6995136967039223d+291, -1.6765103330325837d+291, 0.0d0, 0.0d0, 0.0d0, &
      1.0020841800044864d-292 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('313-5238d302-del', 'U', 'N', 'U', 'N', 2, &
    (/ -0.04632537331791135d0, 0.07777485429306415d0, 4.008336720017946d-292, 0.0d0, 0.0d0, &
      0.8942887233077962d0 /), &
    (/ 0.0d0, -0.0d0, 0.0d0, -1d-150 /))
  call run_given('349-dea1a05f-bd1', 'U', 'T', 'N', 'Y', 2, &
    (/ 0.0d0, 1.0020841800044864d-292, 1d-150, 0.0d0, 8.705657506039019d+148, &
      -1.8095935407894209d+149 /), &
    (/ 0.0d0, 0.0d0, -0.25d0, 0.0d0 /))
  call run_given('377-4cec1fa2-bd', 'L', 'T', 'U', 'N', 3, &
    (/ -0.1349341654550117d0, -0.06411493210368564d0, 5.572055118495128d+141, &
      5.572055118495128d+141, 0.0d0, 0.0d0, -0.15698694864147666d0, 0.0d0, &
      4.9896007738368d+291, 0.0d0, -3.505111458617724d+26, 0.0d0 /), &
    (/ 0.0d0, 2.0d0, 0.0d0, 0.0d0, 0.10469950015487889d0, -0.6592970045340959d0 /))
  call run_given('411-2c43b413-bd', 'U', 'N', 'U', 'N', 2, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, -0.053674068908854254d0, 0.14171587828281504d0 /), &
    (/ 0.0d0, 1d+300, -4.645740214238976d-73, -8.993648815857814d-73 /))
  call run_given('416-ff568fba-bd', 'U', 'N', 'U', 'N', 2, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, -0.053674068908854254d0, 0.14171587828281504d0 /), &
    (/ 0.0d0, 1d+300, -4.645740214238976d-73, -8.993648815857814d-73 /))
  call run_given('417-777bca1c-del', 'U', 'N', 'U', 'N', 2, &
    (/ -0.22960001748622624d0, -0.3922120444510523d0, 0.408367308512501d0, 0.0d0, &
      -0.34608263119407123d0, 0.0d0 /), &
    (/ -5d+299, -5d+299, 2.004168360008973d-292, 2.004168360008973d-292 /))
  call run_given('417-608a7e71-cs', 'U', 'N', 'U', 'N', 2, &
    (/ -0.22960001748622624d0, -0.3922120444510523d0, 0.408367308512501d0, 0.0d0, &
      -0.34608263119407123d0, 0.0d0 /), &
    (/ -5d+299, -5d+299, 2.004168360008973d-292, 2.004168360008973d-292 /))
  call run_given('418-015827bf-del', 'U', 'N', 'U', 'N', 2, &
    (/ -0.22960001748622624d0, -0.3922120444510523d0, 0.408367308512501d0, 0.0d0, &
      -0.34608263119407123d0, 0.0d0 /), &
    (/ -5d+299, -5d+299, 2.004168360008973d-292, 2.004168360008973d-292 /))
  call run_given('425-5a2d411e-cs', 'U', 'N', 'U', 'Y', 3, &
    (/ -0.025857536052438644d0, 0.03553427375617721d0, 0.7907394557599856d0, &
      0.46470684698861475d0, 0.0d0, 0.17768480776701345d0, 0.0d0, -0.4669309470182894d0, &
      0.010401797951386182d0, 0.0d0, -0.0759847541693528d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 4.9896007738368d+291, -2.3433512470751394d+227, &
      -3.124216661046262d+227 /))
  call run_given('430-c90fcf3e-p1', 'L', 'N', 'U', 'N', 3, &
    (/ 0.8869481332357705d0, -0.05251310383576783d0, 1d-150, 0.0d0, 0.0d0, &
      -0.191689959350829d0, 0.25d0, 0.0d0, 8.847355944137784d-151, -4.6609326102969795d-151, &
      -0.3099151484010374d0, -0.6649936330646691d0 /), &
    (/ 0.0d0, 0.0d0, 1d+300, 0.0d0, 1.0d0, 1.0d0 /))
  call run_given('430-0e950ac7-cs', 'L', 'N', 'U', 'Y', 3, &
    (/ -1d+150, 0.0d0, 0.0d0, 5.685504145824964d+231, 0.0d0, 0.0d0, -3.0d0, 0.0d0, &
      0.3879972299970673d0, 0.3879972299970673d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 3.9421308882707146d+22, 0.0d0, 1d+300 /))
  call run_given('430-c90fcf3e-p11', 'L', 'N', 'U', 'N', 3, &
    (/ 0.8869481332357705d0, -0.05251310383576783d0, 1d-150, 0.0d0, 0.0d0, &
      -0.191689959350829d0, 0.25d0, 0.0d0, 8.847355944137784d-151, -4.6609326102969795d-151, &
      -0.3099151484010374d0, -0.6649936330646691d0 /), &
    (/ 0.0d0, 0.0d0, 1d+300, 0.0d0, 1.0d0, 1.0d0 /))
  call run_given('445-3daf950c-bd', 'U', 'N', 'N', 'N', 3, &
    (/ -10407517806309034.0d0, 0.0d0, -2.95473494752296d0, 0.5191737569316186d0, &
      5.010420900022432d-293, 5.010420900022432d-293, -0.6000270440128295d0, &
      -0.7380906428444276d0, -1.0d0, -1.0d0, 0.41737719318707345d0, 0.0d0 /), &
    (/ 0.4234487812143978d0, 0.0d0, 3.272013597329824d-164, 0.0d0, 2.564913505792123d+290, &
      -4.983003920262439d+291 /))
  call run_given('447-dd25438c-bd', 'U', 'N', 'N', 'Y', 3, &
    (/ 0.0d0, -0.5d0, 0.7012204219127169d0, 0.0d0, 0.0d0, 0.42301473832829606d0, &
      0.6338721549546134d0, 0.413801923696589d0, -0.6019527155945288d0, &
      -0.16079906743201045d0, -0.01547329233259351d0, 0.002495924352381722d0 /), &
    (/ -4.9896007738368d+291, 0.0d0, -2.4432073075947516d+61, -2.4432073075947516d+61, 0.0d0, &
      0.0d0 /))
  call run_given('451-329d40d4-del', 'U', 'N', 'N', 'N', 2, &
    (/ 0.0d0, 0.868909735171548d0, -0.027172832869635677d0, 0.016278449803262453d0, &
      -0.3740153964022246d0, -0.3740153964022246d0 /), &
    (/ -2.47924588279118d-301, 9.687793342792929d-301, 9.977729301768446d+299, &
      -6.670217242574368d+298 /))
  call run_given('463-dd25438c-bd1', 'L', 'N', 'N', 'Y', 4, &
    (/ 0.0d0, 1.0020841800044864d-292, 0.3796579008361594d0, 0.3796579008361594d0, 0.0d0, &
      1.2563886803389526d-83, 3.309751596743199d+255, 3.309751596743199d+255, &
      -1.3583991770835992d-142, -1.9410547293293298d-143, 0.4364591519746633d0, &
      0.034868937883260315d0, 0.052161520836950026d0, 0.0d0, -0.13998881035483857d0, 0.0d0, &
      -263607025455180.12d0, -991489988270640.9d0, -0.012672236660808411d0, 0.0d0 /), &
    (/ 0.0d0, 1.0d0, 1.5723811591966484d+291, -1.9369167407949164d+291, 0.0d0, &
      0.8001665164717318d0, -7.304033010317205d-224, -7.304033010317205d-224 /))
  call run_given('470-329d40d4-del1', 'L', 'N', 'N', 'Y', 4, &
    (/ -1.548034932385473d-292, -1.272901670741051d-292, -0.20786398053535438d0, 0.0d0, &
      -0.3549328163987644d0, 0.0d0, 0.0d0, -0.4719585960134671d0, -1.7854425029946952d-295, &
      -1.6470530305094516d-295, -0.3733263543153019d0, -0.2223431459935503d0, 0.0d0, &
      -1.4905232159705537d-260, 0.0d0, 1d-300, 0.0d0, -0.20466754269072207d0, &
      0.220377176368726d0, -0.79847537199106d0 /), &
    (/ -3.677959251440097d+249, 0.0d0, 0.4736707331490101d0, 0.4736707331490101d0, &
      -9.369207062903145d+299, 3.4954197190674895d+299, -8.434719182141114d-151, &
      -5.371732710999379d-151 /))
  call run_given('488-9215091b-del', 'U', 'N', 'N', 'N', 2, &
    (/ 1.913732065947773d-261, 9.247071345339716d-262, 1.7353405721561948d+241, 0.0d0, 0.0d0, &
      0.0d0 /), &
    (/ 2.5196143580267163d-146, 0.0d0, -1.347714547807765d+83, -1.347714547807765d+83 /))
  call run_given('490-5cf68914-del', 'U', 'N', 'N', 'N', 2, &
    (/ -0.3878864717613377d0, 0.0d0, 0.6146743416854527d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ -3.5114861449271886d+299, 9.363197373439503d+299, 0.316000295251608d0, &
      0.316000295251608d0 /))
  call run_given('501-ff568fba-bd1', 'U', 'N', 'N', 'Y', 2, &
    (/ -2.4948003869184d+291, 0.0d0, -5.794472545362862d-238, -5.794472545362862d-238, &
      -8.440059558091933d+191, 1.3901836612767658d+192 /), &
    (/ -5.25891019222979d+299, 8.505519595536867d+299, 0.7988669740962177d0, 0.0d0 /))
  call run_given('502-777bca1c-del1', 'L', 'N', 'N', 'Y', 2, &
    (/ 0.0d0, 2.004168360008973d-292, -0.6659690000424017d0, 0.0d0, 0.18771618123462372d0, &
      0.46342489715453344d0 /), &
    (/ -2.004168360008973d-292, -2.004168360008973d-292, -5.896363945674589d+299, &
      8.076688196293627d+299 /))
  call run_given('502-608a7e71-cs1', 'L', 'N', 'N', 'Y', 2, &
    (/ 0.0d0, 2.004168360008973d-292, -0.6659690000424017d0, 0.0d0, 0.18771618123462372d0, &
      0.46342489715453344d0 /), &
    (/ -2.004168360008973d-292, -2.004168360008973d-292, -5.896363945674589d+299, &
      8.076688196293627d+299 /))
  call run_given('503-015827bf-del1', 'L', 'N', 'N', 'Y', 2, &
    (/ 0.0d0, 2.004168360008973d-292, -0.6659690000424017d0, 0.0d0, 0.18771618123462372d0, &
      0.46342489715453344d0 /), &
    (/ -2.004168360008973d-292, -2.004168360008973d-292, -5.896363945674589d+299, &
      8.076688196293627d+299 /))
  call run_given('509-5a2d411e-cs1', 'U', 'N', 'N', 'N', 3, &
    (/ -0.077807906186017d0, -0.3347765061809997d0, 1.5553053933625808d-292, &
      1.2640078910506544d-292, 3.737902692381684d+291, 3.30517765703427d+291, &
      -5.405864861360991d-293, -3.971716192284042d-292, 0.0d0, 5.320117089162925d-38, &
      -0.10343374083909851d0, 0.0d0 /), &
    (/ 0.0d0, 0.0d0, 1d+300, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('514-c90fcf3e-p12', 'L', 'N', 'N', 'N', 2, &
    (/ 0.0d0, -1.6821673502968375d-296, 1d-150, 0.0d0, 0.7420308048566946d0, 0.0d0 /), &
    (/ -0.2842370221783579d0, 0.0d0, -0.44729027376793057d0, 0.4530096108744048d0 /))
  call run_given('514-0e950ac7-cs1', 'L', 'N', 'N', 'N', 2, &
    (/ 0.0d0, -1.6821673502968375d-296, 1d-150, 0.0d0, 0.7420308048566946d0, 0.0d0 /), &
    (/ -0.2842370221783579d0, 0.0d0, -0.44729027376793057d0, 0.4530096108744048d0 /))
  call run_given('514-c90fcf3e-p13', 'L', 'N', 'N', 'N', 3, &
    (/ 0.10192872327597327d0, 0.4635048521092876d0, -0.31270915216421774d0, &
      0.49245428765258237d0, 0.35019419189475987d0, -0.1961758365296586d0, &
      -0.3883555078704043d0, 0.7493235266539972d0, -0.7288944543008201d0, 0.0d0, &
      -0.029285010740281277d0, -0.8845517714803118d0 /), &
    (/ 1.0d0, 0.0d0, -4.1223462980879187d+298, 0.0d0, -0.16846082841571242d0, &
      0.18471856779839946d0 /))
  call run_given('515-286f309f-del1', 'L', 'N', 'N', 'N', 3, &
    (/ 0.0d0, 1.3873584946643178d+251, 0.3799751942514466d0, 0.0015433731458277073d0, &
      0.27162676608194614d0, 0.4197843493364941d0, -0.056728555417285643d0, &
      0.10781342190640106d0, 8.617623663493116d-296, 0.0d0, -5.4661064516535095d+141, &
      3.5007107775143585d+141 /), &
    (/ -5d+299, -5d+299, -0.06864997142584615d0, 0.10163793259047177d0, &
      -0.24186224098116418d0, -0.6602216673542999d0 /))
  call run_given('539-839e4213-bd', 'L', 'T', 'N', 'Y', 1, &
    (/ 2.004168360008973d-292, 0.0d0 /), &
    (/ -5.908451391444567d+299, -8.067849909048679d+299 /))
  call run_given('549-944294ba-bd', 'U', 'T', 'N', 'N', 5, &
    (/ 4.080881701544169d-37, 0.0d0, 0.0d0, 0.0d0, 0.32543884235041487d0, &
      -0.2490620920391589d0, 0.0d0, 0.0d0, -5.010420900022432d-293, -5.010420900022432d-293, &
      -4.0d0, 0.0d0, -0.7049731205587728d0, 0.32492941738649833d0, -0.9079713427332263d0, &
      0.3517746422587856d0, 0.0d0, 0.09696920639694162d0, -0.5d0, -0.5d0, &
      -2.4948003869184d+291, 0.0d0, 0.17754456804950935d0, 0.17754456804950935d0, &
      -2.353995826557586d+112, 0.0d0, -2.0d0, 0.0d0, -1.3378050562520783d-115, &
      -2.7276940178021207d-115 /), &
    (/ -0.36831674576805573d0, -0.02571527222399114d0, -1.0661555610241324d0, &
      1.6921324769938426d0, -0.021400702049544935d0, -0.08800739955281234d0, &
      0.05277355227282898d0, 0.05277355227282898d0, 0.0d0, 1d+300 /))
  call run_given('594-dd25438c-bd2', 'L', 'T', 'N', 'Y', 1, &
    (/ -4.008336720017946d-292, 0.0d0 /), &
    (/ 4.0d0, 0.0d0 /))
  call run_given('613-329d40d4-del3', 'L', 'T', 'N', 'N', 2, &
    (/ 4.495296033274168d+75, 9.207610209232636d+75, -9.718860818929661d+78, &
      -9.718860818929661d+78, -1d-300, 0.0d0 /), &
    (/ 1.0020841800044864d-292, 1.0020841800044864d-292, 7.2514832917352d+299, &
      -6.885926957910985d+299 /))
  call run_given('630-5cf68914-del1', 'L', 'T', 'N', 'Y', 2, &
    (/ 0.8742007417018529d0, 0.0d0, 0.0d0, 3.623806435031338d+192, 0.0d0, 0.0d0 /), &
    (/ 7.874519947448622d+212, -6.539444265394845d+213, -1.429300067485473d0, &
      -1.3989643730581642d0 /))
  call run_given('662-839e4213-bd1', 'L', 'C', 'N', 'Y', 2, &
    (/ 0.0d0, -0.5324179937748322d0, 0.0d0, -0.626395521511508d0, 0.6774092586929898d0, &
      -0.1181621371324236d0 /), &
    (/ 1.31161752964351d-46, 0.0d0, -2.293293791427275d+298, -2.293293791427275d+298 /))
  call run_given('673-944294ba-bd1', 'U', 'C', 'N', 'N', 5, &
    (/ 0.1621345512858287d0, 0.1621345512858287d0, -4.0d0, 0.0d0, -9.774905527934914d-269, &
      -9.774905527934914d-269, -0.23165306627191878d0, -0.7014652430667733d0, &
      -0.7286801206547209d0, 0.0d0, 0.0d0, 0.549542127898681d0, 4.008336720017946d-292, 0.0d0, &
      -1.495672536694901d-197, -1.495672536694901d-197, 4.456002520570046d-221, &
      4.456002520570046d-221, 4.2059576008750044d-250, 0.0d0, -5d-151, -5d-151, &
      7.472754797677825d+177, 7.472754797677825d+177, 0.8617286374148581d0, 0.0d0, &
      0.4177538865252382d0, -0.5125803523600002d0, -0.5d0, -0.5d0 /), &
    (/ -0.627633145432052d0, -0.46160747802213387d0, 0.0480126528277583d0, &
      0.30148249980922825d0, -0.6645548056168418d0, 0.685506466250488d0, 0.2452509737318619d0, &
      0.2452509737318619d0, 0.2512822426476005d0, 0.5546933455197928d0 /))
  call run_given('718-dd25438c-bd4', 'L', 'C', 'N', 'N', 3, &
    (/ -0.24197501897896456d0, -0.33688158908768817d0, -0.18179743140088278d0, 0.0d0, 0.0d0, &
      -2.0d0, 0.5d0, 0.0d0, 5.664728858661785d-216, 5.664728858661785d-216, &
      -0.7274243632772397d0, 0.3180036792071655d0 /), &
    (/ 0.0d0, 0.5775052642344987d0, 4.9896007738368d+291, 0.0d0, 3.413325826063586d+145, &
      3.413325826063586d+145 /))
  call run_given('737-329d40d4-del5', 'L', 'C', 'N', 'N', 5, &
    (/ 1.1196036620088853d-232, 0.0d0, 0.0d0, 0.0d0, 5d+149, 5d+149, 1.6916552233278153d-159, &
      0.0d0, -3.259800063304177d-292, -2.3324808270007933d-292, -1d+150, 0.0d0, &
      5.77299293030245d-293, 8.190837747642443d-293, 0.0d0, -4.0d0, 0.0d0, 0.0d0, &
      0.297638960786927d0, 0.0d0, 5d+299, 5d+299, 2.181040163142838d0, 2.059869851897896d0, &
      -4.008336720017946d-292, 0.0d0, 0.002222426634229063d0, 0.0d0, 2.6246649071256454d-294, &
      -1.0017403941280366d-292 /), &
    (/ 0.5548134080855238d0, 0.0d0, -0.3240887237918108d0, 0.5832030787740954d0, 0.0d0, &
      0.9004481425045283d0, 0.0d0, 0.31771531762448846d0, -0.1436956008634045d0, 0.0d0 /))
  call run_given('754-5cf68914-del2', 'L', 'C', 'N', 'N', 2, &
    (/ 0.0d0, 0.4482533929162906d0, 4.8968065076058205d+291, 9.578109987581462d+290, 0.0d0, &
      0.0d0 /), &
    (/ -0.04957133952973947d0, 0.0d0, -4.9896007738368d+291, 0.0d0 /))
  call run_given('758-bdd56f71-del1', 'L', 'C', 'N', 'N', 2, &
    (/ -2.4948003869184d+291, 0.0d0, 2.5162292361105608d+61, -6.363543559753259d+60, &
      -9.071615005837941d+299, 4.207826182942435d+299 /), &
    (/ 5d+299, 5d+299, -0.20069290101560444d0, 0.0d0 /))
  call run_given('446-478a6268-bd', 'L', 'N', 'N', 'Y', 1, &
    (/ 0.5d0, 0.5d0 /), &
    (/ 4.197759275434689d+296, 3.709738400491804d+296 /))
  call run_given('593-478a6268-bd1', 'L', 'T', 'N', 'Y', 2, &
    (/ 0.5d0, -0.5d0, 0.0d0, -1.0d0, 1.0d0, 0.0d0 /), &
    (/ -4.691800202364468d+289, -2.4555903362694186d+288, 6.843025874254903d+305, &
      3.1839427719499947d+305 /))
  call run_given('717-478a6268-bd2', 'L', 'C', 'N', 'Y', 2, &
    (/ 0.5d0, 0.5d0, 0.0d0, 1.0d0, 1.0d0, 0.0d0 /), &
    (/ -4.691800202364468d+289, -2.4555903362694186d+288, 6.843025874254903d+305, &
      3.1839427719499947d+305 /))



  ! Signed zeros (ticket 0152): gfortran forms A(J,J)*TSCAL and -X(J)*TSCAL as
  ! complex products with ( TSCAL, +0 ). Off-diagonals near 1e150 force the
  ! careful solve; the diagonal's imaginary part is +0 (_p) or -0 (_m) and x
  ! has -0 imaginary parts. Printed as IEEE bit patterns.
  nz = -0.0d0
  n = 3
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
          AP = (0.0d0, 0.0d0)
          if (iu == 1) then
            AP(1) = dcmplx(2.0d0, di)
            AP(2) = dcmplx(1.0d150, 0.0d0)
            AP(3) = dcmplx(2.0d0, di)
            AP(4) = dcmplx(1.0d150, 0.0d0)
            AP(5) = dcmplx(-1.0d150, 0.0d0)
            AP(6) = dcmplx(2.0d0, di)
          else
            AP(1) = dcmplx(2.0d0, di)
            AP(2) = dcmplx(1.0d150, 0.0d0)
            AP(3) = dcmplx(1.0d150, 0.0d0)
            AP(4) = dcmplx(2.0d0, di)
            AP(5) = dcmplx(-1.0d150, 0.0d0)
            AP(6) = dcmplx(2.0d0, di)
          end if
          x(1) = dcmplx(1.0d0, nz)
          x(2) = dcmplx(2.0d0, nz)
          x(3) = dcmplx(3.0d0, nz)
          cnorm = 0.0d0
          call zlatps(cu, ct, cdg, 'N', n, AP, x, scale, cnorm, info)
          sznm = 'x_' // cu // ct // cdg // '_p'
          if (isz == 2) sznm = 'x_' // cu // ct // cdg // '_m'
          call print_bits(trim(sznm), x_r, 6)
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

  complex*16 function phase(r)
    ! r times a random unit complex number (purely real or purely
    ! imaginary about one time in six each).
    double precision, intent(in) :: r
    double precision :: u, th
    u = urand()
    if (u < 1.0d0 / 6.0d0) then
      phase = dcmplx(r, 0.0d0)
    else if (u < 2.0d0 / 6.0d0) then
      phase = dcmplx(0.0d0, r)
    else
      th = 6.283185307179586d0 * urand()
      phase = dcmplx(r * cos(th), r * sin(th))
    end if
  end function

  double precision function moder(isdiag)
    logical, intent(in) :: isdiag
    if (isdiag) then
      moder = sign(1.0d0 + urand(), urand() - 0.5d0)
    else
      moder = 2.0d0 * urand() - 1.0d0
    end if
  end function

  complex*16 function entry(f, isdiag, sp)
    ! sp: this entry is in the family's special column.
    integer, intent(in) :: f
    logical, intent(in) :: isdiag, sp
    double precision :: r
    r = moder(isdiag)
    select case (f)
    case (2)
      if (isdiag .and. sp) r = sign(1.0d-300 * (1.0d0 + urand()), urand() - 0.5d0)
    case (3)
      if (isdiag .and. sp) r = sign(1.0d-200 * (1.0d0 + urand()), urand() - 0.5d0)
    case (4)
      if (.not. isdiag .and. sp) r = sgnrand(299.0d0, 300.0d0)
    case (5)
      if (sp) r = sgnrand(299.0d0, 300.0d0)
    case (6)
      if (isdiag .and. sp) r = 0.0d0
    case (7)
      if (isdiag) then
        r = sgnrand(-300.0d0, 300.0d0)
      else
        r = sgnrand(-5.0d0, 295.0d0)
      end if
    case (8)
      if (.not. isdiag) r = sgnrand(40.0d0, 120.0d0)
    case (9)
      if (.not. isdiag .and. sp) r = sgnrand(290.0d0, 291.3d0)
    case (10)
      if (isdiag) then
        r = sgnrand(-150.0d0, 150.0d0)
      else
        r = sgnrand(-5.0d0, 150.0d0)
      end if
    end select
    entry = phase(r)
  end function

  complex*16 function xentry(f)
    integer, intent(in) :: f
    double precision :: r
    select case (f)
    case (3)
      r = sgnrand(149.0d0, 151.0d0)
    case (5, 9)
      r = sgnrand(-1.0d0, 300.0d0)
    case (7)
      r = sgnrand(-5.0d0, 300.0d0)
    case (10)
      r = sgnrand(-5.0d0, 150.0d0)
    case default
      r = 2.0d0 * urand() - 1.0d0
    end select
    xentry = phase(r)
  end function

  integer function pidx(cu, n, i, j)
    ! Packed index of A(i, j) (1-based).
    character, intent(in) :: cu
    integer, intent(in) :: n, i, j
    if (cu == 'U') then
      pidx = i + (j * (j - 1)) / 2
    else
      pidx = i + ((2 * n - j) * (j - 1)) / 2
    end if
  end function

  subroutine run_case(f, rep, cu, ct, cdg, cnm, n)
    integer, intent(in) :: f, rep, n
    character, intent(in) :: cu, ct, cdg, cnm
    complex*16 :: ap(36), x0(8)
    integer :: i, j, jsp
    character(len=64) :: nm
    jsp = 1
    if (rep == 2) jsp = (n + 1) / 2
    if (rep == 3) jsp = n
    ap = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          ap(pidx(cu, n, i, j)) = entry(f, i == j, j == jsp)
        end if
      end do
    end do
    do i = 1, n
      x0(i) = xentry(f)
    end do
    write(nm, '(A,I0,A,I0,A,A,A,A,A)') '_f', f, 'r', rep, '_', cu, ct, cdg, cnm
    call finish(nm, cu, ct, cdg, cnm, n, ap, x0)
  end subroutine

  subroutine finish(tag, cu, ct, cdg, cnm, n, ap, x0)
    ! Column norms (NORMIN = 'Y') or a stale CNORM (NORMIN = 'N'), solve, print.
    character(*), intent(in) :: tag
    integer, intent(in) :: n
    character, intent(in) :: cu, ct, cdg, cnm
    complex*16, intent(in) :: ap(36), x0(8)
    complex*16 :: app(36), xb(8)
    double precision :: apr(72), x0r(16), xr(16), cn0(8), cn(8), sc
    double precision :: dzasum
    external :: dzasum
    integer :: i, j, np, inf
    character(len=80) :: nm
    np = (n * (n + 1)) / 2
    if (cnm == 'Y') then
      do j = 1, n
        if (cu == 'U') then
          cn0(j) = dzasum(j - 1, ap(pidx(cu, n, 1, j)), 1)
        else
          cn0(j) = 0.0d0
          if (j < n) cn0(j) = dzasum(n - j, ap(pidx(cu, n, j + 1, j)), 1)
        end if
      end do
    else
      cn0 = 3.0d0
    end if
    app = ap
    xb = x0
    cn = cn0
    sc = -1.0d0
    call zlatps(cu, ct, cdg, cnm, n, app, xb, sc, cn, inf)
    do i = 1, np
      apr(2 * i - 1) = dble(ap(i))
      apr(2 * i) = dimag(ap(i))
    end do
    do i = 1, n
      x0r(2 * i - 1) = dble(x0(i))
      x0r(2 * i) = dimag(x0(i))
      xr(2 * i - 1) = dble(xb(i))
      xr(2 * i) = dimag(xb(i))
    end do
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_char('trans', ct)
    call print_char('diag', cdg)
    call print_char('normin', cnm)
    call print_int('N', n)
    call print_array('AP', apr, 2 * np)
    call print_array('x0', x0r, 2 * n)
    call print_array('cnorm0', cn0, n)
    call print_array('x', xr, 2 * n)
    call print_scalar('scale', sc)
    call print_array('cnorm', cn, n)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, ct, cdg, cnm, n, apv, xv)
    ! A case found by mutating base.js (ticket 0110): AP and x interleaved
    ! (re, im), AP packed column-major.
    character(*), intent(in) :: tag
    integer, intent(in) :: n
    character, intent(in) :: cu, ct, cdg, cnm
    double precision, intent(in) :: apv(*), xv(*)
    complex*16 :: ap(36), x0(8)
    integer :: i
    ap = (0.0d0, 0.0d0)
    x0 = (0.0d0, 0.0d0)
    do i = 1, (n * (n + 1)) / 2
      ap(i) = dcmplx(apv(2 * i - 1), apv(2 * i))
    end do
    do i = 1, n
      x0(i) = dcmplx(xv(2 * i - 1), xv(2 * i))
    end do
    call finish('_' // tag // '_' // cu // ct // cdg // cnm, cu, ct, cdg, cnm, n, ap, x0)
  end subroutine

end program
