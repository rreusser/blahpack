program test_dlagts
  use test_utils
  implicit none

  double precision :: a(5), b(4), c(4), d(3), y(5)
  integer :: in(5), info
  double precision :: tol

  ! Set up a 5x5 tridiagonal, factorize first
  a(1) = 4.0d0; a(2) = 4.0d0; a(3) = 4.0d0; a(4) = 4.0d0; a(5) = 4.0d0
  b(1) = 1.0d0; b(2) = 1.0d0; b(3) = 1.0d0; b(4) = 1.0d0
  c(1) = 1.0d0; c(2) = 1.0d0; c(3) = 1.0d0; c(4) = 1.0d0

  tol = 0.0d0
  call DLAGTF(5, a, 1.0d0, b, c, tol, d, in, info)

  ! Test 1: Solve (T-lambda*I)x = y with perturbation (job=-1)
  y(1) = 1.0d0; y(2) = 2.0d0; y(3) = 3.0d0; y(4) = 4.0d0; y(5) = 5.0d0
  call DLAGTS(-1, 5, a, b, c, d, in, y, tol, info)
  call begin_test('solve_job_m1')
  call print_int('info', info)
  call print_array('y', y, 5)
  call print_scalar('tol', tol)
  call end_test()

  ! Test 2: Solve transpose with perturbation (job=-2)
  ! Re-factorize
  a(1) = 4.0d0; a(2) = 4.0d0; a(3) = 4.0d0; a(4) = 4.0d0; a(5) = 4.0d0
  b(1) = 1.0d0; b(2) = 1.0d0; b(3) = 1.0d0; b(4) = 1.0d0
  c(1) = 1.0d0; c(2) = 1.0d0; c(3) = 1.0d0; c(4) = 1.0d0
  tol = 0.0d0
  call DLAGTF(5, a, 1.0d0, b, c, tol, d, in, info)
  y(1) = 1.0d0; y(2) = 2.0d0; y(3) = 3.0d0; y(4) = 4.0d0; y(5) = 5.0d0
  call DLAGTS(-2, 5, a, b, c, d, in, y, tol, info)
  call begin_test('solve_job_m2')
  call print_int('info', info)
  call print_array('y', y, 5)
  call print_scalar('tol', tol)
  call end_test()

  ! Test 3: N=0
  call DLAGTS(-1, 0, a, b, c, d, in, y, tol, info)
  call begin_test('n_equals_0')
  call print_int('info', info)
  call end_test()

  ! Test 4: Solve without perturbation (job=1)
  a(1) = 4.0d0; a(2) = 4.0d0; a(3) = 4.0d0; a(4) = 4.0d0; a(5) = 4.0d0
  b(1) = 1.0d0; b(2) = 1.0d0; b(3) = 1.0d0; b(4) = 1.0d0
  c(1) = 1.0d0; c(2) = 1.0d0; c(3) = 1.0d0; c(4) = 1.0d0
  tol = 0.0d0
  call DLAGTF(5, a, 1.0d0, b, c, tol, d, in, info)
  y(1) = 1.0d0; y(2) = 2.0d0; y(3) = 3.0d0; y(4) = 4.0d0; y(5) = 5.0d0
  call DLAGTS(1, 5, a, b, c, d, in, y, tol, info)
  call begin_test('solve_job_1')
  call print_int('info', info)
  call print_array('y', y, 5)
  call end_test()

  ! Test 5: Solve transpose without perturbation (job=2)
  a(1) = 4.0d0; a(2) = 4.0d0; a(3) = 4.0d0; a(4) = 4.0d0; a(5) = 4.0d0
  b(1) = 1.0d0; b(2) = 1.0d0; b(3) = 1.0d0; b(4) = 1.0d0
  c(1) = 1.0d0; c(2) = 1.0d0; c(3) = 1.0d0; c(4) = 1.0d0
  tol = 0.0d0
  call DLAGTF(5, a, 1.0d0, b, c, tol, d, in, info)
  y(1) = 1.0d0; y(2) = 2.0d0; y(3) = 3.0d0; y(4) = 4.0d0; y(5) = 5.0d0
  call DLAGTS(2, 5, a, b, c, d, in, y, tol, info)
  call begin_test('solve_job_2')
  call print_int('info', info)
  call print_array('y', y, 5)
  call end_test()

  ! Test 6: N=1 case
  a(1) = 3.0d0
  tol = 0.0d0
  call DLAGTF(1, a, 0.5d0, b, c, tol, d, in, info)
  y(1) = 7.0d0
  call DLAGTS(-1, 1, a, b, c, d, in, y, tol, info)
  call begin_test('n_equals_1')
  call print_int('info', info)
  call print_array('y', y, 1)
  call end_test()

  ! Test 7: N=2 case (exercises the k=N-2 path in back substitution)
  a(1) = 5.0d0; a(2) = 3.0d0
  b(1) = 2.0d0
  c(1) = 0.5d0
  tol = 0.0d0
  call DLAGTF(2, a, 0.0d0, b, c, tol, d, in, info)
  y(1) = 1.0d0; y(2) = 2.0d0
  call DLAGTS(1, 2, a, b, c, d, in, y, tol, info)
  call begin_test('solve_job_1_n2')
  call print_int('info', info)
  call print_array('y', y, 2)
  call end_test()

  ! Test 8: job=2 with N=2
  a(1) = 5.0d0; a(2) = 3.0d0
  b(1) = 2.0d0
  c(1) = 0.5d0
  tol = 0.0d0
  call DLAGTF(2, a, 0.0d0, b, c, tol, d, in, info)
  y(1) = 1.0d0; y(2) = 2.0d0
  call DLAGTS(2, 2, a, b, c, d, in, y, tol, info)
  call begin_test('solve_job_2_n2')
  call print_int('info', info)
  call print_array('y', y, 2)
  call end_test()

  ! Test 9: job=-2 with N=2
  a(1) = 5.0d0; a(2) = 3.0d0
  b(1) = 2.0d0
  c(1) = 0.5d0
  tol = 0.0d0
  call DLAGTF(2, a, 0.0d0, b, c, tol, d, in, info)
  y(1) = 1.0d0; y(2) = 2.0d0
  call DLAGTS(-2, 2, a, b, c, d, in, y, tol, info)
  call begin_test('solve_job_m2_n2')
  call print_int('info', info)
  call print_array('y', y, 2)
  call end_test()

  ! Test 10: job=-1 with explicit tol
  a(1) = 4.0d0; a(2) = 4.0d0; a(3) = 4.0d0; a(4) = 4.0d0; a(5) = 4.0d0
  b(1) = 1.0d0; b(2) = 1.0d0; b(3) = 1.0d0; b(4) = 1.0d0
  c(1) = 1.0d0; c(2) = 1.0d0; c(3) = 1.0d0; c(4) = 1.0d0
  tol = 1.0d-8
  call DLAGTF(5, a, 1.0d0, b, c, tol, d, in, info)
  y(1) = 1.0d0; y(2) = 2.0d0; y(3) = 3.0d0; y(4) = 4.0d0; y(5) = 5.0d0
  call DLAGTS(-1, 5, a, b, c, d, in, y, tol, info)
  call begin_test('solve_job_m1_explicit_tol')
  call print_int('info', info)
  call print_array('y', y, 5)
  call end_test()

  ! Tests 11-12 (ticket 0153): PERT = SIGN( TOL, AK ) follows the sign bit of AK,
  ! so a diagonal A(K) = -0 is perturbed to -TOL, not +TOL. Printed as hex bit
  ! patterns: info, then A, Y on entry, then Y, TOL on exit.
  call neg_zero_case('neg_zero_diag_job_m1', -1)
  call neg_zero_case('neg_zero_diag_job_m2', -2)

  ! Tests 13-14: JOB = -1, TOL = 0 on entry, N = 3 factor given directly (no
  ! interchanges). TOL = EPS*MAX(|A(1)|,|A(2)|,|B(1)|,|A(3)|,|B(2)|,|D(1)|), with
  ! the largest entry B(1) in test 13 and B(2) in test 14.
  a(1) = 1.0d0; a(2) = 1.0d0; a(3) = 1.0d0
  b(1) = 10.0d0; b(2) = 1.0d0
  c(1) = 0.5d0; c(2) = 0.5d0
  d(1) = 0.0d0
  in(1) = 0; in(2) = 0; in(3) = 0
  y(1) = 1.0d0; y(2) = 2.0d0; y(3) = 3.0d0
  tol = 0.0d0
  call DLAGTS(-1, 3, a, b, c, d, in, y, tol, info)
  call begin_test('tol_from_b1')
  call print_int('info', info)
  call print_array('y', y, 3)
  call print_scalar('tol', tol)
  call end_test()

  a(1) = 1.0d0; a(2) = 1.0d0; a(3) = 1.0d0
  b(1) = 1.0d0; b(2) = 10.0d0
  c(1) = 0.5d0; c(2) = 0.5d0
  d(1) = 0.0d0
  in(1) = 0; in(2) = 0; in(3) = 0
  y(1) = 1.0d0; y(2) = 2.0d0; y(3) = 3.0d0
  tol = 0.0d0
  call DLAGTS(-1, 3, a, b, c, d, in, y, tol, info)
  call begin_test('tol_from_b2')
  call print_int('info', info)
  call print_array('y', y, 3)
  call print_scalar('tol', tol)
  call end_test()

contains

  subroutine neg_zero_case(name, job)
    character(*), intent(in) :: name
    integer, intent(in) :: job
    double precision :: a1(1), b1(1), c1(1), d1(1), y1(1), tl, zero
    integer :: in1(1), inf, k
    integer(8) :: bits(4)
    zero = 0.0d0
    a1(1) = -zero
    b1(1) = 0.0d0; c1(1) = 0.0d0; d1(1) = 0.0d0
    in1(1) = 0
    y1(1) = 1.0d0
    tl = 0.25d0
    bits(1) = transfer(a1(1), bits(1))
    bits(2) = transfer(y1(1), bits(1))
    call DLAGTS(job, 1, a1, b1, c1, d1, in1, y1, tl, inf)
    bits(3) = transfer(y1(1), bits(1))
    bits(4) = transfer(tl, bits(1))
    write(*,'(A,A,A,I0,A,3(A,Z16.16,A,","),A,Z16.16,A,A)') '{"name":"', trim(name), '","info":', inf, ',"bits":[', &
      ('"', bits(k), '"', k = 1, 3), '"', bits(4), '"', ']}'
  end subroutine

end program
