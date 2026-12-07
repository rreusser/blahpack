program test_zlarfg
  use test_utils
  implicit none

  complex*16 :: alpha, tau, x(10)
  double precision :: alpha_real(2), tau_real(2), x_real(20)
  equivalence (alpha, alpha_real)
  equivalence (tau, tau_real)
  equivalence (x, x_real)
  double precision :: zero, nz

  ! Test 1: basic case, n=3, real alpha, real x
  alpha = (3.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 1, tau)
  call begin_test('zlarfg_basic_real')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Test 2: complex alpha and x, n=3
  alpha = (2.0d0, 1.0d0)
  x(1) = (1.0d0, -1.0d0)
  x(2) = (0.5d0, 0.5d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 1, tau)
  call begin_test('zlarfg_complex')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Test 3: n=1 (no x vector)
  alpha = (5.0d0, 3.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(1, alpha, x, 1, tau)
  call begin_test('zlarfg_n_one')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call end_test()

  ! Test 4: n=0 (quick return)
  alpha = (5.0d0, 3.0d0)
  tau = (99.0d0, 99.0d0)
  call zlarfg(0, alpha, x, 1, tau)
  call begin_test('zlarfg_n_zero')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call end_test()

  ! Test 5: x is zero, alpha is real => tau=0
  alpha = (4.0d0, 0.0d0)
  x(1) = (0.0d0, 0.0d0)
  x(2) = (0.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 1, tau)
  call begin_test('zlarfg_x_zero_alpha_real')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call end_test()

  ! Test 6: x is zero, alpha has imaginary part => non-trivial
  alpha = (4.0d0, 3.0d0)
  x(1) = (0.0d0, 0.0d0)
  x(2) = (0.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 1, tau)
  call begin_test('zlarfg_x_zero_alpha_complex')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call end_test()

  ! Test 7: stride=2
  x(1) = (1.0d0, 2.0d0)
  x(2) = (99.0d0, 99.0d0)
  x(3) = (3.0d0, 4.0d0)
  x(4) = (99.0d0, 99.0d0)
  alpha = (2.0d0, -1.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 2, tau)
  call begin_test('zlarfg_stride2')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 8)
  call end_test()

  ! Test 8: larger case n=5
  alpha = (1.0d0, 1.0d0)
  x(1) = (2.0d0, 3.0d0)
  x(2) = (4.0d0, 5.0d0)
  x(3) = (6.0d0, 7.0d0)
  x(4) = (8.0d0, 9.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(5, alpha, x, 1, tau)
  call begin_test('zlarfg_larger')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 8)
  call end_test()

  ! Test 9: very small values that trigger the rescaling loop
  ! safmin = dlamch('S')/dlamch('E') ~ 2.2e-308 / 1.1e-16 ~ 2.0e-292
  ! beta needs to be < safmin to trigger, so use alpha ~ 1e-310
  alpha = (1.0d-310, 0.0d0)
  x(1) = (1.0d-310, 0.0d0)
  x(2) = (1.0d-310, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 1, tau)
  call begin_test('zlarfg_rescaling')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! ALPHA = ZLADIV( ONE, ... ): an input where ZLADIV and Smith's division
  ! (gfortran's '/') differ in the last bit of the scaled x (N = 2, so
  ! DZNRM2 is a single sum of squares)
  alpha = (-1.0d0, 1.2d0)
  x(1) = (-1.44d0, 1.39d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(2, alpha, x, 1, tau)
  call begin_test('zlarfg_zladiv')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 2)
  call end_test()

  ! N = 3 scales only X(1:N-1): X(3) lies past the vector and keeps its value
  alpha = (2.0d0, 1.0d0)
  x(1) = (1.0d0, -1.0d0)
  x(2) = (0.5d0, 0.5d0)
  x(3) = (99.0d0, -99.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 1, tau)
  call begin_test('zlarfg_x_past_end')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 6)
  call end_test()

  ! DBLE( ALPHA ) = -0: BETA = -SIGN( DLAPY3( ALPHR, ALPHI, XNORM ), ALPHR )
  ! follows the sign bit of ALPHR, so BETA > 0 (ticket 0153).
  ! Bits: alpha (re, im), tau (re, im), x(1:2) (re, im)
  zero = 0.0d0
  nz = -zero
  alpha = DCMPLX(nz, zero)
  x(1) = (3.0d0, 0.0d0)
  x(2) = (4.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 1, tau)
  call bits_line('zlarfg_alphr_neg_zero', [alpha_real, tau_real, x_real(1:4)], 8)

  alpha = DCMPLX(nz, 1.0d0)
  x(1) = (3.0d0, 0.0d0)
  x(2) = (4.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 1, tau)
  call bits_line('zlarfg_alphr_neg_zero_complex', [alpha_real, tau_real, x_real(1:4)], 8)

  ! The same with X subnormal, so BETA is recomputed after rescaling (second
  ! SIGN) and the recomputed value differs from the rescaled first one
  alpha = DCMPLX(nz, zero)
  x(1) = (1.0d-310, 0.0d0)
  x(2) = (3.0d-310, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfg(3, alpha, x, 1, tau)
  call bits_line('zlarfg_alphr_neg_zero_rescaled', [alpha_real, tau_real, x_real(1:4)], 8)

contains

  ! Prints the bit patterns of V(1:N) as hex, so signed zeros survive.
  subroutine bits_line(name, v, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: v(n)
    integer(8) :: b
    integer :: k
    write(*,'(A,A,A)',advance='no') '{"name":"', trim(name), '","bits":['
    do k = 1, n
      b = transfer(v(k), b)
      if (k > 1) write(*,'(A)',advance='no') ','
      write(*,'(A,Z16.16,A)',advance='no') '"', b, '"'
    end do
    write(*,'(A)') ']}'
  end subroutine

end program
