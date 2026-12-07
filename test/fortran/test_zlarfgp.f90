program test_zlarfgp
  use test_utils
  implicit none

  complex*16 :: alpha, tau, x(10)
  double precision :: alpha_real(2), tau_real(2), x_real(20)
  equivalence (alpha, alpha_real)
  equivalence (tau, tau_real)
  equivalence (x, x_real)
  double precision :: zero, nz
  double precision :: DLAMCH
  external DLAMCH

  ! Test 1: basic case, n=3, positive real alpha, real x
  alpha = (3.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call begin_test('zlarfgp_basic_real_pos')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Test 2: n=3, negative real alpha, real x
  alpha = (-3.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call begin_test('zlarfgp_basic_real_neg')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Test 3: complex alpha and x, n=3
  alpha = (2.0d0, 1.0d0)
  x(1) = (1.0d0, -1.0d0)
  x(2) = (0.5d0, 0.5d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call begin_test('zlarfgp_complex')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Test 4: n=1 (no x vector), complex alpha
  alpha = (5.0d0, 3.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(1, alpha, x, 1, tau)
  call begin_test('zlarfgp_n_one_complex')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call end_test()

  ! Test 5: n=1 (no x vector), negative real alpha
  alpha = (-5.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(1, alpha, x, 1, tau)
  call begin_test('zlarfgp_n_one_neg_real')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call end_test()

  ! Test 6: n=1 (no x vector), positive real alpha
  alpha = (5.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(1, alpha, x, 1, tau)
  call begin_test('zlarfgp_n_one_pos_real')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call end_test()

  ! Test 7: n=0 (quick return)
  alpha = (5.0d0, 3.0d0)
  tau = (99.0d0, 99.0d0)
  call zlarfgp(0, alpha, x, 1, tau)
  call begin_test('zlarfgp_n_zero')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call end_test()

  ! Test 8: x is zero, alpha is real positive => tau=0
  alpha = (4.0d0, 0.0d0)
  x(1) = (0.0d0, 0.0d0)
  x(2) = (0.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call begin_test('zlarfgp_x_zero_alpha_real_pos')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Test 9: x is zero, alpha is real negative => tau=2, alpha flipped
  alpha = (-4.0d0, 0.0d0)
  x(1) = (0.0d0, 0.0d0)
  x(2) = (0.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call begin_test('zlarfgp_x_zero_alpha_real_neg')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Test 10: x is zero, alpha has imaginary part
  alpha = (4.0d0, 3.0d0)
  x(1) = (0.0d0, 0.0d0)
  x(2) = (0.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call begin_test('zlarfgp_x_zero_alpha_complex')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Test 11: stride=2
  x(1) = (1.0d0, 2.0d0)
  x(2) = (99.0d0, 99.0d0)
  x(3) = (3.0d0, 4.0d0)
  x(4) = (99.0d0, 99.0d0)
  alpha = (2.0d0, -1.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 2, tau)
  call begin_test('zlarfgp_stride2')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 8)
  call end_test()

  ! Test 12: larger case n=5
  alpha = (1.0d0, 1.0d0)
  x(1) = (2.0d0, 3.0d0)
  x(2) = (4.0d0, 5.0d0)
  x(3) = (6.0d0, 7.0d0)
  x(4) = (8.0d0, 9.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(5, alpha, x, 1, tau)
  call begin_test('zlarfgp_larger')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 8)
  call end_test()

  ! Test 13: negative real alpha with real x, n=5
  alpha = (-2.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 0.0d0)
  x(3) = (3.0d0, 0.0d0)
  x(4) = (4.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(5, alpha, x, 1, tau)
  call begin_test('zlarfgp_neg_real_alpha_real_x')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 8)
  call end_test()

  ! Test 14: rescaling loop triggered by very small values
  alpha = (1.0d-310, 0.0d0)
  x(1) = (1.0d-310, 0.0d0)
  x(2) = (1.0d-310, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call begin_test('zlarfgp_rescaling')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Test 15: tiny nonzero x (xnorm <= eps*|alpha|) with complex alpha.
  ! LAPACK 3.12.1 takes the general path (x is scaled, not zeroed); 3.12.0
  ! special-cased it, zeroing x.
  alpha = (-4.0d0, 3.0d0)
  x(1) = (1.0d-20, 2.0d-20)
  x(2) = (-3.0d-20, 1.0d-20)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call begin_test('zlarfgp_tiny_x_alpha_complex')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 4)
  call end_test()

  ! Boundary of the tiny-TAU recovery: ABS( TAU ) = SMLNUM exactly (.LE.)
  ! alpha = (1, SMLNUM), x = (2^-530, 0): TAU = (2^-1061, -SMLNUM), whose
  ! modulus rounds to SMLNUM, so ZLARFGP takes the recovery branch
  alpha = DCMPLX(1.0d0, DLAMCH('S') / DLAMCH('E'))
  x(1) = DCMPLX(2.0d0**(-530), 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(2, alpha, x, 1, tau)
  call begin_test('zlarfgp_tau_at_smlnum')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 2)
  call end_test()

  ! ALPHA = ZLADIV( ONE, ... ): an input where ZLADIV and Smith's division
  ! (gfortran's '/') differ in the last bit of the scaled x (N = 2, so
  ! DZNRM2 is a single sum of squares)
  alpha = (1.12d0, 1.38d0)
  x(1) = (-1.65d0, 1.79d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(2, alpha, x, 1, tau)
  call begin_test('zlarfgp_zladiv')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 2)
  call end_test()

  ! TAU = -ALPHA / BETA (BETA < 0 branch) with DIMAG( ALPHA ) = -0:
  ! ALPHA + BETA adds ( BETA, +0 ), so DIMAG( ALPHA ) becomes +0 and
  ! TAU's imaginary part is -0
  alpha = DCMPLX(-4.0d0, SIGN(0.0d0, -1.0d0))
  x(1) = (3.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(2, alpha, x, 1, tau)
  call begin_test('zlarfgp_neg_tau_signed_zero')
  call print_array('alpha', alpha_real, 2)
  call print_array('tau', tau_real, 2)
  call print_array('x', x_real, 2)
  call end_test()

  ! DBLE( ALPHA ) = -0, DIMAG( ALPHA ) /= 0: BETA = SIGN( DLAPY3( ... ), ALPHR )
  ! follows the sign bit of ALPHR, so BETA < 0 and TAU = -ALPHA / BETA
  ! (ticket 0153). Bits: alpha (re, im), tau (re, im), x(1:2) (re, im)
  zero = 0.0d0
  nz = -zero
  alpha = DCMPLX(nz, 1.0d0)
  x(1) = (3.0d0, 0.0d0)
  x(2) = (4.0d0, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call bits_line('zlarfgp_alphr_neg_zero', [alpha_real, tau_real, x_real(1:4)], 8)

  ! The same with X and DIMAG( ALPHA ) subnormal, so BETA is recomputed after
  ! rescaling (second SIGN) and differs from the rescaled first one
  alpha = DCMPLX(nz, 1.0d-310)
  x(1) = (3.0d-310, 0.0d0)
  x(2) = (4.0d-310, 0.0d0)
  tau = (0.0d0, 0.0d0)
  call zlarfgp(3, alpha, x, 1, tau)
  call bits_line('zlarfgp_alphr_neg_zero_rescaled', [alpha_real, tau_real, x_real(1:4)], 8)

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
