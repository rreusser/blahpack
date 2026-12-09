program test_dlartgp
  use test_utils
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  double precision :: f, g, cs, sn, r
  double precision :: out(3)
  double precision :: nz, nanv
  double precision, parameter :: zero = 0.0d0

  ! Test 1: basic rotation, f=3, g=4
  f = 3.0d0
  g = 4.0d0
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('basic')
  call print_array('out', out, 3)
  call end_test()

  ! Test 2: g = 0
  f = 2.5d0
  g = 0.0d0
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('g_zero')
  call print_array('out', out, 3)
  call end_test()

  ! Test 3: g = 0 with negative f
  f = -2.5d0
  g = 0.0d0
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('g_zero_neg_f')
  call print_array('out', out, 3)
  call end_test()

  ! Test 4: f = 0
  f = 0.0d0
  g = 7.0d0
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('f_zero')
  call print_array('out', out, 3)
  call end_test()

  ! Test 5: f = 0 with negative g
  f = 0.0d0
  g = -7.0d0
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('f_zero_neg_g')
  call print_array('out', out, 3)
  call end_test()

  ! Test 6: negative f and g (R must be non-negative)
  f = -3.0d0
  g = -4.0d0
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('neg_f_neg_g')
  call print_array('out', out, 3)
  call end_test()

  ! Test 7: negative f, positive g
  f = -3.0d0
  g = 4.0d0
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('neg_f_pos_g')
  call print_array('out', out, 3)
  call end_test()

  ! Test 8: very large f (overflow scale branch)
  f = 1.0d200
  g = 2.0d200
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('large')
  call print_array('out', out, 3)
  call end_test()

  ! Test 9: very small values (underflow scale branch)
  f = 1.0d-200
  g = 2.0d-200
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('small')
  call print_array('out', out, 3)
  call end_test()

  ! Test 10: mixed magnitude
  f = 1.0d-150
  g = 1.0d150
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('mixed')
  call print_array('out', out, 3)
  call end_test()

  ! Test 11: f == g
  f = 1.0d0
  g = 1.0d0
  call dlartgp(f, g, cs, sn, r)
  out(1) = cs
  out(2) = sn
  out(3) = r
  call begin_test('equal')
  call print_array('out', out, 3)
  call end_test()

  ! Tests 12-13 (ticket 0153): CS = SIGN( ONE, F ) with G = 0 follows the sign bit
  ! of F, so F = -0 gives CS = -1. Inputs and outputs are printed as hex bit
  ! patterns so -0 survives; -0 is made at run time so the compiler cannot fold it.
  nz = -zero
  call bits_case('g_zero_neg_zero_f', nz, zero)
  call bits_case('g_neg_zero_neg_zero_f', nz, nz)

  ! Tests 14-16 (ticket 0058): a NaN F or G. gfortran's MAX returns the non-NaN
  ! operand, so SCALE = MAX( ABS( F1 ), ABS( G1 ) ) picks the scaled branches
  ! (and their loops end); every output is NaN.
  nanv = ieee_value( 0.0d0, ieee_quiet_nan )
  call bits_case('nan_g_large_f', 3.0d200, nanv)
  call bits_case('nan_f_tiny_g', nanv, 3.0d-200)
  call bits_case('nan_g_tiny_f', 3.0d-200, nanv)

contains

  subroutine bits_case(name, ff, gg)
    character(*), intent(in) :: name
    double precision, intent(in) :: ff, gg
    double precision :: c1, s1, r1
    integer(8) :: bits(5)
    integer :: k
    c1 = 12345.0d0
    s1 = 12345.0d0
    r1 = 12345.0d0
    call dlartgp(ff, gg, c1, s1, r1)
    bits(1) = transfer(ff, bits(1))
    bits(2) = transfer(gg, bits(1))
    bits(3) = transfer(c1, bits(1))
    bits(4) = transfer(s1, bits(1))
    bits(5) = transfer(r1, bits(1))
    write(*,'(A,A,A,4(A,Z16.16,A,","),A,Z16.16,A,A)') '{"name":"', trim(name), '","bits":[', &
      ('"', bits(k), '"', k = 1, 4), '"', bits(5), '"', ']}'
  end subroutine

end program
