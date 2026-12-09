program test_dlas2
  use test_utils
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  double precision :: f, g, h, ssmin, ssmax
  double precision :: out(2)

  ! Test 1: FHMN = 0 with GA > FHMX, so SSMAX = MAX( FHMX, GA )*SQRT( ONE+( MIN( FHMX, GA ) / MAX( FHMX, GA ) )**2 )
  ! takes GA as the larger
  f = 0.0d0
  g = 2.5d0
  h = -1.5d0
  call dlas2(f, g, h, ssmin, ssmax)
  out(1) = ssmin
  out(2) = ssmax
  call begin_test('fhmn_zero_g_larger')
  call print_masked('out', out, 2)
  call end_test()

  ! Test 2: FHMN = 0 with GA < FHMX
  f = -0.75d0
  g = 0.25d0
  h = 0.0d0
  call dlas2(f, g, h, ssmin, ssmax)
  out(1) = ssmin
  out(2) = ssmax
  call begin_test('fhmn_zero_g_smaller')
  call print_masked('out', out, 2)
  call end_test()

  ! Test 3: FHMN = 0 and G = NaN (ticket 0058): gfortran's MAX/MIN return the
  ! non-NaN operand, so SSMAX = FHMX*SQRT( 2 )
  f = 0.0d0
  g = ieee_value( 0.0d0, ieee_quiet_nan )
  h = 1.5d0
  call dlas2(f, g, h, ssmin, ssmax)
  out(1) = ssmin
  out(2) = ssmax
  call begin_test('fhmn_zero_g_nan')
  call print_masked('out', out, 2)
  call end_test()

contains

  ! Prints arr with each NaN as 0, and name_nan: 1 where arr is NaN.
  subroutine print_masked(name, arr, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    double precision :: v(n)
    integer :: mask(n), i
    do i = 1, n
      mask(i) = 0
      v(i) = arr(i)
      if (arr(i) /= arr(i)) then
        mask(i) = 1
        v(i) = 0.0d0
      end if
    end do
    call print_array(name, v, n)
    call print_int_array(name // '_nan', mask, n)
  end subroutine

end program
