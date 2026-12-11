program test_libm_log
  ! gfortran's runtime LOG of a double precision value (libm log) on the
  ! integers 1..20000 (the orders whose logarithm dlarre and dlarrv take), on
  ! arguments spanning the whole exponent range, near 1, subnormal, at every
  ! power of two, and on the special values. lib/util.test.js checks util.log
  ! against every case bit for bit, apart from the near ties where libm's log is
  ! not correctly rounded and util.log is (ticket 0172). Values are printed as hex
  ! bit patterns so -0, NaN and subnormals survive.
  use, intrinsic :: ieee_arithmetic
  implicit none
  integer, parameter :: NRAND = 3000
  integer :: i, k, seed
  double precision :: u(4), x
  integer(8) :: bits(2)
  seed = 20261211
  ! integers
  do i = 1, 20000
    call put(dble(i))
  end do
  ! whole exponent range
  do i = 1, NRAND
    call lcg(u)
    call put(10d0**(616d0*u(1) - 308d0))
  end do
  ! near 1, at scales 2^-1 .. 2^-52
  do i = 1, NRAND
    call lcg(u)
    k = 1 + int(52d0*u(2))
    call put(1d0 + (u(1) - 0.5d0)*2d0**(-k))
  end do
  ! subnormal
  do i = 1, 200
    call lcg(u)
    call put(u(1)*2d0**(-1022))
  end do
  ! powers of two, 1 +- a few ulps, the table boundaries 1 + (j + 1/2)/128
  do i = -1074, 1023
    call put(scale(1d0, i))
  end do
  do i = 1, 64
    call put(1d0 + i*epsilon(1d0))
    call put(1d0 - i*epsilon(1d0)/2d0)
  end do
  do i = -38, 53
    call put(1d0 + (i + 0.5d0)/128d0)
  end do
  call put(sqrt(2d0))
  call put(huge(1d0))
  call put(tiny(1d0))
  ! special values
  call put(0d0)
  call put(-0d0)
  call put(ieee_value(x, ieee_positive_inf))
  call put(-1d0)
contains
  subroutine put(a)
    double precision, intent(in) :: a
    double precision :: y
    if (a < 0d0) then
      y = ieee_value(y, ieee_quiet_nan)
    else
      y = log(a)
    end if
    bits(1) = transfer(a, bits(1))
    bits(2) = transfer(y, bits(1))
    write(*,'(A,A,Z16.16,A,",",A,Z16.16,A,A)') '{"b":[', '"', bits(1), '"', '"', bits(2), '"', ']}'
  end subroutine
  subroutine lcg(v)
    double precision, intent(out) :: v(4)
    integer :: m
    do m = 1, 4
      seed = int(mod(int(seed, 8) * 48271_8, 2147483647_8))
      v(m) = dble(seed) / 2147483647d0
    end do
  end subroutine
end program
