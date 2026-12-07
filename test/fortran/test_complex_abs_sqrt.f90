program test_complex_abs_sqrt
  ! gfortran's runtime ABS and SQRT of a COMPLEX*16 value (libm cabs and csqrt) on
  ! operands spanning the whole exponent range, near-diagonal operands, operands
  ! built so the fused multiply-add inside cabs and csqrt rounds at an exact
  ! midpoint of its first sum (the case util.fmaSquare must break by the sign of
  ! the low-order part), signed zeros and the C99 special values. lib/util.test.js
  ! checks util.hypot and lib/cmplx.test.js checks cmplx.sqrtTo against every case
  ! bit for bit (tickets 0149, 0150). Values are printed as hex bit patterns so -0,
  ! NaN and subnormals survive.
  use, intrinsic :: ieee_arithmetic
  use test_utils
  implicit none
  integer, parameter :: N = 3000
  integer :: i, j, k, seed, nties
  double precision :: u(4), x, y, c, t, sp, sv(9)
  integer(8) :: bits(5)
  seed = 20261208
  ! random operands: ordinary, whole exponent range, near the diagonal
  do i = 1, N
    call lcg(u)
    k = mod(i, 3)
    if (k == 0) then
      x = 4d0*u(1) - 2d0
      y = 4d0*u(2) - 2d0
    else
      x = sign(10d0**(616d0*u(1) - 308d0), u(3) - 0.5d0)
      y = sign(10d0**(616d0*u(2) - 308d0), u(4) - 0.5d0)
      if (k == 2) y = sign(abs(x)*(1d0 + (u(2) - 0.5d0)*1d-6), u(4) - 0.5d0)
    end if
    if (mod(i, 23) == 0) x = sign(0d0, u(3) - 0.5d0)
    if (mod(i, 29) == 0) y = sign(0d0, u(4) - 0.5d0)
    call put(x, y)
  end do
  ! exact midpoints: cabs computes fma(b, b, a*a) with a >= b; csqrt fma(x, x, y*y).
  ! Choose c = a*a (or y*y) and b (or x) whose rounded square is an odd multiple
  ! of half a spacing of c, so c + b*b rounds at a tie decided by the low part.
  nties = 0
  do while (nties < 600)
    call lcg(u)
    c = (1d0 + u(1))*2d0**(int(16d0*u(2)) - 8)
    sp = spacing(c)/2d0
    t = dble(2*int(u(3)*2d0**int(1d0 + 30d0*u(4))) + 1)*sp
    y = sqrt(t)
    if (y*y /= t) cycle
    nties = nties + 1
    x = sqrt(c)
    if (mod(nties, 2) == 0) then
      ! cabs: a = x, its square c rounded; b = y
      call put(sign(x, u(3) - 0.5d0), sign(y, u(4) - 0.5d0))
    else
      ! csqrt: the real part y is squared exactly-ish; the imaginary part x gives c = x*x
      call put(sign(y, u(4) - 0.5d0), sign(x, u(3) - 0.5d0))
    end if
  end do
  ! special values
  sv = [ieee_value(1d0, ieee_positive_inf), ieee_value(1d0, ieee_negative_inf), ieee_value(1d0, ieee_quiet_nan), &
        0d0, -0d0, tiny(1d0)*epsilon(1d0), 1d0, -4d0, huge(1d0)]
  do i = 1, 9
    do j = 1, 9
      call put(sv(i), sv(j))
    end do
  end do
contains
  subroutine put(a, b)
    double precision, intent(in) :: a, b
    complex*16 :: z, r
    double precision :: h
    z = dcmplx(a, b)
    h = abs(z)
    r = sqrt(z)
    bits(1) = transfer(a, bits(1))
    bits(2) = transfer(b, bits(1))
    bits(3) = transfer(h, bits(1))
    bits(4) = transfer(dble(r), bits(1))
    bits(5) = transfer(dimag(r), bits(1))
    write(*,'(A,4(A,Z16.16,A,","),A,Z16.16,A,A)') '{"b":[', ('"', bits(k), '"', k = 1, 4), '"', bits(5), '"', ']}'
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
