program test_complex_division
  ! gfortran's COMPLEX*16 division (and complex / real, (1,0) / z, 1 / z) on
  ! operands spanning the whole exponent range, with signed zeros, exact ties
  ! |re| = |im| and purely real or imaginary divisors. lib/cmplx.test.js checks
  ! cmplx.divTo, divAt and div against every case bit for bit (ticket 0143).
  ! Operands and results are printed as hex bit patterns so -0 and subnormals survive.
  use test_utils
  implicit none
  integer, parameter :: N = 3000
  integer :: i, k, seed
  double precision :: u(4), s(4), d
  complex*16 :: a, b
  complex*16, parameter :: cone = (1.0d0, 0.0d0)
  double precision, parameter :: one = 1.0d0
  integer(8) :: bits(14)
  seed = 20261207
  do i = 1, N
    call lcg(u)
    call lcg(s)
    a = dcmplx(sign(10d0**(620d0*u(1)-310d0), s(1)-0.5d0), sign(10d0**(620d0*u(2)-310d0), s(2)-0.5d0))
    b = dcmplx(sign(10d0**(620d0*u(3)-310d0), s(3)-0.5d0), sign(10d0**(620d0*u(4)-310d0), s(4)-0.5d0))
    d = sign(10d0**(620d0*u(2)-310d0), s(4)-0.5d0)
    if (mod(i,7) == 0) b = dcmplx(dble(b), sign(abs(dble(b)), dimag(b)))
    if (mod(i,11) == 0) a = dcmplx(dble(a), sign(0d0, s(2)-0.5d0))
    if (mod(i,13) == 0) b = dcmplx(dble(b), sign(0d0, s(3)-0.5d0))
    if (mod(i,17) == 0) b = dcmplx(sign(0d0, s(1)-0.5d0), dimag(b))
    if (mod(i,19) == 0) a = dcmplx(0d0, 0d0)
    bits(1:2) = transfer(a, bits(1:2))
    bits(3:4) = transfer(b, bits(1:2))
    bits(5) = transfer(d, bits(5))
    bits(6:7) = transfer(a / b, bits(1:2))
    bits(8:9) = transfer(a / d, bits(1:2))
    bits(10:11) = transfer(cone / b, bits(1:2))
    bits(12:13) = transfer(one / b, bits(1:2))
    write(*,'(A,12(A,Z16.16,A,","),A,Z16.16,A,A)') '{"b":[', ('"', bits(k), '"', k = 1, 12), '"', bits(13), '"', ']}'
  end do
contains
  subroutine lcg(v)
    double precision, intent(out) :: v(4)
    integer :: k
    do k = 1, 4
      seed = int(mod(int(seed, 8) * 48271_8, 2147483647_8))
      v(k) = dble(seed) / 2147483647d0
    end do
  end subroutine
end program
