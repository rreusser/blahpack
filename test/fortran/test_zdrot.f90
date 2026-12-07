program test_zdrot
  use test_utils
  implicit none
  complex*16 :: zx(6), zy(6)
  double precision :: zx_r(12), zy_r(12)
  equivalence (zx, zx_r)
  equivalence (zy, zy_r)
  double precision :: c, s, nz

  ! Real-valued vectors stored as complex, with signed zeros. gfortran forms
  ! C*ZX( I ) as the complex product ( C, +0 )*ZX( I ) (ticket 0152), so the
  ! imaginary parts are sums of signed zeros: printed as IEEE bit patterns.
  nz = -0.0d0
  zx(1) = dcmplx(1.0d0, nz)
  zx(2) = dcmplx(-2.0d0, 0.0d0)
  zx(3) = dcmplx(nz, nz)
  zx(4) = dcmplx(3.0d0, nz)
  zx(5) = dcmplx(0.0d0, 1.0d0)
  zx(6) = dcmplx(nz, -2.0d0)
  zy(1) = dcmplx(2.0d0, nz)
  zy(2) = dcmplx(nz, 0.0d0)
  zy(3) = dcmplx(1.0d0, nz)
  zy(4) = dcmplx(-1.0d0, 0.0d0)
  zy(5) = dcmplx(nz, nz)
  zy(6) = dcmplx(4.0d0, 0.0d0)
  c = -0.6d0
  s = 0.8d0
  call zdrot(6, zx, 1, zy, 1, c, s)
  call begin_test('signed_zeros')
  call print_bits('zx', zx_r, 12)
  call print_bits('zy', zy_r, 12)
  call end_test()

  ! c = 0, s = -1: every product C*ZX( I ) is a signed zero.
  zx(1) = dcmplx(1.0d0, nz)
  zx(2) = dcmplx(-2.0d0, 3.0d0)
  zx(3) = dcmplx(nz, 0.0d0)
  zy(1) = dcmplx(nz, 5.0d0)
  zy(2) = dcmplx(0.0d0, nz)
  zy(3) = dcmplx(-1.0d0, -1.0d0)
  c = 0.0d0
  s = -1.0d0
  call zdrot(3, zx, 2, zy, -1, c, s)
  call begin_test('c_zero_strided')
  call print_bits('zx', zx_r, 12)
  call print_bits('zy', zy_r, 12)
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

end program
