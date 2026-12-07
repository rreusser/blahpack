program test_zhpmv
  use test_utils
  implicit none
  double precision :: nz, zalp, zbet
  complex*16 :: zca, zcb
  complex*16 :: ap(15), x(8), y(8)
  double precision :: ap_r(30), x_r(16), y_r(16)
  equivalence (ap, ap_r)
  equivalence (x, x_r)
  equivalence (y, y_r)

  ! 3x3 Hermitian matrix:
  ! A = [2    1+i   3-2i]
  !     [1-i  4     2+i ]
  !     [3+2i 2-i   5   ]
  ! Packed upper: A(1,1)=2, A(1,2)=1+i, A(2,2)=4, A(1,3)=3-2i, A(2,3)=2+i, A(3,3)=5

  ! Test 1: UPLO='U', basic
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0)
  ap(2) = (1.0d0, 1.0d0)
  ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0)
  ap(5) = (2.0d0, 1.0d0)
  ap(6) = (5.0d0, 0.0d0)

  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0)
  x(2) = (2.0d0, -1.0d0)
  x(3) = (3.0d0, 1.0d0)

  y = (0.0d0, 0.0d0)
  call zhpmv('U', 3, (1.0d0,0.0d0), ap, x, 1, (0.0d0,0.0d0), y, 1)
  call begin_test('upper_basic')
  call print_array('y', y_r, 6)
  call end_test()

  ! Test 2: UPLO='L', same Hermitian matrix stored in lower
  ! Packed lower: A(1,1)=2, A(2,1)=1-i, A(3,1)=3+2i, A(2,2)=4, A(3,2)=2-i, A(3,3)=5
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0)
  ap(2) = (1.0d0, -1.0d0)
  ap(3) = (3.0d0, 2.0d0)
  ap(4) = (4.0d0, 0.0d0)
  ap(5) = (2.0d0, -1.0d0)
  ap(6) = (5.0d0, 0.0d0)

  y = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0)
  x(2) = (2.0d0, -1.0d0)
  x(3) = (3.0d0, 1.0d0)
  call zhpmv('L', 3, (1.0d0,0.0d0), ap, x, 1, (0.0d0,0.0d0), y, 1)
  call begin_test('lower_basic')
  call print_array('y', y_r, 6)
  call end_test()

  ! Test 3: complex alpha and beta
  y = (0.0d0, 0.0d0)
  y(1) = (1.0d0, 1.0d0)
  y(2) = (2.0d0, -1.0d0)
  y(3) = (0.5d0, 0.5d0)
  ! Use upper storage
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0)
  ap(2) = (1.0d0, 1.0d0)
  ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0)
  ap(5) = (2.0d0, 1.0d0)
  ap(6) = (5.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0)
  x(2) = (2.0d0, -1.0d0)
  x(3) = (3.0d0, 1.0d0)
  call zhpmv('U', 3, (2.0d0,1.0d0), ap, x, 1, (0.5d0,-0.5d0), y, 1)
  call begin_test('complex_alpha_beta')
  call print_array('y', y_r, 6)
  call end_test()

  ! Test 4: alpha=0, beta=(2,0)
  y = (0.0d0, 0.0d0)
  y(1) = (1.0d0, 2.0d0)
  y(2) = (3.0d0, 4.0d0)
  y(3) = (5.0d0, 6.0d0)
  call zhpmv('U', 3, (0.0d0,0.0d0), ap, x, 1, (2.0d0,0.0d0), y, 1)
  call begin_test('alpha_zero')
  call print_array('y', y_r, 6)
  call end_test()

  ! Test 5: N=0 quick return
  y(1) = (99.0d0, 0.0d0)
  call zhpmv('U', 0, (1.0d0,0.0d0), ap, x, 1, (0.0d0,0.0d0), y, 1)
  call begin_test('n_zero')
  call print_array('y', y_r, 2)
  call end_test()

  ! Test 6: alpha=0, beta=0 -- zero y
  y = (0.0d0, 0.0d0)
  y(1) = (99.0d0, 88.0d0)
  y(2) = (77.0d0, 66.0d0)
  y(3) = (55.0d0, 44.0d0)
  call zhpmv('U', 3, (0.0d0,0.0d0), ap, x, 1, (0.0d0,0.0d0), y, 1)
  call begin_test('alpha_zero_beta_zero')
  call print_array('y', y_r, 6)
  call end_test()

  ! Test 7: non-unit strides incx=2, incy=2
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0)
  x(3) = (2.0d0, -1.0d0)
  x(5) = (3.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  call zhpmv('U', 3, (1.0d0,0.0d0), ap, x, 2, (0.0d0,0.0d0), y, 2)
  call begin_test('stride_2')
  call print_array('y', y_r, 12)
  call end_test()

  ! Test 8: 1x1 scalar
  ap = (0.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  y = (0.0d0, 0.0d0)
  ap(1) = (3.0d0, 0.0d0)
  x(1) = (5.0d0, 2.0d0)
  call zhpmv('U', 1, (2.0d0,1.0d0), ap, x, 1, (0.0d0,0.0d0), y, 1)
  call begin_test('scalar')
  call print_array('y', y_r, 2)
  call end_test()

  ! Test 9: lower with nonzero beta
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0)
  ap(2) = (1.0d0, -1.0d0)
  ap(3) = (3.0d0, 2.0d0)
  ap(4) = (4.0d0, 0.0d0)
  ap(5) = (2.0d0, -1.0d0)
  ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0)
  x(2) = (2.0d0, -1.0d0)
  x(3) = (3.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  y(1) = (1.0d0, 1.0d0)
  y(2) = (2.0d0, -1.0d0)
  y(3) = (0.5d0, 0.5d0)
  call zhpmv('L', 3, (1.0d0,0.0d0), ap, x, 1, (0.5d0,0.0d0), y, 1)
  call begin_test('lower_nonzero_beta')
  call print_array('y', y_r, 6)
  call end_test()

  ! Signed zeros at the mixed real/complex sites (ticket 0152): inputs set at
  ! run time so gfortran cannot fold them; outputs printed as raw bits.
  nz = -0.0d0

  ap_r(1) = nz
  ap_r(2) = nz
  ap_r(3) = 0.0d0
  ap_r(4) = 0.0d0
  ap_r(5) = -1.0d0
  ap_r(6) = 0.0d0
  x_r(1) = -1.0d0
  x_r(2) = 1.0d0
  x_r(3) = 0.0d0
  x_r(4) = 1.0d0
  y_r(1) = nz
  y_r(2) = nz
  y_r(3) = 1.0d0
  y_r(4) = 1.0d0
  zca = dcmplx(-1.0d0, 0.0d0)
  zcb = dcmplx(1.0d0, 0.0d0)
  call zhpmv('L', 2, zca, ap, x, 1, zcb, y, 1)
  call begin_test('signed_zeros_lower')
  call print_bits('y', y_r, 4)
  call end_test()

  ap_r(1) = nz
  ap_r(2) = 1.0d0
  ap_r(3) = 0.0d0
  ap_r(4) = nz
  ap_r(5) = nz
  ap_r(6) = 0.0d0
  x_r(1) = 0.0d0
  x_r(2) = 0.0d0
  x_r(3) = nz
  x_r(4) = 1.0d0
  y_r(1) = 1.0d0
  y_r(2) = nz
  y_r(3) = nz
  y_r(4) = 0.0d0
  zca = dcmplx(-1.0d0, 0.0d0)
  zcb = dcmplx(1.0d0, 0.0d0)
  call zhpmv('U', 2, zca, ap, x, 1, zcb, y, 1)
  call begin_test('signed_zeros_upper')
  call print_bits('y', y_r, 4)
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
