program test_zhpr2
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  complex*16 :: ap(15), x(8), y(8)
  double precision :: ap_r(30), x_r(16), y_r(16)
  equivalence (ap, ap_r)
  equivalence (x, x_r)
  equivalence (y, y_r)

  ! Test 1: UPLO='U', N=3
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, 1.0d0); ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0); ap(5) = (2.0d0, 1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(2) = (2.0d0, -1.0d0); x(3) = (3.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  y(1) = (0.5d0, 1.0d0); y(2) = (1.5d0, -0.5d0); y(3) = (2.5d0, 0.0d0)
  call zhpr2('U', 3, (1.0d0,0.0d0), x, 1, y, 1, ap)
  call begin_test('upper_basic')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 2: UPLO='L', N=3
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, -1.0d0); ap(3) = (3.0d0, 2.0d0)
  ap(4) = (4.0d0, 0.0d0); ap(5) = (2.0d0, -1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(2) = (2.0d0, -1.0d0); x(3) = (3.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  y(1) = (0.5d0, 1.0d0); y(2) = (1.5d0, -0.5d0); y(3) = (2.5d0, 0.0d0)
  call zhpr2('L', 3, (1.0d0,0.0d0), x, 1, y, 1, ap)
  call begin_test('lower_basic')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 3: complex alpha=(2,1)
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, 1.0d0); ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0); ap(5) = (2.0d0, 1.0d0); ap(6) = (5.0d0, 0.0d0)
  call zhpr2('U', 3, (2.0d0,1.0d0), x, 1, y, 1, ap)
  call begin_test('complex_alpha')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 4: alpha=0 (no-op)
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, 1.0d0); ap(3) = (4.0d0, 0.0d0)
  call zhpr2('U', 3, (0.0d0,0.0d0), x, 1, y, 1, ap)
  call begin_test('alpha_zero')
  call print_array('AP', ap_r, 6)
  call end_test()

  ! Test 5: N=0 quick return
  ap(1) = (99.0d0, 0.0d0)
  call zhpr2('U', 0, (1.0d0,0.0d0), x, 1, y, 1, ap)
  call begin_test('n_zero')
  call print_array('AP', ap_r, 2)
  call end_test()

  ! Test 6: N=1 scalar
  ap = (0.0d0, 0.0d0); ap(1) = (3.0d0, 0.0d0)
  x = (0.0d0, 0.0d0); x(1) = (2.0d0, 1.0d0)
  y = (0.0d0, 0.0d0); y(1) = (1.0d0, -0.5d0)
  call zhpr2('U', 1, (1.0d0,0.5d0), x, 1, y, 1, ap)
  call begin_test('scalar')
  call print_array('AP', ap_r, 2)
  call end_test()

  ! Test 7: non-unit strides incx=2, incy=2
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, 1.0d0); ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0); ap(5) = (2.0d0, 1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(3) = (2.0d0, -1.0d0); x(5) = (3.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  y(1) = (0.5d0, 1.0d0); y(3) = (1.5d0, -0.5d0); y(5) = (2.5d0, 0.0d0)
  call zhpr2('U', 3, (1.0d0,0.0d0), x, 2, y, 2, ap)
  call begin_test('stride_2')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 8: x or y has zero elements
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, 1.0d0); ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0); ap(5) = (2.0d0, 1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(2) = (0.0d0, 0.0d0); x(3) = (3.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  y(1) = (0.5d0, 1.0d0); y(2) = (0.0d0, 0.0d0); y(3) = (2.5d0, 0.0d0)
  call zhpr2('U', 3, (1.0d0,0.0d0), x, 1, y, 1, ap)
  call begin_test('zero_elements')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 9: lower with non-unit stride
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, -1.0d0); ap(3) = (3.0d0, 2.0d0)
  ap(4) = (4.0d0, 0.0d0); ap(5) = (2.0d0, -1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(3) = (2.0d0, -1.0d0); x(5) = (3.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  y(1) = (0.5d0, 1.0d0); y(3) = (1.5d0, -0.5d0); y(5) = (2.5d0, 0.0d0)
  call zhpr2('L', 3, (1.0d0,0.0d0), x, 2, y, 2, ap)
  call begin_test('lower_stride_2')
  call print_array('AP', ap_r, 12)
  call end_test()


  ! Zero-skip cases (ticket 0156): kind 1 = Inf, 2 = NaN in a vector entry that
  ! a skipped (zero) multiplier would hit; kind 3 = -0 in A next to a zero
  ! multiplier. Non-finite and -0 values are made at run time.
  call zs_zhpr2('zero_skip_upper_inf', 'U', 1)
  call zs_zhpr2('zero_skip_upper_nan', 'U', 2)
  call zs_zhpr2('zero_skip_upper_signed_zero', 'U', 3)
  call zs_zhpr2('zero_skip_lower_inf', 'L', 1)
  call zs_zhpr2('zero_skip_lower_nan', 'L', 2)
  call zs_zhpr2('zero_skip_lower_signed_zero', 'L', 3)

contains

  subroutine zs_zhpr2(name, uplo, kind)
    character(*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: kind
    complex*16 :: AA(21), xx(6), yy(6)
    double precision :: AAr(42), v
    equivalence (AA, AAr)
    integer :: k
    do k = 1, 21
      AA(k) = dcmplx(0.5d0 * k, 0.25d0 * k)
    end do
    xx = (/ (1d0,1d0), (0d0,0d0), (3d0,-1d0), (0d0,0d0), (0d0,0d0), (6d0,0.5d0) /)
    yy = (/ (2d0,0d0), (0d0,0d0), (-1d0,1d0), (1d0,0d0), (0d0,0d0), (5d0,-1d0) /)
    if (kind == 1) xx(3) = dcmplx(ieee_value(1d0, ieee_positive_inf), 0d0)
    if (kind == 2) yy(3) = dcmplx(ieee_value(1d0, ieee_quiet_nan), 0d0)
    if (kind == 3) then
      v = 0d0
      v = -v
      AA = dcmplx(v, v)
      xx(5) = dcmplx(v, 0d0)
      yy(2) = dcmplx(0d0, v)
    end if
    call zhpr2(uplo, 6, (2d0,1d0), xx, 1, yy, 1, AA)
    call begin_test(name)
    call zs_bits('A', AAr, 42)
    call end_test()
  end subroutine

  subroutine zs_bits(name, arr, n)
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
