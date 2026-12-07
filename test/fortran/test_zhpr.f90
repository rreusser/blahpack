program test_zhpr
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  double precision :: nz, zalp, zbet
  complex*16 :: zca, zcb
  complex*16 :: ap(15), x(8)
  double precision :: ap_r(30), x_r(16)
  equivalence (ap, ap_r)
  equivalence (x, x_r)

  ! Test 1: UPLO='U', N=3
  ! A packed upper: [2, 1+i, 4, 3-2i, 2+i, 5]
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, 1.0d0); ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0); ap(5) = (2.0d0, 1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(2) = (2.0d0, -1.0d0); x(3) = (3.0d0, 1.0d0)
  call zhpr('U', 3, 2.0d0, x, 1, ap)
  call begin_test('upper_basic')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 2: UPLO='L', N=3
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, -1.0d0); ap(3) = (3.0d0, 2.0d0)
  ap(4) = (4.0d0, 0.0d0); ap(5) = (2.0d0, -1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(2) = (2.0d0, -1.0d0); x(3) = (3.0d0, 1.0d0)
  call zhpr('L', 3, 2.0d0, x, 1, ap)
  call begin_test('lower_basic')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 3: alpha=0 (no-op, diagonal stays real)
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, 1.0d0); ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0); ap(5) = (2.0d0, 1.0d0); ap(6) = (5.0d0, 0.0d0)
  call zhpr('U', 3, 0.0d0, x, 1, ap)
  call begin_test('alpha_zero')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 4: N=0 quick return
  ap(1) = (99.0d0, 0.0d0)
  call zhpr('U', 0, 1.0d0, x, 1, ap)
  call begin_test('n_zero')
  call print_array('AP', ap_r, 2)
  call end_test()

  ! Test 5: N=1 scalar case
  ap = (0.0d0, 0.0d0)
  ap(1) = (3.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (2.0d0, 1.0d0)
  call zhpr('U', 1, 1.5d0, x, 1, ap)
  call begin_test('scalar')
  call print_array('AP', ap_r, 2)
  call end_test()

  ! Test 6: non-unit stride incx=2
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, 1.0d0); ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0); ap(5) = (2.0d0, 1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(3) = (2.0d0, -1.0d0); x(5) = (3.0d0, 1.0d0)
  call zhpr('U', 3, 2.0d0, x, 2, ap)
  call begin_test('upper_stride_2')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 7: x has zero element (exercises branch where X(J).NE.ZERO skips)
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, 1.0d0); ap(3) = (4.0d0, 0.0d0)
  ap(4) = (3.0d0, -2.0d0); ap(5) = (2.0d0, 1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(2) = (0.0d0, 0.0d0); x(3) = (3.0d0, 1.0d0)
  call zhpr('U', 3, 2.0d0, x, 1, ap)
  call begin_test('zero_element')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Test 8: lower with non-unit stride
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (1.0d0, -1.0d0); ap(3) = (3.0d0, 2.0d0)
  ap(4) = (4.0d0, 0.0d0); ap(5) = (2.0d0, -1.0d0); ap(6) = (5.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.5d0); x(3) = (2.0d0, -1.0d0); x(5) = (3.0d0, 1.0d0)
  call zhpr('L', 3, 2.0d0, x, 2, ap)
  call begin_test('lower_stride_2')
  call print_array('AP', ap_r, 12)
  call end_test()

  ! Signed zeros at the mixed real/complex sites (ticket 0152): inputs set at
  ! run time so gfortran cannot fold them; outputs printed as raw bits.
  nz = -0.0d0

  ap_r(1) = 0.5d0
  ap_r(2) = 0.5d0
  ap_r(3) = nz
  ap_r(4) = 0.5d0
  ap_r(5) = 0.5d0
  ap_r(6) = 2.0d0
  x_r(1) = 1.0d0
  x_r(2) = 0.0d0
  x_r(3) = nz
  x_r(4) = 1.0d0
  zalp = 0.5d0
  call zhpr('L', 2, zalp, x, 1, ap)
  call begin_test('signed_zeros_lower')
  call print_bits('A', ap_r, 6)
  call end_test()


  ! Zero-skip cases (ticket 0156): kind 1 = Inf, 2 = NaN in a vector entry that
  ! a skipped (zero) multiplier would hit; kind 3 = -0 in A next to a zero
  ! multiplier. Non-finite and -0 values are made at run time.
  call zs_zhpr('zero_skip_upper_inf', 'U', 1)
  call zs_zhpr('zero_skip_upper_nan', 'U', 2)
  call zs_zhpr('zero_skip_upper_signed_zero', 'U', 3)
  call zs_zhpr('zero_skip_lower_inf', 'L', 1)
  call zs_zhpr('zero_skip_lower_nan', 'L', 2)
  call zs_zhpr('zero_skip_lower_signed_zero', 'L', 3)

contains

  subroutine zs_zhpr(name, uplo, kind)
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
    xx = (/ (1d0,1d0), (0d0,0d0), (3d0,-1d0), (0d0,1d0), (0d0,0d0), (6d0,0.5d0) /)
    yy = (/ (2d0,0d0), (0d0,0d0), (-1d0,1d0), (1d0,0d0), (0d0,0d0), (5d0,-1d0) /)
    if (kind == 1) xx(3) = dcmplx(ieee_value(1d0, ieee_positive_inf), 0d0)
    if (kind == 2) xx(3) = dcmplx(ieee_value(1d0, ieee_quiet_nan), 0d0)
    if (kind == 3) then
      v = 0d0
      v = -v
      AA = dcmplx(v, v)
      xx(5) = dcmplx(v, 0d0)
      yy(2) = dcmplx(0d0, v)
    end if
    call zhpr(uplo, 6, 2d0, xx, 1, AA)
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
