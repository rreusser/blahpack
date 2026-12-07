program test_zher
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  double precision :: nz, zalp, zbet
  complex*16 :: zca, zcb
  complex*16 :: A(25), x(10)
  double precision :: A_r(50), x_r(20)
  equivalence (A, A_r)
  equivalence (x, x_r)
  double precision :: alpha

  ! Test 1: upper triangle, 2x2, alpha=1
  ! Hermitian A (upper stored):
  !   A = [ 2    (1+1i) ]
  !       [ .     3     ]
  ! x = [(1,0), (0,1)]
  ! A := alpha*x*x^H + A
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)
  A(3) = (1.0d0, 1.0d0)
  A(4) = (3.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (0.0d0, 1.0d0)
  alpha = 1.0d0
  call zher('U', 2, alpha, x, 1, A, 2)
  call begin_test('upper_basic')
  call print_array('A', A_r, 8)
  call end_test()

  ! Test 2: lower triangle, 2x2, alpha=1
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)
  A(2) = (1.0d0, -1.0d0)
  A(4) = (3.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (0.0d0, 1.0d0)
  alpha = 1.0d0
  call zher('L', 2, alpha, x, 1, A, 2)
  call begin_test('lower_basic')
  call print_array('A', A_r, 8)
  call end_test()

  ! Test 3: N=0 quick return
  A(1) = (99.0d0, 88.0d0)
  alpha = 1.0d0
  call zher('U', 0, alpha, x, 1, A, 1)
  call begin_test('n_zero')
  call print_array('A', A_r, 2)
  call end_test()

  ! Test 4: alpha=0 quick return
  A(1) = (99.0d0, 88.0d0)
  alpha = 0.0d0
  call zher('U', 1, alpha, x, 1, A, 1)
  call begin_test('alpha_zero')
  call print_array('A', A_r, 2)
  call end_test()

  ! Test 5: N=1
  A(1) = (5.0d0, 0.0d0)
  x(1) = (2.0d0, 3.0d0)
  alpha = 1.0d0
  call zher('U', 1, alpha, x, 1, A, 1)
  call begin_test('n_one')
  call print_array('A', A_r, 2)
  call end_test()

  ! Test 6: upper, non-unit stride incx=2
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)
  A(4) = (1.0d0, 1.0d0)
  A(5) = (3.0d0, 0.0d0)
  A(7) = (2.0d0, -1.0d0)
  A(8) = (1.0d0, 2.0d0)
  A(9) = (4.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(3) = (0.0d0, 1.0d0)
  x(5) = (1.0d0, 1.0d0)
  alpha = 2.0d0
  call zher('U', 3, alpha, x, 2, A, 3)
  call begin_test('upper_stride')
  call print_array('A', A_r, 18)
  call end_test()

  ! Test 7: lower, non-unit stride incx=2
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)
  A(2) = (1.0d0, -1.0d0)
  A(3) = (2.0d0, 1.0d0)
  A(5) = (3.0d0, 0.0d0)
  A(6) = (1.0d0, -2.0d0)
  A(9) = (4.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(3) = (0.0d0, 1.0d0)
  x(5) = (1.0d0, 1.0d0)
  alpha = 2.0d0
  call zher('L', 3, alpha, x, 2, A, 3)
  call begin_test('lower_stride')
  call print_array('A', A_r, 18)
  call end_test()

  ! Test 8: alpha=2, upper 3x3
  A = (0.0d0, 0.0d0)
  A(1) = (1.0d0, 0.0d0)
  A(4) = (2.0d0, 1.0d0)
  A(5) = (3.0d0, 0.0d0)
  A(7) = (0.0d0, -1.0d0)
  A(8) = (1.0d0, 1.0d0)
  A(9) = (5.0d0, 0.0d0)
  x(1) = (1.0d0, 1.0d0)
  x(2) = (2.0d0, 0.0d0)
  x(3) = (0.0d0, 3.0d0)
  alpha = 2.0d0
  call zher('U', 3, alpha, x, 1, A, 3)
  call begin_test('upper_alpha2')
  call print_array('A', A_r, 18)
  call end_test()

  ! Test 9: x with zeros (tests skip branch)
  A = (0.0d0, 0.0d0)
  A(1) = (1.0d0, 0.5d0)
  A(3) = (2.0d0, 1.0d0)
  A(4) = (3.0d0, 0.7d0)
  x(1) = (0.0d0, 0.0d0)
  x(2) = (1.0d0, 0.0d0)
  alpha = 1.0d0
  call zher('U', 2, alpha, x, 1, A, 2)
  call begin_test('upper_zeros')
  call print_array('A', A_r, 8)
  call end_test()

  ! Test 10: lower, x with zeros
  A = (0.0d0, 0.0d0)
  A(1) = (1.0d0, 0.5d0)
  A(2) = (2.0d0, -1.0d0)
  A(4) = (3.0d0, 0.7d0)
  x(1) = (0.0d0, 0.0d0)
  x(2) = (1.0d0, 0.0d0)
  alpha = 1.0d0
  call zher('L', 2, alpha, x, 1, A, 2)
  call begin_test('lower_zeros')
  call print_array('A', A_r, 8)
  call end_test()

  ! Test 11: negative stride
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)
  A(3) = (1.0d0, 1.0d0)
  A(4) = (3.0d0, 0.0d0)
  x(1) = (0.0d0, 1.0d0)
  x(2) = (1.0d0, 0.0d0)
  alpha = 1.0d0
  call zher('U', 2, alpha, x, -1, A, 2)
  call begin_test('negative_stride')
  call print_array('A', A_r, 8)
  call end_test()

  ! Signed zeros at the mixed real/complex sites (ticket 0152): inputs set at
  ! run time so gfortran cannot fold them; outputs printed as raw bits.
  nz = -0.0d0

  A_r(1) = 0.5d0
  A_r(2) = 0.5d0
  A_r(3) = nz
  A_r(4) = 0.5d0
  A_r(5) = 0.5d0
  A_r(6) = 2.0d0
  A_r(7) = 0.0d0
  A_r(8) = -1.0d0
  x_r(1) = 1.0d0
  x_r(2) = 0.0d0
  x_r(3) = nz
  x_r(4) = 1.0d0
  zalp = 0.5d0
  call zher('L', 2, zalp, x, 1, A, 2)
  call begin_test('signed_zeros_lower')
  call print_bits('A', A_r, 8)
  call end_test()

  A_r(1) = 0.0d0
  A_r(2) = nz
  A_r(3) = 1.0d0
  A_r(4) = -1.0d0
  A_r(5) = nz
  A_r(6) = 0.0d0
  A_r(7) = 0.5d0
  A_r(8) = 0.0d0
  x_r(1) = 0.0d0
  x_r(2) = nz
  x_r(3) = nz
  x_r(4) = 0.5d0
  zalp = 0.5d0
  call zher('U', 2, zalp, x, 1, A, 2)
  call begin_test('signed_zeros_upper')
  call print_bits('A', A_r, 8)
  call end_test()


  ! Zero-skip cases (ticket 0156): kind 1 = Inf, 2 = NaN in a vector entry that
  ! a skipped (zero) multiplier would hit; kind 3 = -0 in A next to a zero
  ! multiplier. Non-finite and -0 values are made at run time.
  call zs_zher('zero_skip_upper_inf', 'U', 1)
  call zs_zher('zero_skip_upper_nan', 'U', 2)
  call zs_zher('zero_skip_upper_signed_zero', 'U', 3)
  call zs_zher('zero_skip_lower_inf', 'L', 1)
  call zs_zher('zero_skip_lower_nan', 'L', 2)
  call zs_zher('zero_skip_lower_signed_zero', 'L', 3)

contains

  subroutine zs_zher(name, uplo, kind)
    character(*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: kind
    complex*16 :: AA(36), xx(6), yy(6)
    double precision :: AAr(72), v
    equivalence (AA, AAr)
    integer :: k
    do k = 1, 36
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
    call zher(uplo, 6, 2d0, xx, 1, AA, 6)
    call begin_test(name)
    call zs_bits('A', AAr, 72)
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
