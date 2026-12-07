program test_dsyr2
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none

  double precision :: A(25), x(10), y(10)

  ! Test 1: upper triangle, 3x3, alpha=1
  ! A = [1 2 3; 2 5 6; 3 6 9], x = [1, 2, 3], y = [4, 5, 6]
  ! A := 1*x*y' + 1*y*x' + A
  A = 0.0d0; x = 0.0d0; y = 0.0d0
  A(1) = 1.0d0; A(4) = 2.0d0; A(7) = 3.0d0
  A(2) = 2.0d0; A(5) = 5.0d0; A(8) = 6.0d0
  A(3) = 3.0d0; A(6) = 6.0d0; A(9) = 9.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  y(1) = 4.0d0; y(2) = 5.0d0; y(3) = 6.0d0
  call dsyr2('U', 3, 1.0d0, x, 1, y, 1, A, 3)
  call begin_test('upper_basic')
  call print_matrix('A', A, 3, 3, 3)
  call end_test()

  ! Test 2: lower triangle, 3x3, alpha=1
  A = 0.0d0
  A(1) = 1.0d0; A(4) = 2.0d0; A(7) = 3.0d0
  A(2) = 2.0d0; A(5) = 5.0d0; A(8) = 6.0d0
  A(3) = 3.0d0; A(6) = 6.0d0; A(9) = 9.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  y(1) = 4.0d0; y(2) = 5.0d0; y(3) = 6.0d0
  call dsyr2('L', 3, 1.0d0, x, 1, y, 1, A, 3)
  call begin_test('lower_basic')
  call print_matrix('A', A, 3, 3, 3)
  call end_test()

  ! Test 3: upper triangle, alpha=2.5
  A = 0.0d0
  A(1) = 1.0d0; A(4) = 2.0d0; A(7) = 3.0d0
  A(2) = 0.0d0; A(5) = 5.0d0; A(8) = 6.0d0
  A(3) = 0.0d0; A(6) = 0.0d0; A(9) = 9.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  y(1) = 0.5d0; y(2) = 1.5d0; y(3) = 2.5d0
  call dsyr2('U', 3, 2.5d0, x, 1, y, 1, A, 3)
  call begin_test('upper_alpha')
  call print_matrix('A', A, 3, 3, 3)
  call end_test()

  ! Test 4: lower triangle, alpha=0.5
  A = 0.0d0
  A(1) = 1.0d0; A(4) = 0.0d0; A(7) = 0.0d0
  A(2) = 2.0d0; A(5) = 5.0d0; A(8) = 0.0d0
  A(3) = 3.0d0; A(6) = 6.0d0; A(9) = 9.0d0
  x(1) = 2.0d0; x(2) = 3.0d0; x(3) = 4.0d0
  y(1) = 1.0d0; y(2) = -1.0d0; y(3) = 2.0d0
  call dsyr2('L', 3, 0.5d0, x, 1, y, 1, A, 3)
  call begin_test('lower_alpha')
  call print_matrix('A', A, 3, 3, 3)
  call end_test()

  ! Test 5: N=0 quick return
  A = 0.0d0; A(1) = 99.0d0
  call dsyr2('U', 0, 1.0d0, x, 1, y, 1, A, 1)
  call begin_test('n_zero')
  call print_array('A', A, 1)
  call end_test()

  ! Test 6: alpha=0 quick return
  A = 0.0d0; A(1) = 99.0d0
  call dsyr2('U', 3, 0.0d0, x, 1, y, 1, A, 3)
  call begin_test('alpha_zero')
  call print_array('A', A, 1)
  call end_test()

  ! Test 7: N=1
  A = 0.0d0; A(1) = 5.0d0
  x(1) = 3.0d0; y(1) = 2.0d0
  call dsyr2('U', 1, 1.0d0, x, 1, y, 1, A, 1)
  call begin_test('n_one')
  call print_array('A', A, 1)
  call end_test()

  ! Test 8: upper, non-unit stride incx=2, incy=2
  A = 0.0d0
  A(1) = 1.0d0; A(4) = 2.0d0; A(7) = 3.0d0
  A(5) = 5.0d0; A(8) = 6.0d0
  A(9) = 9.0d0
  x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(3) = 2.0d0; x(5) = 3.0d0
  y(1) = 4.0d0; y(3) = 5.0d0; y(5) = 6.0d0
  call dsyr2('U', 3, 1.0d0, x, 2, y, 2, A, 3)
  call begin_test('upper_stride')
  call print_matrix('A', A, 3, 3, 3)
  call end_test()

  ! Test 9: lower, non-unit stride incx=2, incy=3
  A = 0.0d0
  A(1) = 1.0d0
  A(2) = 2.0d0; A(5) = 5.0d0
  A(3) = 3.0d0; A(6) = 6.0d0; A(9) = 9.0d0
  x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(3) = 2.0d0; x(5) = 3.0d0
  y(1) = 4.0d0; y(4) = 5.0d0; y(7) = 6.0d0
  call dsyr2('L', 3, 1.0d0, x, 2, y, 3, A, 3)
  call begin_test('lower_stride')
  call print_matrix('A', A, 3, 3, 3)
  call end_test()

  ! Test 10: upper, 4x4 matrix
  A = 0.0d0
  A(1)  = 1.0d0;  A(5)  = 2.0d0;  A(9)  = 3.0d0;  A(13) = 4.0d0
                   A(6)  = 5.0d0;  A(10) = 6.0d0;  A(14) = 7.0d0
                                    A(11) = 8.0d0;  A(15) = 9.0d0
                                                     A(16) = 10.0d0
  x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(2) = -1.0d0; x(3) = 2.0d0; x(4) = -2.0d0
  y(1) = 3.0d0; y(2) = 0.5d0; y(3) = -1.0d0; y(4) = 1.5d0
  call dsyr2('U', 4, 1.0d0, x, 1, y, 1, A, 4)
  call begin_test('upper_4x4')
  call print_matrix('A', A, 4, 4, 4)
  call end_test()

  ! Test 11: lower, 4x4 matrix
  A = 0.0d0
  A(1)  = 1.0d0
  A(2)  = 2.0d0;  A(6)  = 5.0d0
  A(3)  = 3.0d0;  A(7)  = 6.0d0;  A(11) = 8.0d0
  A(4)  = 4.0d0;  A(8)  = 7.0d0;  A(12) = 9.0d0;  A(16) = 10.0d0
  x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(2) = -1.0d0; x(3) = 2.0d0; x(4) = -2.0d0
  y(1) = 3.0d0; y(2) = 0.5d0; y(3) = -1.0d0; y(4) = 1.5d0
  call dsyr2('L', 4, 1.0d0, x, 1, y, 1, A, 4)
  call begin_test('lower_4x4')
  call print_matrix('A', A, 4, 4, 4)
  call end_test()

  ! Test 12: x has zero elements (tests skip branch)
  A = 0.0d0
  A(1) = 1.0d0; A(4) = 2.0d0; A(7) = 3.0d0
  A(5) = 5.0d0; A(8) = 6.0d0
  A(9) = 9.0d0
  x = 0.0d0; y = 0.0d0
  x(1) = 0.0d0; x(2) = 2.0d0; x(3) = 0.0d0
  y(1) = 0.0d0; y(2) = 5.0d0; y(3) = 0.0d0
  call dsyr2('U', 3, 1.0d0, x, 1, y, 1, A, 3)
  call begin_test('upper_zeros')
  call print_matrix('A', A, 3, 3, 3)
  call end_test()


  ! Zero-skip cases (ticket 0156): kind 1 = Inf, 2 = NaN in a vector entry that
  ! a skipped (zero) multiplier would hit; kind 3 = -0 in A next to a zero
  ! multiplier. Non-finite and -0 values are made at run time.
  call zs_dsyr2('zero_skip_upper_inf', 'U', 1)
  call zs_dsyr2('zero_skip_upper_nan', 'U', 2)
  call zs_dsyr2('zero_skip_upper_signed_zero', 'U', 3)
  call zs_dsyr2('zero_skip_lower_inf', 'L', 1)
  call zs_dsyr2('zero_skip_lower_nan', 'L', 2)
  call zs_dsyr2('zero_skip_lower_signed_zero', 'L', 3)

contains

  subroutine zs_dsyr2(name, uplo, kind)
    character(*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: kind
    double precision :: AA(36), xx(6), yy(6), v
    integer :: k
    do k = 1, 36
      AA(k) = 0.5d0 * k
    end do
    xx = (/ 1d0, 0d0, 3d0, -4d0, 0d0, 6d0 /)
    yy = (/ 2d0, 0d0, -1d0, 3d0, 0d0, 5d0 /)
    if (kind == 1) xx(3) = ieee_value(1d0, ieee_positive_inf)
    if (kind == 2) yy(3) = ieee_value(1d0, ieee_quiet_nan)
    if (kind == 3) then
      v = 0d0
      v = -v
      AA = v
      xx(5) = v
      yy(2) = v
    end if
    call dsyr2(uplo, 6, 2d0, xx, 1, yy, 1, AA, 6)
    call begin_test(name)
    call zs_bits('A', AA, 36)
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
