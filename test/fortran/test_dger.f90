program test_dger
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none

  double precision :: A(16), x(10), y(10)

  ! Test 1: basic 3x2, alpha=1
  ! x = [1, 2, 3], y = [4, 5]
  ! A := 1*x*y^T + 0 = [4 5; 8 10; 12 15]
  A = 0.0d0; x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  y(1) = 4.0d0; y(2) = 5.0d0
  call dger(3, 2, 1.0d0, x, 1, y, 1, A, 3)
  call begin_test('basic')
  call print_matrix('A', A, 3, 3, 2)
  call end_test()

  ! Test 2: alpha=2
  A = 0.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  y(1) = 4.0d0; y(2) = 5.0d0
  call dger(3, 2, 2.0d0, x, 1, y, 1, A, 3)
  call begin_test('alpha_two')
  call print_matrix('A', A, 3, 3, 2)
  call end_test()

  ! Test 3: add to existing matrix
  A = 0.0d0
  A(1) = 10.0d0; A(5) = 20.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  y(1) = 4.0d0; y(2) = 5.0d0
  call dger(3, 2, 1.0d0, x, 1, y, 1, A, 3)
  call begin_test('add_existing')
  call print_matrix('A', A, 3, 3, 2)
  call end_test()

  ! Test 4: alpha=0 (no change)
  A = 0.0d0
  A(1) = 99.0d0
  call dger(3, 2, 0.0d0, x, 1, y, 1, A, 3)
  call begin_test('alpha_zero')
  call print_matrix('A', A, 3, 3, 2)
  call end_test()

  ! Test 5: M=0
  A = 0.0d0; A(1) = 99.0d0
  call dger(0, 2, 1.0d0, x, 1, y, 1, A, 1)
  call begin_test('m_zero')
  call print_array('A', A, 1)
  call end_test()

  ! Test 6: N=0
  A = 0.0d0; A(1) = 99.0d0
  call dger(3, 0, 1.0d0, x, 1, y, 1, A, 3)
  call begin_test('n_zero')
  call print_array('A', A, 1)
  call end_test()

  ! Test 7: non-unit stride incx=2
  A = 0.0d0; x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(3) = 2.0d0; x(5) = 3.0d0
  y(1) = 4.0d0; y(2) = 5.0d0
  call dger(3, 2, 1.0d0, x, 2, y, 1, A, 3)
  call begin_test('stride_x')
  call print_matrix('A', A, 3, 3, 2)
  call end_test()

  ! Test 8: negative stride incy=-1
  A = 0.0d0; x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  y(1) = 4.0d0; y(2) = 5.0d0
  call dger(3, 2, 1.0d0, x, 1, y, -1, A, 3)
  call begin_test('neg_stride_y')
  call print_matrix('A', A, 3, 3, 2)
  call end_test()


  ! Zero-skip cases (ticket 0156): kind 1 = Inf, 2 = NaN in a vector entry that
  ! a skipped (zero) multiplier would hit; kind 3 = -0 in A next to a zero
  ! multiplier. Non-finite and -0 values are made at run time.
  call zs_dger('zero_skip_inf', 1)
  call zs_dger('zero_skip_nan', 2)
  call zs_dger('zero_skip_signed_zero', 3)

contains

  subroutine zs_dger(name, kind)
    character(*), intent(in) :: name
    integer, intent(in) :: kind
    double precision :: AA(36), xx(6), yy(6), v
    integer :: k
    do k = 1, 36
      AA(k) = 0.5d0 * k
    end do
    xx = (/ 1d0, -2d0, 3d0, 4d0, -5d0, 6d0 /)
    yy = (/ 1d0, 0d0, 3d0, -4d0, 0d0, 6d0 /)
    if (kind == 1) xx(3) = ieee_value(1d0, ieee_positive_inf)
    if (kind == 2) xx(3) = ieee_value(1d0, ieee_quiet_nan)
    if (kind == 3) then
      v = 0d0
      v = -v
      AA = v
      yy(5) = v
    end if
    call dger(6, 6, 2d0, xx, 1, yy, 1, AA, 6)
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
