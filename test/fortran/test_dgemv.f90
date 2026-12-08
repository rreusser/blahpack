program test_dgemv
  use test_utils
  implicit none
  double precision :: a(20), x(20), y(20)
  integer :: seed

  ! Test 1: basic — trans='N', m=3, n=2, alpha=1, beta=0, incx=1, incy=1
  ! A = [1 4; 2 5; 3 6] (column-major: 1,2,3,4,5,6)
  ! x = [1, 2], y = [0, 0, 0]
  ! y = 1 * A * x + 0 * y = [1*1+4*2, 2*1+5*2, 3*1+6*2] = [9, 12, 15]
  a = 0.0d0; x = 0.0d0; y = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  x(1) = 1.0d0; x(2) = 2.0d0
  call dgemv('N', 3, 2, 1.0d0, a, 3, x, 1, 0.0d0, y, 1)
  call begin_test('basic')
  call print_array('y', y, 3)
  call end_test()

  ! Test 2: transpose — trans='T', m=3, n=2, same A
  ! y (length 2) = alpha * A^T * x (length 3) + beta * y
  ! A^T = [1 2 3; 4 5 6], x = [1, 2, 3]
  ! y = [1*1+2*2+3*3, 4*1+5*2+6*3] = [14, 32]
  a = 0.0d0; x = 0.0d0; y = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  call dgemv('T', 3, 2, 1.0d0, a, 3, x, 1, 0.0d0, y, 1)
  call begin_test('transpose')
  call print_array('y', y, 2)
  call end_test()

  ! Test 3: alpha_beta — alpha=2.0, beta=3.0, trans='N'
  ! y = 2 * A * x + 3 * y_initial
  a = 0.0d0; x = 0.0d0; y = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  x(1) = 1.0d0; x(2) = 2.0d0
  y(1) = 10.0d0; y(2) = 20.0d0; y(3) = 30.0d0
  call dgemv('N', 3, 2, 2.0d0, a, 3, x, 1, 3.0d0, y, 1)
  call begin_test('alpha_beta')
  call print_array('y', y, 3)
  call end_test()

  ! Test 4: n_zero — quick return
  y(1) = 99.0d0
  call dgemv('N', 3, 0, 1.0d0, a, 3, x, 1, 0.0d0, y, 1)
  call begin_test('n_zero')
  call print_array('y', y, 1)
  call end_test()

  ! Test 5: m_zero — quick return
  y(1) = 99.0d0
  call dgemv('N', 0, 2, 1.0d0, a, 1, x, 1, 0.0d0, y, 1)
  call begin_test('m_zero')
  call print_array('y', y, 1)
  call end_test()

  ! Test 6: non-unit strides — incx=2, incy=2, trans='N'
  ! A = [1 4; 2 5; 3 6] (3x2), x at stride 2: x(1)=1, x(3)=2
  ! y at stride 2: y(1), y(3), y(5)
  a = 0.0d0; x = 0.0d0; y = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  x(1) = 1.0d0; x(3) = 2.0d0
  y(1) = 10.0d0; y(3) = 20.0d0; y(5) = 30.0d0
  call dgemv('N', 3, 2, 1.0d0, a, 3, x, 2, 1.0d0, y, 2)
  call begin_test('stride')
  call print_array('y', y, 6)
  call end_test()

  ! Test 7: transpose with alpha and beta
  ! trans='T', A(3x2), x length 3, y length 2
  ! y = 2 * A^T * x + 3 * y
  a = 0.0d0; x = 0.0d0; y = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  x(1) = 1.0d0; x(2) = 1.0d0; x(3) = 1.0d0
  y(1) = 5.0d0; y(2) = 10.0d0
  call dgemv('T', 3, 2, 2.0d0, a, 3, x, 1, 3.0d0, y, 1)
  call begin_test('transpose_alpha_beta')
  call print_array('y', y, 2)
  call end_test()

  ! Test 8: alpha=0 — should just scale y by beta
  y = 0.0d0
  y(1) = 10.0d0; y(2) = 20.0d0; y(3) = 30.0d0
  call dgemv('N', 3, 2, 0.0d0, a, 3, x, 1, 2.0d0, y, 1)
  call begin_test('alpha_zero')
  call print_array('y', y, 3)
  call end_test()

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Sizes reach the kernel's four-wide blocks and their
  ! remainders in both walks; data mixes magnitudes 2^-12..2^12 with
  ! near-cancelling +-(1 + k*2^-30). Inputs are generated at run time and
  ! printed as IEEE bits with the result (with the seed; large cases print
  ! only the seed). refOrder_t_70x67 and refOrder_t_5x4099 reach the strip
  ! form of a transpose of row-major A (4096 or more elements; strips of 4096
  ! outputs, so 5x4099 crosses a strip boundary).
  seed = 101
  call run_case('refOrder_n_7x7', 'N', 7, 7, 1, 1, 0.7d0, 0.3d0, seed)
  seed = 138
  call run_case('refOrder_n_17x10', 'N', 17, 10, 1, 1, -1.25d0, -0.5d0, seed)
  seed = 175
  call run_case('refOrder_n_9x13_neg', 'N', 9, 13, -1, 2, 0.375d0, 2.0d0, seed)
  seed = 212
  call run_case('refOrder_n_5x1', 'N', 5, 1, 1, 1, 1.5d0, 0.0d0, seed)
  seed = 249
  call run_case('refOrder_n_1x6', 'N', 1, 6, 2, -1, -0.75d0, 1.0d0, seed)
  seed = 286
  call run_case('refOrder_t_7x9', 'T', 7, 9, 1, 1, 0.7d0, 0.3d0, seed)
  seed = 323
  call run_case('refOrder_t_10x17', 'T', 10, 17, 1, 1, -1.25d0, -0.5d0, seed)
  seed = 360
  call run_case('refOrder_t_13x6_neg', 'T', 13, 6, -2, -1, 0.375d0, 2.0d0, seed)
  seed = 397
  call run_case('refOrder_t_8x5', 'T', 8, 5, 1, 1, 1.0d0, 0.0d0, seed)

  seed = 434
  call run_case('refOrder_t_9x1', 'T', 9, 1, 1, -1, -0.625d0, 0.5d0, seed)
  seed = 471
  call run_case('refOrder_t_70x67', 'T', 70, 67, 1, 1, 0.7d0, 0.3d0, seed)
  seed = 508
  call run_case('refOrder_t_5x4099', 'T', 5, 4099, 1, -1, -1.25d0, 1.0d0, seed)

  ! refOrder_t_overflow: in the transpose, the reference sums each column's
  ! products from zero, so +-1e308 cancel before they reach y; adding them to
  ! y one at a time would overflow.
  a = 0.0d0; x = 0.0d0; y = 0.0d0
  a(1) = 1.0d308; a(2) = -1.0d308; a(3) = 0.5d0; a(4) = 0.25d0
  a(6) = -1.0d308; a(7) = 1.0d308; a(8) = 0.125d0; a(9) = 1.0d0
  x(1) = 1.0d0; x(2) = 1.0d0; x(3) = 1.0d0; x(4) = 1.0d0
  y(1) = 1.0d308; y(2) = -1.0d308
  call begin_test('refOrder_t_overflow')
  call print_char('trans', 'T')
  call print_int('M', 4)
  call print_int('N', 2)
  call print_int('lda', 5)
  call print_int('incx', 1)
  call print_int('incy', 1)
  call print_bits('alpha', (/ 1.0d0 /), 1)
  call print_bits('beta', (/ 1.0d0 /), 1)
  call print_bits('A', a, 10)
  call print_bits('x', x, 4)
  call print_bits('y0', y, 2)
  call dgemv('T', 4, 2, 1.0d0, a, 5, x, 1, 1.0d0, y, 1)
  call print_bits('y', y, 2)
  call end_test()

contains

  subroutine fill(arr, n, seed)
    integer, intent(in) :: n
    double precision, intent(out) :: arr(n)
    integer, intent(inout) :: seed
    integer :: k, e
    double precision :: u
    do k = 1, n
      seed = int(mod(int(seed, 8) * 16807_8, 2147483647_8))
      u = dble(seed) / 2147483647.0d0
      select case (mod(seed / 3, 4))
      case (0)
        e = mod(seed / 7, 25) - 12
        arr(k) = (u - 0.5d0) * 2.0d0**e
      case (1)
        arr(k) = 1.0d0 + dble(mod(seed, 97)) * 2.0d0**(-30)
      case (2)
        arr(k) = -(1.0d0 + dble(mod(seed, 89)) * 2.0d0**(-30))
      case default
        arr(k) = u - 0.5d0
      end select
    end do
  end subroutine

  subroutine run_case(name, trans, m, n, incx, incy, alpha, beta, seed)
    character(*), intent(in) :: name
    character, intent(in) :: trans
    integer, intent(in) :: m, n, incx, incy
    double precision, intent(in) :: alpha, beta
    integer, intent(inout) :: seed
    double precision :: aa(30000), xx(5000), yy(5000)
    integer :: lda, lenx, leny, nx, ny, seed0
    lda = m + 1
    if (trans == 'N') then
      lenx = n
      leny = m
    else
      lenx = m
      leny = n
    end if
    nx = 1 + (lenx - 1) * abs(incx)
    ny = 1 + (leny - 1) * abs(incy)
    seed0 = seed
    call fill(aa, lda * n, seed)
    call fill(xx, nx, seed)
    call fill(yy, ny, seed)
    call begin_test(name)
    call print_char('trans', trans)
    call print_int('M', m)
    call print_int('N', n)
    call print_int('lda', lda)
    call print_int('incx', incx)
    call print_int('incy', incy)
    call print_int('seed', seed0)
    call print_bits('alpha', (/ alpha /), 1)
    call print_bits('beta', (/ beta /), 1)
    ! Large cases omit the inputs: the tests regenerate them from the seed.
    if (lda * n <= 400) then
      call print_bits('A', aa, lda * n)
      call print_bits('x', xx, nx)
      call print_bits('y0', yy, ny)
    end if
    call dgemv(trans, m, n, alpha, aa, lda, xx, incx, beta, yy, incy)
    call print_bits('y', yy, ny)
    call end_test()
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
