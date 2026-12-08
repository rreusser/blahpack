program test_zgemv
  use test_utils
  implicit none
  complex*16 :: a(20), x(10), y(10)
  double precision :: a_r(40), x_r(20), y_r(20)
  equivalence (a, a_r)
  equivalence (x, x_r)
  equivalence (y, y_r)
  complex*16 :: alpha, beta

  ! Test 1: basic trans='N', m=2, n=2, alpha=(1,0), beta=(0,0)
  ! A = [ (1+1i) (3+3i) ]   column-major: a(1)=(1,1), a(2)=(2,2), a(3)=(3,3), a(4)=(4,4)
  !     [ (2+2i) (4+4i) ]
  ! x = [ (1,0), (1,0) ]
  ! y = alpha * A * x = A * x = [(1+1i)+(3+3i), (2+2i)+(4+4i)] = [(4,4), (6,6)]
  a = (0.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  y = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 1.0d0)
  a(2) = (2.0d0, 2.0d0)
  a(3) = (3.0d0, 3.0d0)
  a(4) = (4.0d0, 4.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemv('N', 2, 2, alpha, a, 2, x, 1, beta, y, 1)
  call begin_test('zgemv_basic')
  call print_array('y', y_r, 4)
  call end_test()

  ! Test 2: trans='C' (conjugate transpose), m=2, n=2
  ! A^H * x: uses conjugate of A
  ! A^H = [ conj(1+1i) conj(2+2i) ] = [ (1,-1) (2,-2) ]
  !       [ conj(3+3i) conj(4+4i) ]   [ (3,-3) (4,-4) ]
  ! x = [(1,1), (1,1)]
  ! y = A^H * x
  ! y(1) = (1-1i)*(1+1i) + (2-2i)*(1+1i) = (1+1-1+1) + (2+2-2+2) = 2 + 4 = (6, 0)
  !        (1-i)*(1+i) = 1+i-i-i^2 = 1+1 = 2
  !        (2-2i)*(1+i) = 2+2i-2i-2i^2 = 2+2 = 4
  ! y(2) = (3-3i)*(1+i) + (4-4i)*(1+i) = (3+3)+(4+4) = 6 + 8 = (14, 0)
  a = (0.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  y = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 1.0d0)
  a(2) = (2.0d0, 2.0d0)
  a(3) = (3.0d0, 3.0d0)
  a(4) = (4.0d0, 4.0d0)
  x(1) = (1.0d0, 1.0d0)
  x(2) = (1.0d0, 1.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemv('C', 2, 2, alpha, a, 2, x, 1, beta, y, 1)
  call begin_test('zgemv_conj_trans')
  call print_array('y', y_r, 4)
  call end_test()

  ! Test 3: alpha and beta scaling, trans='N'
  ! y = alpha * A * x + beta * y
  ! alpha = (2,1), beta = (1,1)
  a = (0.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  y = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 0.0d0)
  a(2) = (0.0d0, 1.0d0)
  a(3) = (2.0d0, 0.0d0)
  a(4) = (0.0d0, 2.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (1.0d0, 0.0d0)
  y(1) = (1.0d0, 0.0d0)
  y(2) = (0.0d0, 1.0d0)
  alpha = (2.0d0, 1.0d0)
  beta = (1.0d0, 1.0d0)
  call zgemv('N', 2, 2, alpha, a, 2, x, 1, beta, y, 1)
  call begin_test('zgemv_alpha_beta')
  call print_array('y', y_r, 4)
  call end_test()

  ! Test 4: m=0, n=0 — quick return
  y(1) = (99.0d0, 88.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemv('N', 0, 0, alpha, a, 1, x, 1, beta, y, 1)
  call begin_test('zgemv_zero_dim')
  call print_array('y', y_r, 2)
  call end_test()

  ! Test 5: trans='T' (transpose, no conjugate)
  ! A^T * x (no conjugation)
  a = (0.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  y = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 1.0d0)
  a(2) = (2.0d0, 2.0d0)
  a(3) = (3.0d0, 3.0d0)
  a(4) = (4.0d0, 4.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (0.0d0, 1.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemv('T', 2, 2, alpha, a, 2, x, 1, beta, y, 1)
  call begin_test('zgemv_trans')
  call print_array('y', y_r, 4)
  call end_test()

  ! Test 6: non-unit stride, trans='N', m=2, n=2, incx=2, incy=2
  a = (0.0d0, 0.0d0)
  x = (0.0d0, 0.0d0)
  y = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 0.0d0)
  a(2) = (2.0d0, 0.0d0)
  a(3) = (3.0d0, 0.0d0)
  a(4) = (4.0d0, 0.0d0)
  x(1) = (1.0d0, 1.0d0)
  x(2) = (99.0d0, 99.0d0)
  x(3) = (2.0d0, 2.0d0)
  y(1) = (0.0d0, 0.0d0)
  y(2) = (88.0d0, 88.0d0)
  y(3) = (0.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemv('N', 2, 2, alpha, a, 2, x, 2, beta, y, 2)
  call begin_test('zgemv_stride')
  call print_array('y', y_r, 6)
  call end_test()


  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Sizes reach the kernel's four-wide blocks and their
  ! remainders in every walk, the transpose's strip form (M*N >= 4096 with
  ! row-major A) and a strip boundary (a dimension above 2048). Data mixes
  ! magnitudes 2^-12..2^12 with near-cancelling +-(1 + k*2^-30). Inputs are
  ! generated at run time from `seed` (printed as IEEE bits for the small
  ! cases) and the result is printed as IEEE bits.
  call run_case('refOrder_n_7x7', 'N', 7, 7, 1, 1, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 101)
  call run_case('refOrder_n_17x10', 'N', 17, 10, 1, 1, (-1.25d0, 0.5d0), (-0.5d0, 0.0d0), 138)
  call run_case('refOrder_n_9x13_neg', 'N', 9, 13, -1, 2, (0.375d0, -1.0d0), (2.0d0, 1.0d0), 175)
  call run_case('refOrder_n_5x1', 'N', 5, 1, 1, 1, (1.5d0, 0.0d0), (0.0d0, 0.0d0), 212)
  call run_case('refOrder_n_1x6', 'N', 1, 6, 2, -1, (-0.75d0, 0.25d0), (1.0d0, 0.0d0), 249)
  call run_case('refOrder_n_5x2051', 'N', 5, 2051, -1, 1, (0.7d0, -0.3d0), (0.5d0, 0.5d0), 266)
  call run_case('refOrder_t_7x9', 'T', 7, 9, 1, 1, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 286)
  call run_case('refOrder_t_10x17', 'T', 10, 17, 1, 1, (-1.25d0, 0.5d0), (-0.5d0, 0.0d0), 323)
  call run_case('refOrder_t_13x6_neg', 'T', 13, 6, -2, -1, (0.375d0, -1.0d0), (2.0d0, 1.0d0), 360)
  call run_case('refOrder_t_8x5', 'T', 8, 5, 1, 1, (1.0d0, 0.0d0), (0.0d0, 0.0d0), 397)
  call run_case('refOrder_t_9x1', 'T', 9, 1, 1, -1, (-0.625d0, 0.0d0), (0.5d0, -0.5d0), 434)
  call run_case('refOrder_t_70x67', 'T', 70, 67, 1, 1, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 471)
  call run_case('refOrder_t_5x2051', 'T', 5, 2051, 1, 1, (-1.25d0, 0.5d0), (1.0d0, 0.0d0), 508)
  call run_case('refOrder_c_7x9', 'C', 7, 9, 1, 1, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 545)
  call run_case('refOrder_c_10x17', 'C', 10, 17, 1, 1, (-1.25d0, 0.5d0), (-0.5d0, 0.0d0), 582)
  call run_case('refOrder_c_13x6_neg', 'C', 13, 6, -2, -1, (0.375d0, -1.0d0), (2.0d0, 1.0d0), 619)
  call run_case('refOrder_c_9x1', 'C', 9, 1, 1, -1, (-0.625d0, 0.0d0), (0.5d0, -0.5d0), 656)
  call run_case('refOrder_c_67x70_neg', 'C', 67, 70, -1, 2, (0.7d0, -0.3d0), (0.0d0, 1.0d0), 693)
  call run_case('refOrder_c_6x2050_neg', 'C', 6, 2050, 2, -1, (1.0d0, 0.0d0), (0.25d0, 0.0d0), 730)

  ! refOrder_t_overflow: in the transpose, the reference sums each column's
  ! products from zero, so +-1e308 cancel before they reach y; adding them to
  ! y one at a time would overflow.
  a = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0); y = (0.0d0, 0.0d0)
  a(1) = (1.0d308, 0.5d0); a(2) = (-1.0d308, 0.25d0); a(3) = (0.5d0, 1.0d308); a(4) = (0.25d0, -1.0d308)
  a(6) = (-1.0d308, 1.0d0); a(7) = (1.0d308, 0.0d0); a(8) = (0.125d0, -1.0d308); a(9) = (1.0d0, 1.0d308)
  x(1) = (1.0d0, 0.0d0); x(2) = (1.0d0, 0.0d0); x(3) = (1.0d0, 0.0d0); x(4) = (1.0d0, 0.0d0)
  y(1) = (1.0d308, -1.0d308); y(2) = (-1.0d308, 1.0d308)
  call begin_test('refOrder_t_overflow')
  call print_char('trans', 'T')
  call print_int('M', 4)
  call print_int('N', 2)
  call print_int('lda', 5)
  call print_int('incx', 1)
  call print_int('incy', 1)
  call print_bits('alpha', (/ 1.0d0, 0.0d0 /), 2)
  call print_bits('beta', (/ 1.0d0, 0.0d0 /), 2)
  call print_bits('A', a_r, 20)
  call print_bits('x', x_r, 8)
  call print_bits('y0', y_r, 4)
  call zgemv('T', 4, 2, (1.0d0, 0.0d0), a, 5, x, 1, (1.0d0, 0.0d0), y, 1)
  call print_bits('y', y_r, 4)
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

  ! Fills A (lda = M + 1), x and y from `seed` in that order, two doubles per
  ! complex element, runs ZGEMV and prints the result. The inputs are printed
  ! too when A has at most 400 elements.
  subroutine run_case(name, trans, m, n, incx, incy, alpha, beta, seed0)
    character(*), intent(in) :: name
    character, intent(in) :: trans
    integer, intent(in) :: m, n, incx, incy, seed0
    complex*16, intent(in) :: alpha, beta
    double precision, allocatable :: ar(:), xr(:), yr(:)
    complex*16, allocatable :: aa(:), xx(:), yy(:)
    integer :: lda, lenx, leny, nx, ny, k, seed
    seed = seed0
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
    allocate(ar(2 * lda * n), xr(2 * nx), yr(2 * ny), aa(lda * n), xx(nx), yy(ny))
    call fill(ar, 2 * lda * n, seed)
    call fill(xr, 2 * nx, seed)
    call fill(yr, 2 * ny, seed)
    do k = 1, lda * n
      aa(k) = dcmplx(ar(2 * k - 1), ar(2 * k))
    end do
    do k = 1, nx
      xx(k) = dcmplx(xr(2 * k - 1), xr(2 * k))
    end do
    do k = 1, ny
      yy(k) = dcmplx(yr(2 * k - 1), yr(2 * k))
    end do
    call begin_test(name)
    call print_char('trans', trans)
    call print_int('M', m)
    call print_int('N', n)
    call print_int('lda', lda)
    call print_int('incx', incx)
    call print_int('incy', incy)
    call print_int('seed', seed0)
    call print_bits('alpha', (/ dble(alpha), dimag(alpha) /), 2)
    call print_bits('beta', (/ dble(beta), dimag(beta) /), 2)
    if (lda * n <= 400) then
      call print_bits('A', ar, 2 * lda * n)
      call print_bits('x', xr, 2 * nx)
      call print_bits('y0', yr, 2 * ny)
    end if
    call zgemv(trans, m, n, alpha, aa, lda, xx, incx, beta, yy, incy)
    do k = 1, ny
      yr(2 * k - 1) = dble(yy(k))
      yr(2 * k) = dimag(yy(k))
    end do
    call print_bits('y', yr, 2 * ny)
    call end_test()
    deallocate(ar, xr, yr, aa, xx, yy)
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
