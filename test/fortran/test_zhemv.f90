program test_zhemv
  use test_utils
  implicit none
  double precision :: nz, zalp, zbet
  complex*16 :: zca, zcb
  complex*16 :: A(25), x(10), y(10)
  double precision :: A_r(50), x_r(20), y_r(20)
  equivalence (A, A_r)
  equivalence (x, x_r)
  equivalence (y, y_r)
  complex*16 :: alpha, beta

  ! Test 1: upper triangle, 3x3, alpha=(1,0), beta=(0,0)
  ! Hermitian A (upper stored):
  !   A = [ 2    (1+1i) (2-1i) ]
  !       [ .     3     (1+2i) ]
  !       [ .     .      4     ]
  ! x = [(1,0), (0,1), (1,1)]
  ! y := alpha * A * x + beta * y = A * x
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)   ! A(1,1) = 2 (real diagonal)
  A(4) = (1.0d0, 1.0d0)   ! A(1,2) = 1+i
  A(5) = (3.0d0, 0.0d0)   ! A(2,2) = 3 (real diagonal)
  A(7) = (2.0d0, -1.0d0)  ! A(1,3) = 2-i
  A(8) = (1.0d0, 2.0d0)   ! A(2,3) = 1+2i
  A(9) = (4.0d0, 0.0d0)   ! A(3,3) = 4 (real diagonal)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (0.0d0, 1.0d0)
  x(3) = (1.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zhemv('U', 3, alpha, A, 3, x, 1, beta, y, 1)
  call begin_test('upper_basic')
  call print_array('y', y_r, 6)
  call end_test()

  ! Test 2: lower triangle, 3x3, alpha=(1,0), beta=(0,0)
  ! Same Hermitian matrix but stored in lower triangle:
  !   A = [ 2     .      .    ]
  !       [(1-1i) 3      .    ]
  !       [(2+1i) (1-2i) 4    ]
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)   ! A(1,1) = 2
  A(2) = (1.0d0, -1.0d0)  ! A(2,1) = 1-i (conj of upper A(1,2))
  A(3) = (2.0d0, 1.0d0)   ! A(3,1) = 2+i (conj of upper A(1,3))
  A(5) = (3.0d0, 0.0d0)   ! A(2,2) = 3
  A(6) = (1.0d0, -2.0d0)  ! A(3,2) = 1-2i (conj of upper A(2,3))
  A(9) = (4.0d0, 0.0d0)   ! A(3,3) = 4
  x(1) = (1.0d0, 0.0d0)
  x(2) = (0.0d0, 1.0d0)
  x(3) = (1.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zhemv('L', 3, alpha, A, 3, x, 1, beta, y, 1)
  call begin_test('lower_basic')
  call print_array('y', y_r, 6)
  call end_test()

  ! Test 3: N=0 quick return
  y(1) = (99.0d0, 88.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zhemv('U', 0, alpha, A, 1, x, 1, beta, y, 1)
  call begin_test('n_zero')
  call print_array('y', y_r, 2)
  call end_test()

  ! Test 4: alpha=0, beta=1 quick return
  y(1) = (5.0d0, 6.0d0)
  y(2) = (7.0d0, 8.0d0)
  alpha = (0.0d0, 0.0d0)
  beta = (1.0d0, 0.0d0)
  call zhemv('U', 2, alpha, A, 3, x, 1, beta, y, 1)
  call begin_test('alpha_zero_beta_one')
  call print_array('y', y_r, 4)
  call end_test()

  ! Test 5: alpha=0, beta=(2,1) — scale y only
  y(1) = (1.0d0, 0.0d0)
  y(2) = (0.0d0, 1.0d0)
  alpha = (0.0d0, 0.0d0)
  beta = (2.0d0, 1.0d0)
  call zhemv('U', 2, alpha, A, 3, x, 1, beta, y, 1)
  call begin_test('alpha_zero_beta_scale')
  call print_array('y', y_r, 4)
  call end_test()

  ! Test 6: N=1
  A(1) = (5.0d0, 0.0d0)  ! Hermitian 1x1: diagonal must be real
  x(1) = (2.0d0, 3.0d0)
  y(1) = (1.0d0, 1.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (1.0d0, 0.0d0)
  call zhemv('U', 1, alpha, A, 1, x, 1, beta, y, 1)
  call begin_test('n_one')
  call print_array('y', y_r, 2)
  call end_test()

  ! Test 7: upper, non-unit stride incx=2, incy=2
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
  y = (0.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zhemv('U', 3, alpha, A, 3, x, 2, beta, y, 2)
  call begin_test('upper_stride')
  call print_array('y', y_r, 10)
  call end_test()

  ! Test 8: lower, non-unit stride incx=2, incy=2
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
  y = (0.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zhemv('L', 3, alpha, A, 3, x, 2, beta, y, 2)
  call begin_test('lower_stride')
  call print_array('y', y_r, 10)
  call end_test()

  ! Test 9: complex alpha and beta
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)
  A(4) = (1.0d0, 1.0d0)
  A(5) = (3.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (1.0d0, 0.0d0)
  y(1) = (1.0d0, 0.0d0)
  y(2) = (0.0d0, 1.0d0)
  alpha = (2.0d0, 1.0d0)
  beta = (1.0d0, -1.0d0)
  call zhemv('U', 2, alpha, A, 2, x, 1, beta, y, 1)
  call begin_test('complex_alpha_beta')
  call print_array('y', y_r, 4)
  call end_test()

  ! Test 10: beta=0 (zero y first)
  A = (0.0d0, 0.0d0)
  A(1) = (1.0d0, 0.0d0)
  A(3) = (1.0d0, 1.0d0)
  A(4) = (2.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (1.0d0, 0.0d0)
  y(1) = (99.0d0, 99.0d0)
  y(2) = (99.0d0, 99.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zhemv('U', 2, alpha, A, 2, x, 1, beta, y, 1)
  call begin_test('beta_zero')
  call print_array('y', y_r, 4)
  call end_test()

  ! Signed zeros at the mixed real/complex sites (ticket 0152): inputs set at
  ! run time so gfortran cannot fold them; outputs printed as raw bits.
  nz = -0.0d0

  A_r(1) = 0.0d0
  A_r(2) = nz
  A_r(3) = 0.0d0
  A_r(4) = nz
  A_r(5) = nz
  A_r(6) = -1.0d0
  A_r(7) = nz
  A_r(8) = -1.0d0
  x_r(1) = nz
  x_r(2) = 1.0d0
  x_r(3) = nz
  x_r(4) = -1.0d0
  y_r(1) = -1.0d0
  y_r(2) = -1.0d0
  y_r(3) = nz
  y_r(4) = nz
  zca = dcmplx(-1.0d0, 0.0d0)
  zcb = dcmplx(1.0d0, 0.0d0)
  call zhemv('U', 2, zca, A, 2, x, 1, zcb, y, 1)
  call begin_test('signed_zeros_upper')
  call print_bits('y', y_r, 4)
  call end_test()

  A_r(1) = nz
  A_r(2) = -1.0d0
  A_r(3) = 0.0d0
  A_r(4) = nz
  A_r(5) = 0.0d0
  A_r(6) = nz
  A_r(7) = 0.0d0
  A_r(8) = -1.0d0
  x_r(1) = nz
  x_r(2) = 0.0d0
  x_r(3) = -1.0d0
  x_r(4) = 0.0d0
  y_r(1) = 0.0d0
  y_r(2) = nz
  y_r(3) = 0.0d0
  y_r(4) = nz
  zca = dcmplx(-1.0d0, nz)
  zcb = dcmplx(1.0d0, 0.0d0)
  call zhemv('L', 2, zca, A, 2, x, 1, zcb, y, 1)
  call begin_test('signed_zeros_lower')
  call print_bits('y', y_r, 4)
  call end_test()

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Sizes reach the kernel's four-column blocks, the 4x4
  ! diagonal corners, the rectangular part of each block and the column
  ! remainder (N mod 4 = 1, 2, 3), for both triangles. Data mixes magnitudes
  ! 2^-12..2^12 with near-cancelling +-(1 + k*2^-30); the stored diagonal has a
  ! nonzero imaginary part, which the reference never reads. Inputs are
  ! generated at run time from `seed` (printed as IEEE bits for the small
  ! cases) and the result is printed as IEEE bits.
  call run_case('refOrder_u_1', 'U', 1, 1, 1, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 101)
  call run_case('refOrder_u_3', 'U', 3, 1, 1, (-1.25d0, 0.5d0), (-0.5d0, 0.0d0), 138)
  call run_case('refOrder_u_4', 'U', 4, 1, 1, (0.375d0, -1.0d0), (2.0d0, 1.0d0), 175)
  call run_case('refOrder_u_7', 'U', 7, 1, 1, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 212)
  call run_case('refOrder_u_10_neg', 'U', 10, -1, 2, (1.5d0, 0.0d0), (0.0d0, 0.0d0), 249)
  call run_case('refOrder_u_13_neg', 'U', 13, 2, -1, (-0.75d0, 0.25d0), (1.0d0, 0.0d0), 286)
  call run_case('refOrder_u_17', 'U', 17, 1, 1, (0.0d0, 1.0d0), (0.5d0, 0.5d0), 323)
  call run_case('refOrder_u_34', 'U', 34, 1, -1, (0.7d0, -0.3d0), (0.0d0, 1.0d0), 360)
  call run_case('refOrder_l_1', 'L', 1, 1, 1, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 397)
  call run_case('refOrder_l_3', 'L', 3, 1, 1, (-1.25d0, 0.5d0), (-0.5d0, 0.0d0), 434)
  call run_case('refOrder_l_4', 'L', 4, 1, 1, (0.375d0, -1.0d0), (2.0d0, 1.0d0), 471)
  call run_case('refOrder_l_7', 'L', 7, 1, 1, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 508)
  call run_case('refOrder_l_10_neg', 'L', 10, -1, 2, (1.5d0, 0.0d0), (0.0d0, 0.0d0), 545)
  call run_case('refOrder_l_13_neg', 'L', 13, 2, -1, (-0.75d0, 0.25d0), (1.0d0, 0.0d0), 582)
  call run_case('refOrder_l_17', 'L', 17, 1, 1, (0.0d0, 1.0d0), (0.5d0, 0.5d0), 619)
  call run_case('refOrder_l_34', 'L', 34, -1, 1, (0.7d0, -0.3d0), (0.0d0, 1.0d0), 656)

  ! roundoff_*: non-dyadic inputs, so the order of the diagonal update
  ! Y(J) = Y(J) + TEMP1*DBLE(A(J,J)) + ALPHA*TEMP2, left to right, shows in
  ! the last bits (ticket 0161). Unit strides take the reference's J loop,
  ! the others its JX/JY loop.
  call roundoff_case('roundoff_u_33', 'U', 33, 1, 1)
  call roundoff_case('roundoff_u_34_neg', 'U', 34, -1, 2)
  call roundoff_case('roundoff_l_33', 'L', 33, 1, 1)
  call roundoff_case('roundoff_l_34_neg', 'L', 34, 2, -1)

contains

  ! Fills A (lda = N), x and y from simple non-dyadic formulas (the JS test
  ! forms the same values), runs ZHEMV with alpha = (0.7,-0.3) and
  ! beta = (1.1,0.2) and prints y as IEEE bits.
  subroutine roundoff_case(name, uplo, n, incx, incy)
    character(*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: n, incx, incy
    complex*16, allocatable :: aa(:), xx(:), yy(:)
    double precision, allocatable :: yr(:)
    integer :: nx, ny, k
    nx = 1 + (n - 1) * abs(incx)
    ny = 1 + (n - 1) * abs(incy)
    allocate(aa(n * n), xx(nx), yy(ny), yr(2 * ny))
    do k = 1, n * n
      aa(k) = dcmplx(dble(mod(k*37, 101))/53.0d0 - 0.9d0, 0.45d0 - dble(mod(k*29, 89))/71.0d0)
    end do
    do k = 1, nx
      xx(k) = dcmplx(dble(mod(k*17, 43))/9.0d0 - 2.1d0, dble(mod(k*13, 31))/13.0d0 + 0.1d0)
    end do
    do k = 1, ny
      yy(k) = dcmplx(dble(mod(k*7, 19))/3.0d0 - 2.0d0, 1.0d0 - dble(mod(k*11, 23))/17.0d0)
    end do
    call zhemv(uplo, n, (0.7d0, -0.3d0), aa, n, xx, incx, (1.1d0, 0.2d0), yy, incy)
    do k = 1, ny
      yr(2 * k - 1) = dble(yy(k))
      yr(2 * k) = dimag(yy(k))
    end do
    call begin_test(name)
    call print_bits('y', yr, 2 * ny)
    call end_test()
    deallocate(aa, xx, yy, yr)
  end subroutine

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

  ! Fills A (lda = N + 1, both triangles), x and y from `seed` in that order,
  ! two doubles per complex element, runs ZHEMV and prints the result. The
  ! inputs are printed too when A has at most 400 elements.
  subroutine run_case(name, uplo, n, incx, incy, alpha, beta, seed0)
    character(*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: n, incx, incy, seed0
    complex*16, intent(in) :: alpha, beta
    double precision, allocatable :: ar(:), xr(:), yr(:)
    complex*16, allocatable :: aa(:), xx(:), yy(:)
    integer :: lda, nx, ny, k, seed
    seed = seed0
    lda = n + 1
    nx = 1 + (n - 1) * abs(incx)
    ny = 1 + (n - 1) * abs(incy)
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
    call print_char('uplo', uplo)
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
    call zhemv(uplo, n, alpha, aa, lda, xx, incx, beta, yy, incy)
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
