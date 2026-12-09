program test_zsymv
  use test_utils
  implicit none

  integer, parameter :: NMAX = 4
  complex*16 :: A(NMAX, NMAX), x(NMAX), y(NMAX), alpha, beta
  double precision :: y_r(2*NMAX)
  equivalence (y, y_r)
  integer :: n

  ! Test 1: Upper, alpha=1, beta=0
  n = 4
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  A = (0.0d0, 0.0d0)
  A(1,1) = (2.0d0, 1.0d0)
  A(1,2) = (1.0d0, 2.0d0)
  A(1,3) = (3.0d0, -1.0d0)
  A(1,4) = (0.5d0, 0.5d0)
  A(2,2) = (5.0d0, -1.0d0)
  A(2,3) = (2.0d0, 1.0d0)
  A(2,4) = (1.0d0, -2.0d0)
  A(3,3) = (4.0d0, 2.0d0)
  A(3,4) = (3.0d0, 0.0d0)
  A(4,4) = (6.0d0, -3.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (0.0d0, 1.0d0)
  x(3) = (2.0d0, -1.0d0)
  x(4) = (1.0d0, 1.0d0)
  y = (0.0d0, 0.0d0)
  call ZSYMV('U', n, alpha, A, NMAX, x, 1, beta, y, 1)
  call begin_test('upper_a1_b0')
  call print_int('n', n)
  call print_array('y', y_r, 2*n)
  call end_test()

  ! Test 2: Lower, alpha=(2,1), beta=(0.5,0)
  alpha = (2.0d0, 1.0d0)
  beta = (0.5d0, 0.0d0)
  A = (0.0d0, 0.0d0)
  A(1,1) = (2.0d0, 1.0d0)
  A(2,1) = (1.0d0, 2.0d0)
  A(2,2) = (5.0d0, -1.0d0)
  A(3,1) = (3.0d0, -1.0d0)
  A(3,2) = (2.0d0, 1.0d0)
  A(3,3) = (4.0d0, 2.0d0)
  A(4,1) = (0.5d0, 0.5d0)
  A(4,2) = (1.0d0, -2.0d0)
  A(4,3) = (3.0d0, 0.0d0)
  A(4,4) = (6.0d0, -3.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (0.0d0, 1.0d0)
  x(3) = (2.0d0, -1.0d0)
  x(4) = (1.0d0, 1.0d0)
  ! y still has result from test 1
  call ZSYMV('L', n, alpha, A, NMAX, x, 1, beta, y, 1)
  call begin_test('lower_a2_b05')
  call print_int('n', n)
  call print_array('y', y_r, 2*n)
  call end_test()

  ! Test 3: N=0
  y = (99.0d0, 99.0d0)
  call ZSYMV('U', 0, alpha, A, NMAX, x, 1, beta, y, 1)
  call begin_test('n0')
  call print_array('y', y_r, 2)
  call end_test()

  ! Test 4: alpha=0, beta=1 (quick return)
  alpha = (0.0d0, 0.0d0)
  beta = (1.0d0, 0.0d0)
  y(1) = (7.0d0, 3.0d0)
  y(2) = (2.0d0, 5.0d0)
  call ZSYMV('U', 2, alpha, A, NMAX, x, 1, beta, y, 1)
  call begin_test('a0_b1')
  call print_array('y', y_r, 4)
  call end_test()

  ! roundoff_*: non-dyadic inputs, so the order of the diagonal update
  ! Y(J) = Y(J) + TEMP1*A(J,J) + ALPHA*TEMP2, left to right, shows in the last
  ! bits (ticket 0161). Unit strides take the reference's J loop, the others
  ! its JX/JY loop.
  call roundoff_case('roundoff_u_13', 'U', 13, 1, 1)
  call roundoff_case('roundoff_u_14_neg', 'U', 14, -1, 2)
  call roundoff_case('roundoff_l_13', 'L', 13, 1, 1)
  call roundoff_case('roundoff_l_14_neg', 'L', 14, 2, -1)

contains

  ! Fills A (lda = N), x and y from integer-modulus formulas (the JS test forms
  ! the same values), runs ZSYMV with alpha = (0.7,-0.3) and beta = (1.1,0.2)
  ! and prints y as IEEE bits.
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
    call ZSYMV(uplo, n, (0.7d0, -0.3d0), aa, n, xx, incx, (1.1d0, 0.2d0), yy, incy)
    do k = 1, ny
      yr(2 * k - 1) = dble(yy(k))
      yr(2 * k) = dimag(yy(k))
    end do
    call begin_test(name)
    call print_bits('y', yr, 2 * ny)
    call end_test()
    deallocate(aa, xx, yy, yr)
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
