program test_dsymv
  use test_utils
  implicit none
  double precision :: a(25), x(20), y(20)
  integer :: seed

  ! Test 1: uplo='U', basic — N=4, alpha=1, beta=0, incx=1, incy=1
  ! Symmetric matrix (upper triangle stored):
  !   A = [ 1  2  3  4 ]
  !       [ .  5  6  7 ]
  !       [ .  .  8  9 ]
  !       [ .  .  . 10 ]
  ! Full symmetric:
  !   [ 1  2  3  4 ]
  !   [ 2  5  6  7 ]
  !   [ 3  6  8  9 ]
  !   [ 4  7  9 10 ]
  ! x = [1, 2, 3, 4]
  ! y = A*x = [1+4+9+16, 2+10+18+28, 3+12+24+36, 4+14+27+40] = [30, 58, 75, 85]
  a = 0.0d0; x = 0.0d0; y = 0.0d0
  a(1) = 1.0d0; a(2) = 0.0d0; a(3) = 0.0d0; a(4) = 0.0d0
  a(5) = 2.0d0; a(6) = 5.0d0; a(7) = 0.0d0; a(8) = 0.0d0
  a(9) = 3.0d0; a(10) = 6.0d0; a(11) = 8.0d0; a(12) = 0.0d0
  a(13) = 4.0d0; a(14) = 7.0d0; a(15) = 9.0d0; a(16) = 10.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0; x(4) = 4.0d0
  call dsymv('U', 4, 1.0d0, a, 4, x, 1, 0.0d0, y, 1)
  call begin_test('upper_basic')
  call print_array('y', y, 4)
  call end_test()

  ! Test 2: uplo='L', basic — same symmetric matrix, lower triangle stored
  ! Column-major lower triangle:
  ! col1: [1, 2, 3, 4], col2: [_, 5, 6, 7], col3: [_, _, 8, 9], col4: [_, _, _, 10]
  a = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  a(5) = 0.0d0; a(6) = 5.0d0; a(7) = 6.0d0; a(8) = 7.0d0
  a(9) = 0.0d0; a(10) = 0.0d0; a(11) = 8.0d0; a(12) = 9.0d0
  a(13) = 0.0d0; a(14) = 0.0d0; a(15) = 0.0d0; a(16) = 10.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0; x(4) = 4.0d0
  y = 0.0d0
  call dsymv('L', 4, 1.0d0, a, 4, x, 1, 0.0d0, y, 1)
  call begin_test('lower_basic')
  call print_array('y', y, 4)
  call end_test()

  ! Test 3: alpha=2, beta=0.5
  ! y_new = 2*A*x + 0.5*y_initial
  a = 0.0d0
  a(1) = 1.0d0; a(5) = 2.0d0; a(9) = 3.0d0; a(13) = 4.0d0
  a(6) = 5.0d0; a(10) = 6.0d0; a(14) = 7.0d0
  a(11) = 8.0d0; a(15) = 9.0d0
  a(16) = 10.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0; x(4) = 4.0d0
  y(1) = 10.0d0; y(2) = 20.0d0; y(3) = 30.0d0; y(4) = 40.0d0
  call dsymv('U', 4, 2.0d0, a, 4, x, 1, 0.5d0, y, 1)
  call begin_test('alpha_beta')
  call print_array('y', y, 4)
  call end_test()

  ! Test 4: N=0 quick return
  y(1) = 99.0d0
  call dsymv('U', 0, 1.0d0, a, 1, x, 1, 0.0d0, y, 1)
  call begin_test('n_zero')
  call print_array('y', y, 1)
  call end_test()

  ! Test 5: N=1
  a = 0.0d0; x = 0.0d0; y = 0.0d0
  a(1) = 3.0d0
  x(1) = 5.0d0
  y(1) = 7.0d0
  call dsymv('U', 1, 2.0d0, a, 1, x, 1, 3.0d0, y, 1)
  call begin_test('n_one')
  call print_array('y', y, 1)
  call end_test()

  ! Test 6: alpha=0, should just scale y by beta
  y(1) = 10.0d0; y(2) = 20.0d0; y(3) = 30.0d0; y(4) = 40.0d0
  call dsymv('U', 4, 0.0d0, a, 4, x, 1, 2.0d0, y, 1)
  call begin_test('alpha_zero')
  call print_array('y', y, 4)
  call end_test()

  ! Test 7: non-unit strides — incx=2, incy=2, uplo='U'
  ! Same symmetric matrix upper triangle
  a = 0.0d0
  a(1) = 1.0d0; a(5) = 2.0d0; a(9) = 3.0d0
  a(6) = 4.0d0; a(10) = 5.0d0
  a(11) = 6.0d0
  ! N=3, x at stride 2: x(1)=1, x(3)=2, x(5)=3
  ! y at stride 2: y(1), y(3), y(5)
  x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(3) = 2.0d0; x(5) = 3.0d0
  y(1) = 1.0d0; y(3) = 2.0d0; y(5) = 3.0d0
  call dsymv('U', 3, 1.0d0, a, 3, x, 2, 1.0d0, y, 2)
  call begin_test('stride')
  call print_array('y', y, 6)
  call end_test()

  ! Test 8: uplo='L' with non-unit strides and alpha=2, beta=0.5
  a = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(5) = 0.0d0; a(6) = 4.0d0; a(7) = 5.0d0
  a(9) = 0.0d0; a(10) = 0.0d0; a(11) = 6.0d0
  x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(3) = 2.0d0; x(5) = 3.0d0
  y(1) = 10.0d0; y(3) = 20.0d0; y(5) = 30.0d0
  call dsymv('L', 3, 2.0d0, a, 3, x, 2, 0.5d0, y, 2)
  call begin_test('lower_stride_alpha_beta')
  call print_array('y', y, 6)
  call end_test()

  ! Test 9: negative stride — incx=-1, incy=-1, uplo='U'
  a = 0.0d0
  a(1) = 1.0d0; a(4) = 2.0d0; a(7) = 3.0d0
  a(5) = 4.0d0; a(8) = 5.0d0
  a(9) = 6.0d0
  x = 0.0d0; y = 0.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  y(1) = 0.0d0; y(2) = 0.0d0; y(3) = 0.0d0
  call dsymv('U', 3, 1.0d0, a, 3, x, -1, 0.0d0, y, -1)
  call begin_test('negative_stride')
  call print_array('y', y, 3)
  call end_test()

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Sizes reach the kernel's four-column blocks, the 4x4
  ! diagonal corners and the N % 4 remainders; from N = 128 a row-major A is
  ! walked along its rows in strips of 512 columns, so N = 130 reaches the
  ! row walks and N = 517 and 1030 cross strip boundaries (with a partial
  ! last strip and leftover rows). Data mixes magnitudes 2^-12..2^12 with
  ! near-cancelling +-(1 + k*2^-30). Inputs are generated at run time and
  ! printed as IEEE bits with the result (with the seed; large cases print
  ! only the seed). The whole lda-by-N array is filled; only the stored
  ! triangle is referenced.
  seed = 101
  call run_case('refOrder_u_7', 'U', 7, 1, 1, 0.7d0, 0.3d0, seed)
  seed = 138
  call run_case('refOrder_l_7', 'L', 7, 1, 1, 0.7d0, 0.3d0, seed)
  seed = 175
  call run_case('refOrder_u_12', 'U', 12, 1, 1, -1.25d0, -0.5d0, seed)
  seed = 212
  call run_case('refOrder_l_12', 'L', 12, 1, 1, -1.25d0, -0.5d0, seed)
  seed = 249
  call run_case('refOrder_u_9_neg', 'U', 9, -1, 2, 0.375d0, 2.0d0, seed)
  seed = 286
  call run_case('refOrder_l_9_neg', 'L', 9, 2, -1, 0.375d0, 2.0d0, seed)
  seed = 323
  call run_case('refOrder_u_1', 'U', 1, 1, 1, 1.5d0, 0.0d0, seed)
  seed = 360
  call run_case('refOrder_l_6', 'L', 6, 1, -1, 1.0d0, 1.0d0, seed)
  seed = 397
  call run_case('refOrder_u_130', 'U', 130, 1, 1, 0.7d0, 0.3d0, seed)
  seed = 434
  call run_case('refOrder_l_130', 'L', 130, 1, 1, 0.7d0, 0.3d0, seed)
  seed = 471
  call run_case('refOrder_u_517', 'U', 517, 1, 1, -1.25d0, 1.0d0, seed)
  seed = 508
  call run_case('refOrder_l_517', 'L', 517, 1, 1, -1.25d0, 1.0d0, seed)
  seed = 545
  call run_case('refOrder_u_1030_neg', 'U', 1030, -1, 2, 0.375d0, 0.0d0, seed)
  seed = 582
  call run_case('refOrder_l_1030_neg', 'L', 1030, 2, -1, 0.375d0, 0.0d0, seed)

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

  subroutine run_case(name, uplo, n, incx, incy, alpha, beta, seed)
    character(*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: n, incx, incy
    double precision, intent(in) :: alpha, beta
    integer, intent(inout) :: seed
    double precision, allocatable :: aa(:), xx(:), yy(:)
    integer :: lda, nx, ny, seed0
    lda = n + 1
    nx = 1 + (n - 1) * abs(incx)
    ny = 1 + (n - 1) * abs(incy)
    allocate(aa(lda * n), xx(nx), yy(ny))
    seed0 = seed
    call fill(aa, lda * n, seed)
    call fill(xx, nx, seed)
    call fill(yy, ny, seed)
    call begin_test(name)
    call print_char('uplo', uplo)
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
    call dsymv(uplo, n, alpha, aa, lda, xx, incx, beta, yy, incy)
    call print_bits('y', yy, ny)
    call end_test()
    deallocate(aa, xx, yy)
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
