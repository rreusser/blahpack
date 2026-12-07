program test_zher2
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  complex*16 :: A(25), x(10), y(10)
  double precision :: A_r(50), x_r(20), y_r(20)
  equivalence (A, A_r)
  equivalence (x, x_r)
  equivalence (y, y_r)
  complex*16 :: alpha

  ! Test 1: upper triangle, 2x2, alpha=(1,0)
  ! Hermitian A (upper stored):
  !   A = [ 2    (1+1i) ]
  !       [ .     3     ]
  ! x = [(1,0), (0,1)], y = [(1,1), (2,0)]
  ! A := alpha*x*conj(y)' + conj(alpha)*y*conj(x)' + A
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)
  A(3) = (1.0d0, 1.0d0)
  A(4) = (3.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (0.0d0, 1.0d0)
  y(1) = (1.0d0, 1.0d0)
  y(2) = (2.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call zher2('U', 2, alpha, x, 1, y, 1, A, 2)
  call begin_test('upper_basic')
  call print_array('A', A_r, 8)
  call end_test()

  ! Test 2: lower triangle, 2x2, alpha=(1,0)
  ! Same Hermitian matrix stored in lower:
  !   A = [ 2     .  ]
  !       [(1-1i) 3  ]
  A = (0.0d0, 0.0d0)
  A(1) = (2.0d0, 0.0d0)
  A(2) = (1.0d0, -1.0d0)
  A(4) = (3.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (0.0d0, 1.0d0)
  y(1) = (1.0d0, 1.0d0)
  y(2) = (2.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call zher2('L', 2, alpha, x, 1, y, 1, A, 2)
  call begin_test('lower_basic')
  call print_array('A', A_r, 8)
  call end_test()

  ! Test 3: N=0 quick return
  A(1) = (99.0d0, 88.0d0)
  alpha = (1.0d0, 0.0d0)
  call zher2('U', 0, alpha, x, 1, y, 1, A, 1)
  call begin_test('n_zero')
  call print_array('A', A_r, 2)
  call end_test()

  ! Test 4: alpha=0 quick return
  A(1) = (99.0d0, 88.0d0)
  alpha = (0.0d0, 0.0d0)
  call zher2('U', 2, alpha, x, 1, y, 1, A, 2)
  call begin_test('alpha_zero')
  call print_array('A', A_r, 2)
  call end_test()

  ! Test 5: N=1
  A(1) = (5.0d0, 0.0d0)
  x(1) = (2.0d0, 3.0d0)
  y(1) = (1.0d0, -1.0d0)
  alpha = (1.0d0, 0.0d0)
  call zher2('U', 1, alpha, x, 1, y, 1, A, 1)
  call begin_test('n_one')
  call print_array('A', A_r, 2)
  call end_test()

  ! Test 6: upper, non-unit stride incx=2, incy=2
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
  y(1) = (1.0d0, 1.0d0)
  y(3) = (2.0d0, 0.0d0)
  y(5) = (0.0d0, -1.0d0)
  alpha = (1.0d0, 0.0d0)
  call zher2('U', 3, alpha, x, 2, y, 2, A, 3)
  call begin_test('upper_stride')
  call print_array('A', A_r, 18)
  call end_test()

  ! Test 7: lower, non-unit stride incx=2, incy=2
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
  y(1) = (1.0d0, 1.0d0)
  y(3) = (2.0d0, 0.0d0)
  y(5) = (0.0d0, -1.0d0)
  alpha = (1.0d0, 0.0d0)
  call zher2('L', 3, alpha, x, 2, y, 2, A, 3)
  call begin_test('lower_stride')
  call print_array('A', A_r, 18)
  call end_test()

  ! Test 8: complex alpha
  A = (0.0d0, 0.0d0)
  A(1) = (1.0d0, 0.0d0)
  A(3) = (0.0d0, 1.0d0)
  A(4) = (2.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (1.0d0, 0.0d0)
  y(1) = (1.0d0, 0.0d0)
  y(2) = (0.0d0, 1.0d0)
  alpha = (2.0d0, 1.0d0)
  call zher2('U', 2, alpha, x, 1, y, 1, A, 2)
  call begin_test('complex_alpha')
  call print_array('A', A_r, 8)
  call end_test()

  ! Test 9: upper, 3x3, alpha=(1,0) — larger matrix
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
  y(1) = (0.0d0, 1.0d0)
  y(2) = (1.0d0, -1.0d0)
  y(3) = (2.0d0, 2.0d0)
  alpha = (1.0d0, 0.0d0)
  call zher2('U', 3, alpha, x, 1, y, 1, A, 3)
  call begin_test('upper_3x3')
  call print_array('A', A_r, 18)
  call end_test()

  ! Test 10: x and y with zeros (tests skip branch)
  A = (0.0d0, 0.0d0)
  A(1) = (1.0d0, 0.0d0)
  A(3) = (2.0d0, 1.0d0)
  A(4) = (3.0d0, 0.0d0)
  x(1) = (0.0d0, 0.0d0)
  x(2) = (1.0d0, 0.0d0)
  y(1) = (0.0d0, 0.0d0)
  y(2) = (2.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call zher2('U', 2, alpha, x, 1, y, 1, A, 2)
  call begin_test('upper_zeros')
  call print_array('A', A_r, 8)
  call end_test()


  ! Zero-skip cases (ticket 0156): kind 1 = Inf, 2 = NaN in a vector entry that
  ! a skipped (zero) multiplier would hit; kind 3 = -0 in A next to a zero
  ! multiplier. Non-finite and -0 values are made at run time.
  call zs_zher2('zero_skip_upper_inf', 'U', 1)
  call zs_zher2('zero_skip_upper_nan', 'U', 2)
  call zs_zher2('zero_skip_upper_signed_zero', 'U', 3)
  call zs_zher2('zero_skip_lower_inf', 'L', 1)
  call zs_zher2('zero_skip_lower_nan', 'L', 2)
  call zs_zher2('zero_skip_lower_signed_zero', 'L', 3)
  call zs_parts_zher2('zero_skip_parts_upper', 'U')
  call zs_parts_zher2('zero_skip_parts_lower', 'L')

contains

  subroutine zs_parts_zher2(name, uplo)
    character(*), intent(in) :: name
    character, intent(in) :: uplo
    complex*16 :: AA(400), xx(20), yy(20), px(5), py(5)
    double precision :: AAr(800)
    equivalence (AA, AAr)
    integer :: k, b
    ! Position k of block b gets pattern mod(b+k,5): every (xr,xi,yr,yi)
    ! zero pattern reaches every slot of the four-column blocks.
    px = (/ (1d0,0.5d0), (0d0,2d0), (0d0,0d0), (0d0,0d0), (0d0,0d0) /)
    py = (/ (0.5d0,-1d0), (1d0,0d0), (-1d0,0.5d0), (0d0,1.5d0), (0d0,0d0) /)
    do k = 1, 400
      AA(k) = dcmplx(0.5d0 * k, 0.25d0 * k)
    end do
    do b = 0, 4
      do k = 0, 3
        xx(4*b+k+1) = px(mod(b+k,5)+1)
        yy(4*b+k+1) = py(mod(b+k,5)+1)
      end do
    end do
    call zher2(uplo, 20, (2d0,1d0), xx, 1, yy, 1, AA, 20)
    call begin_test(name)
    call zs_bits('A', AAr, 800)
    call end_test()
  end subroutine

  subroutine zs_zher2(name, uplo, kind)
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
    call zher2(uplo, 6, (2d0,1d0), xx, 1, yy, 1, AA, 6)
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

end program
