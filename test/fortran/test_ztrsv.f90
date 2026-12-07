program test_ztrsv
  use test_utils
  implicit none
  complex*16 :: a(4, 4), x(10)
  double precision :: x_r(20), a_r(32)
  equivalence (x, x_r)
  equivalence (a, a_r)
  integer :: n

  ! Test 1: upper triangular, no transpose, non-unit diagonal, N=2
  ! A = [[2+1i, 3+1i], [0, 4+2i]]  (upper triangular, col-major)
  ! b = [7+6i, 2+6i]
  ! Solve A*x = b by back-substitution:
  ! x(2) = b(2)/A(2,2) = (2+6i)/(4+2i)
  ! x(1) = (b(1) - A(1,2)*x(2))/A(1,1)
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  x(1) = (7.0d0, 6.0d0)
  x(2) = (2.0d0, 6.0d0)
  call ztrsv('U', 'N', 'N', n, a, 4, x, 1)
  call begin_test('ztrsv_upper_no_trans')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 2: lower triangular, no transpose, non-unit diagonal, N=2
  ! A = [[2+1i, 0], [3+1i, 4+2i]]
  ! b = [2+1i, 5+7i]
  ! x(1) = b(1)/A(1,1) = (2+1i)/(2+1i) = 1
  ! x(2) = (b(2) - A(2,1)*x(1))/A(2,2) = (5+7i - (3+i))/( 4+2i) = (2+6i)/(4+2i)
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  x(1) = (2.0d0, 1.0d0)
  x(2) = (5.0d0, 7.0d0)
  call ztrsv('L', 'N', 'N', n, a, 4, x, 1)
  call begin_test('ztrsv_lower_no_trans')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 3: upper triangular, unit diagonal, N=2
  ! A = [[1, 3+1i], [0, 1]] (unit diagonal ignored)
  ! b = [3+4i, 1+1i]
  ! x(2) = b(2) = 1+1i   (unit diag)
  ! x(1) = b(1) - A(1,2)*x(2) = 3+4i - (3+i)*(1+i) = 3+4i - (2+4i) = 1
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)  ! should be ignored
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)  ! should be ignored
  x(1) = (3.0d0, 4.0d0)
  x(2) = (1.0d0, 1.0d0)
  call ztrsv('U', 'N', 'U', n, a, 4, x, 1)
  call begin_test('ztrsv_unit_diag')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 4: upper triangular, transpose (A^T), non-unit, N=2
  ! A = [[2+1i, 3+1i], [0, 4+2i]]
  ! Solve A^T * x = b  (no conjugate)
  ! A^T = [[2+1i, 0], [3+1i, 4+2i]]
  ! b = [2+1i, 5+7i]
  ! x(1) = b(1)/A(1,1)^T = (2+1i)/(2+1i) = 1
  ! x(2) = (b(2) - A(1,2)^T*x(1))/A(2,2)^T = (5+7i - (3+i))/( 4+2i) = (2+6i)/(4+2i)
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  x(1) = (2.0d0, 1.0d0)
  x(2) = (5.0d0, 7.0d0)
  call ztrsv('U', 'T', 'N', n, a, 4, x, 1)
  call begin_test('ztrsv_upper_trans')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 5: upper triangular, conjugate transpose (A^H), non-unit, N=2
  ! A = [[2+1i, 3+1i], [0, 4+2i]]
  ! Solve A^H * x = b
  ! A^H = [[2-1i, 0], [3-1i, 4-2i]]
  ! b = [2-1i, 9+1i]
  ! x(1) = b(1)/conj(A(1,1)) = (2-1i)/(2-1i) = 1
  ! x(2) = (b(2) - conj(A(1,2))*x(1))/conj(A(2,2))
  !       = (9+i - (3-i))/( 4-2i) = (6+2i)/(4-2i)
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  x(1) = (2.0d0, -1.0d0)
  x(2) = (9.0d0, 1.0d0)
  call ztrsv('U', 'C', 'N', n, a, 4, x, 1)
  call begin_test('ztrsv_upper_conjtrans')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 6: N=0 quick return
  x(1) = (5.0d0, 5.0d0)
  call ztrsv('U', 'N', 'N', 0, a, 4, x, 1)
  call begin_test('ztrsv_n_zero')
  call print_array('x', x_r, 2)
  call end_test()

  ! Test 7: N=1, upper, non-unit
  n = 1
  a(1,1) = (3.0d0, 2.0d0)
  x(1) = (4.0d0, 7.0d0)
  call ztrsv('U', 'N', 'N', n, a, 4, x, 1)
  call begin_test('ztrsv_n_one')
  call print_array('x', x_r, 2)
  call end_test()

  ! Test 8: non-unit stride incx=2, upper, no transpose, N=2
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 0.0d0)
  a(1,2) = (1.0d0, 1.0d0)
  a(2,2) = (3.0d0, 0.0d0)
  x(1) = (3.0d0, 1.0d0)
  x(2) = (99.0d0, 99.0d0)  ! padding (not accessed)
  x(3) = (0.0d0, 3.0d0)
  call ztrsv('U', 'N', 'N', n, a, 4, x, 2)
  call begin_test('ztrsv_stride')
  call print_array('x', x_r, 6)
  call end_test()

  ! Test 9: lower, conj-trans, non-unit, N=3
  n = 3
  a = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 1.0d0)
  a(3,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  a(3,2) = (5.0d0, 2.0d0)
  a(3,3) = (6.0d0, 3.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 3.0d0)
  x(3) = (4.0d0, 5.0d0)
  call ztrsv('L', 'C', 'N', n, a, 4, x, 1)
  call begin_test('ztrsv_lower_conjtrans')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 10: lower, transpose (no conj), non-unit, N=3
  n = 3
  a = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 1.0d0)
  a(3,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  a(3,2) = (5.0d0, 2.0d0)
  a(3,3) = (6.0d0, 3.0d0)
  x(1) = (1.0d0, 0.0d0)
  x(2) = (2.0d0, 3.0d0)
  x(3) = (4.0d0, 5.0d0)
  call ztrsv('L', 'T', 'N', n, a, 4, x, 1)
  call begin_test('ztrsv_lower_trans')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 11: negative stride incx=-1, lower, no transpose, N=2
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 0.0d0)
  a(2,1) = (1.0d0, 1.0d0)
  a(2,2) = (3.0d0, 0.0d0)
  x(1) = (4.0d0, 0.0d0)
  x(2) = (5.0d0, 1.0d0)
  call ztrsv('L', 'N', 'N', n, a, 4, x, -1)
  call begin_test('ztrsv_neg_stride')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 12: lower, unit diag, no transpose, N=3
  n = 3
  a = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)  ! ignored
  a(2,1) = (1.0d0, 0.0d0)
  a(3,1) = (2.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)  ! ignored
  a(3,2) = (3.0d0, 0.0d0)
  a(3,3) = (99.0d0, 99.0d0)  ! ignored
  x(1) = (1.0d0, 0.0d0)
  x(2) = (3.0d0, 1.0d0)
  x(3) = (10.0d0, 5.0d0)
  call ztrsv('L', 'N', 'U', n, a, 4, x, 1)
  call begin_test('ztrsv_lower_unit')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 13: upper, conj-trans, non-unit, N=2, diagonal with |imag|>|real|
  ! This tests the else-branch of Smith's formula for conjugate divide
  ! A(j,j) has large imaginary part => conj has |ai| > |ar|
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 5.0d0)   ! |imag|=5 > |real|=1
  a(1,2) = (2.0d0, 1.0d0)
  a(2,2) = (1.0d0, 4.0d0)   ! |imag|=4 > |real|=1
  x(1) = (3.0d0, 2.0d0)
  x(2) = (1.0d0, 1.0d0)
  call ztrsv('U', 'C', 'N', n, a, 4, x, 1)
  call begin_test('ztrsv_upper_conjtrans_smith')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Test 14: lower, conj-trans, non-unit, N=2, diagonal with |imag|>|real|
  n = 2
  a = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 5.0d0)
  a(2,1) = (2.0d0, 1.0d0)
  a(2,2) = (1.0d0, 4.0d0)
  x(1) = (3.0d0, 2.0d0)
  x(2) = (1.0d0, 1.0d0)
  call ztrsv('L', 'C', 'N', n, a, 4, x, 1)
  call begin_test('ztrsv_lower_conjtrans_smith')
  call print_array('x', x_r, 2*n)
  call end_test()

  ! Reference zero skips (ticket 0156): IF (X(J).NE.ZERO) guards the update of
  ! column J (and its diagonal division) in the no-transpose branches.
  call zero_skip_cases()

contains

  subroutine zero_skip_cases()
    double precision, volatile :: pinf, qnan, nz
    complex*16 :: af(3, 3), x0(3)

    pinf = huge(1.0d0)
    pinf = pinf * 2.0d0
    qnan = pinf - pinf
    nz = -0.0d0

    ! Upper, N = 3: x(2) = 0, A(1,2) non-finite, A(2,3) = 0 keeps x(2) zero.
    af = (0.0d0, 0.0d0)
    af(1, 1) = (2.0d0, 1.0d0)
    af(1, 2) = dcmplx(pinf, 0.0d0)
    af(1, 3) = (1.0d0, -1.0d0)
    af(2, 2) = dcmplx(0.0d0, 0.0d0)
    af(3, 3) = (4.0d0, 2.0d0)
    x0 = [ (1.0d0, 2.0d0), (0.0d0, 0.0d0), (3.0d0, -1.0d0) ]
    call run_case('ztrsv_zero_skip_upper_inf', 'U', 'N', 3, 1, af, x0)
    af(1, 2) = dcmplx(qnan, 0.0d0)
    af(2, 2) = dcmplx(qnan, qnan)
    call run_case('ztrsv_zero_skip_upper_nan', 'U', 'U', 3, 2, af, x0)

    ! Lower, N = 3: mirror image.
    af = (0.0d0, 0.0d0)
    af(3, 3) = (2.0d0, 1.0d0)
    af(3, 2) = dcmplx(pinf, 0.0d0)
    af(3, 1) = (1.0d0, -1.0d0)
    af(2, 2) = dcmplx(0.0d0, 0.0d0)
    af(1, 1) = (4.0d0, 2.0d0)
    x0 = [ (3.0d0, -1.0d0), (0.0d0, 0.0d0), (1.0d0, 2.0d0) ]
    call run_case('ztrsv_zero_skip_lower_inf', 'L', 'N', 3, 1, af, x0)
    af(3, 2) = dcmplx(qnan, 0.0d0)
    af(2, 2) = dcmplx(qnan, qnan)
    call run_case('ztrsv_zero_skip_lower_nan', 'L', 'U', 3, 2, af, x0)

    ! Signed zeros, N = 2: an update by a zero x(j) would flip a -0 in x.
    af = (0.0d0, 0.0d0)
    af(1, 1) = (2.0d0, 1.0d0)
    af(1, 2) = (-1.0d0, 0.5d0)
    af(2, 2) = (2.0d0, 1.0d0)
    x0 = (0.0d0, 0.0d0)
    x0(1) = dcmplx(nz, nz)
    call run_case('ztrsv_zero_skip_upper_signed_zeros', 'U', 'N', 2, 1, af, x0)
    af = (0.0d0, 0.0d0)
    af(2, 2) = (2.0d0, 1.0d0)
    af(2, 1) = (-1.0d0, 0.5d0)
    af(1, 1) = (2.0d0, 1.0d0)
    x0 = (0.0d0, 0.0d0)
    x0(2) = dcmplx(nz, nz)
    call run_case('ztrsv_zero_skip_lower_signed_zeros', 'L', 'N', 2, 1, af, x0)
  end subroutine

  subroutine run_case(name, uplo, diag, n, incx, af, x0)
    character(*), intent(in) :: name
    character, intent(in) :: uplo, diag
    integer, intent(in) :: n, incx
    complex*16, intent(in) :: af(3, 3), x0(3)
    complex*16 :: ab(3, 3), ap(6), xv(5)
    integer :: i, j, k, nx
    nx = 1 + (n - 1) * incx
    xv = (9.0d0, 9.0d0)
    do i = 1, n
      xv(1 + (i - 1) * incx) = x0(i)
    end do
    call ztrsv(uplo, 'N', diag, n, af, 3, xv, incx)
    call begin_test(name)
    call print_zbits('x', xv, nx)
    call end_test()
  end subroutine

  subroutine print_zbits(name, z, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    complex*16, intent(in) :: z(n)
    integer(8) :: b
    integer :: k
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do k = 1, n
      if (k > 1) write(*, '(A)', advance='no') ','
      b = transfer(dble(z(k)), b)
      write(*, '(A,Z16.16,A)', advance='no') '"', b, '",'
      b = transfer(dimag(z(k)), b)
      write(*, '(A,Z16.16,A)', advance='no') '"', b, '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

end program
