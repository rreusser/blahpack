program test_ztbmv
  use test_utils
  implicit none
  complex*16 :: a(12), x(8)
  double precision :: a_r(24), x_r(16)
  equivalence (a, a_r)
  equivalence (x, x_r)

  ! 4x4 upper triangular band matrix with K=2
  ! Upper band storage (LDA=3):
  ! Row 1 (2nd superdiag): *      *      a13    a24
  ! Row 2 (1st superdiag): *      a12    a23    a34
  ! Row 3 (diagonal):      a11    a22    a33    a44

  ! Test 1: UPLO='U', TRANS='N', DIAG='N'
  a = (0.0d0, 0.0d0)
  a(3) = (2.0d0, 1.0d0)     ! a11
  a(5) = (1.0d0, 0.5d0)     ! a12
  a(6) = (3.0d0, -1.0d0)    ! a22
  a(7) = (4.0d0, 2.0d0)     ! a13
  a(8) = (5.0d0, 0.0d0)     ! a23
  a(9) = (6.0d0, -0.5d0)    ! a33
  a(11) = (7.0d0, 1.0d0)    ! a34
  a(12) = (8.0d0, -2.0d0)   ! a44

  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0); x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0); x(4) = (4.0d0, 0.5d0)
  call ztbmv('U', 'N', 'N', 4, 2, a, 3, x, 1)
  call begin_test('upper_no_trans_nonunit')
  call print_array('x', x_r, 8)
  call end_test()

  ! Test 2: UPLO='U', TRANS='T'
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0); x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0); x(4) = (4.0d0, 0.5d0)
  call ztbmv('U', 'T', 'N', 4, 2, a, 3, x, 1)
  call begin_test('upper_trans_nonunit')
  call print_array('x', x_r, 8)
  call end_test()

  ! Test 3: UPLO='U', TRANS='C' (conjugate transpose)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0); x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0); x(4) = (4.0d0, 0.5d0)
  call ztbmv('U', 'C', 'N', 4, 2, a, 3, x, 1)
  call begin_test('upper_conj_trans_nonunit')
  call print_array('x', x_r, 8)
  call end_test()

  ! Test 4: UPLO='U', DIAG='U' (unit diagonal)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0); x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0); x(4) = (4.0d0, 0.5d0)
  call ztbmv('U', 'N', 'U', 4, 2, a, 3, x, 1)
  call begin_test('upper_no_trans_unit')
  call print_array('x', x_r, 8)
  call end_test()

  ! Test 5: UPLO='L', TRANS='N', DIAG='N'
  ! Lower band storage (LDA=3, K=2):
  ! Row 1 (diagonal):      a11    a22    a33    a44
  ! Row 2 (1st subdiag):   a21    a32    a43    *
  ! Row 3 (2nd subdiag):   a31    a42    *      *
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 1.0d0)     ! a11
  a(2) = (1.0d0, 0.5d0)     ! a21
  a(3) = (4.0d0, 2.0d0)     ! a31
  a(4) = (3.0d0, -1.0d0)    ! a22
  a(5) = (5.0d0, 0.0d0)     ! a32
  a(6) = (7.0d0, 1.0d0)     ! a42
  a(7) = (6.0d0, -0.5d0)    ! a33
  a(8) = (8.0d0, -2.0d0)    ! a43
  a(10) = (9.0d0, 0.5d0)    ! a44

  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0); x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0); x(4) = (4.0d0, 0.5d0)
  call ztbmv('L', 'N', 'N', 4, 2, a, 3, x, 1)
  call begin_test('lower_no_trans_nonunit')
  call print_array('x', x_r, 8)
  call end_test()

  ! Test 6: UPLO='L', TRANS='T'
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0); x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0); x(4) = (4.0d0, 0.5d0)
  call ztbmv('L', 'T', 'N', 4, 2, a, 3, x, 1)
  call begin_test('lower_trans_nonunit')
  call print_array('x', x_r, 8)
  call end_test()

  ! Test 7: UPLO='L', TRANS='C'
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0); x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0); x(4) = (4.0d0, 0.5d0)
  call ztbmv('L', 'C', 'N', 4, 2, a, 3, x, 1)
  call begin_test('lower_conj_trans_nonunit')
  call print_array('x', x_r, 8)
  call end_test()

  ! Test 8: N=0 quick return
  x(1) = (99.0d0, 0.0d0)
  call ztbmv('U', 'N', 'N', 0, 2, a, 3, x, 1)
  call begin_test('n_zero')
  call print_array('x', x_r, 2)
  call end_test()

  ! Test 9: non-unit stride incx=2
  a = (0.0d0, 0.0d0)
  a(3) = (2.0d0, 1.0d0); a(5) = (1.0d0, 0.5d0); a(6) = (3.0d0, -1.0d0)
  a(7) = (4.0d0, 2.0d0); a(8) = (5.0d0, 0.0d0); a(9) = (6.0d0, -0.5d0)
  a(11) = (7.0d0, 1.0d0); a(12) = (8.0d0, -2.0d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0); x(3) = (2.0d0, 1.0d0)
  x(5) = (3.0d0, -1.0d0); x(7) = (4.0d0, 0.5d0)
  call ztbmv('U', 'N', 'N', 4, 2, a, 3, x, 2)
  call begin_test('upper_stride_2')
  call print_array('x', x_r, 16)
  call end_test()

  ! Test 10: 1x1 scalar case
  a = (0.0d0, 0.0d0); a(1) = (5.0d0, 2.0d0)
  x = (0.0d0, 0.0d0); x(1) = (3.0d0, -1.0d0)
  call ztbmv('U', 'N', 'N', 1, 0, a, 1, x, 1)
  call begin_test('scalar')
  call print_array('x', x_r, 2)
  call end_test()

  ! Test 11: UPLO='L', DIAG='U' (unit diagonal)
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 1.0d0); a(2) = (1.0d0, 0.5d0); a(3) = (4.0d0, 2.0d0)
  a(4) = (3.0d0, -1.0d0); a(5) = (5.0d0, 0.0d0); a(6) = (7.0d0, 1.0d0)
  a(7) = (6.0d0, -0.5d0); a(8) = (8.0d0, -2.0d0)
  a(10) = (9.0d0, 0.5d0)
  x = (0.0d0, 0.0d0)
  x(1) = (1.0d0, 0.0d0); x(2) = (2.0d0, 1.0d0)
  x(3) = (3.0d0, -1.0d0); x(4) = (4.0d0, 0.5d0)
  call ztbmv('L', 'N', 'U', 4, 2, a, 3, x, 1)
  call begin_test('lower_no_trans_unit')
  call print_array('x', x_r, 8)
  call end_test()

  ! Reference zero skips (ticket 0156): IF (X(J).NE.ZERO) guards the update of
  ! column J (and its diagonal product) in the no-transpose branches.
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
    af(2, 2) = dcmplx(pinf, 1.0d0)
    af(3, 3) = (4.0d0, 2.0d0)
    x0 = [ (1.0d0, 2.0d0), (0.0d0, 0.0d0), (3.0d0, -1.0d0) ]
    call run_case('zero_skip_upper_inf', 'U', 'N', 3, 1, af, x0)
    af(1, 2) = dcmplx(qnan, 0.0d0)
    af(2, 2) = dcmplx(qnan, qnan)
    call run_case('zero_skip_upper_nan', 'U', 'U', 3, 2, af, x0)

    ! Lower, N = 3: mirror image.
    af = (0.0d0, 0.0d0)
    af(3, 3) = (2.0d0, 1.0d0)
    af(3, 2) = dcmplx(pinf, 0.0d0)
    af(3, 1) = (1.0d0, -1.0d0)
    af(2, 2) = dcmplx(pinf, 1.0d0)
    af(1, 1) = (4.0d0, 2.0d0)
    x0 = [ (3.0d0, -1.0d0), (0.0d0, 0.0d0), (1.0d0, 2.0d0) ]
    call run_case('zero_skip_lower_inf', 'L', 'N', 3, 1, af, x0)
    af(3, 2) = dcmplx(qnan, 0.0d0)
    af(2, 2) = dcmplx(qnan, qnan)
    call run_case('zero_skip_lower_nan', 'L', 'U', 3, 2, af, x0)

    ! Signed zeros, N = 2: an update by a zero x(j) would flip a -0 in x.
    af = (0.0d0, 0.0d0)
    af(1, 1) = (2.0d0, 1.0d0)
    af(1, 2) = (-1.0d0, 0.5d0)
    af(2, 2) = (2.0d0, 1.0d0)
    x0 = (0.0d0, 0.0d0)
    x0(1) = dcmplx(nz, nz)
    call run_case('zero_skip_upper_signed_zeros', 'U', 'N', 2, 1, af, x0)
    af = (0.0d0, 0.0d0)
    af(2, 2) = (2.0d0, 1.0d0)
    af(2, 1) = (-1.0d0, 0.5d0)
    af(1, 1) = (2.0d0, 1.0d0)
    x0 = (0.0d0, 0.0d0)
    x0(2) = dcmplx(nz, nz)
    call run_case('zero_skip_lower_signed_zeros', 'L', 'N', 2, 1, af, x0)
  end subroutine

  subroutine run_case(name, uplo, diag, n, incx, af, x0)
    character(*), intent(in) :: name
    character, intent(in) :: uplo, diag
    integer, intent(in) :: n, incx
    complex*16, intent(in) :: af(3, 3), x0(3)
    complex*16 :: ab(3, 3), ap(6), xv(5)
    integer :: i, j, k, nx
    ab = (0.0d0, 0.0d0)
    k = n - 1
    do j = 1, n
      do i = 1, n
        if (uplo == 'U' .and. i <= j .and. i >= j - k) ab(k + 1 + i - j, j) = af(i, j)
        if (uplo == 'L' .and. i >= j .and. i <= j + k) ab(1 + i - j, j) = af(i, j)
      end do
    end do
    nx = 1 + (n - 1) * incx
    xv = (9.0d0, 9.0d0)
    do i = 1, n
      xv(1 + (i - 1) * incx) = x0(i)
    end do
    call ztbmv(uplo, 'N', diag, n, k, ab, 3, xv, incx)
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
