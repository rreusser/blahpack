program test_ztbsv
  use test_utils
  implicit none
  ! Use separate arrays with proper LDA for each test
  double precision :: x_r(20)
  complex*16 :: x(10)
  equivalence (x, x_r)

  ! LDA=2, 4 columns
  double precision :: A2_r(40)
  complex*16 :: A2(2, 5)
  equivalence (A2, A2_r)

  ! LDA=3, 4 columns
  double precision :: A3_r(40)
  complex*16 :: A3(3, 5)
  equivalence (A3, A3_r)

  ! ============================================================
  ! Test 1: Upper, No transpose, Non-unit, N=3, K=1
  ! Band storage LDA=K+1=2:
  !   Row 1 (superdiag): [*   2+0i  3+0i]
  !   Row 2 (diag):      [4+0i  5+0i  6+0i]
  ! Full A: [4  2  0; 0  5  3; 0  0  6]
  ! Solve Ax = b with b = [10, 19, 18]
  A2 = (0.0d0, 0.0d0)
  A2(1,1) = (0.0d0,0.0d0); A2(2,1) = (4.0d0,0.0d0)
  A2(1,2) = (2.0d0,0.0d0); A2(2,2) = (5.0d0,0.0d0)
  A2(1,3) = (3.0d0,0.0d0); A2(2,3) = (6.0d0,0.0d0)
  x(1) = (10.0d0,0.0d0); x(2) = (19.0d0,0.0d0); x(3) = (18.0d0,0.0d0)
  call ZTBSV('U', 'N', 'N', 3, 1, A2, 2, x, 1)
  call begin_test('upper_notrans_nonunit')
  call print_array('x', x_r, 6)
  call end_test()

  ! ============================================================
  ! Test 2: Lower, No transpose, Non-unit, N=3, K=1
  ! Band storage LDA=2:
  !   Row 1 (diag):    [2+0i  3+0i  4+0i]
  !   Row 2 (subdiag): [1+0i  1+0i  *]
  A2 = (0.0d0, 0.0d0)
  A2(1,1) = (2.0d0,0.0d0); A2(2,1) = (1.0d0,0.0d0)
  A2(1,2) = (3.0d0,0.0d0); A2(2,2) = (1.0d0,0.0d0)
  A2(1,3) = (4.0d0,0.0d0); A2(2,3) = (0.0d0,0.0d0)
  x(1) = (2.0d0,0.0d0); x(2) = (7.0d0,0.0d0); x(3) = (14.0d0,0.0d0)
  call ZTBSV('L', 'N', 'N', 3, 1, A2, 2, x, 1)
  call begin_test('lower_notrans_nonunit')
  call print_array('x', x_r, 6)
  call end_test()

  ! ============================================================
  ! Test 3: Upper, Transpose, Non-unit, N=3, K=1
  A2 = (0.0d0, 0.0d0)
  A2(1,1) = (0.0d0,0.0d0); A2(2,1) = (4.0d0,0.0d0)
  A2(1,2) = (2.0d0,0.0d0); A2(2,2) = (5.0d0,0.0d0)
  A2(1,3) = (3.0d0,0.0d0); A2(2,3) = (6.0d0,0.0d0)
  x(1) = (4.0d0,0.0d0); x(2) = (12.0d0,0.0d0); x(3) = (24.0d0,0.0d0)
  call ZTBSV('U', 'T', 'N', 3, 1, A2, 2, x, 1)
  call begin_test('upper_trans_nonunit')
  call print_array('x', x_r, 6)
  call end_test()

  ! ============================================================
  ! Test 4: Upper, Conjugate transpose, Non-unit, N=3, K=1
  A2 = (0.0d0, 0.0d0)
  A2(1,1) = (0.0d0,0.0d0); A2(2,1) = (2.0d0,0.0d0)
  A2(1,2) = (1.0d0,1.0d0); A2(2,2) = (3.0d0,0.0d0)
  A2(1,3) = (2.0d0,-1.0d0); A2(2,3) = (4.0d0,0.0d0)
  x(1) = (2.0d0,0.0d0); x(2) = (4.0d0,-1.0d0); x(3) = (6.0d0,1.0d0)
  call ZTBSV('U', 'C', 'N', 3, 1, A2, 2, x, 1)
  call begin_test('upper_conjtrans_nonunit')
  call print_array('x', x_r, 6)
  call end_test()

  ! ============================================================
  ! Test 5: Lower, Transpose, Non-unit, N=3, K=1
  A2 = (0.0d0, 0.0d0)
  A2(1,1) = (2.0d0,0.0d0); A2(2,1) = (1.0d0,0.0d0)
  A2(1,2) = (3.0d0,0.0d0); A2(2,2) = (1.0d0,0.0d0)
  A2(1,3) = (4.0d0,0.0d0); A2(2,3) = (0.0d0,0.0d0)
  x(1) = (4.0d0,0.0d0); x(2) = (9.0d0,0.0d0); x(3) = (12.0d0,0.0d0)
  call ZTBSV('L', 'T', 'N', 3, 1, A2, 2, x, 1)
  call begin_test('lower_trans_nonunit')
  call print_array('x', x_r, 6)
  call end_test()

  ! ============================================================
  ! Test 6: Lower, Conjugate transpose, Non-unit, N=3, K=1
  A2 = (0.0d0, 0.0d0)
  A2(1,1) = (2.0d0,0.0d0); A2(2,1) = (1.0d0,1.0d0)
  A2(1,2) = (3.0d0,1.0d0); A2(2,2) = (2.0d0,-1.0d0)
  A2(1,3) = (4.0d0,0.0d0); A2(2,3) = (0.0d0,0.0d0)
  x(1) = (3.0d0,-1.0d0); x(2) = (5.0d0,0.0d0); x(3) = (4.0d0,0.0d0)
  call ZTBSV('L', 'C', 'N', 3, 1, A2, 2, x, 1)
  call begin_test('lower_conjtrans_nonunit')
  call print_array('x', x_r, 6)
  call end_test()

  ! ============================================================
  ! Test 7: Unit diagonal, Upper, N=3, K=1
  A2 = (0.0d0, 0.0d0)
  A2(1,1) = (0.0d0,0.0d0); A2(2,1) = (99.0d0,0.0d0)
  A2(1,2) = (2.0d0,0.0d0); A2(2,2) = (99.0d0,0.0d0)
  A2(1,3) = (3.0d0,0.0d0); A2(2,3) = (99.0d0,0.0d0)
  x(1) = (7.0d0,0.0d0); x(2) = (7.0d0,0.0d0); x(3) = (1.0d0,0.0d0)
  call ZTBSV('U', 'N', 'U', 3, 1, A2, 2, x, 1)
  call begin_test('upper_unit')
  call print_array('x', x_r, 6)
  call end_test()

  ! ============================================================
  ! Test 8: N=0 quick return
  call ZTBSV('U', 'N', 'N', 0, 1, A2, 2, x, 1)
  call begin_test('n_zero')
  call print_array('x', x_r, 6)
  call end_test()

  ! ============================================================
  ! Test 9: Complex entries, Upper, N=3, K=1
  A2 = (0.0d0, 0.0d0)
  A2(1,1) = (0.0d0,0.0d0); A2(2,1) = (3.0d0,0.0d0)
  A2(1,2) = (1.0d0,1.0d0); A2(2,2) = (2.0d0,1.0d0)
  A2(1,3) = (2.0d0,-1.0d0); A2(2,3) = (4.0d0,-1.0d0)
  x(1) = (3.0d0,2.0d0); x(2) = (5.0d0,1.0d0); x(3) = (8.0d0,-2.0d0)
  call ZTBSV('U', 'N', 'N', 3, 1, A2, 2, x, 1)
  call begin_test('upper_complex')
  call print_array('x', x_r, 6)
  call end_test()

  ! ============================================================
  ! Test 10: K=2 (2 superdiagonals), Upper, N=4, LDA=3
  A3 = (0.0d0, 0.0d0)
  A3(1,1) = (0.0d0,0.0d0); A3(2,1) = (0.0d0,0.0d0); A3(3,1) = (4.0d0,0.0d0)
  A3(1,2) = (0.0d0,0.0d0); A3(2,2) = (2.0d0,0.0d0); A3(3,2) = (4.0d0,0.0d0)
  A3(1,3) = (1.0d0,0.0d0); A3(2,3) = (2.0d0,0.0d0); A3(3,3) = (4.0d0,0.0d0)
  A3(1,4) = (1.0d0,0.0d0); A3(2,4) = (2.0d0,0.0d0); A3(3,4) = (4.0d0,0.0d0)
  x(1) = (7.0d0,0.0d0); x(2) = (7.0d0,0.0d0); x(3) = (6.0d0,0.0d0); x(4) = (4.0d0,0.0d0)
  call ZTBSV('U', 'N', 'N', 4, 2, A3, 3, x, 1)
  call begin_test('upper_k2')
  call print_array('x', x_r, 8)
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
    call run_case('zero_skip_upper_inf', 'U', 'N', 3, 1, af, x0)
    af(1, 2) = dcmplx(qnan, 0.0d0)
    af(2, 2) = dcmplx(qnan, qnan)
    call run_case('zero_skip_upper_nan', 'U', 'U', 3, 2, af, x0)

    ! Lower, N = 3: mirror image.
    af = (0.0d0, 0.0d0)
    af(3, 3) = (2.0d0, 1.0d0)
    af(3, 2) = dcmplx(pinf, 0.0d0)
    af(3, 1) = (1.0d0, -1.0d0)
    af(2, 2) = dcmplx(0.0d0, 0.0d0)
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
    call ztbsv(uplo, 'N', diag, n, k, ab, 3, xv, incx)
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
