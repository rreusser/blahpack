program test_dlacon
  use test_utils
  implicit none

  double precision :: v(10), x(10), est, zero
  integer :: isgn(10), kase, n, i, j, iter
  integer, parameter :: lda = 10
  double precision :: a(lda,10)

  ! Test 1: 3x3 identity matrix — 1-norm is exactly 1
  n = 3
  a = 0.0d0
  do i = 1, n
    a(i, i) = 1.0d0
  end do
  kase = 0
  est = 0.0d0
  iter = 0
  do
    call dlacon(n, v, x, isgn, est, kase)
    if (kase .eq. 0) exit
    iter = iter + 1
    if (iter > 20) exit
    if (kase .eq. 1) then
      call dgemv('N', n, n, 1.0d0, a, lda, x, 1, 0.0d0, v, 1)
      x(1:n) = v(1:n)
    else
      call dgemv('T', n, n, 1.0d0, a, lda, x, 1, 0.0d0, v, 1)
      x(1:n) = v(1:n)
    end if
  end do
  call begin_test('identity_3x3')
  call print_scalar('est', est)
  call print_int('iterations', iter)
  call end_test()

  ! Test 2: 4x4 upper triangular
  ! A = [[1, 2, 3, 4], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
  ! Column sums: 1, 3, 4, 5 => 1-norm = 5
  n = 4
  a = 0.0d0
  a(1,1) = 1.0d0; a(1,2) = 2.0d0; a(1,3) = 3.0d0; a(1,4) = 4.0d0
  a(2,2) = 1.0d0; a(3,3) = 1.0d0; a(4,4) = 1.0d0
  kase = 0
  est = 0.0d0
  iter = 0
  do
    call dlacon(n, v, x, isgn, est, kase)
    if (kase .eq. 0) exit
    iter = iter + 1
    if (iter > 20) exit
    if (kase .eq. 1) then
      call dgemv('N', n, n, 1.0d0, a, lda, x, 1, 0.0d0, v, 1)
      x(1:n) = v(1:n)
    else
      call dgemv('T', n, n, 1.0d0, a, lda, x, 1, 0.0d0, v, 1)
      x(1:n) = v(1:n)
    end if
  end do
  call begin_test('upper_tri_4x4')
  call print_scalar('est', est)
  call print_int('iterations', iter)
  call end_test()

  ! Test 3: 1x1 matrix
  n = 1
  a(1,1) = 7.0d0
  kase = 0
  est = 0.0d0
  iter = 0
  do
    call dlacon(n, v, x, isgn, est, kase)
    if (kase .eq. 0) exit
    iter = iter + 1
    if (iter > 20) exit
    if (kase .eq. 1) then
      x(1) = a(1,1) * x(1)
    else
      x(1) = a(1,1) * x(1)
    end if
  end do
  call begin_test('1x1')
  call print_scalar('est', est)
  call print_int('iterations', iter)
  call end_test()

  ! Test 4: 5x5 diagonal matrix — 1-norm = max diagonal
  n = 5
  a = 0.0d0
  a(1,1) = 2.0d0; a(2,2) = -5.0d0; a(3,3) = 3.0d0
  a(4,4) = 1.0d0; a(5,5) = 4.0d0
  kase = 0
  est = 0.0d0
  iter = 0
  do
    call dlacon(n, v, x, isgn, est, kase)
    if (kase .eq. 0) exit
    iter = iter + 1
    if (iter > 20) exit
    if (kase .eq. 1) then
      call dgemv('N', n, n, 1.0d0, a, lda, x, 1, 0.0d0, v, 1)
      x(1:n) = v(1:n)
    else
      call dgemv('T', n, n, 1.0d0, a, lda, x, 1, 0.0d0, v, 1)
      x(1:n) = v(1:n)
    end if
  end do
  call begin_test('diag_5x5')
  call print_scalar('est', est)
  call print_int('iterations', iter)
  call end_test()

  ! Test 5: 3x3 dense matrix
  ! A = [[1, -2, 3], [4, 5, -6], [-7, 8, 9]]
  ! Column sums: |1|+|4|+|7| = 12, |2|+|5|+|8| = 15, |3|+|6|+|9| = 18
  ! 1-norm = 18
  n = 3
  a = 0.0d0
  a(1,1) = 1.0d0; a(2,1) = 4.0d0; a(3,1) = -7.0d0
  a(1,2) = -2.0d0; a(2,2) = 5.0d0; a(3,2) = 8.0d0
  a(1,3) = 3.0d0; a(2,3) = -6.0d0; a(3,3) = 9.0d0
  kase = 0
  est = 0.0d0
  iter = 0
  do
    call dlacon(n, v, x, isgn, est, kase)
    if (kase .eq. 0) exit
    iter = iter + 1
    if (iter > 20) exit
    if (kase .eq. 1) then
      call dgemv('N', n, n, 1.0d0, a, lda, x, 1, 0.0d0, v, 1)
      x(1:n) = v(1:n)
    else
      call dgemv('T', n, n, 1.0d0, a, lda, x, 1, 0.0d0, v, 1)
      x(1:n) = v(1:n)
    end if
  end do
  call begin_test('dense_3x3')
  call print_scalar('est', est)
  call print_int('iterations', iter)
  call end_test()

  ! Tests 6-7 (ticket 0153): X( I ) = SIGN( ONE, X( I ) ) and NINT( SIGN( ONE, X( I ) ) )
  ! follow the sign bit, so an X( I ) = -0 handed back by the caller counts as negative.
  ! N = 2, the caller hands back X1 after the first call, (1, 0) after the second and
  ! X3 after the third. Printed as hex bit patterns: X1, X3, then X and EST after the
  ! second and after the fourth call; ISGN and KASE as integers.
  zero = 0.0d0
  ! X1 = (-0, 3): ISGN = (-1, 1). X3 = (-0, 5): the sign vector repeats, so the
  ! fourth call goes to the final stage (alternating vector, KASE = 1)
  call seq_case('neg_zero_sign_vector_repeats', -zero, 3.0d0, -zero, 5.0d0)
  ! X3 = (-0, -5): the sign of X(2) changes and EST grows, so X = (-1, -1), KASE = 2
  call seq_case('neg_zero_sign_vector_update', -zero, 3.0d0, -zero, -5.0d0)

contains

  subroutine seq_case(name, x1a, x1b, x3a, x3b)
    character(*), intent(in) :: name
    double precision, intent(in) :: x1a, x1b, x3a, x3b
    double precision :: vv(2), xx(2), ee
    integer :: ig(2), ks, ig2(2), ks2, k
    integer(8) :: bits(10)
    ks = 0
    ee = 0.0d0
    call dlacon(2, vv, xx, ig, ee, ks)
    xx(1) = x1a; xx(2) = x1b
    bits(1) = transfer(xx(1), bits(1)); bits(2) = transfer(xx(2), bits(1))
    call dlacon(2, vv, xx, ig, ee, ks)
    bits(5) = transfer(xx(1), bits(1)); bits(6) = transfer(xx(2), bits(1))
    bits(7) = transfer(ee, bits(1))
    ig2 = ig
    ks2 = ks
    xx(1) = 1.0d0; xx(2) = 0.0d0
    call dlacon(2, vv, xx, ig, ee, ks)
    xx(1) = x3a; xx(2) = x3b
    bits(3) = transfer(xx(1), bits(1)); bits(4) = transfer(xx(2), bits(1))
    call dlacon(2, vv, xx, ig, ee, ks)
    bits(8) = transfer(xx(1), bits(1)); bits(9) = transfer(xx(2), bits(1))
    bits(10) = transfer(ee, bits(1))
    write(*,'(A,A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,9(A,Z16.16,A,","),A,Z16.16,A,A)') '{"name":"', trim(name), &
      '","isgn2":[', ig2(1), ',', ig2(2), '],"kase2":', ks2, ',"isgn4":[', ig(1), ',', ig(2), '],"kase4":', ks, &
      ',"bits":[', ('"', bits(k), '"', k = 1, 9), '"', bits(10), '"', ']}'
  end subroutine

end program
