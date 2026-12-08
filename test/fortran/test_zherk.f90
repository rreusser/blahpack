program test_zherk
  use test_utils
  implicit none
  double precision :: nz, zalp, zbet
  complex*16 :: zca, zcb
  complex*16 :: a(100), c(100)
  double precision :: a_r(200), c_r(200)
  equivalence (a, a_r)
  equivalence (c, c_r)
  integer :: lda, ldc
  double precision :: pinf, qnan, zero
  integer :: k, l, it, ia, ib
  double precision :: zalps(3), zbets(3), kout(162)
  character(1) :: uplos(4) = (/ 'U', 'L', 'U', 'L' /)
  character(1) :: transs(4) = (/ 'N', 'N', 'C', 'C' /)
  character(11) :: knames(4) = (/ 'k_zero_un  ', 'k_zero_ln  ', 'k_zero_uc  ', 'k_zero_lc  ' /)

  ! Test 1: upper, N (no-transpose), N=3, K=2
  ! C := alpha*A*A^H + beta*C, A is 3x2, C is 3x3 upper
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zherk('U', 'N', 3, 2, 2.0d0, a, 3, 1.0d0, c, 3)
  call begin_test('upper_N')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 2: lower, N (no-transpose), N=3, K=2
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zherk('L', 'N', 3, 2, 2.0d0, a, 3, 1.0d0, c, 3)
  call begin_test('lower_N')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 3: upper, C (conjugate-transpose), N=3, K=2
  ! C := alpha*A^H*A + beta*C, A is 2x3
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  ! A is 2x3, col-major: A(1,1)=(1,2) A(2,1)=(3,4) A(1,2)=(5,6) A(2,2)=(7,8) A(1,3)=(9,10) A(2,3)=(11,12)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zherk('U', 'C', 3, 2, 2.0d0, a, 2, 1.0d0, c, 3)
  call begin_test('upper_C')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 4: lower, C (conjugate-transpose), N=3, K=2
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zherk('L', 'C', 3, 2, 2.0d0, a, 2, 1.0d0, c, 3)
  call begin_test('lower_C')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 5: alpha=0, beta=2 (just scale C), upper
  c = (0.0d0, 0.0d0)
  c(1) = (2.0d0, 0.0d0); c(4) = (3.0d0, 1.0d0); c(5) = (4.0d0, 0.0d0)
  c(7) = (5.0d0, 2.0d0); c(8) = (6.0d0, 3.0d0); c(9) = (7.0d0, 0.0d0)
  call zherk('U', 'N', 3, 2, 0.0d0, a, 3, 2.0d0, c, 3)
  call begin_test('alpha_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 6: alpha=0, beta=0 (zero out upper triangle)
  c = (0.0d0, 0.0d0)
  c(1) = (5.0d0, 0.0d0); c(4) = (6.0d0, 1.0d0); c(5) = (7.0d0, 0.0d0)
  c(7) = (8.0d0, 2.0d0); c(8) = (9.0d0, 3.0d0); c(9) = (10.0d0, 0.0d0)
  call zherk('U', 'N', 3, 2, 0.0d0, a, 3, 0.0d0, c, 3)
  call begin_test('alpha_zero_beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 7: alpha=0, beta=0, lower
  c = (0.0d0, 0.0d0)
  c(1) = (5.0d0, 0.0d0); c(2) = (6.0d0, 1.0d0); c(3) = (7.0d0, 2.0d0)
  c(5) = (8.0d0, 0.0d0); c(6) = (9.0d0, 3.0d0); c(9) = (10.0d0, 0.0d0)
  call zherk('L', 'N', 3, 2, 0.0d0, a, 3, 0.0d0, c, 3)
  call begin_test('alpha_zero_beta_zero_lower')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 8: alpha=0, beta scale, lower
  c = (0.0d0, 0.0d0)
  c(1) = (2.0d0, 0.0d0); c(2) = (3.0d0, 1.0d0); c(3) = (5.0d0, 2.0d0)
  c(5) = (4.0d0, 0.0d0); c(6) = (6.0d0, 3.0d0); c(9) = (7.0d0, 0.0d0)
  call zherk('L', 'N', 3, 2, 0.0d0, a, 3, 3.0d0, c, 3)
  call begin_test('alpha_zero_beta_scale_lower')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 9: beta=0 upper N
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 0.0d0); c(5) = (99.0d0, 0.0d0); c(9) = (99.0d0, 0.0d0)
  call zherk('U', 'N', 3, 2, 1.0d0, a, 3, 0.0d0, c, 3)
  call begin_test('beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 10: upper_N with beta != 0 and beta != 1
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zherk('U', 'N', 3, 2, 1.0d0, a, 3, 0.5d0, c, 3)
  call begin_test('upper_N_beta_half')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 11: lower_N with beta=0
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 0.0d0); c(5) = (99.0d0, 0.0d0); c(9) = (99.0d0, 0.0d0)
  call zherk('L', 'N', 3, 2, 1.0d0, a, 3, 0.0d0, c, 3)
  call begin_test('lower_N_beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 12: lower_N with beta != 0, beta != 1
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zherk('L', 'N', 3, 2, 1.0d0, a, 3, 0.5d0, c, 3)
  call begin_test('lower_N_beta_half')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 13: upper_C with beta=0
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 0.0d0); c(5) = (99.0d0, 0.0d0); c(9) = (99.0d0, 0.0d0)
  call zherk('U', 'C', 3, 2, 1.0d0, a, 2, 0.0d0, c, 3)
  call begin_test('upper_C_beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 14: lower_C with beta=0
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 0.0d0); c(5) = (99.0d0, 0.0d0); c(9) = (99.0d0, 0.0d0)
  call zherk('L', 'C', 3, 2, 1.0d0, a, 2, 0.0d0, c, 3)
  call begin_test('lower_C_beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Signed zeros at the mixed real/complex sites (ticket 0152): inputs set at
  ! run time so gfortran cannot fold them; outputs printed as raw bits.
  nz = -0.0d0

  a_r(1) = 2.0d0
  a_r(2) = 0.5d0
  a_r(3) = 0.0d0
  a_r(4) = -1.0d0
  a_r(5) = 0.5d0
  a_r(6) = 2.0d0
  a_r(7) = 2.0d0
  a_r(8) = nz
  c_r(1) = 1.0d0
  c_r(2) = 1.0d0
  c_r(3) = 1.0d0
  c_r(4) = 1.0d0
  c_r(5) = 0.5d0
  c_r(6) = 0.0d0
  c_r(7) = 0.5d0
  c_r(8) = nz
  zalp = 0.0d0
  zbet = -1.0d0
  call zherk('U', 'C', 2, 2, zalp, a, 2, zbet, c, 2)
  call begin_test('signed_zeros_upper_c')
  call print_bits('C', c_r, 8)
  call end_test()

  a_r(1) = 1.0d0
  a_r(2) = nz
  a_r(3) = 0.0d0
  a_r(4) = nz
  a_r(5) = 0.0d0
  a_r(6) = 1.0d0
  a_r(7) = nz
  a_r(8) = nz
  c_r(1) = 2.0d0
  c_r(2) = 2.0d0
  c_r(3) = 2.0d0
  c_r(4) = 2.0d0
  c_r(5) = 0.0d0
  c_r(6) = -1.0d0
  c_r(7) = 0.5d0
  c_r(8) = nz
  zalp = -1.0d0
  zbet = 0.0d0
  call zherk('L', 'C', 2, 2, zalp, a, 2, zbet, c, 2)
  call begin_test('signed_zeros_lower_c')
  call print_bits('C', c_r, 8)
  call end_test()

  a_r(1) = 0.5d0
  a_r(2) = 0.0d0
  a_r(3) = nz
  a_r(4) = 0.0d0
  a_r(5) = nz
  a_r(6) = -1.0d0
  a_r(7) = 0.0d0
  a_r(8) = -1.0d0
  c_r(1) = 2.0d0
  c_r(2) = -1.0d0
  c_r(3) = 0.0d0
  c_r(4) = 0.0d0
  c_r(5) = nz
  c_r(6) = nz
  c_r(7) = 0.5d0
  c_r(8) = 0.0d0
  zalp = -1.0d0
  zbet = -1.0d0
  call zherk('L', 'N', 2, 2, zalp, a, 2, zbet, c, 2)
  call begin_test('signed_zeros_lower_n')
  call print_bits('C', c_r, 8)
  call end_test()

  a_r(1) = 1.0d0
  a_r(2) = 2.0d0
  a_r(3) = 0.0d0
  a_r(4) = 1.0d0
  a_r(5) = -1.0d0
  a_r(6) = 1.0d0
  a_r(7) = 2.0d0
  a_r(8) = 2.0d0
  c_r(1) = 2.0d0
  c_r(2) = 2.0d0
  c_r(3) = 2.0d0
  c_r(4) = 0.0d0
  c_r(5) = 0.5d0
  c_r(6) = 0.0d0
  c_r(7) = 0.0d0
  c_r(8) = 2.0d0
  zalp = 0.0d0
  zbet = -1.0d0
  call zherk('U', 'N', 2, 2, zalp, a, 2, zbet, c, 2)
  call begin_test('signed_zeros_upper_n')
  call print_bits('C', c_r, 8)
  call end_test()

  ! Zero-skip cases (ticket 0156): in the no-transpose branches the reference
  ! updates column J only when A(J,L) is nonzero, so an Inf/NaN in A(I,L)
  ! does not reach C(I,J) through a zero A(J,L). Special values are made at
  ! run time so gfortran cannot fold them. Diagonal imaginary parts of C are
  ! nonzero garbage (the reference ignores them).
  zero = 0.0d0
  pinf = huge(1.0d0)
  pinf = pinf * 2.0d0
  qnan = pinf - pinf

  ! Upper, N=3, K=2: Inf in A(1,1); A(2,1) = A(3,1) = 0
  a = (0.0d0, 0.0d0)
  a(1) = dcmplx(pinf, zero); a(2) = dcmplx(zero, zero); a(3) = dcmplx(zero, zero)
  a(4) = (1.0d0, 1.0d0); a(5) = (2.0d0, -1.0d0); a(6) = (0.5d0, 0.0d0)
  do k = 1, 9
    c(k) = dcmplx(0.5d0 * k, 0.25d0 * k)
  end do
  call zherk('U', 'N', 3, 2, 1.0d0, a, 3, 1.0d0, c, 3)
  call begin_test('skip_upper_inf')
  call print_bits('c', c_r, 18)
  call end_test()

  ! Upper, N=3, K=2: NaN in the imaginary part of A(1,1); alpha = 2, beta = 0.5
  a = (0.0d0, 0.0d0)
  a(1) = dcmplx(1.0d0, qnan); a(2) = dcmplx(zero, zero); a(3) = dcmplx(zero, zero)
  a(4) = (1.0d0, 1.0d0); a(5) = (2.0d0, -1.0d0); a(6) = (0.5d0, 0.0d0)
  do k = 1, 9
    c(k) = dcmplx(0.5d0 * k, 0.25d0 * k)
  end do
  call zherk('U', 'N', 3, 2, 2.0d0, a, 3, 0.5d0, c, 3)
  call begin_test('skip_upper_nan')
  call print_bits('c', c_r, 18)
  call end_test()

  ! Lower, N=3, K=2: Inf in A(3,1); A(1,1) = A(2,1) = 0
  a = (0.0d0, 0.0d0)
  a(1) = dcmplx(zero, zero); a(2) = dcmplx(zero, zero); a(3) = dcmplx(pinf, zero)
  a(4) = (1.0d0, 1.0d0); a(5) = (2.0d0, -1.0d0); a(6) = (0.5d0, 0.0d0)
  do k = 1, 9
    c(k) = dcmplx(0.5d0 * k, 0.25d0 * k)
  end do
  call zherk('L', 'N', 3, 2, 1.0d0, a, 3, 1.0d0, c, 3)
  call begin_test('skip_lower_inf')
  call print_bits('c', c_r, 18)
  call end_test()

  ! Lower, N=3, K=2: NaN in A(3,2); A(1,2) = A(2,2) = 0, beta = 0
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 1.0d0); a(2) = (2.0d0, -1.0d0); a(3) = (0.5d0, 0.0d0)
  a(4) = dcmplx(zero, zero); a(5) = dcmplx(zero, zero); a(6) = dcmplx(qnan, zero)
  do k = 1, 9
    c(k) = dcmplx(0.5d0 * k, 0.25d0 * k)
  end do
  call zherk('L', 'N', 3, 2, 1.0d0, a, 3, 0.0d0, c, 3)
  call begin_test('skip_lower_nan')
  call print_bits('c', c_r, 18)
  call end_test()

  ! Infinite alpha, upper, N=3, K=1: TEMP = ALPHA*DCONJG(A(J,L)) is not
  ! formed for A(J,L) = 0
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 0.5d0); a(2) = dcmplx(zero, zero); a(3) = (2.0d0, 0.0d0)
  do k = 1, 9
    c(k) = dcmplx(0.5d0 * k, 0.25d0 * k)
  end do
  call zherk('U', 'N', 3, 1, pinf, a, 3, 1.0d0, c, 3)
  call begin_test('skip_alpha_inf')
  call print_bits('c', c_r, 18)
  call end_test()

  ! Infinite alpha, lower, N=3, K=1, beta = 0
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 0.5d0); a(2) = dcmplx(zero, zero); a(3) = (2.0d0, 0.0d0)
  do k = 1, 9
    c(k) = dcmplx(0.5d0 * k, 0.25d0 * k)
  end do
  call zherk('L', 'N', 3, 1, pinf, a, 3, 0.0d0, c, 3)
  call begin_test('skip_alpha_inf_lower')
  call print_bits('c', c_r, 18)
  call end_test()

  ! Register-tile sized, upper, N=9, K=3: Inf in A(1,2), A(5,2) = A(7,2) = 0
  do l = 1, 3
    do k = 1, 9
      a(k + (l-1)*9) = dcmplx(0.125d0 * (k + 2*l) - 0.75d0, 0.0625d0 * (k - l))
    end do
  end do
  a(1 + 9) = dcmplx(pinf, zero); a(5 + 9) = dcmplx(zero, zero); a(7 + 9) = dcmplx(zero, zero)
  do k = 1, 81
    c(k) = dcmplx(0.25d0 * k, -0.125d0 * k)
  end do
  call zherk('U', 'N', 9, 3, 0.5d0, a, 9, 2.0d0, c, 9)
  call begin_test('skip_tiled_upper_inf')
  call print_bits('c', c_r, 162)
  call end_test()

  ! Register-tile sized, lower, N=9, K=3: Inf in A(6,1), A(1,1) = A(3,1) = 0
  do l = 1, 3
    do k = 1, 9
      a(k + (l-1)*9) = dcmplx(0.125d0 * (k + 2*l) - 0.75d0, 0.0625d0 * (k - l))
    end do
  end do
  a(6) = dcmplx(pinf, zero); a(1) = dcmplx(zero, zero); a(3) = dcmplx(zero, zero)
  do k = 1, 81
    c(k) = dcmplx(0.25d0 * k, -0.125d0 * k)
  end do
  call zherk('L', 'N', 9, 3, 0.5d0, a, 9, 2.0d0, c, 9)
  call begin_test('skip_tiled_lower_inf')
  call print_bits('c', c_r, 162)
  call end_test()

  ! Register-tile sized, lower, N=9, K=3: NaN in A(9,3), A(2,3) = A(6,3) = 0
  do l = 1, 3
    do k = 1, 9
      a(k + (l-1)*9) = dcmplx(0.125d0 * (k + 2*l) - 0.75d0, 0.0625d0 * (k - l))
    end do
  end do
  a(9 + 18) = dcmplx(qnan, zero); a(2 + 18) = dcmplx(zero, zero); a(6 + 18) = dcmplx(zero, zero)
  do k = 1, 81
    c(k) = dcmplx(0.25d0 * k, -0.125d0 * k)
  end do
  call zherk('L', 'N', 9, 3, 0.5d0, a, 9, 2.0d0, c, 9)
  call begin_test('skip_tiled_lower_nan')
  call print_bits('c', c_r, 162)
  call end_test()

  ! K = 0 (ticket 0156 follow-up): the reference returns early only when
  ! BETA = 1. Otherwise trans = 'N' scales C by BETA, while trans = 'C' still
  ! stores ALPHA*TEMP + BETA*C with TEMP = 0 (NaN for a non-finite ALPHA; the
  ! sign of a zero can change). For each (uplo, trans): alpha in
  ! {Inf, NaN, -1} x beta in {0, 1, 0.5}, nine 3x3 results concatenated.
  zalps(1) = pinf; zalps(2) = qnan; zalps(3) = -1.0d0
  zbets(1) = 0.0d0; zbets(2) = 1.0d0; zbets(3) = 0.5d0
  nz = -zero
  do it = 1, 4
    do ia = 1, 3
      do ib = 1, 3
        c(1) = dcmplx(nz, 5.0d0); c(2) = dcmplx(nz, nz); c(3) = dcmplx(pinf, nz)
        c(4) = dcmplx(nz, nz); c(5) = dcmplx(pinf, qnan); c(6) = dcmplx(qnan, 1.0d0)
        c(7) = dcmplx(pinf, nz); c(8) = dcmplx(qnan, 1.0d0); c(9) = dcmplx(2.0d0, nz)
        a = (1.0d0, 1.0d0)
        call zherk(uplos(it), transs(it), 3, 0, zalps(ia), a, 3, zbets(ib), c, 3)
        do k = 1, 18
          kout(k + 18*((ia-1)*3 + ib - 1)) = c_r(k)
        end do
      end do
    end do
    call begin_test(knames(it))
    call print_bits('c', kout, 162)
    call end_test()
  end do

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Both uplo and trans; sizes reach the kernel's 2x2 tiles,
  ! the odd row/column remainders and, for no-transpose, the K-strips of 256
  ! (K = 257, 300). Data mixes magnitudes 2^-12..2^12 with near-cancelling
  ! +-(1 + k*2^-30); the *_zeros_* cases also hold many +-0 in A and C, where
  ! the reference's skip of a zero A(j,l) decides the sign of a zero result.
  ! Inputs are generated at run time from `seed` (printed as IEEE bits for
  ! the small cases) and the result is printed as IEEE bits.
  call run_case('refOrder_un_7x5', 'U', 'N', 7, 5, 0.7d0, 0.3d0, 101, 0)
  call run_case('refOrder_un_10x9', 'U', 'N', 10, 9, -1.25d0, 0.0d0, 138, 0)
  call run_case('refOrder_un_33x17', 'U', 'N', 33, 17, 0.375d0, 1.0d0, 175, 0)
  call run_case('refOrder_un_5x300', 'U', 'N', 5, 300, 1.0d0, -0.5d0, 212, 0)
  call run_case('refOrder_un_6x257', 'U', 'N', 6, 257, -0.625d0, 2.0d0, 249, 0)
  call run_case('refOrder_un_1x3', 'U', 'N', 1, 3, 0.7d0, 0.3d0, 266, 0)
  call run_case('refOrder_ln_7x5', 'L', 'N', 7, 5, 0.7d0, 0.3d0, 286, 0)
  call run_case('refOrder_ln_10x9', 'L', 'N', 10, 9, -1.25d0, 0.0d0, 323, 0)
  call run_case('refOrder_ln_33x17', 'L', 'N', 33, 17, 0.375d0, 1.0d0, 360, 0)
  call run_case('refOrder_ln_5x300', 'L', 'N', 5, 300, 1.0d0, -0.5d0, 397, 0)
  call run_case('refOrder_ln_6x257', 'L', 'N', 6, 257, -0.625d0, 2.0d0, 434, 0)
  call run_case('refOrder_ln_2x4', 'L', 'N', 2, 4, 0.7d0, 0.3d0, 471, 0)
  call run_case('refOrder_uc_7x5', 'U', 'C', 7, 5, 0.7d0, 0.3d0, 508, 0)
  call run_case('refOrder_uc_10x9', 'U', 'C', 10, 9, -1.25d0, 0.0d0, 545, 0)
  call run_case('refOrder_uc_33x17', 'U', 'C', 33, 17, 0.375d0, 1.0d0, 582, 0)
  call run_case('refOrder_lc_7x5', 'L', 'C', 7, 5, 0.7d0, 0.3d0, 619, 0)
  call run_case('refOrder_lc_10x9', 'L', 'C', 10, 9, -1.25d0, 0.0d0, 656, 0)
  call run_case('refOrder_lc_9x300', 'L', 'C', 9, 300, 1.0d0, -0.5d0, 693, 0)
  call run_case('refOrder_un_zeros_9x6', 'U', 'N', 9, 6, 1.0d0, 1.0d0, 730, 1)
  call run_case('refOrder_ln_zeros_9x6', 'L', 'N', 9, 6, 1.0d0, -1.0d0, 767, 1)
  call run_case('refOrder_un_zeros_8x3', 'U', 'N', 8, 3, -0.5d0, -1.0d0, 804, 1)
  call run_case('refOrder_ln_zeros_8x3', 'L', 'N', 8, 3, 2.0d0, 1.0d0, 841, 1)
  call run_case('refOrder_uc_zeros_9x6', 'U', 'C', 9, 6, 1.0d0, -1.0d0, 878, 1)

  ! zmode 2: as zmode 1, with rows 3 and 6 of A all +-0, so a diagonal entry is a
  ! zero whose sign the skips decide (C(3,3), C(6,6) are set to zeros). zmode 3: an infinity in A(N,1), the
  ! last row (the reference's skips decide which entries it reaches).
  ! Alpha = 0 and K = 0 scale C by beta only.
  call run_case('refOrder_un_zerorow_9x4', 'U', 'N', 9, 4, 1.0d0, -1.0d0, 915, 2)
  call run_case('refOrder_ln_zerorow_9x4', 'L', 'N', 9, 4, 0.5d0, 1.0d0, 952, 2)
  call run_case('refOrder_un_inflast_7x3', 'U', 'N', 7, 3, 0.5d0, 2.0d0, 989, 3)
  call run_case('refOrder_ln_inflast_7x3', 'L', 'N', 7, 3, 0.5d0, 2.0d0, 1026, 3)
  call run_case('refOrder_un_alpha0_7x3', 'U', 'N', 7, 3, 0.0d0, 0.5d0, 1063, 0)
  call run_case('refOrder_ln_alpha0_7x3', 'L', 'N', 7, 3, 0.0d0, -2.0d0, 1100, 0)
  call run_case('refOrder_uc_alpha0_6x3', 'U', 'C', 6, 3, 0.0d0, 0.0d0, 1137, 0)
  call run_case('refOrder_lc_alpha0_6x3', 'L', 'C', 6, 3, 0.0d0, 0.0d0, 1174, 0)
  call run_case('refOrder_ln_k0_6x0', 'L', 'N', 6, 0, 1.0d0, 0.5d0, 1211, 0)

contains

  subroutine fill(arr, n, seed, zmode)
    integer, intent(in) :: n, zmode
    double precision, intent(out) :: arr(n)
    integer, intent(inout) :: seed
    integer :: k, e
    double precision :: u
    do k = 1, n
      seed = int(mod(int(seed, 8) * 16807_8, 2147483647_8))
      u = dble(seed) / 2147483647.0d0
      if (zmode >= 1 .and. zmode <= 2 .and. mod(seed / 5, 5) < 3) then
        if (mod(seed, 2) == 0) then
          arr(k) = 0.0d0
        else
          arr(k) = -0.0d0
        end if
        cycle
      end if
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

  ! Fills A (lda = rows of A + 1) and then C (ldc = n) from `seed`, two
  ! doubles per complex element, runs ZHERK and prints all of C. The inputs
  ! are printed too when A and C together have at most 400 elements.
  subroutine run_case(name, uplo, trans, n, k, alpha, beta, seed0, zmode)
    character(*), intent(in) :: name
    character, intent(in) :: uplo, trans
    integer, intent(in) :: n, k, seed0, zmode
    double precision, intent(in) :: alpha, beta
    double precision, allocatable :: ar(:), cr(:)
    complex*16, allocatable :: aa(:), cc(:)
    integer :: nra, nca, lda, j, seed
    seed = seed0
    if (trans == 'N') then
      nra = n
      nca = k
    else
      nra = k
      nca = n
    end if
    lda = nra + 1
    allocate(ar(2 * max(1, lda * nca)), cr(2 * n * n), aa(max(1, lda * nca)), cc(n * n))
    call fill(ar, 2 * lda * nca, seed, zmode)
    call fill(cr, 2 * n * n, seed, zmode)
    if (zmode == 2) then
      do j = 0, nca - 1
        ar(2 * (3 + j * lda) - 1) = 0.0d0
        ar(2 * (3 + j * lda)) = -0.0d0
        ar(2 * (6 + j * lda) - 1) = -0.0d0
        ar(2 * (6 + j * lda)) = 0.0d0
      end do
      ! C(3,3) and C(6,6) are zeros: -0 when beta = 1, else +0 (beta*(+0) = -0 for beta < 0)
      if (beta == 1.0d0) then
        cr(2 * (3 + 2 * n) - 1) = -0.0d0
        cr(2 * (6 + 5 * n) - 1) = -0.0d0
      else
        cr(2 * (3 + 2 * n) - 1) = 0.0d0
        cr(2 * (6 + 5 * n) - 1) = 0.0d0
      end if
      ! Row 4 of A is (1, 0) then zeros, and beta*C(4,4) = -alpha: C(4,4) cancels to zero
      do j = 0, nca - 1
        ar(2 * (4 + j * lda) - 1) = 0.0d0
        ar(2 * (4 + j * lda)) = 0.0d0
      end do
      ar(7) = 1.0d0
      cr(2 * (4 + 3 * n) - 1) = -alpha / beta
    else if (zmode == 3) then
      ar(2 * n - 1) = pinf
    end if
    do j = 1, lda * nca
      aa(j) = dcmplx(ar(2 * j - 1), ar(2 * j))
    end do
    do j = 1, n * n
      cc(j) = dcmplx(cr(2 * j - 1), cr(2 * j))
    end do
    call begin_test(name)
    call print_char('uplo', uplo)
    call print_char('trans', trans)
    call print_int('N', n)
    call print_int('K', k)
    call print_int('lda', lda)
    call print_int('seed', seed0)
    call print_int('zmode', zmode)
    call print_bits('alpha', (/ alpha /), 1)
    call print_bits('beta', (/ beta /), 1)
    if (lda * nca + n * n <= 400) then
      call print_bits('A', ar, 2 * lda * nca)
      call print_bits('C0', cr, 2 * n * n)
    end if
    call zherk(uplo, trans, n, k, alpha, aa, lda, beta, cc, n)
    do j = 1, n * n
      cr(2 * j - 1) = dble(cc(j))
      cr(2 * j) = dimag(cc(j))
    end do
    call print_bits('C', cr, 2 * n * n)
    call end_test()
    deallocate(ar, cr, aa, cc)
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
