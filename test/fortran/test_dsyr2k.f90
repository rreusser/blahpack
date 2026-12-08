program test_dsyr2k
  use test_utils
  implicit none
  double precision :: a(100), b(100), c(100)
  double precision :: pinf, qnan, nz, zero
  integer :: k, l
  double precision :: alphas(4), betas(4), out(144)

  ! Test 1: upper, no transpose, 3x3, K=2
  ! C := alpha*A*B^T + alpha*B*A^T + beta*C, A is 3x2, B is 3x2, C is 3x3 upper
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0; b(3) = 2.5d0
  b(4) = 3.5d0; b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 1.0d0; c(5) = 1.0d0; c(9) = 1.0d0
  call dsyr2k('U', 'N', 3, 2, 2.0d0, a, 3, b, 3, 1.0d0, c, 3)
  call begin_test('upper_N')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 2: lower, no transpose, 3x3, K=2
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0; b(3) = 2.5d0
  b(4) = 3.5d0; b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 1.0d0; c(5) = 1.0d0; c(9) = 1.0d0
  call dsyr2k('L', 'N', 3, 2, 2.0d0, a, 3, b, 3, 1.0d0, c, 3)
  call begin_test('lower_N')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 3: upper, transpose, 3x3, K=2
  ! C := alpha*A^T*B + alpha*B^T*A + beta*C, A is 2x3, B is 2x3, C is 3x3 upper
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0
  a(3) = 3.0d0; a(4) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0
  b(3) = 2.5d0; b(4) = 3.5d0
  b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 1.0d0; c(5) = 1.0d0; c(9) = 1.0d0
  call dsyr2k('U', 'T', 3, 2, 2.0d0, a, 2, b, 2, 1.0d0, c, 3)
  call begin_test('upper_T')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 4: lower, transpose
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0
  a(3) = 3.0d0; a(4) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0
  b(3) = 2.5d0; b(4) = 3.5d0
  b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 1.0d0; c(5) = 1.0d0; c(9) = 1.0d0
  call dsyr2k('L', 'T', 3, 2, 2.0d0, a, 2, b, 2, 1.0d0, c, 3)
  call begin_test('lower_T')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 5: alpha=0, beta=2 (just scale C upper)
  c = 0.0d0
  c(1) = 2.0d0; c(4) = 3.0d0; c(5) = 4.0d0; c(7) = 5.0d0; c(8) = 6.0d0; c(9) = 7.0d0
  call dsyr2k('U', 'N', 3, 2, 0.0d0, a, 3, b, 3, 2.0d0, c, 3)
  call begin_test('alpha_zero')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 6: beta=0 (zero out C before update)
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0; b(3) = 2.5d0
  b(4) = 3.5d0; b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 99.0d0; c(5) = 99.0d0; c(9) = 99.0d0
  call dsyr2k('U', 'N', 3, 2, 1.0d0, a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('beta_zero')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 7: N=0 quick return
  call dsyr2k('U', 'N', 0, 2, 1.0d0, a, 1, b, 1, 1.0d0, c, 1)
  call begin_test('n_zero')
  call print_int('done', 1)
  call end_test()

  ! Test 8: alpha=0, beta=0 -> zero upper triangle
  c = 0.0d0
  c(1) = 5.0d0; c(4) = 6.0d0; c(5) = 7.0d0; c(7) = 8.0d0; c(8) = 9.0d0; c(9) = 10.0d0
  call dsyr2k('U', 'N', 3, 2, 0.0d0, a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('alpha_zero_beta_zero')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 9: alpha=0, beta=0, lower -> zero lower triangle
  c = 0.0d0
  c(1) = 5.0d0; c(2) = 6.0d0; c(3) = 7.0d0; c(5) = 8.0d0; c(6) = 9.0d0; c(9) = 10.0d0
  call dsyr2k('L', 'N', 3, 2, 0.0d0, a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('alpha_zero_beta_zero_lower')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 10: alpha=0, beta=3, upper -> scale upper triangle
  c = 0.0d0
  c(1) = 2.0d0; c(4) = 3.0d0; c(5) = 4.0d0; c(7) = 5.0d0; c(8) = 6.0d0; c(9) = 7.0d0
  call dsyr2k('U', 'N', 3, 2, 0.0d0, a, 3, b, 3, 3.0d0, c, 3)
  call begin_test('alpha_zero_beta_scale_upper')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 11: alpha=0, beta=3, lower -> scale lower triangle
  c = 0.0d0
  c(1) = 2.0d0; c(2) = 3.0d0; c(3) = 5.0d0; c(5) = 4.0d0; c(6) = 6.0d0; c(9) = 7.0d0
  call dsyr2k('L', 'N', 3, 2, 0.0d0, a, 3, b, 3, 3.0d0, c, 3)
  call begin_test('alpha_zero_beta_scale_lower')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 12: upper_N with beta=0.5
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0; b(3) = 2.5d0
  b(4) = 3.5d0; b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 1.0d0; c(5) = 1.0d0; c(9) = 1.0d0
  call dsyr2k('U', 'N', 3, 2, 1.0d0, a, 3, b, 3, 0.5d0, c, 3)
  call begin_test('upper_N_beta_half')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 13: lower_N with beta=0
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0; b(3) = 2.5d0
  b(4) = 3.5d0; b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 99.0d0; c(5) = 99.0d0; c(9) = 99.0d0
  call dsyr2k('L', 'N', 3, 2, 1.0d0, a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('lower_N_beta_zero')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 14: lower_N with beta=0.5
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0; b(3) = 2.5d0
  b(4) = 3.5d0; b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 1.0d0; c(5) = 1.0d0; c(9) = 1.0d0
  call dsyr2k('L', 'N', 3, 2, 1.0d0, a, 3, b, 3, 0.5d0, c, 3)
  call begin_test('lower_N_beta_half')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 15: K=0 with beta != 1 (should scale C)
  c = 0.0d0
  c(1) = 2.0d0; c(4) = 3.0d0; c(5) = 4.0d0; c(7) = 5.0d0; c(8) = 6.0d0; c(9) = 7.0d0
  call dsyr2k('U', 'N', 3, 0, 1.0d0, a, 3, b, 3, 2.0d0, c, 3)
  call begin_test('k_zero_beta_scale')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 16: upper_T with beta=0
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0
  a(3) = 3.0d0; a(4) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0
  b(3) = 2.5d0; b(4) = 3.5d0
  b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 99.0d0; c(5) = 99.0d0; c(9) = 99.0d0
  call dsyr2k('U', 'T', 3, 2, 1.0d0, a, 2, b, 2, 0.0d0, c, 3)
  call begin_test('upper_T_beta_zero')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Test 17: lower_T with beta=0
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0
  a(3) = 3.0d0; a(4) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 0.5d0; b(2) = 1.5d0
  b(3) = 2.5d0; b(4) = 3.5d0
  b(5) = 4.5d0; b(6) = 5.5d0
  c(1) = 99.0d0; c(5) = 99.0d0; c(9) = 99.0d0
  call dsyr2k('L', 'T', 3, 2, 1.0d0, a, 2, b, 2, 0.0d0, c, 3)
  call begin_test('lower_T_beta_zero')
  call print_matrix('c', c, 3, 3, 3)
  call end_test()

  ! Zero-skip cases (ticket 0156): the reference skips the rank-2 update of
  ! column J when A(J,L) = 0 and B(J,L) = 0, so an Inf/NaN in A(I,L) or
  ! B(I,L) does not reach C(I,J). Special values are made at run time.
  zero = 0.0d0
  pinf = huge(1.0d0)
  pinf = pinf * 2.0d0
  qnan = pinf - pinf
  nz = -zero

  ! Upper, N: Inf in A(1,1); A(2,1) = 0 but B(2,1) = 1 (no skip);
  ! A(4,1) = B(4,1) = 0 (skip)
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = pinf; a(2) = 0.0d0; a(3) = 2.0d0; a(4) = 0.0d0
  a(5) = 1.0d0; a(6) = 2.0d0; a(7) = 3.0d0; a(8) = 4.0d0
  b(1) = 1.0d0; b(2) = 1.0d0; b(3) = 1.0d0; b(4) = 0.0d0
  b(5) = 2.0d0; b(6) = 1.0d0; b(7) = 0.0d0; b(8) = 1.0d0
  do k = 1, 16
    c(k) = 0.5d0 * k
  end do
  call dsyr2k('U', 'N', 4, 2, 1.0d0, a, 4, b, 4, 1.0d0, c, 4)
  call begin_test('skip_upper_inf_a')
  call print_bits('c', c, 16)
  call end_test()

  ! Upper, N: NaN in B(1,1); A(2,1) = B(2,1) = A(4,1) = B(4,1) = 0
  a = 0.0d0; b = 0.0d0
  a(1) = 1.0d0; a(2) = 0.0d0; a(3) = 3.0d0; a(4) = 0.0d0
  a(5) = 1.0d0; a(6) = 2.0d0; a(7) = 3.0d0; a(8) = 4.0d0
  b(1) = qnan; b(2) = 0.0d0; b(3) = 2.0d0; b(4) = 0.0d0
  b(5) = 2.0d0; b(6) = 1.0d0; b(7) = 0.0d0; b(8) = 1.0d0
  do k = 1, 16
    c(k) = 0.5d0 * k
  end do
  call dsyr2k('U', 'N', 4, 2, 2.0d0, a, 4, b, 4, 0.5d0, c, 4)
  call begin_test('skip_upper_nan_b')
  call print_bits('c', c, 16)
  call end_test()

  ! Lower, N: Inf in B(4,1); A(1,1) = B(1,1) = A(3,1) = B(3,1) = 0
  a = 0.0d0; b = 0.0d0
  a(1) = 0.0d0; a(2) = 2.0d0; a(3) = 0.0d0; a(4) = 1.0d0
  a(5) = 1.0d0; a(6) = 2.0d0; a(7) = 3.0d0; a(8) = 4.0d0
  b(1) = 0.0d0; b(2) = 1.0d0; b(3) = 0.0d0; b(4) = pinf
  b(5) = 2.0d0; b(6) = 1.0d0; b(7) = 0.0d0; b(8) = 1.0d0
  do k = 1, 16
    c(k) = 0.5d0 * k
  end do
  call dsyr2k('L', 'N', 4, 2, 1.0d0, a, 4, b, 4, 1.0d0, c, 4)
  call begin_test('skip_lower_inf_b')
  call print_bits('c', c, 16)
  call end_test()

  ! Lower, N: NaN in A(4,2); A(1,2) = B(1,2) = A(3,2) = B(3,2) = 0, beta = 0
  a = 0.0d0; b = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  a(5) = 0.0d0; a(6) = 2.0d0; a(7) = 0.0d0; a(8) = qnan
  b(1) = 1.0d0; b(2) = 0.0d0; b(3) = 1.0d0; b(4) = 2.0d0
  b(5) = 0.0d0; b(6) = 1.0d0; b(7) = 0.0d0; b(8) = 3.0d0
  do k = 1, 16
    c(k) = 0.5d0 * k
  end do
  call dsyr2k('L', 'N', 4, 2, 1.0d0, a, 4, b, 4, 0.0d0, c, 4)
  call begin_test('skip_lower_nan_a')
  call print_bits('c', c, 16)
  call end_test()

  ! Signed zeros, upper, N: rows 2 and 4 of A and B are zero
  a = 0.0d0; b = 0.0d0
  a(1) = 1.0d0; a(2) = 0.0d0; a(3) = 2.0d0; a(4) = 0.0d0
  a(5) = 3.0d0; a(6) = nz; a(7) = -1.0d0; a(8) = 0.0d0
  b(1) = 2.0d0; b(2) = nz; b(3) = 1.0d0; b(4) = 0.0d0
  b(5) = -1.0d0; b(6) = 0.0d0; b(7) = 1.0d0; b(8) = nz
  do k = 1, 16
    c(k) = nz
  end do
  call dsyr2k('U', 'N', 4, 2, 1.0d0, a, 4, b, 4, 1.0d0, c, 4)
  call begin_test('skip_signed_zero_upper')
  call print_bits('c', c, 16)
  call end_test()

  ! Signed zeros, lower, N: rows 1 and 3 of A and B are zero
  a = 0.0d0; b = 0.0d0
  a(1) = 0.0d0; a(2) = 1.0d0; a(3) = nz; a(4) = 2.0d0
  a(5) = 0.0d0; a(6) = -3.0d0; a(7) = 0.0d0; a(8) = 1.0d0
  b(1) = nz; b(2) = 2.0d0; b(3) = 0.0d0; b(4) = 1.0d0
  b(5) = 0.0d0; b(6) = 1.0d0; b(7) = 0.0d0; b(8) = -2.0d0
  do k = 1, 16
    c(k) = nz
  end do
  call dsyr2k('L', 'N', 4, 2, 1.0d0, a, 4, b, 4, 1.0d0, c, 4)
  call begin_test('skip_signed_zero_lower')
  call print_bits('c', c, 16)
  call end_test()

  ! Infinite alpha, upper, N: no TEMP is formed for A(J,L) = B(J,L) = 0
  a = 0.0d0; b = 0.0d0
  a(1) = 1.0d0; a(2) = 0.0d0; a(3) = 2.0d0
  b(1) = 1.0d0; b(2) = 0.0d0; b(3) = 1.0d0
  do k = 1, 9
    c(k) = 0.5d0 * k
  end do
  call dsyr2k('U', 'N', 3, 1, pinf, a, 3, b, 3, 1.0d0, c, 3)
  call begin_test('skip_alpha_inf')
  call print_bits('c', c, 9)
  call end_test()

  ! Register-tile sized, upper, N=9, K=3: Inf in A(1,2),
  ! A(5,2) = B(5,2) = A(7,2) = B(7,2) = 0
  do l = 1, 3
    do k = 1, 9
      a(k + (l-1)*9) = 0.125d0 * (k + 2*l) - 0.75d0
      b(k + (l-1)*9) = 0.25d0 * (2*k - l) - 1.0d0
    end do
  end do
  a(1 + 9) = pinf
  a(5 + 9) = 0.0d0; b(5 + 9) = 0.0d0
  a(7 + 9) = 0.0d0; b(7 + 9) = 0.0d0
  do k = 1, 81
    c(k) = 0.25d0 * k
  end do
  call dsyr2k('U', 'N', 9, 3, 0.5d0, a, 9, b, 9, 2.0d0, c, 9)
  call begin_test('skip_tiled_upper_inf')
  call print_bits('c', c, 81)
  call end_test()

  ! Register-tile sized, lower, N=9, K=3: NaN in B(9,3),
  ! A(2,3) = B(2,3) = A(6,3) = B(6,3) = 0
  do l = 1, 3
    do k = 1, 9
      a(k + (l-1)*9) = 0.125d0 * (k + 2*l) - 0.75d0
      b(k + (l-1)*9) = 0.25d0 * (2*k - l) - 1.0d0
    end do
  end do
  b(9 + 18) = qnan
  a(2 + 18) = 0.0d0; b(2 + 18) = 0.0d0
  a(6 + 18) = 0.0d0; b(6 + 18) = 0.0d0
  do k = 1, 81
    c(k) = 0.25d0 * k
  end do
  call dsyr2k('L', 'N', 9, 3, 0.5d0, a, 9, b, 9, 2.0d0, c, 9)
  call begin_test('skip_tiled_lower_nan')
  call print_bits('c', c, 81)
  call end_test()

  ! K = 0 with alpha /= 0: the reference still runs its loops. The dot-form
  ! branches (TRANS = 'T') store ALPHA*0 + ALPHA*0 (or BETA*C + ALPHA*0 + ALPHA*0); the no-transpose
  ! branches scale the triangle by BETA. C holds -0, Inf and NaN in both triangles;
  ! every alpha in {Inf, NaN, 2.5, -2.5} x beta in {0, 1, 0.5, -1}.
  alphas(1) = pinf; alphas(2) = qnan; alphas(3) = 2.5d0; alphas(4) = -2.5d0
  betas(1) = zero; betas(2) = 1.0d0; betas(3) = 0.5d0; betas(4) = -1.0d0
  call kzero('U', 'N', 'k_zero_special_upper_n')
  call kzero('L', 'N', 'k_zero_special_lower_n')
  call kzero('U', 'T', 'k_zero_special_upper_t')
  call kzero('L', 'T', 'k_zero_special_lower_t')

contains

  subroutine kzero(uplo, trans, name)
    character, intent(in) :: uplo, trans
    character(*), intent(in) :: name
    integer :: ia, ib, m
    do ia = 1, 4
      do ib = 1, 4
        c(1) = nz; c(2) = pinf; c(3) = qnan; c(4) = qnan; c(5) = pinf
        c(6) = nz; c(7) = 3.0d0; c(8) = nz; c(9) = 0.5d0
        call dsyr2k(uplo, trans, 3, 0, alphas(ia), a, 3, b, 3, betas(ib), c, 3)
        do m = 1, 9
          out(m + 9*((ib-1) + 4*(ia-1))) = c(m)
        end do
      end do
    end do
    call begin_test(name)
    call print_bits('c', out, 144)
    call end_test()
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
