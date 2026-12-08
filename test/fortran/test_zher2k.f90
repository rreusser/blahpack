program test_zher2k
  use test_utils
  implicit none
  double precision :: nz, zalp, zbet
  double precision :: pinf, qnan, zero, rbe
  complex*16 :: zal
  complex*16 :: zca, zcb
  complex*16 :: a(100), b(100), c(100)
  double precision :: a_r(200), b_r(200), c_r(200)
  equivalence (a, a_r)
  equivalence (b, b_r)
  equivalence (c, c_r)
  complex*16 :: zalphas(5)
  double precision :: rbetas(4), out(360)

  ! Test 1: upper, N (no-transpose), N=3, K=2
  ! C := alpha*A*B^H + conj(alpha)*B*A^H + beta*C, A is 3x2, B is 3x2, C is 3x3
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0); b(3) = (4.5d0, 5.5d0)
  b(4) = (6.5d0, 7.5d0); b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zher2k('U', 'N', 3, 2, (2.0d0, 1.0d0), a, 3, b, 3, 1.0d0, c, 3)
  call begin_test('upper_N')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 2: lower, N (no-transpose), N=3, K=2
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0); b(3) = (4.5d0, 5.5d0)
  b(4) = (6.5d0, 7.5d0); b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zher2k('L', 'N', 3, 2, (2.0d0, 1.0d0), a, 3, b, 3, 1.0d0, c, 3)
  call begin_test('lower_N')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 3: upper, C (conjugate-transpose), N=3, K=2
  ! C := alpha*A^H*B + conj(alpha)*B^H*A + beta*C, A is 2x3, B is 2x3
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0)
  b(3) = (4.5d0, 5.5d0); b(4) = (6.5d0, 7.5d0)
  b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zher2k('U', 'C', 3, 2, (2.0d0, 1.0d0), a, 2, b, 2, 1.0d0, c, 3)
  call begin_test('upper_C')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 4: lower, C (conjugate-transpose), N=3, K=2
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0)
  b(3) = (4.5d0, 5.5d0); b(4) = (6.5d0, 7.5d0)
  b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zher2k('L', 'C', 3, 2, (2.0d0, 1.0d0), a, 2, b, 2, 1.0d0, c, 3)
  call begin_test('lower_C')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 5: alpha=0, beta=2 (just scale C), upper
  c = (0.0d0, 0.0d0)
  c(1) = (2.0d0, 0.0d0); c(4) = (3.0d0, 1.0d0); c(5) = (4.0d0, 0.0d0)
  c(7) = (5.0d0, 2.0d0); c(8) = (6.0d0, 3.0d0); c(9) = (7.0d0, 0.0d0)
  call zher2k('U', 'N', 3, 2, (0.0d0, 0.0d0), a, 3, b, 3, 2.0d0, c, 3)
  call begin_test('alpha_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 6: alpha=0, beta=0 (zero out upper triangle)
  c = (0.0d0, 0.0d0)
  c(1) = (5.0d0, 0.0d0); c(4) = (6.0d0, 1.0d0); c(5) = (7.0d0, 0.0d0)
  c(7) = (8.0d0, 2.0d0); c(8) = (9.0d0, 3.0d0); c(9) = (10.0d0, 0.0d0)
  call zher2k('U', 'N', 3, 2, (0.0d0, 0.0d0), a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('alpha_zero_beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 7: alpha=0, beta=0, lower
  c = (0.0d0, 0.0d0)
  c(1) = (5.0d0, 0.0d0); c(2) = (6.0d0, 1.0d0); c(3) = (7.0d0, 2.0d0)
  c(5) = (8.0d0, 0.0d0); c(6) = (9.0d0, 3.0d0); c(9) = (10.0d0, 0.0d0)
  call zher2k('L', 'N', 3, 2, (0.0d0, 0.0d0), a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('alpha_zero_beta_zero_lower')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 8: alpha=0, beta=3, lower (scale lower triangle)
  c = (0.0d0, 0.0d0)
  c(1) = (2.0d0, 0.0d0); c(2) = (3.0d0, 1.0d0); c(3) = (5.0d0, 2.0d0)
  c(5) = (4.0d0, 0.0d0); c(6) = (6.0d0, 3.0d0); c(9) = (7.0d0, 0.0d0)
  call zher2k('L', 'N', 3, 2, (0.0d0, 0.0d0), a, 3, b, 3, 3.0d0, c, 3)
  call begin_test('alpha_zero_beta_scale_lower')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 9: beta=0 upper N
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0); b(3) = (4.5d0, 5.5d0)
  b(4) = (6.5d0, 7.5d0); b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 0.0d0); c(5) = (99.0d0, 0.0d0); c(9) = (99.0d0, 0.0d0)
  call zher2k('U', 'N', 3, 2, (2.0d0, 1.0d0), a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 10: upper_N with beta != 0 and beta != 1
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0); b(3) = (4.5d0, 5.5d0)
  b(4) = (6.5d0, 7.5d0); b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zher2k('U', 'N', 3, 2, (2.0d0, 1.0d0), a, 3, b, 3, 0.5d0, c, 3)
  call begin_test('upper_N_beta_half')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 11: lower_N with beta=0
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0); b(3) = (4.5d0, 5.5d0)
  b(4) = (6.5d0, 7.5d0); b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 0.0d0); c(5) = (99.0d0, 0.0d0); c(9) = (99.0d0, 0.0d0)
  call zher2k('L', 'N', 3, 2, (2.0d0, 1.0d0), a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('lower_N_beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 12: lower_N with beta != 0, beta != 1
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0); b(3) = (4.5d0, 5.5d0)
  b(4) = (6.5d0, 7.5d0); b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zher2k('L', 'N', 3, 2, (2.0d0, 1.0d0), a, 3, b, 3, 0.5d0, c, 3)
  call begin_test('lower_N_beta_half')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 13: upper_C with beta=0
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0)
  b(3) = (4.5d0, 5.5d0); b(4) = (6.5d0, 7.5d0)
  b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 0.0d0); c(5) = (99.0d0, 0.0d0); c(9) = (99.0d0, 0.0d0)
  call zher2k('U', 'C', 3, 2, (2.0d0, 1.0d0), a, 2, b, 2, 0.0d0, c, 3)
  call begin_test('upper_C_beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 14: lower_C with beta=0
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0)
  b(3) = (4.5d0, 5.5d0); b(4) = (6.5d0, 7.5d0)
  b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 0.0d0); c(5) = (99.0d0, 0.0d0); c(9) = (99.0d0, 0.0d0)
  call zher2k('L', 'C', 3, 2, (2.0d0, 1.0d0), a, 2, b, 2, 0.0d0, c, 3)
  call begin_test('lower_C_beta_zero')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 15: N=0 quick return
  call zher2k('U', 'N', 0, 2, (1.0d0, 0.0d0), a, 1, b, 1, 1.0d0, c, 1)
  call begin_test('n_zero')
  call print_int('done', 1)
  call end_test()

  ! Test 16: K=0, beta != 1 (should scale C)
  c = (0.0d0, 0.0d0)
  c(1) = (2.0d0, 0.0d0); c(4) = (3.0d0, 1.0d0); c(5) = (4.0d0, 0.0d0)
  c(7) = (5.0d0, 2.0d0); c(8) = (6.0d0, 3.0d0); c(9) = (7.0d0, 0.0d0)
  call zher2k('U', 'N', 3, 0, (1.0d0, 0.0d0), a, 3, b, 3, 2.0d0, c, 3)
  call begin_test('k_zero_beta_scale')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 17: K=0, beta=1 (quick return, no-op)
  c = (0.0d0, 0.0d0)
  c(1) = (2.0d0, 0.0d0); c(4) = (3.0d0, 1.0d0); c(5) = (4.0d0, 0.0d0)
  c(7) = (5.0d0, 2.0d0); c(8) = (6.0d0, 3.0d0); c(9) = (7.0d0, 0.0d0)
  call zher2k('U', 'N', 3, 0, (1.0d0, 0.0d0), a, 3, b, 3, 1.0d0, c, 3)
  call begin_test('k_zero_beta_one')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 18: upper_C with beta=0.5
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0)
  b(3) = (4.5d0, 5.5d0); b(4) = (6.5d0, 7.5d0)
  b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zher2k('U', 'C', 3, 2, (2.0d0, 1.0d0), a, 2, b, 2, 0.5d0, c, 3)
  call begin_test('upper_C_beta_half')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 19: lower_C with beta=0.5
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0)
  a(3) = (5.0d0, 6.0d0); a(4) = (7.0d0, 8.0d0)
  a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0)
  b(3) = (4.5d0, 5.5d0); b(4) = (6.5d0, 7.5d0)
  b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zher2k('L', 'C', 3, 2, (2.0d0, 1.0d0), a, 2, b, 2, 0.5d0, c, 3)
  call begin_test('lower_C_beta_half')
  call print_array('c', c_r, 18)
  call end_test()

  ! Test 20: alpha with real=1, imag=0 (real alpha), upper N
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 2.0d0); a(2) = (3.0d0, 4.0d0); a(3) = (5.0d0, 6.0d0)
  a(4) = (7.0d0, 8.0d0); a(5) = (9.0d0, 10.0d0); a(6) = (11.0d0, 12.0d0)
  b(1) = (0.5d0, 1.5d0); b(2) = (2.5d0, 3.5d0); b(3) = (4.5d0, 5.5d0)
  b(4) = (6.5d0, 7.5d0); b(5) = (8.5d0, 9.5d0); b(6) = (10.5d0, 11.5d0)
  c(1) = (1.0d0, 0.0d0); c(5) = (1.0d0, 0.0d0); c(9) = (1.0d0, 0.0d0)
  call zher2k('U', 'N', 3, 2, (1.0d0, 0.0d0), a, 3, b, 3, 1.0d0, c, 3)
  call begin_test('upper_N_real_alpha')
  call print_array('c', c_r, 18)
  call end_test()

  ! Signed zeros at the mixed real/complex sites (ticket 0152): inputs set at
  ! run time so gfortran cannot fold them; outputs printed as raw bits.
  nz = -0.0d0

  a_r(1) = 2.0d0
  a_r(2) = -1.0d0
  a_r(3) = nz
  a_r(4) = 1.0d0
  a_r(5) = nz
  a_r(6) = 2.0d0
  a_r(7) = 0.0d0
  a_r(8) = nz
  b_r(1) = nz
  b_r(2) = 1.0d0
  b_r(3) = 1.0d0
  b_r(4) = 1.0d0
  b_r(5) = 0.0d0
  b_r(6) = 0.0d0
  b_r(7) = 0.5d0
  b_r(8) = 0.0d0
  c_r(1) = -1.0d0
  c_r(2) = 0.5d0
  c_r(3) = 2.0d0
  c_r(4) = nz
  c_r(5) = 0.0d0
  c_r(6) = nz
  c_r(7) = 0.5d0
  c_r(8) = 2.0d0
  zca = dcmplx(0.0d0, nz)
  zbet = 0.5d0
  call zher2k('U', 'N', 2, 2, zca, a, 2, b, 2, zbet, c, 2)
  call begin_test('signed_zeros_upper_n')
  call print_bits('C', c_r, 8)
  call end_test()

  a_r(1) = nz
  a_r(2) = 1.0d0
  a_r(3) = 0.0d0
  a_r(4) = 1.0d0
  a_r(5) = 0.0d0
  a_r(6) = -1.0d0
  a_r(7) = -1.0d0
  a_r(8) = 1.0d0
  b_r(1) = 0.0d0
  b_r(2) = nz
  b_r(3) = 1.0d0
  b_r(4) = nz
  b_r(5) = nz
  b_r(6) = 2.0d0
  b_r(7) = 0.5d0
  b_r(8) = 0.5d0
  c_r(1) = nz
  c_r(2) = nz
  c_r(3) = 2.0d0
  c_r(4) = nz
  c_r(5) = 1.0d0
  c_r(6) = 0.5d0
  c_r(7) = -1.0d0
  c_r(8) = 2.0d0
  zca = dcmplx(nz, 0.0d0)
  zbet = 0.5d0
  call zher2k('L', 'N', 2, 2, zca, a, 2, b, 2, zbet, c, 2)
  call begin_test('signed_zeros_lower_n')
  call print_bits('C', c_r, 8)
  call end_test()

  a_r(1) = 1.0d0
  a_r(2) = -1.0d0
  a_r(3) = 0.5d0
  a_r(4) = 0.0d0
  a_r(5) = -1.0d0
  a_r(6) = 0.5d0
  a_r(7) = -1.0d0
  a_r(8) = 0.0d0
  b_r(1) = nz
  b_r(2) = 0.0d0
  b_r(3) = 1.0d0
  b_r(4) = 0.5d0
  b_r(5) = 2.0d0
  b_r(6) = 0.0d0
  b_r(7) = 2.0d0
  b_r(8) = 1.0d0
  c_r(1) = -1.0d0
  c_r(2) = nz
  c_r(3) = 0.5d0
  c_r(4) = 0.0d0
  c_r(5) = 0.5d0
  c_r(6) = 0.5d0
  c_r(7) = 0.0d0
  c_r(8) = 0.0d0
  zca = dcmplx(nz, nz)
  zbet = -1.0d0
  call zher2k('L', 'C', 2, 2, zca, a, 2, b, 2, zbet, c, 2)
  call begin_test('signed_zeros_lower_c')
  call print_bits('C', c_r, 8)
  call end_test()

  a_r(1) = 2.0d0
  a_r(2) = 0.0d0
  a_r(3) = 1.0d0
  a_r(4) = -1.0d0
  a_r(5) = 1.0d0
  a_r(6) = 0.0d0
  a_r(7) = 0.5d0
  a_r(8) = 0.0d0
  b_r(1) = 0.5d0
  b_r(2) = nz
  b_r(3) = -1.0d0
  b_r(4) = nz
  b_r(5) = 0.5d0
  b_r(6) = -1.0d0
  b_r(7) = 1.0d0
  b_r(8) = 2.0d0
  c_r(1) = 2.0d0
  c_r(2) = -1.0d0
  c_r(3) = 0.5d0
  c_r(4) = 0.0d0
  c_r(5) = nz
  c_r(6) = nz
  c_r(7) = 0.0d0
  c_r(8) = 0.0d0
  zca = dcmplx(0.0d0, 0.0d0)
  zbet = 0.5d0
  call zher2k('U', 'C', 2, 2, zca, a, 2, b, 2, zbet, c, 2)
  call begin_test('signed_zeros_upper_c')
  call print_bits('C', c_r, 8)
  call end_test()

  ! Zero-skip cases (ticket 0156): the reference skips the update of column J
  ! when A(J,L) = 0 and B(J,L) = 0 (both parts zero), so an Inf/NaN in A(I,L) or B(I,L)
  ! does not reach C(I,J). Special values are made at run time.
  zero = 0.0d0
  pinf = huge(1.0d0)
  pinf = pinf * 2.0d0
  qnan = pinf - pinf
  nz = -zero

  ! Upper, N: Inf in A(1,1); column 2 is skipped for L=1 (A(2,1) = 0 and B(2,1) = 0); A(2,2) = (0,1) is not zero
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = pinf; a_r(2) = 0.0d0
  a_r(3) = 0.0d0; a_r(4) = 0.0d0
  a_r(5) = 1.0d0; a_r(6) = 2.0d0
  a_r(7) = 1.0d0; a_r(8) = 1.0d0
  a_r(9) = 0.0d0; a_r(10) = 1.0d0
  a_r(11) = 2.0d0; a_r(12) = 0.0d0
  b_r(1) = 1.0d0; b_r(2) = 0.0d0
  b_r(3) = 0.0d0; b_r(4) = 0.0d0
  b_r(5) = 0.0d0; b_r(6) = 1.0d0
  b_r(7) = 1.0d0; b_r(8) = -1.0d0
  b_r(9) = 0.0d0; b_r(10) = 0.0d0
  b_r(11) = 1.0d0; b_r(12) = 1.0d0
  c_r(1) = 0.5d0; c_r(2) = -0.25d0
  c_r(3) = 1.0d0; c_r(4) = -0.5d0
  c_r(5) = 1.5d0; c_r(6) = -0.75d0
  c_r(7) = 2.0d0; c_r(8) = -1.0d0
  c_r(9) = 2.5d0; c_r(10) = -1.25d0
  c_r(11) = 3.0d0; c_r(12) = -1.5d0
  c_r(13) = 3.5d0; c_r(14) = -1.75d0
  c_r(15) = 4.0d0; c_r(16) = -2.0d0
  c_r(17) = 4.5d0; c_r(18) = -2.25d0
  zal = dcmplx(1.0d0, 0.5d0)
  rbe = 1.0d0
  call zher2k('U', 'N', 3, 2, zal, a, 3, b, 3, rbe, c, 3)
  call begin_test('skip_upper_inf')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Lower, N: NaN in A(3,2); column 1 is skipped for L=2 (A(1,2) = 0 and B(1,2) = 0)
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 1.0d0; a_r(2) = 0.0d0
  a_r(3) = 1.0d0; a_r(4) = -1.0d0
  a_r(5) = 2.0d0; a_r(6) = 1.0d0
  a_r(7) = 0.0d0; a_r(8) = 0.0d0
  a_r(9) = 0.5d0; a_r(10) = 0.0d0
  a_r(11) = 1.0d0; a_r(12) = qnan
  b_r(1) = 0.0d0; b_r(2) = 1.0d0
  b_r(3) = 1.0d0; b_r(4) = 0.0d0
  b_r(5) = 1.0d0; b_r(6) = 1.0d0
  b_r(7) = 0.0d0; b_r(8) = 0.0d0
  b_r(9) = 2.0d0; b_r(10) = 0.0d0
  b_r(11) = 0.0d0; b_r(12) = 0.0d0
  c_r(1) = 0.25d0; c_r(2) = 0.5d0
  c_r(3) = 0.5d0; c_r(4) = 1.0d0
  c_r(5) = 0.75d0; c_r(6) = 1.5d0
  c_r(7) = 1.0d0; c_r(8) = 2.0d0
  c_r(9) = 1.25d0; c_r(10) = 2.5d0
  c_r(11) = 1.5d0; c_r(12) = 3.0d0
  c_r(13) = 1.75d0; c_r(14) = 3.5d0
  c_r(15) = 2.0d0; c_r(16) = 4.0d0
  c_r(17) = 2.25d0; c_r(18) = 4.5d0
  zal = dcmplx(0.5d0, -1.0d0)
  rbe = 0.5d0
  call zher2k('L', 'N', 3, 2, zal, a, 3, b, 3, rbe, c, 3)
  call begin_test('skip_lower_nan')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Lower, N: Inf in B(3,1); column 1 is skipped for L=1 (A(1,1) = B(1,1) = 0); A(2,1) = 0 but B(2,1) = (0,1) is not
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 0.0d0; a_r(2) = 0.0d0
  a_r(3) = 1.0d0; a_r(4) = 0.0d0
  a_r(5) = 0.0d0; a_r(6) = 0.0d0
  a_r(7) = 1.0d0; a_r(8) = 1.0d0
  a_r(9) = 2.0d0; a_r(10) = 0.0d0
  a_r(11) = 0.0d0; a_r(12) = 1.0d0
  b_r(1) = 0.0d0; b_r(2) = 0.0d0
  b_r(3) = 0.0d0; b_r(4) = 1.0d0
  b_r(5) = pinf; b_r(6) = 0.0d0
  b_r(7) = 1.0d0; b_r(8) = 0.0d0
  b_r(9) = 0.0d0; b_r(10) = 0.0d0
  b_r(11) = 1.0d0; b_r(12) = 0.0d0
  c_r(1) = 0.5d0; c_r(2) = 0.25d0
  c_r(3) = 1.0d0; c_r(4) = 0.5d0
  c_r(5) = 1.5d0; c_r(6) = 0.75d0
  c_r(7) = 2.0d0; c_r(8) = 1.0d0
  c_r(9) = 2.5d0; c_r(10) = 1.25d0
  c_r(11) = 3.0d0; c_r(12) = 1.5d0
  c_r(13) = 3.5d0; c_r(14) = 1.75d0
  c_r(15) = 4.0d0; c_r(16) = 2.0d0
  c_r(17) = 4.5d0; c_r(18) = 2.25d0
  zal = dcmplx(1.0d0, 0.0d0)
  rbe = 1.0d0
  call zher2k('L', 'N', 3, 2, zal, a, 3, b, 3, rbe, c, 3)
  call begin_test('skip_lower_inf_b')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Signed zeros, upper, N: row 2 of A and B is zero, so column 2 of C keeps its -0 parts
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 1.0d0; a_r(2) = 0.0d0
  a_r(3) = nz; a_r(4) = 0.0d0
  a_r(5) = 2.0d0; a_r(6) = -1.0d0
  a_r(7) = 0.0d0; a_r(8) = 1.0d0
  a_r(9) = 0.0d0; a_r(10) = nz
  a_r(11) = 1.0d0; a_r(12) = 0.0d0
  b_r(1) = 1.0d0; b_r(2) = 1.0d0
  b_r(3) = 0.0d0; b_r(4) = nz
  b_r(5) = 1.0d0; b_r(6) = 0.0d0
  b_r(7) = 2.0d0; b_r(8) = 0.0d0
  b_r(9) = nz; b_r(10) = nz
  b_r(11) = 0.0d0; b_r(12) = -1.0d0
  c_r(1) = nz; c_r(2) = nz
  c_r(3) = nz; c_r(4) = nz
  c_r(5) = nz; c_r(6) = nz
  c_r(7) = nz; c_r(8) = nz
  c_r(9) = nz; c_r(10) = nz
  c_r(11) = nz; c_r(12) = nz
  c_r(13) = nz; c_r(14) = nz
  c_r(15) = nz; c_r(16) = nz
  c_r(17) = nz; c_r(18) = nz
  zal = dcmplx(1.0d0, 0.0d0)
  rbe = 1.0d0
  call zher2k('U', 'N', 3, 2, zal, a, 3, b, 3, rbe, c, 3)
  call begin_test('skip_signed_zero_upper')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Signed zeros, lower, N: row 1 of A and B is zero, so column 1 of C keeps its -0 parts
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 0.0d0; a_r(2) = nz
  a_r(3) = 1.0d0; a_r(4) = 0.0d0
  a_r(5) = 2.0d0; a_r(6) = 1.0d0
  a_r(7) = nz; a_r(8) = 0.0d0
  a_r(9) = 1.0d0; a_r(10) = -1.0d0
  a_r(11) = 0.0d0; a_r(12) = 1.0d0
  b_r(1) = nz; b_r(2) = 0.0d0
  b_r(3) = 0.0d0; b_r(4) = 1.0d0
  b_r(5) = 1.0d0; b_r(6) = 0.0d0
  b_r(7) = 0.0d0; b_r(8) = 0.0d0
  b_r(9) = 1.0d0; b_r(10) = 0.0d0
  b_r(11) = 2.0d0; b_r(12) = 2.0d0
  c_r(1) = nz; c_r(2) = nz
  c_r(3) = nz; c_r(4) = nz
  c_r(5) = nz; c_r(6) = nz
  c_r(7) = nz; c_r(8) = nz
  c_r(9) = nz; c_r(10) = nz
  c_r(11) = nz; c_r(12) = nz
  c_r(13) = nz; c_r(14) = nz
  c_r(15) = nz; c_r(16) = nz
  c_r(17) = nz; c_r(18) = nz
  zal = dcmplx(1.0d0, 0.0d0)
  rbe = 1.0d0
  call zher2k('L', 'N', 3, 2, zal, a, 3, b, 3, rbe, c, 3)
  call begin_test('skip_signed_zero_lower')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Infinite alpha, upper, N: no TEMP is formed for a zero A(J,L) and B(J,L)
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 1.0d0; a_r(2) = 0.0d0
  a_r(3) = 0.0d0; a_r(4) = 0.0d0
  a_r(5) = 2.0d0; a_r(6) = 0.0d0
  b_r(1) = 1.0d0; b_r(2) = 0.0d0
  b_r(3) = 0.0d0; b_r(4) = 0.0d0
  b_r(5) = 1.0d0; b_r(6) = 0.0d0
  c_r(1) = 0.5d0; c_r(2) = 0.5d0
  c_r(3) = 1.0d0; c_r(4) = 1.0d0
  c_r(5) = 1.5d0; c_r(6) = 1.5d0
  c_r(7) = 2.0d0; c_r(8) = 2.0d0
  c_r(9) = 2.5d0; c_r(10) = 2.5d0
  c_r(11) = 3.0d0; c_r(12) = 3.0d0
  c_r(13) = 3.5d0; c_r(14) = 3.5d0
  c_r(15) = 4.0d0; c_r(16) = 4.0d0
  c_r(17) = 4.5d0; c_r(18) = 4.5d0
  zal = dcmplx(pinf, 0.0d0)
  rbe = 1.0d0
  call zher2k('U', 'N', 3, 1, zal, a, 3, b, 3, rbe, c, 3)
  call begin_test('skip_alpha_inf')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Upper, N, beta = 1: column 2 skipped for every L; its diagonal imaginary part is still set to 0
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = pinf; a_r(2) = 0.0d0
  a_r(3) = 0.0d0; a_r(4) = 0.0d0
  a_r(5) = 1.0d0; a_r(6) = 0.0d0
  a_r(7) = 1.0d0; a_r(8) = 0.0d0
  a_r(9) = 0.0d0; a_r(10) = 0.0d0
  a_r(11) = 1.0d0; a_r(12) = 1.0d0
  b_r(1) = 1.0d0; b_r(2) = 0.0d0
  b_r(3) = 0.0d0; b_r(4) = 0.0d0
  b_r(5) = 1.0d0; b_r(6) = 1.0d0
  b_r(7) = 0.0d0; b_r(8) = 1.0d0
  b_r(9) = 0.0d0; b_r(10) = 0.0d0
  b_r(11) = 2.0d0; b_r(12) = 0.0d0
  c_r(1) = 0.5d0; c_r(2) = 0.75d0
  c_r(3) = 1.0d0; c_r(4) = 1.5d0
  c_r(5) = 1.5d0; c_r(6) = 2.25d0
  c_r(7) = 2.0d0; c_r(8) = 3.0d0
  c_r(9) = 2.5d0; c_r(10) = 3.75d0
  c_r(11) = 3.0d0; c_r(12) = 4.5d0
  c_r(13) = 3.5d0; c_r(14) = 5.25d0
  c_r(15) = 4.0d0; c_r(16) = 6.0d0
  c_r(17) = 4.5d0; c_r(18) = 6.75d0
  zal = dcmplx(1.0d0, 0.5d0)
  rbe = 1.0d0
  call zher2k('U', 'N', 3, 2, zal, a, 3, b, 3, rbe, c, 3)
  call begin_test('skip_upper_inf_beta_one')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Lower, N, beta = 0.5: column 2 skipped for every L; its diagonal is BETA*DBLE(C(2,2))
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 1.0d0; a_r(2) = 0.0d0
  a_r(3) = 0.0d0; a_r(4) = 0.0d0
  a_r(5) = pinf; a_r(6) = 0.0d0
  a_r(7) = 1.0d0; a_r(8) = 1.0d0
  a_r(9) = 0.0d0; a_r(10) = 0.0d0
  a_r(11) = 1.0d0; a_r(12) = 0.0d0
  b_r(1) = 1.0d0; b_r(2) = 1.0d0
  b_r(3) = 0.0d0; b_r(4) = 0.0d0
  b_r(5) = 1.0d0; b_r(6) = 0.0d0
  b_r(7) = 2.0d0; b_r(8) = 0.0d0
  b_r(9) = 0.0d0; b_r(10) = 0.0d0
  b_r(11) = 0.0d0; b_r(12) = 1.0d0
  c_r(1) = 0.5d0; c_r(2) = 0.75d0
  c_r(3) = 1.0d0; c_r(4) = 1.5d0
  c_r(5) = 1.5d0; c_r(6) = 2.25d0
  c_r(7) = 2.0d0; c_r(8) = 3.0d0
  c_r(9) = 2.5d0; c_r(10) = 3.75d0
  c_r(11) = 3.0d0; c_r(12) = 4.5d0
  c_r(13) = 3.5d0; c_r(14) = 5.25d0
  c_r(15) = 4.0d0; c_r(16) = 6.0d0
  c_r(17) = 4.5d0; c_r(18) = 6.75d0
  zal = dcmplx(1.0d0, 0.5d0)
  rbe = 0.5d0
  call zher2k('L', 'N', 3, 2, zal, a, 3, b, 3, rbe, c, 3)
  call begin_test('skip_lower_inf_beta_half')
  call print_bits('C', c_r, 18)
  call end_test()

  ! K = 0 with alpha /= 0: the reference still runs its loops. The dot-form
  ! branches (TRANS = 'C') store ALPHA*TEMP1 + DCONJG(ALPHA)*TEMP2 with
  ! TEMP1 = TEMP2 = 0 (plus BETA*C; DBLE of it on the diagonal); the no-transpose
  ! branches scale the triangle by BETA. C holds -0, Inf and NaN in both parts and
  ! both triangles; every alpha in {(Inf,0), (NaN,0), (2.5,-1.5), (-2.5,0.5), (0,Inf)}
  ! x beta in {0, 1, 0.5, -1}.
  zalphas(1) = dcmplx(pinf, zero); zalphas(2) = dcmplx(qnan, zero)
  zalphas(3) = dcmplx(2.5d0, -1.5d0); zalphas(4) = dcmplx(-2.5d0, 0.5d0)
  zalphas(5) = dcmplx(zero, pinf)
  rbetas(1) = zero; rbetas(2) = 1.0d0; rbetas(3) = 0.5d0; rbetas(4) = -1.0d0
  call kzero('U', 'N', 'k_zero_special_upper_n')
  call kzero('L', 'N', 'k_zero_special_lower_n')
  call kzero('U', 'C', 'k_zero_special_upper_c')
  call kzero('L', 'C', 'k_zero_special_lower_c')

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Sizes reach the no-transpose kernel's untiled path (N < 28)
  ! and its 2x2 tiles (N >= 28) with an odd last row or column and a strip
  ! boundary of the K loop (K > 256), and the conjugate-transpose tiles and
  ! their remainders. Data mixes magnitudes 2^-12..2^12 with near-cancelling
  ! +-(1 + k*2^-30). With zmode = 1, A(r,l) and B(r,l) are both zero (which the
  ! reference skips) for every l at row 4 and for every even l at row
  ! mod(7*l, N) + 1, and row and column 4 of C hold (-0, -0); with zmode = 2,
  ! A(3,2) = (Inf, .) and B(min(5,N),1) = (., NaN) (bits add). Inputs are
  ! generated at run time from `seed` (printed as IEEE bits for the small
  ! cases) and the whole C storage is printed as IEEE bits.
  call run_case('refOrder_un_7x5', 'U', 'N', 7, 5, (0.7d0, -0.3d0), 0.5d0, 101, 0)
  call run_case('refOrder_ln_9x4', 'L', 'N', 9, 4, (-1.25d0, 0.5d0), 1.0d0, 138, 0)
  call run_case('refOrder_un_6x5_skip', 'U', 'N', 6, 5, (0.375d0, -1.0d0), 1.0d0, 160, 1)
  call run_case('refOrder_un_29x257', 'U', 'N', 29, 257, (0.375d0, -1.0d0), -0.5d0, 175, 0)
  call run_case('refOrder_ln_30x7', 'L', 'N', 30, 7, (0.7d0, 0.2d0), 0.0d0, 212, 0)
  call run_case('refOrder_ln_29x6', 'L', 'N', 29, 6, (-0.75d0, 0.25d0), 1.0d0, 249, 0)
  call run_case('refOrder_un_30x5_skip', 'U', 'N', 30, 5, (1.5d0, 0.0d0), 1.0d0, 266, 1)
  call run_case('refOrder_ln_31x9_skip', 'L', 'N', 31, 9, (0.0d0, 0.625d0), 0.5d0, 286, 1)
  call run_case('refOrder_un_5x3_beta0', 'U', 'N', 5, 3, (0.7d0, -0.3d0), 0.0d0, 471, 0)
  call run_case('refOrder_ln_6x4_beta0', 'L', 'N', 6, 4, (-1.25d0, 0.5d0), 0.0d0, 508, 0)
  call run_case('refOrder_un_29x4_nonfinite', 'U', 'N', 29, 4, (0.7d0, -0.3d0), 0.5d0, 545, 2)
  call run_case('refOrder_ln_28x3_nonfinite', 'L', 'N', 28, 3, (-1.25d0, 0.5d0), 1.0d0, 582, 3)
  call run_case('refOrder_un_28x2_alpha_inf', 'U', 'N', 28, 2, dcmplx(pinf, 0.0d0), 1.0d0, 619, 1)
  call run_case('refOrder_ln_29x3_alpha_nan', 'L', 'N', 29, 3, dcmplx(0.5d0, qnan), 0.5d0, 656, 1)
  call run_case('refOrder_uc_7x9', 'U', 'C', 7, 9, (0.7d0, -0.3d0), 0.5d0, 323, 0)
  call run_case('refOrder_lc_10x17', 'L', 'C', 10, 17, (-1.25d0, 0.5d0), 0.0d0, 360, 0)
  call run_case('refOrder_uc_29x33', 'U', 'C', 29, 33, (0.375d0, -1.0d0), 1.0d0, 397, 0)
  call run_case('refOrder_lc_9x300', 'L', 'C', 9, 300, (0.0d0, 0.625d0), -1.0d0, 434, 0)

contains

  ! Fills an array from `seed`: magnitudes 2^-12..2^12 mixed with
  ! near-cancelling +-(1 + k*2^-30).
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

  ! Fills A, B (lda = rows + 1) and C (ldc = N + 1) from `seed` in that
  ! order, two doubles per complex element, applies zmode (no-transpose only),
  ! runs ZHER2K and prints the result. The inputs are printed too when A has
  ! at most 400 elements.
  subroutine run_case(name, uplo, trans, n, k, alpha, beta, seed0, zmode)
    character(*), intent(in) :: name
    character, intent(in) :: uplo, trans
    integer, intent(in) :: n, k, seed0, zmode
    complex*16, intent(in) :: alpha
    double precision, intent(in) :: beta
    double precision, allocatable :: ar(:), br(:), cr(:)
    complex*16, allocatable :: aa(:), bb(:), cc(:)
    integer :: nra, ka, lda, ldc, m, l, r, p, seed
    seed = seed0
    if (trans == 'N') then
      nra = n
      ka = k
    else
      nra = k
      ka = n
    end if
    lda = nra + 1
    ldc = n + 1
    allocate(ar(2 * lda * ka), br(2 * lda * ka), cr(2 * ldc * n))
    allocate(aa(lda * ka), bb(lda * ka), cc(ldc * n))
    call fill(ar, 2 * lda * ka, seed)
    call fill(br, 2 * lda * ka, seed)
    call fill(cr, 2 * ldc * n, seed)
    if (iand(zmode, 1) /= 0) then
      do l = 1, k
        do m = 1, 2
          if (m == 1) then
            r = 4
          else
            if (mod(l, 2) /= 0) cycle
            r = mod(7 * l, n) + 1
          end if
          p = 2 * (r + (l - 1) * lda)
          ar(p - 1) = -0.0d0
          ar(p) = 0.0d0
          br(p - 1) = 0.0d0
          br(p) = -0.0d0
        end do
      end do
      do m = 1, n
        p = 2 * (m + 3 * ldc)
        cr(p - 1) = -0.0d0
        cr(p) = -0.0d0
        p = 2 * (4 + (m - 1) * ldc)
        cr(p - 1) = -0.0d0
        cr(p) = -0.0d0
      end do
    end if
    if (iand(zmode, 2) /= 0) then
      p = 2 * (3 + lda)
      ar(p - 1) = pinf
      p = 2 * min(5, n)
      br(p) = qnan
    end if
    do m = 1, lda * ka
      aa(m) = dcmplx(ar(2 * m - 1), ar(2 * m))
      bb(m) = dcmplx(br(2 * m - 1), br(2 * m))
    end do
    do m = 1, ldc * n
      cc(m) = dcmplx(cr(2 * m - 1), cr(2 * m))
    end do
    call begin_test(name)
    call print_char('uplo', uplo)
    call print_char('trans', trans)
    call print_int('N', n)
    call print_int('K', k)
    call print_int('lda', lda)
    call print_int('ldc', ldc)
    call print_int('seed', seed0)
    call print_int('zmode', zmode)
    call print_bits('alpha', (/ dble(alpha), dimag(alpha) /), 2)
    call print_bits('beta', (/ beta /), 1)
    if (lda * ka <= 400) then
      call print_bits('A', ar, 2 * lda * ka)
      call print_bits('B', br, 2 * lda * ka)
      call print_bits('C0', cr, 2 * ldc * n)
    end if
    call zher2k(uplo, trans, n, k, alpha, aa, lda, bb, lda, beta, cc, ldc)
    do m = 1, ldc * n
      cr(2 * m - 1) = dble(cc(m))
      cr(2 * m) = dimag(cc(m))
    end do
    call print_bits('C', cr, 2 * ldc * n)
    call end_test()
    deallocate(ar, br, cr, aa, bb, cc)
  end subroutine

  subroutine kzero(uplo, trans, name)
    character, intent(in) :: uplo, trans
    character(*), intent(in) :: name
    integer :: ia, ib, m
    do ia = 1, 5
      do ib = 1, 4
        c(1) = dcmplx(nz, pinf); c(2) = dcmplx(pinf, nz); c(3) = dcmplx(qnan, pinf)
        c(4) = dcmplx(qnan, 3.0d0); c(5) = dcmplx(pinf, qnan); c(6) = dcmplx(nz, qnan)
        c(7) = dcmplx(3.0d0, nz); c(8) = dcmplx(nz, 0.5d0); c(9) = dcmplx(0.5d0, nz)
        call zher2k(uplo, trans, 3, 0, zalphas(ia), a, 3, b, 3, rbetas(ib), c, 3)
        do m = 1, 18
          out(m + 18*((ib-1) + 4*(ia-1))) = c_r(m)
        end do
      end do
    end do
    call begin_test(name)
    call print_bits('C', out, 360)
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
