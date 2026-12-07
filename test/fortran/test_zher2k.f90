program test_zher2k
  use test_utils
  implicit none
  double precision :: nz, zalp, zbet
  complex*16 :: zca, zcb
  complex*16 :: a(100), b(100), c(100)
  double precision :: a_r(200), b_r(200), c_r(200)
  equivalence (a, a_r)
  equivalence (b, b_r)
  equivalence (c, c_r)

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

contains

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
