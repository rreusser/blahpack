program test_zgemm
  use test_utils
  implicit none
  complex*16 :: a(4,4), b(4,4), c(4,4), alpha, beta
  double precision :: c_r(32)
  equivalence (c, c_r)
  integer :: m, n, k, lda, ldb, ldc
  double precision :: pinf, dnan, nz
  integer :: it
  character(1) :: tas(5), tbs(5)

  lda = 4
  ldb = 4
  ldc = 4

  ! Test 1: basic N,N — C := alpha*A*B + beta*C
  ! A = [ (1,1) (3,0) ]   B = [ (1,0) (0,1) ]
  !     [ (2,0) (4,1) ]       [ (0,-1) (1,0) ]
  ! alpha = (1,0), beta = (0,0)
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 0.0d0)
  a(1,2) = (3.0d0, 0.0d0)
  a(2,2) = (4.0d0, 1.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, -1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('N', 'N', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_basic_nn')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 2: trans='C' on A — C := alpha*A^H*B + beta*C
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 2.0d0)
  a(1,2) = (3.0d0, 3.0d0)
  a(2,2) = (4.0d0, 4.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (1.0d0, 1.0d0)
  b(2,2) = (2.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('C', 'N', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_conjA')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 3: alpha and beta scaling
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (2.0d0, 1.0d0)
  b(2,1) = (0.0d0, 0.0d0)
  b(1,2) = (0.0d0, 0.0d0)
  b(2,2) = (3.0d0, 2.0d0)
  c(1,1) = (1.0d0, 1.0d0)
  c(2,1) = (0.0d0, 0.0d0)
  c(1,2) = (0.0d0, 0.0d0)
  c(2,2) = (1.0d0, 1.0d0)
  alpha = (2.0d0, 1.0d0)
  beta = (1.0d0, -1.0d0)
  call zgemm('N', 'N', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_alpha_beta')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 4: M=0 quick return
  c = (0.0d0, 0.0d0)
  c(1,1) = (99.0d0, 88.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (1.0d0, 0.0d0)
  call zgemm('N', 'N', 0, 2, 2, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_m_zero')
  call print_cmatrix('c', c_r, ldc, 1, 1)
  call end_test()

  ! Test 5: trans='T' on B — C := alpha*A*B^T + beta*C
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 0.0d0)
  a(1,2) = (0.0d0, 1.0d0)
  a(2,2) = (1.0d0, -1.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 0.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('N', 'T', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_transB')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 6: trans='C' on B — C := alpha*A*B^H + beta*C
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 1.0d0)
  a(1,2) = (2.0d0, 0.0d0)
  a(2,2) = (0.0d0, 2.0d0)
  b(1,1) = (1.0d0, 1.0d0)
  b(2,1) = (2.0d0, 2.0d0)
  b(1,2) = (3.0d0, 3.0d0)
  b(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('N', 'C', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_conjB')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 7: transA='T', transB='N' — C := alpha*A^T*B + beta*C
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 2.0d0)
  a(1,2) = (3.0d0, 3.0d0)
  a(2,2) = (4.0d0, 4.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (1.0d0, 1.0d0)
  b(2,2) = (2.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('T', 'N', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_transA_N')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 8: alpha=(0,0) with beta=(0,0) — C should be zeroed
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  c(1,1) = (5.0d0, 3.0d0)
  c(2,1) = (7.0d0, 2.0d0)
  c(1,2) = (1.0d0, 1.0d0)
  c(2,2) = (9.0d0, 4.0d0)
  alpha = (0.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('N', 'N', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_alpha_zero_beta_zero')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 9: alpha=(0,0) with non-trivial beta — C := beta*C
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  c(1,1) = (2.0d0, 1.0d0)
  c(2,1) = (3.0d0, 2.0d0)
  c(1,2) = (4.0d0, 3.0d0)
  c(2,2) = (5.0d0, 4.0d0)
  alpha = (0.0d0, 0.0d0)
  beta = (2.0d0, 1.0d0)
  call zgemm('N', 'N', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_alpha_zero_beta_scale')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 10: transA='C', transB='C' — C := alpha*A^H*B^H + beta*C
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 2.0d0)
  a(1,2) = (3.0d0, 3.0d0)
  a(2,2) = (4.0d0, 4.0d0)
  b(1,1) = (1.0d0, 1.0d0)
  b(2,1) = (2.0d0, 2.0d0)
  b(1,2) = (3.0d0, 3.0d0)
  b(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('C', 'C', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_conjA_conjB')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 11: transA='T', transB='T' — C := alpha*A^T*B^T + beta*C
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 0.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (2.0d0, 1.0d0)
  b(2,2) = (1.0d0, -1.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('T', 'T', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_transA_transB')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 12: transA='T', transB='C' — C := alpha*A^T*B^H + beta*C
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 0.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 1.0d0)
  b(2,1) = (2.0d0, 2.0d0)
  b(1,2) = (3.0d0, 3.0d0)
  b(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('T', 'C', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_transA_conjB')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 13: transA='C', transB='T' — C := alpha*A^H*B^T + beta*C
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 1.0d0)
  a(2,1) = (2.0d0, 2.0d0)
  a(1,2) = (3.0d0, 3.0d0)
  a(2,2) = (4.0d0, 4.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (2.0d0, 1.0d0)
  b(2,2) = (1.0d0, -1.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.0d0, 0.0d0)
  call zgemm('C', 'T', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_conjA_transB')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 14: K=0 — should just scale C by beta
  m = 2
  n = 2
  k = 0
  c = (0.0d0, 0.0d0)
  c(1,1) = (1.0d0, 2.0d0)
  c(2,1) = (3.0d0, 4.0d0)
  c(1,2) = (5.0d0, 6.0d0)
  c(2,2) = (7.0d0, 8.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (2.0d0, 0.0d0)
  call zgemm('N', 'N', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_k_zero')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 15: transA='N', transB='T', with non-trivial beta
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 0.0d0)
  b(1,2) = (0.0d0, 0.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  c(1,1) = (1.0d0, 1.0d0)
  c(2,1) = (2.0d0, 2.0d0)
  c(1,2) = (3.0d0, 3.0d0)
  c(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (2.0d0, 1.0d0)
  call zgemm('N', 'T', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_NT_beta_scale')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 16: transA='C', transB='C', with non-zero beta
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 0.0d0)
  b(1,2) = (0.0d0, 0.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  c(1,1) = (1.0d0, 1.0d0)
  c(2,1) = (2.0d0, 2.0d0)
  c(1,2) = (3.0d0, 3.0d0)
  c(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.5d0, 0.5d0)
  call zgemm('C', 'C', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_CC_beta_nonzero')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 17: transA='N', transB='C' with non-trivial beta
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 1.0d0)
  b(2,1) = (2.0d0, 2.0d0)
  b(1,2) = (3.0d0, 3.0d0)
  b(2,2) = (4.0d0, 4.0d0)
  c(1,1) = (1.0d0, 0.0d0)
  c(2,1) = (0.0d0, 0.0d0)
  c(1,2) = (0.0d0, 0.0d0)
  c(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (2.0d0, 0.0d0)
  call zgemm('N', 'C', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_NC_beta_scale')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 18: transA='T', transB='N' with non-zero beta
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (1.0d0, 1.0d0)
  b(2,2) = (2.0d0, 0.0d0)
  c(1,1) = (1.0d0, 1.0d0)
  c(2,1) = (2.0d0, 2.0d0)
  c(1,2) = (3.0d0, 3.0d0)
  c(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (1.0d0, 1.0d0)
  call zgemm('T', 'N', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_TN_beta_nonzero')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 19: transA='C', transB='N' with non-zero beta
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (1.0d0, 1.0d0)
  b(2,2) = (2.0d0, 0.0d0)
  c(1,1) = (1.0d0, 1.0d0)
  c(2,1) = (2.0d0, 2.0d0)
  c(1,2) = (3.0d0, 3.0d0)
  c(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (1.0d0, 1.0d0)
  call zgemm('C', 'N', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_CN_beta_nonzero')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 20: transA='C', transB='T' with non-zero beta
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (2.0d0, 1.0d0)
  b(2,2) = (1.0d0, -1.0d0)
  c(1,1) = (1.0d0, 1.0d0)
  c(2,1) = (2.0d0, 2.0d0)
  c(1,2) = (3.0d0, 3.0d0)
  c(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.5d0, 0.0d0)
  call zgemm('C', 'T', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_CT_beta_nonzero')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 21: transA='T', transB='C' with non-zero beta
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 1.0d0)
  b(2,1) = (2.0d0, 2.0d0)
  b(1,2) = (3.0d0, 3.0d0)
  b(2,2) = (4.0d0, 4.0d0)
  c(1,1) = (1.0d0, 1.0d0)
  c(2,1) = (2.0d0, 2.0d0)
  c(1,2) = (3.0d0, 3.0d0)
  c(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.5d0, 0.0d0)
  call zgemm('T', 'C', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_TC_beta_nonzero')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Test 22: transA='T', transB='T' with non-zero beta
  m = 2
  n = 2
  k = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  c = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(2,1) = (0.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (2.0d0, 1.0d0)
  b(2,2) = (1.0d0, -1.0d0)
  c(1,1) = (1.0d0, 1.0d0)
  c(2,1) = (2.0d0, 2.0d0)
  c(1,2) = (3.0d0, 3.0d0)
  c(2,2) = (4.0d0, 4.0d0)
  alpha = (1.0d0, 0.0d0)
  beta = (0.5d0, 0.0d0)
  call zgemm('T', 'T', m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
  call begin_test('zgemm_TT_beta_nonzero')
  call print_cmatrix('c', c_r, ldc, m, n)
  call end_test()

  ! Tests (ticket 0158): K = 0 and beta = (1,0) is the reference quick return
  ! (zgemm.f line 276), so C stays untouched even where alpha*0 + 1*C would
  ! not be C: (Inf, 2) would become (Inf, NaN), -0 would become +0.
  pinf = huge(1.0d0)
  pinf = pinf*2.0d0
  dnan = pinf - pinf
  nz = 0.0d0
  nz = -nz
  tas = (/ 'N', 'N', 'T', 'C', 'C' /)
  tbs = (/ 'N', 'C', 'N', 'T', 'C' /)
  do it = 1, 5
    m = 2
    n = 2
    k = 0
    a = (0.0d0, 0.0d0)
    b = (0.0d0, 0.0d0)
    c = (0.0d0, 0.0d0)
    c(1,1) = dcmplx(pinf, 2.0d0)
    c(2,1) = dcmplx(nz, nz)
    c(1,2) = dcmplx(dnan, 3.0d0)
    c(2,2) = dcmplx(-pinf, nz)
    alpha = (0.5d0, 0.25d0)
    beta = (1.0d0, 0.0d0)
    call zgemm(tas(it), tbs(it), m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    call begin_test('zgemm_k_zero_beta_one_' // tas(it) // tbs(it))
    call print_cbits('c', c_r, ldc, m, n)
    call end_test()
  end do

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Every TRANSA/TRANSB pair; sizes reach the 2x2 tile, the
  ! odd edge row and edge column, and (op(A) = A) a K-strip boundary
  ! (K > 1024). BETA is general, zero and one. Data mixes magnitudes
  ! 2^-12..2^12 with near-cancelling +-(1 + k*2^-30). Inputs are generated at
  ! run time from `seed` (printed as IEEE bits for the small cases) and the
  ! result is printed as IEEE bits.
  call run_case('refOrder_nn_7x5x6', 'N', 'N', 7, 5, 6, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 101)
  call run_case('refOrder_nn_6x6x9_beta0', 'N', 'N', 6, 6, 9, (-1.25d0, 0.5d0), (0.0d0, 0.0d0), 138)
  call run_case('refOrder_nn_5x7x4_beta1', 'N', 'N', 5, 7, 4, (0.375d0, -1.0d0), (1.0d0, 0.0d0), 175)
  call run_case('refOrder_nt_7x5x6', 'N', 'T', 7, 5, 6, (0.7d0, -0.3d0), (0.5d0, 0.5d0), 212)
  call run_case('refOrder_nc_5x7x9', 'N', 'C', 5, 7, 9, (-0.75d0, 0.25d0), (2.0d0, 1.0d0), 249)
  call run_case('refOrder_nn_3x3x2050', 'N', 'N', 3, 3, 2050, (0.7d0, 0.2d0), (-0.5d0, 0.0d0), 266)
  call run_case('refOrder_nc_5x4x1100_beta1', 'N', 'C', 5, 4, 1100, (1.5d0, -0.5d0), (1.0d0, 0.0d0), 286)
  call run_case('refOrder_nt_4x5x1030_beta0', 'N', 'T', 4, 5, 1030, (0.3d0, 0.9d0), (0.0d0, 0.0d0), 303)
  call run_case('refOrder_tn_7x5x6', 'T', 'N', 7, 5, 6, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 323)
  call run_case('refOrder_tt_5x7x9', 'T', 'T', 5, 7, 9, (-1.25d0, 0.5d0), (0.5d0, 0.5d0), 360)
  call run_case('refOrder_tc_6x5x8_beta0', 'T', 'C', 6, 5, 8, (0.375d0, -1.0d0), (0.0d0, 0.0d0), 397)
  call run_case('refOrder_cn_7x6x5', 'C', 'N', 7, 6, 5, (0.7d0, -0.3d0), (2.0d0, 1.0d0), 434)
  call run_case('refOrder_ct_5x5x7', 'C', 'T', 5, 5, 7, (-0.75d0, 0.25d0), (-0.5d0, 0.0d0), 471)
  call run_case('refOrder_cc_7x7x9', 'C', 'C', 7, 7, 9, (1.5d0, -0.5d0), (0.3d0, -0.1d0), 508)
  call run_case('refOrder_nn_17x13x33', 'N', 'N', 17, 13, 33, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 545)
  call run_case('refOrder_cn_13x17x33', 'C', 'N', 13, 17, 33, (0.7d0, 0.2d0), (0.3d0, -0.1d0), 582)

contains

  subroutine fill(arr, nn, seed)
    integer, intent(in) :: nn
    double precision, intent(out) :: arr(nn)
    integer, intent(inout) :: seed
    integer :: q, e
    double precision :: u
    do q = 1, nn
      seed = int(mod(int(seed, 8) * 16807_8, 2147483647_8))
      u = dble(seed) / 2147483647.0d0
      select case (mod(seed / 3, 4))
      case (0)
        e = mod(seed / 7, 25) - 12
        arr(q) = (u - 0.5d0) * 2.0d0**e
      case (1)
        arr(q) = 1.0d0 + dble(mod(seed, 97)) * 2.0d0**(-30)
      case (2)
        arr(q) = -(1.0d0 + dble(mod(seed, 89)) * 2.0d0**(-30))
      case default
        arr(q) = u - 0.5d0
      end select
    end do
  end subroutine

  ! Fills A (column-major, lda = rows + 1), B (ldb = rows + 1) and C
  ! (ldc = M + 1) from `seed` in that order, two doubles per complex element,
  ! runs ZGEMM and prints the M x N result. The inputs are printed too when
  ! A and B have at most 400 elements each.
  subroutine run_case(name, ta, tb, mm, nn, kk, al, be, seed0)
    character(*), intent(in) :: name
    character, intent(in) :: ta, tb
    integer, intent(in) :: mm, nn, kk, seed0
    complex*16, intent(in) :: al, be
    double precision, allocatable :: ar(:), br(:), cr(:), out(:)
    complex*16, allocatable :: aa(:), bb(:), cc(:)
    integer :: ra, ca, rb, cb, la, lb, lc, q, i, j, seed
    seed = seed0
    if (ta == 'N') then
      ra = mm
      ca = kk
    else
      ra = kk
      ca = mm
    end if
    if (tb == 'N') then
      rb = kk
      cb = nn
    else
      rb = nn
      cb = kk
    end if
    la = ra + 1
    lb = rb + 1
    lc = mm + 1
    allocate(ar(2 * la * ca), br(2 * lb * cb), cr(2 * lc * nn), out(2 * mm * nn))
    allocate(aa(la * ca), bb(lb * cb), cc(lc * nn))
    call fill(ar, 2 * la * ca, seed)
    call fill(br, 2 * lb * cb, seed)
    call fill(cr, 2 * lc * nn, seed)
    do q = 1, la * ca
      aa(q) = dcmplx(ar(2 * q - 1), ar(2 * q))
    end do
    do q = 1, lb * cb
      bb(q) = dcmplx(br(2 * q - 1), br(2 * q))
    end do
    do q = 1, lc * nn
      cc(q) = dcmplx(cr(2 * q - 1), cr(2 * q))
    end do
    call begin_test(name)
    call print_char('transa', ta)
    call print_char('transb', tb)
    call print_int('M', mm)
    call print_int('N', nn)
    call print_int('K', kk)
    call print_int('lda', la)
    call print_int('ldb', lb)
    call print_int('ldc', lc)
    call print_int('seed', seed0)
    call print_bits('alpha', (/ dble(al), dimag(al) /), 2)
    call print_bits('beta', (/ dble(be), dimag(be) /), 2)
    if (la * ca <= 400 .and. lb * cb <= 400) then
      call print_bits('A', ar, 2 * la * ca)
      call print_bits('B', br, 2 * lb * cb)
      call print_bits('C0', cr, 2 * lc * nn)
    end if
    call zgemm(ta, tb, mm, nn, kk, al, aa, la, bb, lb, be, cc, lc)
    do j = 1, nn
      do i = 1, mm
        q = i + (j - 1) * lc
        out(2 * (i + (j - 1) * mm) - 1) = dble(cc(q))
        out(2 * (i + (j - 1) * mm)) = dimag(cc(q))
      end do
    end do
    call print_bits('C', out, 2 * mm * nn)
    call end_test()
    deallocate(ar, br, cr, out, aa, bb, cc)
  end subroutine

  subroutine print_bits(name, arr, nn)
    character(*), intent(in) :: name
    integer, intent(in) :: nn
    double precision, intent(in) :: arr(nn)
    integer(8) :: bits
    integer :: q
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do q = 1, nn
      if (q > 1) write(*, '(A)', advance='no') ','
      bits = transfer(arr(q), bits)
      write(*, '(A,Z16.16,A)', advance='no') '"', bits, '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine
  subroutine print_cbits(name, arr, lda_val, m_val, n_val)
    character(*), intent(in) :: name
    integer, intent(in) :: lda_val, m_val, n_val
    double precision, intent(in) :: arr(2*lda_val, *)
    integer(8) :: bits
    integer :: i, j, p
    logical :: first
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    first = .true.
    do j = 1, n_val
      do i = 1, m_val
        do p = 1, 2
          if (.not. first) write(*, '(A)', advance='no') ','
          first = .false.
          bits = transfer(arr(2*(i-1)+p, j), bits)
          write(*, '(A,Z16.16,A)', advance='no') '"', bits, '"'
        end do
      end do
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

  subroutine print_cmatrix(name, arr, lda_val, m_val, n_val)
    character(*), intent(in) :: name
    integer, intent(in) :: lda_val, m_val, n_val
    double precision, intent(in) :: arr(2*lda_val, *)
    integer :: i, j
    logical :: first
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    first = .true.
    do j = 1, n_val
      do i = 1, m_val
        if (.not. first) write(*, '(A)', advance='no') ','
        first = .false.
        write(*, '(ES25.17E3)', advance='no') arr(2*(i-1)+1, j)
        write(*, '(A)', advance='no') ','
        write(*, '(ES25.17E3)', advance='no') arr(2*(i-1)+2, j)
      end do
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

end program
