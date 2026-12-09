program test_zposvx
  use test_utils
  implicit none
  ! Signed-zero case (ticket 0152)
  complex*16 :: sz_a(9), sz_af(9), sz_b(6), sz_x(6), sz_z(6), sz_work(20)
  double precision :: sz_br(12), sz_xr(12), sz_r(3), sz_c(3), sz_ferr(2), sz_berr(2)
  double precision :: sz_rwork(20), sz_rcond, sz_nz
  equivalence (sz_b, sz_br)
  equivalence (sz_x, sz_xr)
  character :: sz_eq
  integer :: sz_ipiv(3), sz_k, sz_info
  integer, parameter :: MAXN = 10
  complex*16 :: a(MAXN*MAXN), af(MAXN*MAXN), b(MAXN*MAXN), x(MAXN*MAXN)
  complex*16 :: work(2*MAXN)
  double precision :: a_r(2*MAXN*MAXN), x_r(2*MAXN*MAXN), b_r(2*MAXN*MAXN)
  double precision :: af_r(2*MAXN*MAXN)
  equivalence (af, af_r)
  equivalence (a, a_r)
  equivalence (x, x_r)
  equivalence (b, b_r)
  double precision :: s(MAXN), ferr(MAXN), berr(MAXN), rwork(MAXN)
  double precision :: rcond
  integer :: info, n, nrhs
  character :: fact, uplo, equed

  ! ============================================================
  ! Test 1: FACT='N', UPLO='U', 3x3 HPD, 1 RHS
  ! A = [[4, 1+i, 0], [1-i, 3, 1], [0, 1, 2]]
  ! ============================================================
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)
  b(1) = (5.0d0, 1.0d0); b(2) = (5.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zposvx('N', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_N_upper')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! ============================================================
  ! Test 2: FACT='N', UPLO='L', same system
  ! ============================================================
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)
  b(1) = (5.0d0, 1.0d0); b(2) = (5.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zposvx('N', 'L', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_N_lower')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! ============================================================
  ! Test 3: FACT='E', equilibrate (poorly scaled HPD)
  ! A = [[100, 1+i, 0.1], [1-i, 1, 0.05+0.05i], [0.1, 0.05-0.05i, 0.01]]
  ! ============================================================
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (100.0d0, 0.0d0);    a(4) = (1.0d0, 1.0d0);       a(7) = (0.1d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0);     a(5) = (1.0d0, 0.0d0);       a(8) = (0.05d0, 0.05d0)
  a(3) = (0.1d0, 0.0d0);      a(6) = (0.05d0, -0.05d0);    a(9) = (0.01d0, 0.0d0)
  ! b = A * [1+0i, 1+0i, 1+0i]
  b(1) = (101.1d0, 1.0d0); b(2) = (1.05d0, -0.95d0); b(3) = (0.16d0, -0.05d0)
  equed = 'N'
  call zposvx('E', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_E')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call print_array('s', s, n)
  call end_test()

  ! ============================================================
  ! Test 4: FACT='F', pre-factored matrix
  ! First factor with FACT='N', then use FACT='F'
  ! ============================================================
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)
  b(1) = (5.0d0, 1.0d0); b(2) = (5.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zposvx('N', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  ! Now re-solve with different RHS using FACT='F'
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)
  b(1) = (1.0d0, 0.0d0); b(2) = (2.0d0, 1.0d0); b(3) = (3.0d0, 0.0d0)
  call zposvx('F', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_F')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! ============================================================
  ! Test 5: Not positive definite (info > 0)
  ! ============================================================
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 0.0d0);  a(4) = (2.0d0, 0.0d0);  a(7) = (3.0d0, 0.0d0)
  a(2) = (2.0d0, 0.0d0);  a(5) = (-1.0d0, 0.0d0); a(8) = (4.0d0, 0.0d0)
  a(3) = (3.0d0, 0.0d0);  a(6) = (4.0d0, 0.0d0);  a(9) = (5.0d0, 0.0d0)
  b(1) = (1.0d0, 0.0d0); b(2) = (2.0d0, 0.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zposvx('N', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('not_posdef')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call end_test()

  ! ============================================================
  ! Test 6: N=0 (quick return)
  ! ============================================================
  equed = 'N'
  call zposvx('N', 'U', 0, 1, a, 1, af, 1, equed, s, b, 1, x, 1, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call end_test()

  ! ============================================================
  ! Test 7: Multiple RHS (nrhs=2)
  ! ============================================================
  n = 3
  nrhs = 2
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)
  b(1) = (5.0d0, 1.0d0); b(2) = (5.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  b(4) = (1.0d0, 0.0d0); b(5) = (2.0d0, 1.0d0);  b(6) = (3.0d0, 0.0d0)
  equed = 'N'
  call zposvx('N', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('multi_rhs')
  call print_array('x', x_r, 2*n*nrhs)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call print_int('info', info)
  call end_test()

  ! ============================================================
  ! Test 8: FACT='E' with UPLO='L'
  ! ============================================================
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (100.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);       a(7) = (0.1d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0);   a(5) = (1.0d0, 0.0d0);       a(8) = (0.05d0, 0.05d0)
  a(3) = (0.1d0, 0.0d0);    a(6) = (0.05d0, -0.05d0);    a(9) = (0.01d0, 0.0d0)
  b(1) = (101.1d0, 1.0d0); b(2) = (1.05d0, -0.95d0); b(3) = (0.16d0, -0.05d0)
  equed = 'N'
  call zposvx('E', 'L', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_E_lower')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! FACT='F' with EQUED='Y': factor and scale with FACT='E' first, then
  ! solve with the saved A (now diag(S)*A*diag(S)), AF and S. SCOND is
  ! computed from S, and FERR is divided by it.
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (100.0d0, 0.0d0);    a(4) = (1.0d0, 1.0d0);       a(7) = (0.1d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0);     a(5) = (1.0d0, 0.0d0);       a(8) = (0.05d0, 0.05d0)
  a(3) = (0.1d0, 0.0d0);      a(6) = (0.05d0, -0.05d0);    a(9) = (0.01d0, 0.0d0)
  b(1) = (101.1d0, 1.0d0); b(2) = (1.05d0, -0.95d0); b(3) = (0.16d0, -0.05d0)
  equed = 'N'
  call zposvx('E', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  b(1) = (1.0d0, 2.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.5d0)
  call zposvx('F', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_F_equed_Y')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call print_int('info', info)
  call print_char('equed', equed)
  call print_array('s', s, n)
  call end_test()

  ! ============================================================
  ! bad_scale (ticket 0165): FACT='F', EQUED='Y' with a scale factor
  ! that is not positive. The reference returns INFO = -10 before
  ! touching anything; X, FERR, BERR, RCOND keep their sentinels.
  ! ============================================================
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)
  b(1) = (5.0d0, 1.0d0); b(2) = (5.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zposvx('N', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  b(1) = (5.0d0, 1.0d0); b(2) = (5.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  x = (-7.0d0, -7.0d0)
  ferr = -7.0d0; berr = -7.0d0; rcond = -7.0d0
  s(1) = 1.0d0; s(2) = 0.0d0; s(3) = 1.0d0
  equed = 'Y'
  call zposvx('F', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('bad_scale_zero')
  call print_int('info', info)
  call print_char('equed', equed)
  call print_scalar('rcond', rcond)
  call print_array('x', x_r, 2*n)
  call print_array('b', b_r, 2*n)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call end_test()

  x = (-7.0d0, -7.0d0)
  ferr = -7.0d0; berr = -7.0d0; rcond = -7.0d0
  s(1) = 1.0d0; s(2) = 2.0d0; s(3) = -0.5d0
  equed = 'Y'
  call zposvx('F', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('bad_scale_neg')
  call print_int('info', info)
  call print_char('equed', equed)
  call print_scalar('rcond', rcond)
  call print_array('x', x_r, 2*n)
  call print_array('b', b_r, 2*n)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call end_test()

  ! ============================================================
  ! nrhs_zero (ticket 0039): no quick return; still factors and
  ! computes RCOND.
  ! ============================================================
  n = 3
  nrhs = 0
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)
  af = (0.0d0, 0.0d0)
  rcond = -7.0d0
  equed = 'N'
  call zposvx('N', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('nrhs_zero')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_char('equed', equed)
  call print_array('af', af_r, 2*n*n)
  call end_test()

  n = 3
  nrhs = 0
  a = (0.0d0, 0.0d0)
  a(1) = (100.0d0, 0.0d0);    a(4) = (1.0d0, 1.0d0);       a(7) = (0.1d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0);     a(5) = (1.0d0, 0.0d0);       a(8) = (0.05d0, 0.05d0)
  a(3) = (0.1d0, 0.0d0);      a(6) = (0.05d0, -0.05d0);    a(9) = (0.01d0, 0.0d0)
  af = (0.0d0, 0.0d0)
  rcond = -7.0d0
  equed = 'N'
  call zposvx('E', 'U', n, nrhs, a, n, af, n, equed, s, b, n, x, n, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('nrhs_zero_fact_e')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_char('equed', equed)
  call print_array('s', s, n)
  call print_array('a', a_r, 2*n*n)
  call print_array('af', af_r, 2*n*n)
  call end_test()

  ! ============================================================
  ! n_zero_nrhs2 (ticket 0039): N = 0 sets RCOND = 1 and zeroes
  ! FERR/BERR for each right-hand side.
  ! ============================================================
  ferr = -7.0d0; berr = -7.0d0; rcond = -7.0d0
  equed = 'N'
  call zposvx('N', 'U', 0, 2, a, 1, af, 1, equed, s, b, 1, x, 1, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('n_zero_nrhs2')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 2)
  call print_array('berr', berr, 2)
  call end_test()

  ! Signed zeros (ticket 0152): gfortran forms S(I)*B(I,J) and S(I)*X(I,J)
  ! with a real S(I) as complex products ( S(I), +0 )*B(I,J). A = I with the
  ! factor -I, already equilibrated and factored (FACT = 'F'), so the solve
  ! leaves signed zeros in X and refinement makes no correction. Inputs are set at
  ! run time and outputs printed as IEEE bit patterns.
  sz_nz = -0.0d0
  sz_z(1) = dcmplx(1.0d0, sz_nz)
  sz_z(2) = dcmplx(sz_nz, -1.0d0)
  sz_z(3) = dcmplx(sz_nz, 1.0d0)
  sz_z(4) = dcmplx(-1.0d0, sz_nz)
  sz_z(5) = dcmplx(2.0d0, -3.0d0)
  sz_z(6) = dcmplx(sz_nz, -2.0d0)
  sz_r(1) = 0.5d0; sz_r(2) = 4.0d0; sz_r(3) = 2.0d0
  sz_c(1) = 2.0d0; sz_c(2) = 0.25d0; sz_c(3) = 3.0d0
  sz_ipiv(1) = 1; sz_ipiv(2) = 2; sz_ipiv(3) = 3
  call begin_test('signed_zeros')
  sz_a = (0.0d0, 0.0d0)
  sz_a(1) = (1.0d0, 0.0d0); sz_a(5) = (1.0d0, 0.0d0); sz_a(9) = (1.0d0, 0.0d0)
  sz_af = -sz_a
  do sz_k = 1, 6
    sz_b(sz_k) = sz_z(sz_k)
  end do
  sz_x = (0.0d0, 0.0d0)
  sz_eq = 'Y'
  call zposvx('F', 'U', 3, 2, sz_a, 3, sz_af, 3, sz_eq, sz_r, &
              sz_b, 3, sz_x, 3, sz_rcond, sz_ferr, sz_berr, sz_work, sz_rwork, sz_info)
  call print_int('info', sz_info)
  call print_bits('b', sz_br, 12)
  call print_bits('x', sz_xr, 12)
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

! Replaces the reference XERBLA, which STOPs: the bad_scale cases record
! the negative INFO the driver returns. Prints nothing (stdout is the fixture).
subroutine xerbla(srname, info)
  character(*), intent(in) :: srname
  integer, intent(in) :: info
end subroutine
