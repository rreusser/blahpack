program test_zpbsvx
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

  complex*16 :: ab(200), afb(200), b(200), x(200), work(200)
  double precision :: ab_r(400), afb_r(400), b_r(400), x_r(400)
  equivalence (ab, ab_r)
  equivalence (afb, afb_r)
  equivalence (b, b_r)
  equivalence (x, x_r)
  double precision :: s(20), ferr(20), berr(20), rwork(200), rcond
  integer :: info
  character :: equed

  ! Test 1: FACT='N', UPLO='U', N=3, KD=1, NRHS=1
  ! Hermitian positive definite banded: diag=4, super=(-1,0.5)
  ! Upper band storage (KD+1=2 rows, 3 cols):
  !   row 0 (super): *       (-1,0.5)  (-1,0.5)
  !   row 1 (diag):  (4,0)   (4,0)     (4,0)
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (0.0d0, 0.0d0); ab(2) = (4.0d0, 0.0d0)
  ab(3) = (-1.0d0, 0.5d0); ab(4) = (4.0d0, 0.0d0)
  ab(5) = (-1.0d0, 0.5d0); ab(6) = (4.0d0, 0.0d0)
  ! b = (1+i, 2-i, 3+0i)
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('N', 'U', 3, 1, 1, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_n_upper')
  call print_array('x', x_r, 6)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call print_array('afb', afb_r, 12)
  call print_char('equed', equed)
  call end_test()

  ! Test 2: FACT='N', UPLO='L', N=3, KD=1, NRHS=1
  ! Lower band storage (KD+1=2 rows, 3 cols):
  !   row 0 (diag):  (4,0)      (4,0)      (4,0)
  !   row 1 (sub):   (-1,-0.5)  (-1,-0.5)  *
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (4.0d0, 0.0d0); ab(2) = (-1.0d0, -0.5d0)
  ab(3) = (4.0d0, 0.0d0); ab(4) = (-1.0d0, -0.5d0)
  ab(5) = (4.0d0, 0.0d0); ab(6) = (0.0d0, 0.0d0)
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('N', 'L', 3, 1, 1, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_n_lower')
  call print_array('x', x_r, 6)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call print_array('afb', afb_r, 12)
  call print_char('equed', equed)
  call end_test()

  ! Test 3: FACT='F', UPLO='U', reuse factorization, KD=1
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (0.0d0, 0.0d0); ab(2) = (4.0d0, 0.0d0)
  ab(3) = (-1.0d0, 0.5d0); ab(4) = (4.0d0, 0.0d0)
  ab(5) = (-1.0d0, 0.5d0); ab(6) = (4.0d0, 0.0d0)
  afb(1:6) = ab(1:6)
  call zpbtrf('U', 3, 1, afb, 2, info)
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('F', 'U', 3, 1, 1, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_f_upper')
  call print_array('x', x_r, 6)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call end_test()

  ! Test 4: FACT='F', UPLO='L', reuse factorization, KD=1
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (4.0d0, 0.0d0); ab(2) = (-1.0d0, -0.5d0)
  ab(3) = (4.0d0, 0.0d0); ab(4) = (-1.0d0, -0.5d0)
  ab(5) = (4.0d0, 0.0d0); ab(6) = (0.0d0, 0.0d0)
  afb(1:6) = ab(1:6)
  call zpbtrf('L', 3, 1, afb, 2, info)
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('F', 'L', 3, 1, 1, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_f_lower')
  call print_array('x', x_r, 6)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call end_test()

  ! Test 5: N=0 quick return
  equed = 'N'
  call zpbsvx('N', 'U', 0, 0, 1, ab, 1, afb, 1, equed, s, b, 1, x, 1, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call end_test()

  ! Test 6: N=1, KD=0, UPLO='U'
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (4.0d0, 0.0d0)
  b(1) = (8.0d0, 4.0d0)
  equed = 'N'
  call zpbsvx('N', 'U', 1, 0, 1, ab, 1, afb, 1, equed, s, b, 1, x, 1, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('n_one_upper')
  call print_array('x', x_r, 2)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call end_test()

  ! Test 7: FACT='E' (equilibrate), UPLO='U', KD=1, 3x3, 1 RHS
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (0.0d0, 0.0d0); ab(2) = (4.0d0, 0.0d0)
  ab(3) = (-1.0d0, 0.5d0); ab(4) = (4.0d0, 0.0d0)
  ab(5) = (-1.0d0, 0.5d0); ab(6) = (4.0d0, 0.0d0)
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('E', 'U', 3, 1, 1, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_e_upper')
  call print_array('x', x_r, 6)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call print_array('afb', afb_r, 12)
  call print_array('s', s, 3)
  call print_char('equed', equed)
  call end_test()

  ! Test 8: FACT='E', UPLO='L', KD=1, 3x3, 1 RHS
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (4.0d0, 0.0d0); ab(2) = (-1.0d0, -0.5d0)
  ab(3) = (4.0d0, 0.0d0); ab(4) = (-1.0d0, -0.5d0)
  ab(5) = (4.0d0, 0.0d0); ab(6) = (0.0d0, 0.0d0)
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('E', 'L', 3, 1, 1, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_e_lower')
  call print_array('x', x_r, 6)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call print_array('afb', afb_r, 12)
  call print_array('s', s, 3)
  call print_char('equed', equed)
  call end_test()

  ! Test 9: Multi-RHS (2 right-hand sides), UPLO='U', FACT='N', KD=1
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (0.0d0, 0.0d0); ab(2) = (4.0d0, 0.0d0)
  ab(3) = (-1.0d0, 0.5d0); ab(4) = (4.0d0, 0.0d0)
  ab(5) = (-1.0d0, 0.5d0); ab(6) = (4.0d0, 0.0d0)
  ! b(:,1) = (1+i, 2-i, 3+0i), b(:,2) = (5+i, 4-i, 3+0i)
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  b(4) = (5.0d0, 1.0d0); b(5) = (4.0d0, -1.0d0); b(6) = (3.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('N', 'U', 3, 1, 2, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('multi_rhs')
  call print_array('x', x_r, 12)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 2)
  call print_array('berr', berr, 2)
  call end_test()

  ! Test 10: Multi-RHS, UPLO='L', FACT='N', KD=1
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (4.0d0, 0.0d0); ab(2) = (-1.0d0, -0.5d0)
  ab(3) = (4.0d0, 0.0d0); ab(4) = (-1.0d0, -0.5d0)
  ab(5) = (4.0d0, 0.0d0); ab(6) = (0.0d0, 0.0d0)
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  b(4) = (5.0d0, 1.0d0); b(5) = (4.0d0, -1.0d0); b(6) = (3.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('N', 'L', 3, 1, 2, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('multi_rhs_lower')
  call print_array('x', x_r, 12)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 2)
  call print_array('berr', berr, 2)
  call end_test()

  ! Test 11: Not positive definite (should fail in zpbtrf)
  ! A = [ 1  (2+i); (2-i)  1 ] KD=1
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(2) = (1.0d0, 0.0d0)  ! diag(1)
  ab(3) = (2.0d0, 1.0d0)  ! super(1,2)
  ab(4) = (1.0d0, 0.0d0)  ! diag(2)
  b(1) = (1.0d0, 0.0d0); b(2) = (1.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('N', 'U', 2, 1, 1, ab, 2, afb, 2, equed, s, b, 2, x, 2, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('not_pos_def')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call end_test()

  ! Test 12: FACT='E' with multi-RHS, UPLO='U', KD=1
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ab(1) = (0.0d0, 0.0d0); ab(2) = (4.0d0, 0.0d0)
  ab(3) = (-1.0d0, 0.5d0); ab(4) = (4.0d0, 0.0d0)
  ab(5) = (-1.0d0, 0.5d0); ab(6) = (4.0d0, 0.0d0)
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  b(4) = (5.0d0, 1.0d0); b(5) = (4.0d0, -1.0d0); b(6) = (3.0d0, 0.0d0)
  equed = 'N'
  call zpbsvx('E', 'U', 3, 1, 2, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_e_multi_rhs')
  call print_array('x', x_r, 12)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 2)
  call print_array('berr', berr, 2)
  call print_array('s', s, 3)
  call print_char('equed', equed)
  call end_test()

  ! Test 13: Larger matrix N=4, KD=2 (pentadiagonal), FACT='N', UPLO='U'
  ! Hermitian positive definite band with KD=2
  ! diag=6, super1=(-0.5,-0.5), super2=(0.25,0)
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  s = 0.0d0
  ! Column 1: *, *, (6,0)
  ab(1) = (0.0d0, 0.0d0); ab(2) = (0.0d0, 0.0d0); ab(3) = (6.0d0, 0.0d0)
  ! Column 2: *, (-0.5,-0.5), (6,0)
  ab(4) = (0.0d0, 0.0d0); ab(5) = (-0.5d0, -0.5d0); ab(6) = (6.0d0, 0.0d0)
  ! Column 3: (0.25,0), (-0.5,-0.5), (6,0)
  ab(7) = (0.25d0, 0.0d0); ab(8) = (-0.5d0, -0.5d0); ab(9) = (6.0d0, 0.0d0)
  ! Column 4: (0.25,0), (-0.5,-0.5), (6,0)
  ab(10) = (0.25d0, 0.0d0); ab(11) = (-0.5d0, -0.5d0); ab(12) = (6.0d0, 0.0d0)
  b(1) = (1.0d0, 2.0d0); b(2) = (2.0d0, -1.0d0)
  b(3) = (3.0d0, 0.0d0); b(4) = (4.0d0, 1.0d0)
  equed = 'N'
  call zpbsvx('N', 'U', 4, 2, 1, ab, 3, afb, 3, equed, s, b, 4, x, 4, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('n4_upper_kd2')
  call print_array('x', x_r, 8)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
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
  sz_a(1) = (1.0d0, 0.0d0); sz_a(2) = (1.0d0, 0.0d0); sz_a(3) = (1.0d0, 0.0d0)
  sz_af = -sz_a
  do sz_k = 1, 6
    sz_b(sz_k) = sz_z(sz_k)
  end do
  sz_x = (0.0d0, 0.0d0)
  sz_eq = 'Y'
  call zpbsvx('F', 'U', 3, 0, 2, sz_a, 1, sz_af, 1, sz_eq, sz_r, &
              sz_b, 3, sz_x, 3, sz_rcond, sz_ferr, sz_berr, sz_work, sz_rwork, sz_info)
  call print_int('info', sz_info)
  call print_bits('b', sz_br, 12)
  call print_bits('x', sz_xr, 12)
  call end_test()
  ! FACT='F', EQUED='Y', UPLO='U', KD=1: SCOND comes from the supplied S
  ! (smallest and largest not first), FERR is divided by it
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0); x = (0.0d0, 0.0d0)
  ab(1) = (0.0d0, 0.0d0); ab(2) = (4.0d0, 0.0d0)
  ab(3) = (-1.0d0, 0.5d0); ab(4) = (4.0d0, 0.0d0)
  ab(5) = (-1.0d0, 0.5d0); ab(6) = (4.0d0, 0.0d0)
  afb(1:6) = ab(1:6)
  call zpbtrf('U', 3, 1, afb, 2, info)
  s = 0.0d0
  s(1) = 0.5d0; s(2) = 4.0d0; s(3) = 0.25d0
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  equed = 'Y'
  call zpbsvx('F', 'U', 3, 1, 1, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_f_equed_y_upper')
  call print_array('x', x_r, 6)
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call end_test()

  ! bad_scale (ticket 0165): FACT='F', EQUED='Y' with a scale factor that
  ! is not positive. The reference returns INFO = -11 before touching
  ! anything; X, FERR, BERR, RCOND keep their sentinels.
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0)
  ab(1) = (0.0d0, 0.0d0); ab(2) = (4.0d0, 0.0d0)
  ab(3) = (-1.0d0, 0.5d0); ab(4) = (4.0d0, 0.0d0)
  ab(5) = (-1.0d0, 0.5d0); ab(6) = (4.0d0, 0.0d0)
  afb(1:6) = ab(1:6)
  call zpbtrf('U', 3, 1, afb, 2, info)
  s = 0.0d0
  s(1) = 1.0d0; s(2) = 0.0d0; s(3) = 1.0d0
  b(1) = (1.0d0, 1.0d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 0.0d0)
  x = (-7.0d0, -7.0d0)
  ferr = -7.0d0; berr = -7.0d0; rcond = -7.0d0
  equed = 'Y'
  call zpbsvx('F', 'U', 3, 1, 1, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('bad_scale_zero')
  call print_int('info', info)
  call print_char('equed', equed)
  call print_scalar('rcond', rcond)
  call print_array('x', x_r, 6)
  call print_array('b', b_r, 6)
  call print_array('afb', afb_r, 12)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call end_test()

  s(1) = 1.0d0; s(2) = 2.0d0; s(3) = -0.5d0
  x = (-7.0d0, -7.0d0)
  ferr = -7.0d0; berr = -7.0d0; rcond = -7.0d0
  equed = 'Y'
  call zpbsvx('F', 'U', 3, 1, 1, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('bad_scale_neg')
  call print_int('info', info)
  call print_char('equed', equed)
  call print_scalar('rcond', rcond)
  call print_array('x', x_r, 6)
  call print_array('b', b_r, 6)
  call print_array('afb', afb_r, 12)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call end_test()

  ! nrhs_zero (ticket 0039): no quick return; still factors and computes RCOND.
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0)
  ab(1) = (0.0d0, 0.0d0); ab(2) = (4.0d0, 0.0d0)
  ab(3) = (-1.0d0, 0.5d0); ab(4) = (4.0d0, 0.0d0)
  ab(5) = (-1.0d0, 0.5d0); ab(6) = (4.0d0, 0.0d0)
  rcond = -7.0d0
  equed = 'N'
  call zpbsvx('N', 'U', 3, 1, 0, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('nrhs_zero')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_char('equed', equed)
  call print_array('afb', afb_r, 12)
  call end_test()

  ! nrhs_zero with FACT='E' on a badly scaled matrix (equilibrates):
  ! diag (100, 1, 0.01), super (1+i, 0.05+0.05i)
  ab = (0.0d0, 0.0d0); afb = (0.0d0, 0.0d0)
  ab(1) = (0.0d0, 0.0d0); ab(2) = (100.0d0, 0.0d0)
  ab(3) = (1.0d0, 1.0d0); ab(4) = (1.0d0, 0.0d0)
  ab(5) = (0.05d0, 0.05d0); ab(6) = (0.01d0, 0.0d0)
  s = 0.0d0
  rcond = -7.0d0
  equed = 'N'
  call zpbsvx('E', 'U', 3, 1, 0, ab, 2, afb, 2, equed, s, b, 3, x, 3, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('nrhs_zero_fact_e')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_char('equed', equed)
  call print_array('s', s, 3)
  call print_array('ab', ab_r, 12)
  call print_array('afb', afb_r, 12)
  call end_test()

  ! n_zero_nrhs2 (ticket 0039): N = 0 sets RCOND = 1 and zeroes FERR/BERR.
  ferr = -7.0d0; berr = -7.0d0; rcond = -7.0d0
  equed = 'N'
  call zpbsvx('N', 'U', 0, 0, 2, ab, 1, afb, 1, equed, s, b, 1, x, 1, &
              rcond, ferr, berr, work, rwork, info)
  call begin_test('n_zero_nrhs2')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, 2)
  call print_array('berr', berr, 2)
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
