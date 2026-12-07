program test_ztgevc
  use test_utils
  implicit none
  ! Signed-zero case (ticket 0152).
  double precision :: nz

  complex*16 :: S(4, 4), PP(4, 4), VL(4, 4), VR(4, 4), WORK(20)
  double precision :: S_r(32), PP_r(32), VL_r(32), VR_r(32), RWORK(20)
  equivalence (S, S_r)
  equivalence (PP, PP_r)
  equivalence (VL, VL_r)
  equivalence (VR, VR_r)
  logical :: SELECTV(4)
  ! 22x22 pencil for the SUM = TEMP*SUM case.
  complex*16 :: SJ(22, 22), PJ(22, 22), VLJ(22, 1), WORKJ(44)
  double precision :: VLJ_r(44), RWORKJ(44)
  equivalence (VLJ, VLJ_r)
  logical :: SELJ(22)
  integer :: info, M, i

  ! Setup: a 3x3 upper triangular pair (S, P) with P having real positive diagonal
  ! Test 1: Right eigenvectors only (SIDE='R', HOWMNY='A')
  S = (0.0d0, 0.0d0)
  S(1,1) = (2.0d0, 1.0d0); S(1,2) = (1.0d0, 0.5d0); S(1,3) = (0.5d0, 0.0d0)
  S(2,2) = (3.0d0, -1.0d0); S(2,3) = (0.0d0, 1.0d0)
  S(3,3) = (1.0d0, 2.0d0)
  PP = (0.0d0, 0.0d0)
  PP(1,1) = (1.0d0, 0.0d0); PP(1,2) = (0.5d0, 0.0d0); PP(1,3) = (0.0d0, 0.0d0)
  PP(2,2) = (2.0d0, 0.0d0); PP(2,3) = (0.25d0, 0.0d0)
  PP(3,3) = (1.5d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  VL = (0.0d0, 0.0d0)
  call ztgevc('R', 'A', SELECTV, 3, S, 4, PP, 4, VL, 4, VR, 4, 3, M, WORK, RWORK, info)
  call begin_test('right_all')
  call print_int('info', info)
  call print_int('m', M)
  call print_array('vr', VR_r, 24)
  call end_test()

  ! Test 2: Left eigenvectors only (SIDE='L', HOWMNY='A')
  VL = (0.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  call ztgevc('L', 'A', SELECTV, 3, S, 4, PP, 4, VL, 4, VR, 4, 3, M, WORK, RWORK, info)
  call begin_test('left_all')
  call print_int('info', info)
  call print_int('m', M)
  call print_array('vl', VL_r, 24)
  call end_test()

  ! Test 3: Both eigenvectors (SIDE='B', HOWMNY='A')
  VL = (0.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  call ztgevc('B', 'A', SELECTV, 3, S, 4, PP, 4, VL, 4, VR, 4, 3, M, WORK, RWORK, info)
  call begin_test('both_all')
  call print_int('info', info)
  call print_int('m', M)
  call print_array('vl', VL_r, 24)
  call print_array('vr', VR_r, 24)
  call end_test()

  ! Test 4: Selected eigenvectors (HOWMNY='S', right only)
  VR = (0.0d0, 0.0d0)
  SELECTV(1) = .TRUE.
  SELECTV(2) = .FALSE.
  SELECTV(3) = .TRUE.
  call ztgevc('R', 'S', SELECTV, 3, S, 4, PP, 4, VL, 4, VR, 4, 2, M, WORK, RWORK, info)
  call begin_test('right_selected')
  call print_int('info', info)
  call print_int('m', M)
  call print_array('vr', VR_r, 24)
  call end_test()

  ! Test 5: Backtransform (HOWMNY='B', right)
  ! VR = identity as input (backtransform matrix)
  VR = (0.0d0, 0.0d0)
  do i = 1, 3
    VR(i, i) = (1.0d0, 0.0d0)
  end do
  call ztgevc('R', 'B', SELECTV, 3, S, 4, PP, 4, VL, 4, VR, 4, 3, M, WORK, RWORK, info)
  call begin_test('right_backtransform')
  call print_int('info', info)
  call print_int('m', M)
  call print_array('vr', VR_r, 24)
  call end_test()

  ! Test 6: N=0 quick return
  call ztgevc('R', 'A', SELECTV, 0, S, 4, PP, 4, VL, 4, VR, 4, 0, M, WORK, RWORK, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call print_int('m', M)
  call end_test()

  ! Test 7: 2x2 system
  S = (0.0d0, 0.0d0)
  S(1,1) = (1.0d0, 0.0d0); S(1,2) = (0.5d0, 0.5d0)
  S(2,2) = (2.0d0, 0.0d0)
  PP = (0.0d0, 0.0d0)
  PP(1,1) = (1.0d0, 0.0d0); PP(1,2) = (0.0d0, 0.0d0)
  PP(2,2) = (1.0d0, 0.0d0)
  VL = (0.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  call ztgevc('B', 'A', SELECTV, 2, S, 4, PP, 4, VL, 4, VR, 4, 2, M, WORK, RWORK, info)
  call begin_test('both_2x2')
  call print_int('info', info)
  call print_int('m', M)
  call print_array('vl', VL_r, 8)
  call print_array('vr', VR_r, 8)
  call end_test()

  ! Signed zeros (ticket 0152): gfortran forms TEMP*S(JE,JE), SALPHA*BSCALE,
  ! ACOEFF*SUMA, ACOEFF*S(J,J), TEMP*WORK(...) and the rest as complex
  ! products with ( r, +0 ). Printed as IEEE bit patterns.
  nz = -0.0d0
  S = (0.0d0, 0.0d0)
  S(1,1) = dcmplx(2.0d0, nz); S(1,2) = dcmplx(1.0d0, nz); S(1,3) = dcmplx(0.5d0, 0.0d0)
  S(2,2) = dcmplx(3.0d0, 0.0d0); S(2,3) = dcmplx(nz, nz)
  S(3,3) = dcmplx(1.0d0, nz)
  PP = (0.0d0, 0.0d0)
  PP(1,1) = dcmplx(1.0d0, 0.0d0); PP(1,2) = dcmplx(0.5d0, nz); PP(1,3) = dcmplx(nz, 0.0d0)
  PP(2,2) = dcmplx(2.0d0, 0.0d0); PP(2,3) = dcmplx(0.25d0, nz)
  PP(3,3) = dcmplx(1.5d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  VL = (0.0d0, 0.0d0)
  call ztgevc('B', 'A', SELECTV, 3, S, 4, PP, 4, VL, 4, VR, 4, 3, M, WORK, RWORK, info)
  call begin_test('signed_zeros')
  call print_int('info', info)
  call print_int('m', M)
  call print_bits('vl', VL_r, 24)
  call print_bits('vr', VR_r, 24)
  call end_test()


  ! Scaling branches (ticket 0152). LSB without LSA: |S(JE,JE)| is 1e-10 of
  ! ANORM while BNORM is ~1e285, so ABS1(BCOEFF) < SMALL and SCALE ~ 3e3;
  ! S(1,1) - (S(2,2)/P(2,2))*P(1,1) keeps BCOEFF*P comparable to ACOEFF*S,
  ! so the eigenvectors depend on BCOEFF = BSCALE*( SCALE*SALPHA ).
  S = (0.0d0, 0.0d0); PP = (0.0d0, 0.0d0); VL = (0.0d0, 0.0d0); VR = (0.0d0, 0.0d0)
  S(1,1) = (2.0d-10, 1.0d-10); S(1,2) = (1.0d0, 0.5d0); S(2,2) = (1.0d-10, 0.5d-10)
  PP(1,1) = (1.0d285, 0.0d0); PP(1,2) = (3.0d284, 1.0d284); PP(2,2) = (1.0d285, 0.0d0)
  call ztgevc('B', 'A', SELECTV, 2, S, 4, PP, 4, VL, 4, VR, 4, 2, M, WORK, RWORK, info)
  call begin_test('lsb_scaling')
  call print_int('info', info)
  call print_int('m', M)
  call print_bits('vl', VL_r, 16)
  call print_bits('vr', VR_r, 16)
  call end_test()

  ! LSA without LSB: the same pencil with the roles of S and P swapped, so
  ! BCOEFF = SCALE*BCOEFF.
  S = (0.0d0, 0.0d0); PP = (0.0d0, 0.0d0); VL = (0.0d0, 0.0d0); VR = (0.0d0, 0.0d0)
  S(1,1) = (1.0d285, 2.0d284); S(1,2) = (3.0d284, 1.0d284); S(2,2) = (1.0d285, 4.0d284)
  PP(1,1) = (2.0d-10, 0.0d0); PP(1,2) = (1.0d0, 0.5d0); PP(2,2) = (1.0d-10, 0.0d0)
  call ztgevc('B', 'A', SELECTV, 2, S, 4, PP, 4, VL, 4, VR, 4, 2, M, WORK, RWORK, info)
  call begin_test('lsa_scaling')
  call print_int('info', info)
  call print_int('m', M)
  call print_bits('vl', VL_r, 16)
  call print_bits('vr', VR_r, 16)
  call end_test()

  ! LSB and LSA with a diagonal entry of 1e-300 (SCALE clamped by
  ! 1/( SAFMIN*MAX( ONE, ... ) )).
  S = (0.0d0, 0.0d0); PP = (0.0d0, 0.0d0); VL = (0.0d0, 0.0d0); VR = (0.0d0, 0.0d0)
  S(1,1) = (1.0d-300, 0.0d0); S(1,2) = (1.0d0, 0.0d0); S(2,2) = (1.0d0, 0.0d0)
  PP(1,1) = (1.0d0, 0.0d0); PP(1,2) = (0.5d0, 0.0d0); PP(2,2) = (2.0d0, 0.0d0)
  call ztgevc('B', 'A', SELECTV, 2, S, 4, PP, 4, VL, 4, VR, 4, 2, M, WORK, RWORK, info)
  call begin_test('lsb_tiny')
  call print_int('info', info)
  call print_int('m', M)
  call print_bits('vl', VL_r, 16)
  call print_bits('vr', VR_r, 16)
  call end_test()

  S = (0.0d0, 0.0d0); PP = (0.0d0, 0.0d0); VL = (0.0d0, 0.0d0); VR = (0.0d0, 0.0d0)
  S(1,1) = (1.0d0, 0.0d0); S(1,2) = (1.0d0, 0.0d0); S(2,2) = (2.0d0, 0.0d0)
  PP(1,1) = (1.0d-300, 0.0d0); PP(1,2) = (0.5d0, 0.0d0); PP(2,2) = (1.0d0, 0.0d0)
  call ztgevc('B', 'A', SELECTV, 2, S, 4, PP, 4, VL, 4, VR, 4, 2, M, WORK, RWORK, info)
  call begin_test('lsa_tiny')
  call print_int('info', info)
  call print_int('m', M)
  call print_bits('vl', VL_r, 16)
  call print_bits('vr', VR_r, 16)
  call end_test()

  ! LSB with SCALE clamped to ONE/( SAFMIN*MAX( ONE, ABS( ACOEFF ), ... ) ):
  ! ANORM ~ 1e-10 makes ACOEFF ~ 1e10, BNORM ~ 1e291 (below BIG) and
  ! subnormal S(JE,JE) make SCALE = ( SMALL/ABS1( SALPHA ) )*BNORM exceed
  ! the clamp (unclamped, SCALE*ACOEFF overflows).
  S = (0.0d0, 0.0d0); PP = (0.0d0, 0.0d0); VL = (0.0d0, 0.0d0); VR = (0.0d0, 0.0d0)
  S(1,1) = (1.0d-310, 0.0d0); S(1,2) = (1.0d-10, 2.0d-11); S(2,2) = (3.0d-310, 0.0d0)
  PP(1,1) = (1.0d291, 0.0d0); PP(1,2) = (1.0d290, 3.0d290); PP(2,2) = (5.0d290, 0.0d0)
  call ztgevc('B', 'A', SELECTV, 2, S, 4, PP, 4, VL, 4, VR, 4, 2, M, WORK, RWORK, info)
  call begin_test('scale_clamp')
  call print_int('info', info)
  call print_int('m', M)
  call print_bits('vl', VL_r, 16)
  call print_bits('vr', VR_r, 16)
  call end_test()

  ! SUM = TEMP*SUM in the left solve: S = I + superdiagonal of (1, 0.5), P = I
  ! (one eigenvalue of multiplicity 22), left eigenvector JE = 1 only. Every D
  ! is clamped to DMIN, so X grows by ~1/ULP per step until
  ! ABS1(SUM) >= BIGNUM*ABS1(D); all results finite.
  SJ = (0.0d0, 0.0d0); PJ = (0.0d0, 0.0d0); VLJ = (0.0d0, 0.0d0)
  do i = 1, 22
    SJ(i,i) = (1.0d0, 0.0d0); PJ(i,i) = (1.0d0, 0.0d0)
    if (i > 1) SJ(i-1,i) = (1.0d0, 0.5d0)
    SELJ(i) = (i == 1)
  end do
  call ztgevc('L', 'S', SELJ, 22, SJ, 22, PJ, 22, VLJ, 22, VR, 1, 1, M, WORKJ, RWORKJ, info)
  call begin_test('sum_rescale')
  call print_int('info', info)
  call print_int('m', M)
  call print_bits('vl', VLJ_r, 44)
  call end_test()

  ! Right-solve update order: WORK(JR) = ( WORK(JR) + CA*S(JR,J) ) - CB*P(JR,J)
  ! (found by a search over eighths; WORK(JR) + ( CA*S - CB*P ) differs in
  ! the last bit of VR(1:3,3)).
  S = (0.0d0, 0.0d0); PP = (0.0d0, 0.0d0); VL = (0.0d0, 0.0d0); VR = (0.0d0, 0.0d0)
  S(1,1) = (1.375d0, -1.5d0); S(1,2) = (-0.5d0, -1.625d0); S(2,2) = (1.875d0, 0.125d0)
  S(1,3) = (-1.75d0, 1.625d0); S(2,3) = (1.5d0, -1.875d0); S(3,3) = (-1.375d0, 1.375d0)
  PP(1,1) = (0.5d0, 0.0d0); PP(1,2) = (-1.75d0, -0.875d0); PP(2,2) = (1.0d0, 0.0d0)
  PP(1,3) = (0.75d0, 1.625d0); PP(2,3) = (-0.75d0, -0.5d0); PP(3,3) = (-0.375d0, 0.0d0)
  call ztgevc('B', 'A', SELECTV, 3, S, 4, PP, 4, VL, 4, VR, 4, 3, M, WORK, RWORK, info)
  call begin_test('update_order')
  call print_int('info', info)
  call print_int('m', M)
  call print_bits('vl', VL_r, 24)
  call print_bits('vr', VR_r, 24)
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
