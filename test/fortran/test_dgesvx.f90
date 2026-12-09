program test_dgesvx
  use test_utils
  implicit none
  double precision :: a(100), af(100), b(100), x(100)
  double precision :: r(10), c(10), ferr(10), berr(10), work(400)
  integer :: ipiv(10), iwork(10), info, n, nrhs
  double precision :: rcond
  character :: fact, trans, equed
  integer :: itest

  ! Test 1: FACT='N', TRANS='N', 3x3 well-conditioned, 1 RHS
  n = 3
  nrhs = 1
  fact = 'N'
  trans = 'N'
  ! A = [[4,1,1],[1,3,1],[1,1,2]] (col-major)
  a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 1.0d0
  a(4) = 1.0d0; a(5) = 3.0d0; a(6) = 1.0d0
  a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 2.0d0
  ! b = [1, 2, 3]
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  equed = 'N'
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  call begin_test('fact_N_trans_N')
  call print_array('x', x, n)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call print_int('info', info)
  call print_char('equed', equed)
  call print_scalar('rpvgrw', work(1))
  call end_test()

  ! Test 2: FACT='N', TRANS='T', same system
  n = 3
  nrhs = 1
  fact = 'N'
  trans = 'T'
  a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 1.0d0
  a(4) = 1.0d0; a(5) = 3.0d0; a(6) = 1.0d0
  a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 2.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  equed = 'N'
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  call begin_test('fact_N_trans_T')
  call print_array('x', x, n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! Test 3: FACT='E', equilibrate before solving
  n = 3
  nrhs = 1
  fact = 'E'
  trans = 'N'
  ! Use a poorly scaled matrix
  a(1) = 1.0d6; a(2) = 1.0d0; a(3) = 1.0d0
  a(4) = 1.0d0; a(5) = 1.0d-3; a(6) = 1.0d0
  a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 1.0d3
  b(1) = 1.0d6 + 2.0d0; b(2) = 2.001d0; b(3) = 1.002d3
  equed = 'N'
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  call begin_test('fact_E')
  call print_array('x', x, n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! Test 4: FACT='F' with pre-factored matrix
  ! First factor A via FACT='N'
  n = 3
  nrhs = 1
  fact = 'N'
  trans = 'N'
  a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 1.0d0
  a(4) = 1.0d0; a(5) = 3.0d0; a(6) = 1.0d0
  a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 2.0d0
  b(1) = 6.0d0; b(2) = 5.0d0; b(3) = 4.0d0
  equed = 'N'
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  ! Now use FACT='F' with the factored AF and IPIV
  ! Restore A for norm computation
  a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 1.0d0
  a(4) = 1.0d0; a(5) = 3.0d0; a(6) = 1.0d0
  a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 2.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  fact = 'F'
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  call begin_test('fact_F')
  call print_array('x', x, n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! Test 5: singular matrix (info > 0)
  n = 3
  nrhs = 1
  fact = 'N'
  trans = 'N'
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 1.0d0; a(5) = 2.0d0; a(6) = 3.0d0
  a(7) = 1.0d0; a(8) = 2.0d0; a(9) = 3.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  equed = 'N'
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  call begin_test('singular')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_scalar('rpvgrw', work(1))
  call end_test()

  ! Test 6: N=0 (quick return)
  n = 0
  nrhs = 1
  fact = 'N'
  trans = 'N'
  equed = 'N'
  call dgesvx(fact, trans, n, nrhs, a, 1, af, 1, ipiv, equed, &
              r, c, b, 1, x, 1, rcond, ferr, berr, work, iwork, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call end_test()

  ! Test 7: Multiple RHS (nrhs=2)
  n = 3
  nrhs = 2
  fact = 'N'
  trans = 'N'
  a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 1.0d0
  a(4) = 1.0d0; a(5) = 3.0d0; a(6) = 1.0d0
  a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 2.0d0
  ! b col 1 = [1,2,3], col 2 = [6,5,4]
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 6.0d0; b(5) = 5.0d0; b(6) = 4.0d0
  equed = 'N'
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  call begin_test('multi_rhs')
  call print_array('x', x, n*nrhs)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call print_int('info', info)
  call end_test()

  ! Test 8: FACT='E' with TRANS='T'
  n = 3
  nrhs = 1
  fact = 'E'
  trans = 'T'
  a(1) = 1.0d6; a(2) = 1.0d0; a(3) = 1.0d0
  a(4) = 1.0d0; a(5) = 1.0d-3; a(6) = 1.0d0
  a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 1.0d3
  b(1) = 1.0d6 + 2.0d0; b(2) = 2.001d0; b(3) = 1.002d3
  equed = 'N'
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  call begin_test('fact_E_trans_T')
  call print_array('x', x, n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! Test 9/10: FACT='F', EQUED='B' with supplied R and C: ROWCND and COLCND
  ! come from R and C (smallest and largest not first), FERR is divided by them
  do itest = 1, 2
    n = 3
    nrhs = 1
    fact = 'N'
    trans = 'N'
    equed = 'N'
    a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 1.0d0
    a(4) = 1.0d0; a(5) = 3.0d0; a(6) = 1.0d0
    a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 2.0d0
    b(1) = 6.0d0; b(2) = 5.0d0; b(3) = 4.0d0
    call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
                r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
    a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 1.0d0
    a(4) = 1.0d0; a(5) = 3.0d0; a(6) = 1.0d0
    a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 2.0d0
    b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
    r(1) = 0.5d0; r(2) = 4.0d0; r(3) = 2.0d0
    c(1) = 3.0d0; c(2) = 0.25d0; c(3) = 1.0d0
    fact = 'F'
    equed = 'B'
    if ( itest == 2 ) trans = 'T'
    call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
                r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
    if ( itest == 1 ) then
      call begin_test('fact_F_equed_B_trans_N')
    else
      call begin_test('fact_F_equed_B_trans_T')
    end if
    call print_array('x', x, n)
    call print_array('ferr', ferr, nrhs)
    call print_array('berr', berr, nrhs)
    call print_scalar('rcond', rcond)
    call print_scalar('rpvgrw', work(1))
    call print_int('info', info)
    call print_char('equed', equed)
    call end_test()
  end do

  ! Tests 11-15 (ticket 0165): FACT='F' with a supplied scale factor that is
  ! not positive. The reference returns INFO = -11 (R) or -12 (C) before
  ! touching anything; X, FERR, BERR, RCOND, B keep their values.
  do itest = 1, 5
    n = 3
    nrhs = 1
    fact = 'N'
    trans = 'N'
    equed = 'N'
    a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 1.0d0
    a(4) = 1.0d0; a(5) = 3.0d0; a(6) = 1.0d0
    a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 2.0d0
    b(1) = 6.0d0; b(2) = 5.0d0; b(3) = 4.0d0
    call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
                r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
    b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
    r(1) = 0.5d0; r(2) = 4.0d0; r(3) = 2.0d0
    c(1) = 3.0d0; c(2) = 0.25d0; c(3) = 1.0d0
    x(1:3) = -7.0d0; ferr(1) = -7.0d0; berr(1) = -7.0d0; rcond = -7.0d0
    fact = 'F'
    select case ( itest )
    case ( 1 )
      equed = 'R'; r(2) = 0.0d0
    case ( 2 )
      equed = 'R'; r(3) = -1.0d0
    case ( 3 )
      equed = 'C'; c(2) = 0.0d0
    case ( 4 )
      equed = 'C'; c(1) = -2.0d0
    case ( 5 )
      equed = 'B'; r(1) = -1.0d0; c(3) = 0.0d0
    end select
    call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
                r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
    select case ( itest )
    case ( 1 )
      call begin_test('bad_scale_row_zero')
    case ( 2 )
      call begin_test('bad_scale_row_negative')
    case ( 3 )
      call begin_test('bad_scale_col_zero')
    case ( 4 )
      call begin_test('bad_scale_col_negative')
    case ( 5 )
      call begin_test('bad_scale_both')
    end select
    call print_int('info', info)
    call print_char('equed', equed)
    call print_scalar('rcond', rcond)
    call print_array('x', x, n)
    call print_array('b', b, n)
    call print_array('ferr', ferr, nrhs)
    call print_array('berr', berr, nrhs)
    call print_array('r', r, n)
    call print_array('c', c, n)
    call end_test()
  end do

  ! Test 16 (ticket 0039): NRHS = 0, FACT='N'. No quick return: A is still
  ! factored, RCOND and the reciprocal pivot growth factor are computed.
  n = 3
  nrhs = 0
  fact = 'N'
  trans = 'N'
  equed = 'N'
  a(1) = 2.0d0; a(2) = 4.0d0; a(3) = 1.0d0
  a(4) = 1.0d0; a(5) = 3.0d0; a(6) = 5.0d0
  a(7) = 3.0d0; a(8) = 1.0d0; a(9) = 2.0d0
  af(1:9) = -7.0d0; ipiv(1:3) = 0; rcond = -7.0d0; work(1) = -7.0d0
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  call begin_test('nrhs_zero')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('af', af, n*n)
  call print_int_array('ipiv', ipiv, n)
  call print_char('equed', equed)
  call print_scalar('rpvgrw', work(1))
  call end_test()

  ! Test 17 (ticket 0039): NRHS = 0, FACT='E' on a matrix that equilibrates
  n = 3
  nrhs = 0
  fact = 'E'
  trans = 'N'
  equed = 'N'
  a(1) = 1.0d6; a(2) = 1.0d0; a(3) = 1.0d0
  a(4) = 1.0d0; a(5) = 1.0d-3; a(6) = 1.0d0
  a(7) = 1.0d0; a(8) = 1.0d0; a(9) = 1.0d3
  af(1:9) = -7.0d0; ipiv(1:3) = 0; rcond = -7.0d0; work(1) = -7.0d0
  call dgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, iwork, info)
  call begin_test('nrhs_zero_equil')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('a', a, n*n)
  call print_array('af', af, n*n)
  call print_int_array('ipiv', ipiv, n)
  call print_char('equed', equed)
  call print_array('r', r, n)
  call print_array('c', c, n)
  call print_scalar('rpvgrw', work(1))
  call end_test()

  ! Test 18 (ticket 0039): N = 0, NRHS = 2. RCOND = 1, FERR = BERR = 0,
  ! WORK(1) = 1.
  n = 0
  nrhs = 2
  fact = 'N'
  trans = 'N'
  equed = 'N'
  ferr(1:2) = -7.0d0; berr(1:2) = -7.0d0; rcond = -7.0d0; work(1) = -7.0d0
  call dgesvx(fact, trans, n, nrhs, a, 1, af, 1, ipiv, equed, &
              r, c, b, 1, x, 1, rcond, ferr, berr, work, iwork, info)
  call begin_test('n_zero_nrhs2')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call print_scalar('rpvgrw', work(1))
  call end_test()

end program

! The reference XERBLA prints and STOPs; this one does nothing, so the program
! can record the INFO of an invalid-argument case and go on.
subroutine xerbla( srname, info )
  character(len=*) :: srname
  integer :: info
end subroutine xerbla
