program test_zgesvx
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
  double precision :: a_r(200), af_r(200), b_r(200), x_r(200), work_r(400)
  complex*16 :: a(100), af(100), b(100), x(100), work(200)
  equivalence (a, a_r)
  equivalence (af, af_r)
  equivalence (b, b_r)
  equivalence (x, x_r)
  equivalence (work, work_r)
  double precision :: r(10), c(10), ferr(10), berr(10), rwork(200)
  integer :: ipiv(10), info, n, nrhs, i, j
  double precision :: rcond
  character :: fact, trans, equed

  ! Test 1: FACT='N', TRANS='N', 3x3 well-conditioned, 1 RHS
  n = 3; nrhs = 1; fact = 'N'; trans = 'N'; equed = 'N'
  a(1) = (4.0d0, 1.0d0);   a(2) = (1.0d0, -1.0d0);  a(3) = (0.5d0, 0.2d0)
  a(4) = (1.0d0, 0.5d0);   a(5) = (3.0d0, 2.0d0);   a(6) = (1.0d0, -0.5d0)
  a(7) = (0.5d0, 0.1d0);   a(8) = (1.0d0, 0.3d0);   a(9) = (2.0d0, 1.0d0)
  ! b = A * [1;1;1]
  do i = 1, n
    b(i) = (0.0d0, 0.0d0)
    do j = 1, n
      b(i) = b(i) + a(i + (j-1)*n)
    end do
  end do
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_N_trans_N')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call print_int('info', info)
  call print_char('equed', equed)
  call print_scalar('rpvgrw', rwork(1))
  call end_test()

  ! Test 2: FACT='N', TRANS='C' (conjugate-transpose)
  n = 3; nrhs = 1; fact = 'N'; trans = 'C'; equed = 'N'
  a(1) = (4.0d0, 1.0d0);   a(2) = (1.0d0, -1.0d0);  a(3) = (0.5d0, 0.2d0)
  a(4) = (1.0d0, 0.5d0);   a(5) = (3.0d0, 2.0d0);   a(6) = (1.0d0, -0.5d0)
  a(7) = (0.5d0, 0.1d0);   a(8) = (1.0d0, 0.3d0);   a(9) = (2.0d0, 1.0d0)
  ! b = A^H * [1;1;1]
  do i = 1, n
    b(i) = (0.0d0, 0.0d0)
    do j = 1, n
      b(i) = b(i) + conjg(a(j + (i-1)*n))
    end do
  end do
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_N_trans_C')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! Test 3: FACT='E', equilibrate before solving
  n = 3; nrhs = 1; fact = 'E'; trans = 'N'; equed = 'N'
  a(1) = (1.0d6, 0.0d0);  a(2) = (1.0d0, 0.0d0);  a(3) = (1.0d0, 0.0d0)
  a(4) = (1.0d0, 0.0d0);  a(5) = (1.0d-3, 0.0d0); a(6) = (1.0d0, 0.0d0)
  a(7) = (1.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0);  a(9) = (1.0d3, 0.0d0)
  b(1) = dcmplx(1.0d6 + 2.0d0, 0.0d0)
  b(2) = dcmplx(2.001d0, 0.0d0)
  b(3) = dcmplx(1.002d3, 0.0d0)
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_E')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! Test 4: FACT='F' with pre-factored matrix
  n = 3; nrhs = 1; fact = 'N'; trans = 'N'; equed = 'N'
  a(1) = (4.0d0, 1.0d0);   a(2) = (1.0d0, -1.0d0);  a(3) = (0.5d0, 0.2d0)
  a(4) = (1.0d0, 0.5d0);   a(5) = (3.0d0, 2.0d0);   a(6) = (1.0d0, -0.5d0)
  a(7) = (0.5d0, 0.1d0);   a(8) = (1.0d0, 0.3d0);   a(9) = (2.0d0, 1.0d0)
  do i = 1, n
    b(i) = (0.0d0, 0.0d0)
    do j = 1, n
      b(i) = b(i) + a(i + (j-1)*n)
    end do
  end do
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  ! Now use FACT='F' with the factored AF and IPIV, new RHS
  a(1) = (4.0d0, 1.0d0);   a(2) = (1.0d0, -1.0d0);  a(3) = (0.5d0, 0.2d0)
  a(4) = (1.0d0, 0.5d0);   a(5) = (3.0d0, 2.0d0);   a(6) = (1.0d0, -0.5d0)
  a(7) = (0.5d0, 0.1d0);   a(8) = (1.0d0, 0.3d0);   a(9) = (2.0d0, 1.0d0)
  ! b = A * [2+1i; -1+1i; 0.5-0.5i]
  do i = 1, n
    b(i) = a(i)*dcmplx(2.0d0,1.0d0) + a(n+i)*dcmplx(-1.0d0,1.0d0) + &
           a(2*n+i)*dcmplx(0.5d0,-0.5d0)
  end do
  fact = 'F'
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_F')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! Test 5: singular matrix (info > 0)
  n = 3; nrhs = 1; fact = 'N'; trans = 'N'; equed = 'N'
  a(1) = (1.0d0, 0.0d0); a(2) = (2.0d0, 0.0d0); a(3) = (3.0d0, 0.0d0)
  a(4) = (1.0d0, 0.0d0); a(5) = (2.0d0, 0.0d0); a(6) = (3.0d0, 0.0d0)
  a(7) = (1.0d0, 0.0d0); a(8) = (2.0d0, 0.0d0); a(9) = (3.0d0, 0.0d0)
  b(1) = (1.0d0, 0.0d0); b(2) = (2.0d0, 0.0d0); b(3) = (3.0d0, 0.0d0)
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  call begin_test('singular')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_scalar('rpvgrw', rwork(1))
  call end_test()

  ! Test 6: N=0 quick return
  n = 0; nrhs = 1; fact = 'N'; trans = 'N'; equed = 'N'
  call zgesvx(fact, trans, n, nrhs, a, 1, af, 1, ipiv, equed, &
              r, c, b, 1, x, 1, rcond, ferr, berr, work, rwork, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call end_test()

  ! Test 7: Multiple RHS (nrhs=2)
  n = 3; nrhs = 2; fact = 'N'; trans = 'N'; equed = 'N'
  a(1) = (4.0d0, 1.0d0);   a(2) = (1.0d0, -1.0d0);  a(3) = (0.5d0, 0.2d0)
  a(4) = (1.0d0, 0.5d0);   a(5) = (3.0d0, 2.0d0);   a(6) = (1.0d0, -0.5d0)
  a(7) = (0.5d0, 0.1d0);   a(8) = (1.0d0, 0.3d0);   a(9) = (2.0d0, 1.0d0)
  ! RHS 1: b = A * [1;1;1]
  do i = 1, n
    b(i) = (0.0d0, 0.0d0)
    do j = 1, n
      b(i) = b(i) + a(i + (j-1)*n)
    end do
  end do
  ! RHS 2: b = A * [2+1i; -1+1i; 0.5-0.5i]
  do i = 1, n
    b(n+i) = a(i)*dcmplx(2.0d0,1.0d0) + a(n+i)*dcmplx(-1.0d0,1.0d0) + &
             a(2*n+i)*dcmplx(0.5d0,-0.5d0)
  end do
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  call begin_test('multi_rhs')
  call print_array('x', x_r, 2*n*nrhs)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call print_int('info', info)
  call end_test()

  ! Test 8: FACT='E' with TRANS='C'
  n = 3; nrhs = 1; fact = 'E'; trans = 'C'; equed = 'N'
  a(1) = (1.0d6, 0.0d0);  a(2) = (1.0d0, 0.0d0);  a(3) = (1.0d0, 0.0d0)
  a(4) = (1.0d0, 0.0d0);  a(5) = (1.0d-3, 0.0d0); a(6) = (1.0d0, 0.0d0)
  a(7) = (1.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0);  a(9) = (1.0d3, 0.0d0)
  b(1) = dcmplx(1.0d6 + 2.0d0, 0.0d0)
  b(2) = dcmplx(2.001d0, 0.0d0)
  b(3) = dcmplx(1.002d3, 0.0d0)
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  call begin_test('fact_E_trans_C')
  call print_array('x', x_r, 2*n)
  call print_scalar('rcond', rcond)
  call print_int('info', info)
  call print_char('equed', equed)
  call end_test()

  ! Signed zeros (ticket 0152): gfortran forms R(I)*B(I,J) and C(I)*X(I,J)
  ! with real scale factors as complex products ( R(I), +0 )*B(I,J). A = -I,
  ! already equilibrated and factored (FACT = 'F'), so the solve leaves signed
  ! zeros in X and refinement makes no correction. Inputs are set at
  ! run time and outputs printed as IEEE bit patterns.
  sz_nz = -0.0d0
  sz_z(1) = dcmplx(1.0d0, sz_nz)
  sz_z(2) = dcmplx(sz_nz, -1.0d0)
  sz_z(3) = dcmplx(sz_nz, 1.0d0)
  sz_z(4) = dcmplx(-1.0d0, 0.0d0)
  sz_z(5) = dcmplx(2.0d0, -3.0d0)
  sz_z(6) = dcmplx(sz_nz, -2.0d0)
  sz_r(1) = 0.5d0; sz_r(2) = 4.0d0; sz_r(3) = 2.0d0
  sz_c(1) = 2.0d0; sz_c(2) = 0.25d0; sz_c(3) = 3.0d0
  sz_ipiv(1) = 1; sz_ipiv(2) = 2; sz_ipiv(3) = 3
  call begin_test('signed_zeros')
  sz_a = (0.0d0, 0.0d0)
  sz_a(1) = (-1.0d0, 0.0d0); sz_a(5) = (-1.0d0, 0.0d0); sz_a(9) = (-1.0d0, 0.0d0)
  sz_af = sz_a
  do sz_k = 1, 6
    sz_b(sz_k) = sz_z(sz_k)
  end do
  sz_x = (0.0d0, 0.0d0)
  sz_eq = 'B'
  call zgesvx('F', 'N', 3, 2, sz_a, 3, sz_af, 3, sz_ipiv, sz_eq, sz_r, sz_c, &
              sz_b, 3, sz_x, 3, sz_rcond, sz_ferr, sz_berr, sz_work, sz_rwork, sz_info)
  call print_int('info_notrans', sz_info)
  call print_bits('b_notrans', sz_br, 12)
  call print_bits('x_notrans', sz_xr, 12)
  sz_a = (0.0d0, 0.0d0)
  sz_a(1) = (-1.0d0, 0.0d0); sz_a(5) = (-1.0d0, 0.0d0); sz_a(9) = (-1.0d0, 0.0d0)
  sz_af = sz_a
  do sz_k = 1, 6
    sz_b(sz_k) = sz_z(sz_k)
  end do
  sz_x = (0.0d0, 0.0d0)
  sz_eq = 'B'
  call zgesvx('F', 'C', 3, 2, sz_a, 3, sz_af, 3, sz_ipiv, sz_eq, sz_r, sz_c, &
              sz_b, 3, sz_x, 3, sz_rcond, sz_ferr, sz_berr, sz_work, sz_rwork, sz_info)
  call print_int('info_trans', sz_info)
  call print_bits('b_trans', sz_br, 12)
  call print_bits('x_trans', sz_xr, 12)
  call end_test()
  ! Test: FACT='F', EQUED='B' with supplied R and C: ROWCND and COLCND
  ! come from R and C (smallest and largest not first), FERR is divided by them
  do j = 1, 2
    n = 3; nrhs = 1; fact = 'N'; trans = 'N'; equed = 'N'
    a(1) = (4.0d0, 1.0d0);   a(2) = (1.0d0, -1.0d0);  a(3) = (0.5d0, 0.2d0)
    a(4) = (1.0d0, 0.5d0);   a(5) = (3.0d0, 2.0d0);   a(6) = (1.0d0, -0.5d0)
    a(7) = (0.5d0, 0.1d0);   a(8) = (1.0d0, 0.3d0);   a(9) = (2.0d0, 1.0d0)
    b(1) = (1.0d0, 0.0d0); b(2) = (1.0d0, 0.0d0); b(3) = (1.0d0, 0.0d0)
    call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
                r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
    a(1) = (4.0d0, 1.0d0);   a(2) = (1.0d0, -1.0d0);  a(3) = (0.5d0, 0.2d0)
    a(4) = (1.0d0, 0.5d0);   a(5) = (3.0d0, 2.0d0);   a(6) = (1.0d0, -0.5d0)
    a(7) = (0.5d0, 0.1d0);   a(8) = (1.0d0, 0.3d0);   a(9) = (2.0d0, 1.0d0)
    b(1) = (1.0d0, 2.0d0); b(2) = (-1.0d0, 0.5d0); b(3) = (0.25d0, -3.0d0)
    r(1) = 0.5d0; r(2) = 4.0d0; r(3) = 2.0d0
    c(1) = 3.0d0; c(2) = 0.25d0; c(3) = 1.0d0
    fact = 'F'; equed = 'B'
    if ( j == 2 ) trans = 'C'
    call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
                r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
    if ( j == 1 ) then
      call begin_test('fact_F_equed_B_trans_N')
    else
      call begin_test('fact_F_equed_B_trans_C')
    end if
    call print_array('x', x_r, 2*n)
    call print_array('ferr', ferr, nrhs)
    call print_array('berr', berr, nrhs)
    call print_scalar('rcond', rcond)
    call print_scalar('rpvgrw', rwork(1))
    call print_int('info', info)
    call print_char('equed', equed)
    call end_test()
  end do


  ! bad_scale (ticket 0165): FACT='F' with a supplied scale factor that is
  ! not positive. The reference returns INFO = -11 (R) or -12 (C) before
  ! touching anything; X, FERR, BERR, RCOND, B keep their values.
  do j = 1, 5
    n = 3; nrhs = 1; fact = 'N'; trans = 'N'; equed = 'N'
    a(1) = (4.0d0, 1.0d0);   a(2) = (1.0d0, -1.0d0);  a(3) = (0.5d0, 0.2d0)
    a(4) = (1.0d0, 0.5d0);   a(5) = (3.0d0, 2.0d0);   a(6) = (1.0d0, -0.5d0)
    a(7) = (0.5d0, 0.1d0);   a(8) = (1.0d0, 0.3d0);   a(9) = (2.0d0, 1.0d0)
    b(1) = (1.0d0, 0.0d0); b(2) = (1.0d0, 0.0d0); b(3) = (1.0d0, 0.0d0)
    call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
                r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
    b(1) = (1.0d0, 2.0d0); b(2) = (-1.0d0, 0.5d0); b(3) = (0.25d0, -3.0d0)
    r(1) = 0.5d0; r(2) = 4.0d0; r(3) = 2.0d0
    c(1) = 3.0d0; c(2) = 0.25d0; c(3) = 1.0d0
    x(1:3) = (-7.0d0, -7.0d0); ferr(1) = -7.0d0; berr(1) = -7.0d0; rcond = -7.0d0
    fact = 'F'
    select case ( j )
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
    call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
                r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
    select case ( j )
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
    call print_array('x', x_r, 2*n)
    call print_array('b', b_r, 2*n)
    call print_array('ferr', ferr, nrhs)
    call print_array('berr', berr, nrhs)
    call print_array('r', r, n)
    call print_array('c', c, n)
    call end_test()
  end do

  ! nrhs_zero (ticket 0039): NRHS = 0, FACT='N'. No quick return: A is still
  ! factored, RCOND and the reciprocal pivot growth factor are computed.
  n = 3; nrhs = 0; fact = 'N'; trans = 'N'; equed = 'N'
  a(1) = (1.0d0, 1.0d0);   a(2) = (4.0d0, -1.0d0);  a(3) = (0.5d0, 2.0d0)
  a(4) = (1.0d0, 0.5d0);   a(5) = (3.0d0, 2.0d0);   a(6) = (5.0d0, -0.5d0)
  a(7) = (3.0d0, 0.1d0);   a(8) = (1.0d0, 0.3d0);   a(9) = (2.0d0, 1.0d0)
  af(1:9) = (-7.0d0, -7.0d0); ipiv(1:3) = 0; rcond = -7.0d0; rwork(1) = -7.0d0
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  call begin_test('nrhs_zero')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('af', af_r, 2*n*n)
  call print_int_array('ipiv', ipiv, n)
  call print_char('equed', equed)
  call print_scalar('rpvgrw', rwork(1))
  call end_test()

  ! nrhs_zero_equil (ticket 0039): NRHS = 0, FACT='E' on a matrix that
  ! equilibrates
  n = 3; nrhs = 0; fact = 'E'; trans = 'N'; equed = 'N'
  a(1) = (1.0d6, 0.0d0);  a(2) = (1.0d0, 0.0d0);  a(3) = (1.0d0, 0.0d0)
  a(4) = (1.0d0, 0.0d0);  a(5) = (1.0d-3, 0.0d0); a(6) = (1.0d0, 0.0d0)
  a(7) = (1.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0);  a(9) = (1.0d3, 0.0d0)
  af(1:9) = (-7.0d0, -7.0d0); ipiv(1:3) = 0; rcond = -7.0d0; rwork(1) = -7.0d0
  call zgesvx(fact, trans, n, nrhs, a, n, af, n, ipiv, equed, &
              r, c, b, n, x, n, rcond, ferr, berr, work, rwork, info)
  call begin_test('nrhs_zero_equil')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('a', a_r, 2*n*n)
  call print_array('af', af_r, 2*n*n)
  call print_int_array('ipiv', ipiv, n)
  call print_char('equed', equed)
  call print_array('r', r, n)
  call print_array('c', c, n)
  call print_scalar('rpvgrw', rwork(1))
  call end_test()

  ! n_zero_nrhs2 (ticket 0039): N = 0, NRHS = 2. RCOND = 1, FERR = BERR = 0,
  ! RWORK(1) = 1.
  n = 0; nrhs = 2; fact = 'N'; trans = 'N'; equed = 'N'
  ferr(1:2) = -7.0d0; berr(1:2) = -7.0d0; rcond = -7.0d0; rwork(1) = -7.0d0
  call zgesvx(fact, trans, n, nrhs, a, 1, af, 1, ipiv, equed, &
              r, c, b, 1, x, 1, rcond, ferr, berr, work, rwork, info)
  call begin_test('n_zero_nrhs2')
  call print_int('info', info)
  call print_scalar('rcond', rcond)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call print_scalar('rpvgrw', rwork(1))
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

! The reference XERBLA prints and STOPs; this one does nothing, so the program
! can record the INFO of an invalid-argument case and go on.
subroutine xerbla( srname, info )
  character(len=*) :: srname
  integer :: info
end subroutine xerbla
