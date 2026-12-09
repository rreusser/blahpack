program test_zgbsvx
  use test_utils
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  ! Signed-zero case (ticket 0152)
  complex*16 :: sz_a(9), sz_af(9), sz_b(6), sz_x(6), sz_z(6), sz_work(20)
  double precision :: sz_br(12), sz_xr(12), sz_r(3), sz_c(3), sz_ferr(2), sz_berr(2)
  double precision :: sz_rwork(20), sz_rcond, sz_nz
  equivalence (sz_b, sz_br)
  equivalence (sz_x, sz_xr)
  character :: sz_eq
  integer :: sz_ipiv(3), sz_k, sz_info
  ! Ticket 0146: complex modulus. A = [ p 0 ; z0 0 ] (N = 2, KL = 1, KU = 0)
  ! with p = a(1+i), a = 2.21d57, so IZAMAX pivots on p (|re|+|im| larger)
  ! while |z0| > |p|. U is singular at column 2 (INFO = 2), and
  ! RWORK(1) = ANORM / ZLANTB('M', U) = |z0| / |p|, with |z0| from the
  ! reference's ABS (libm hypot): 0x4BE02EEB2FBD5E1C.
  complex*16 :: ab(2, 2), afb(3, 2), b(2, 1), x(2, 1), work(4)
  double precision :: r(2), c(2), ferr(1), berr(1), rwork(4), rcond
  integer :: ipiv(2), info
  character :: equed
  external :: zgbsvx
  ! FACT='F' with EQUED='B', and the NaN singular pivot-growth case (ticket 0058)
  complex*16 :: e_ab(3, 4), e_afb(4, 4), e_b(4, 1), e_x(4, 1), e_work(8)
  double precision :: e_xr(8), e_r(4), e_c(4), e_ferr(1), e_berr(1), e_rwork(4), e_rcond
  equivalence (e_x, e_xr)
  integer :: e_ipiv(4), e_info, e_j, e_k
  character :: e_eq, e_tr
  ! Invalid scale factors (ticket 0165), NRHS = 0 and N = 0 (ticket 0039)
  double precision :: e_br(8), e_afbr(32), e_abr(24), n_ferr(2), n_berr(2)
  equivalence (e_b, e_br)
  equivalence (e_afb, e_afbr)
  equivalence (e_ab, e_abr)

  ab = (0.0d0, 0.0d0)
  ab(1, 1) = dcmplx( 2.21d57, 2.21d57 )
  ab(2, 1) = dcmplx( 2.6925073999222928d+57, 1.6816266569090004d+57 )
  b = (1.0d0, 0.0d0)
  equed = 'N'
  call zgbsvx( 'N', 'N', 2, 1, 0, 1, ab, 2, afb, 3, ipiv, equed, r, c, &
               b, 2, x, 2, rcond, ferr, berr, work, rwork, info )
  call begin_test( 'modulus_singular_rpvgrw' )
  call print_int( 'info', info )
  call print_scalar( 'rpvgrw', rwork(1) )
  call print_scalar( 'rcond', rcond )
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
  sz_a(1) = (-1.0d0, 0.0d0); sz_a(2) = (-1.0d0, 0.0d0); sz_a(3) = (-1.0d0, 0.0d0)
  sz_af = sz_a
  do sz_k = 1, 6
    sz_b(sz_k) = sz_z(sz_k)
  end do
  sz_x = (0.0d0, 0.0d0)
  sz_eq = 'B'
  call zgbsvx('F', 'N', 3, 0, 0, 2, sz_a, 1, sz_af, 1, sz_ipiv, sz_eq, sz_r, sz_c, &
              sz_b, 3, sz_x, 3, sz_rcond, sz_ferr, sz_berr, sz_work, sz_rwork, sz_info)
  call print_int('info_notrans', sz_info)
  call print_bits('b_notrans', sz_br, 12)
  call print_bits('x_notrans', sz_xr, 12)
  sz_a = (0.0d0, 0.0d0)
  sz_a(1) = (-1.0d0, 0.0d0); sz_a(2) = (-1.0d0, 0.0d0); sz_a(3) = (-1.0d0, 0.0d0)
  sz_af = sz_a
  do sz_k = 1, 6
    sz_b(sz_k) = sz_z(sz_k)
  end do
  sz_x = (0.0d0, 0.0d0)
  sz_eq = 'B'
  call zgbsvx('F', 'C', 3, 0, 0, 2, sz_a, 1, sz_af, 1, sz_ipiv, sz_eq, sz_r, sz_c, &
              sz_b, 3, sz_x, 3, sz_rcond, sz_ferr, sz_berr, sz_work, sz_rwork, sz_info)
  call print_int('info_trans', sz_info)
  call print_bits('b_trans', sz_br, 12)
  call print_bits('x_trans', sz_xr, 12)
  call end_test()
  ! FACT='F', EQUED='B' with supplied R and C (4x4 tridiagonal A factored
  ! with FACT='N' first): ROWCND and COLCND come from R and C (smallest and
  ! largest not first), FERR is divided by them. TRANS = 'N' and 'C'.
  do e_k = 1, 2
    e_ab = (0.0d0, 0.0d0)
    do e_j = 1, 4
      e_ab(1, e_j) = (0.5d0, -1.0d0)
      e_ab(2, e_j) = (4.0d0, 1.0d0)
      e_ab(3, e_j) = (-1.0d0, 0.5d0)
    end do
    e_ab(1, 1) = (0.0d0, 0.0d0); e_ab(3, 4) = (0.0d0, 0.0d0)
    e_b = (1.0d0, 0.0d0)
    e_eq = 'N'
    call zgbsvx( 'N', 'N', 4, 1, 1, 1, e_ab, 3, e_afb, 4, e_ipiv, e_eq, e_r, e_c, &
                 e_b, 4, e_x, 4, e_rcond, e_ferr, e_berr, e_work, e_rwork, e_info )
    e_b(1, 1) = (5.0d0, 1.0d0); e_b(2, 1) = (-8.0d0, 2.0d0)
    e_b(3, 1) = (0.5d0, -3.0d0); e_b(4, 1) = (16.0d0, 0.25d0)
    e_r(1) = 0.5d0; e_r(2) = 4.0d0; e_r(3) = 0.25d0; e_r(4) = 2.0d0
    e_c(1) = 3.0d0; e_c(2) = 0.125d0; e_c(3) = 8.0d0; e_c(4) = 1.0d0
    e_eq = 'B'
    e_tr = 'N'
    if ( e_k == 2 ) e_tr = 'C'
    e_x = (0.0d0, 0.0d0)
    call zgbsvx( 'F', e_tr, 4, 1, 1, 1, e_ab, 3, e_afb, 4, e_ipiv, e_eq, e_r, e_c, &
                 e_b, 4, e_x, 4, e_rcond, e_ferr, e_berr, e_work, e_rwork, e_info )
    if ( e_k == 1 ) then
      call begin_test('factored_equed_both_notrans')
    else
      call begin_test('factored_equed_both_conjtrans')
    end if
    call print_array('x', e_xr, 8)
    call print_array('ferr', e_ferr, 1)
    call print_array('berr', e_berr, 1)
    call print_scalar('rcond', e_rcond)
    call print_scalar('rpvgrw', e_rwork(1))
    call print_int('info', e_info)
    call end_test()
  end do

  ! Zero pivot in column 2 (INFO = 2) with a NaN in column 2 of A below the
  ! pivot: the reciprocal pivot growth takes the MAX over the leading INFO
  ! columns of A, and MAX ignores the NaN.
  ! A = [1 1 0; 2 2 1; 0 NaN 1]: rows swapped, row 2 eliminates to 0.
  e_ab = (0.0d0, 0.0d0)
  e_ab(2, 1) = (1.0d0, 0.0d0); e_ab(3, 1) = (2.0d0, 0.0d0)
  e_ab(1, 2) = (1.0d0, 0.0d0); e_ab(2, 2) = (2.0d0, 0.0d0)
  e_ab(3, 2) = dcmplx( ieee_value( 0.0d0, ieee_quiet_nan ), 0.0d0 )
  e_ab(1, 3) = (1.0d0, 0.0d0); e_ab(2, 3) = (1.0d0, 0.0d0)
  e_b = (1.0d0, 0.0d0)
  e_eq = 'N'
  e_rwork = 0.0d0
  call zgbsvx( 'N', 'N', 3, 1, 1, 1, e_ab, 3, e_afb, 4, e_ipiv, e_eq, e_r, e_c, &
               e_b, 4, e_x, 4, e_rcond, e_ferr, e_berr, e_work, e_rwork, e_info )
  call begin_test('singular_nan_below_pivot')
  call print_int('info', e_info)
  call print_scalar('rcond', e_rcond)
  if ( e_rwork(1) /= e_rwork(1) ) then
    call print_scalar('rpvgrw', 0.0d0)
    call print_int('rpvgrw_nan', 1)
  else
    call print_scalar('rpvgrw', e_rwork(1))
    call print_int('rpvgrw_nan', 0)
  end if
  call end_test()


  ! FACT='F' with a scale factor that is not positive (ticket 0165): the
  ! reference returns INFO = -13 (R) or -14 (C) before touching anything.
  ! X, FERR, BERR, RCOND and RWORK(1) are preset to -7 to show it.
  do e_k = 1, 5
    call factor_tridiag()
    e_r(1) = 0.5d0; e_r(2) = 4.0d0; e_r(3) = 0.25d0; e_r(4) = 2.0d0
    e_c(1) = 3.0d0; e_c(2) = 0.125d0; e_c(3) = 8.0d0; e_c(4) = 1.0d0
    select case ( e_k )
    case ( 1 )
      e_eq = 'R'; e_r(2) = 0.0d0
    case ( 2 )
      e_eq = 'R'; e_r(3) = -1.0d0
    case ( 3 )
      e_eq = 'C'; e_c(2) = 0.0d0
    case ( 4 )
      e_eq = 'C'; e_c(4) = -2.0d0
    case ( 5 )
      e_eq = 'B'; e_r(1) = -1.0d0; e_c(3) = 0.0d0
    end select
    e_x = (-7.0d0, -7.0d0)
    e_ferr = -7.0d0; e_berr = -7.0d0; e_rcond = -7.0d0; e_rwork = -7.0d0
    call zgbsvx( 'F', 'N', 4, 1, 1, 1, e_ab, 3, e_afb, 4, e_ipiv, e_eq, e_r, e_c, &
                 e_b, 4, e_x, 4, e_rcond, e_ferr, e_berr, e_work, e_rwork, e_info )
    select case ( e_k )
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
    call print_int('info', e_info)
    call print_char('equed', e_eq)
    call print_array('x', e_xr, 8)
    call print_array('ferr', e_ferr, 1)
    call print_array('berr', e_berr, 1)
    call print_scalar('rcond', e_rcond)
    call print_scalar('rpvgrw', e_rwork(1))
    call print_array('b', e_br, 8)
    call print_array('r', e_r, 4)
    call print_array('c', e_c, 4)
    call print_array('afb', e_afbr, 32)
    call end_test()
  end do

  ! NRHS = 0, FACT='N' (ticket 0039): no quick return; the reference still
  ! factors A and sets RCOND and the pivot growth RWORK(1).
  call set_asymmetric()
  e_afb = (0.0d0, 0.0d0); e_ipiv = 0; e_eq = 'N'
  e_rcond = -7.0d0; e_rwork = 0.0d0
  call zgbsvx( 'N', 'N', 4, 1, 1, 0, e_ab, 3, e_afb, 4, e_ipiv, e_eq, e_r, e_c, &
               e_b, 4, e_x, 4, e_rcond, e_ferr, e_berr, e_work, e_rwork, e_info )
  call begin_test('nrhs_zero')
  call print_int('info', e_info)
  call print_scalar('rcond', e_rcond)
  call print_scalar('rpvgrw', e_rwork(1))
  call print_char('equed', e_eq)
  call print_array('afb', e_afbr, 32)
  call print_int_array('ipiv', e_ipiv, 4)
  call end_test()

  ! NRHS = 0, FACT='E' on the same matrix with row 2 scaled by 1e4 and row 3
  ! by 1e-3: the reference equilibrates, factors, and sets RCOND.
  call set_asymmetric()
  e_ab(3, 1) = e_ab(3, 1) * 1.0d4; e_ab(2, 2) = e_ab(2, 2) * 1.0d4
  e_ab(1, 3) = e_ab(1, 3) * 1.0d4
  e_ab(3, 2) = e_ab(3, 2) * 1.0d-3; e_ab(2, 3) = e_ab(2, 3) * 1.0d-3
  e_ab(1, 4) = e_ab(1, 4) * 1.0d-3
  e_afb = (0.0d0, 0.0d0); e_ipiv = 0; e_eq = 'N'; e_r = 0.0d0; e_c = 0.0d0
  e_rcond = -7.0d0; e_rwork = 0.0d0
  call zgbsvx( 'E', 'N', 4, 1, 1, 0, e_ab, 3, e_afb, 4, e_ipiv, e_eq, e_r, e_c, &
               e_b, 4, e_x, 4, e_rcond, e_ferr, e_berr, e_work, e_rwork, e_info )
  call begin_test('nrhs_zero_equil')
  call print_int('info', e_info)
  call print_scalar('rcond', e_rcond)
  call print_scalar('rpvgrw', e_rwork(1))
  call print_char('equed', e_eq)
  call print_array('r', e_r, 4)
  call print_array('c', e_c, 4)
  call print_array('ab', e_abr, 24)
  call print_array('afb', e_afbr, 32)
  call print_int_array('ipiv', e_ipiv, 4)
  call end_test()

  ! N = 0, NRHS = 2 (ticket 0039): RCOND = 1, FERR = BERR = 0, RWORK(1) = 1.
  ! Outputs preset to -7.
  e_eq = 'N'
  n_ferr = -7.0d0; n_berr = -7.0d0; e_rcond = -7.0d0; e_rwork = -7.0d0
  call zgbsvx( 'N', 'N', 0, 0, 0, 2, e_ab, 1, e_afb, 1, e_ipiv, e_eq, e_r, e_c, &
               e_b, 1, e_x, 1, e_rcond, n_ferr, n_berr, e_work, e_rwork, e_info )
  call begin_test('n_zero_nrhs2')
  call print_int('info', e_info)
  call print_scalar('rcond', e_rcond)
  call print_array('ferr', n_ferr, 2)
  call print_array('berr', n_berr, 2)
  call print_scalar('rpvgrw', e_rwork(1))
  call print_char('equed', e_eq)
  call end_test()

contains

  ! 4x4 tridiagonal A (super 0.5-i, diag 4+i, sub -1+0.5i) factored with
  ! FACT='N' into e_afb/e_ipiv; leaves e_b = [5+i, -8+2i, 0.5-3i, 16+0.25i].
  subroutine factor_tridiag()
    integer :: j
    e_ab = (0.0d0, 0.0d0)
    do j = 1, 4
      e_ab(1, j) = (0.5d0, -1.0d0)
      e_ab(2, j) = (4.0d0, 1.0d0)
      e_ab(3, j) = (-1.0d0, 0.5d0)
    end do
    e_ab(1, 1) = (0.0d0, 0.0d0); e_ab(3, 4) = (0.0d0, 0.0d0)
    e_afb = (0.0d0, 0.0d0)
    e_b = (1.0d0, 0.0d0)
    e_eq = 'N'
    call zgbsvx( 'N', 'N', 4, 1, 1, 1, e_ab, 3, e_afb, 4, e_ipiv, e_eq, e_r, e_c, &
                 e_b, 4, e_x, 4, e_rcond, e_ferr, e_berr, e_work, e_rwork, e_info )
    e_b(1, 1) = (5.0d0, 1.0d0); e_b(2, 1) = (-8.0d0, 2.0d0)
    e_b(3, 1) = (0.5d0, -3.0d0); e_b(4, 1) = (16.0d0, 0.25d0)
  end subroutine

  ! 4x4 asymmetric band A (KL = KU = 1): super [3+i, 2-i, 3+0.5i],
  ! diag [2+i, 5, 4-i, 6+2i], sub [1-i, 1+2i, 2]
  subroutine set_asymmetric()
    e_ab = (0.0d0, 0.0d0)
    e_ab(2, 1) = (2.0d0, 1.0d0);  e_ab(3, 1) = (1.0d0, -1.0d0)
    e_ab(1, 2) = (3.0d0, 1.0d0);  e_ab(2, 2) = (5.0d0, 0.0d0);  e_ab(3, 2) = (1.0d0, 2.0d0)
    e_ab(1, 3) = (2.0d0, -1.0d0); e_ab(2, 3) = (4.0d0, -1.0d0); e_ab(3, 3) = (2.0d0, 0.0d0)
    e_ab(1, 4) = (3.0d0, 0.5d0);  e_ab(2, 4) = (6.0d0, 2.0d0)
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

! Reference XERBLA prints and STOPs; this one does nothing, so the program
! can record the INFO of an invalid-argument case and go on.
subroutine xerbla( srname, info )
  character(len=*) :: srname
  integer :: info
end subroutine xerbla
