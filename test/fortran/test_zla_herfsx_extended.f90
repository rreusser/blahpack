program test_zla_herfsx_extended
  use test_utils
  implicit none

  integer, parameter :: N = 4
  integer, parameter :: NRHSMAX = 2
  integer, parameter :: N_ERR_BNDS = 3

  complex*16 :: a(N*N), af(N*N), work(64)
  complex*16 :: b(N*NRHSMAX), y(N*NRHSMAX), y0(N*NRHSMAX)
  complex*16 :: res(N), dy(N), y_tail(N)
  double precision :: a_r(2*N*N), af_r(2*N*N)
  double precision :: b_r(2*N*NRHSMAX), y_r(2*N*NRHSMAX), y0_r(2*N*NRHSMAX)
  equivalence (a, a_r)
  equivalence (af, af_r)
  equivalence (b, b_r)
  equivalence (y, y_r)
  equivalence (y0, y0_r)

  double precision :: c(N), ayb(N), berr_out(NRHSMAX)
  double precision :: err_bnds_norm(NRHSMAX*N_ERR_BNDS)
  double precision :: err_bnds_comp(NRHSMAX*N_ERR_BNDS)
  integer :: ipiv(N), nrhs, info, prec_type, ithresh, n_norms
  double precision :: rcond, rthresh, dz_ub
  logical :: colequ, ignore_cwise

  prec_type = 1
  rthresh = 0.5d0
  dz_ub = 0.25d0
  rcond = 1.0d-10
  ignore_cwise = .false.
  n_norms = 2

  ! ============================================================
  ! Case 1: upper, 2 RHS, Y from ZHETRS, no column equilibration.
  ! Hermitian indefinite 4x4 (same matrix as the JS tests).
  ! ============================================================
  call build_a()
  nrhs = 2
  call build_b()
  af = a
  call zhetrf('U', N, af, N, ipiv, work, 64, info)
  if (info /= 0) stop 'zhetrf failed upper'
  y = b
  call zhetrs('U', N, nrhs, af, N, ipiv, y, N, info)
  y0 = y
  colequ = .false.
  c = 1.0d0
  ithresh = 10
  call run_case('U', 'upper_two_rhs')

  ! ============================================================
  ! Case 2: lower, 1 RHS, zero initial Y, column equilibration:
  ! several refinement steps, componentwise ratio DZ_Z tracked.
  ! ============================================================
  call build_a()
  nrhs = 1
  call build_b()
  af = a
  call zhetrf('L', N, af, N, ipiv, work, 64, info)
  if (info /= 0) stop 'zhetrf failed lower'
  y = (0.0d0, 0.0d0)
  y0 = y
  colequ = .true.
  c(1) = 0.5d0; c(2) = 2.0d0; c(3) = 1.0d0; c(4) = 1.5d0
  ithresh = 30
  call run_case('L', 'lower_zero_y_colequ')

  ! ============================================================
  ! Case 3: upper, 1 RHS, zero initial Y, no equilibration.
  ! ============================================================
  call build_a()
  nrhs = 1
  call build_b()
  af = a
  call zhetrf('U', N, af, N, ipiv, work, 64, info)
  if (info /= 0) stop 'zhetrf failed upper zero'
  y = (0.0d0, 0.0d0)
  y0 = y
  colequ = .false.
  c = 1.0d0
  ithresh = 30
  call run_case('U', 'upper_zero_y')

  ! ============================================================
  ! Case 4: case 3 with a negative PREC_TYPE. The reference has no
  ! PREC_TYPE check: it refines exactly as for PREC_TYPE = 1.
  ! ============================================================
  call build_a()
  nrhs = 1
  call build_b()
  af = a
  call zhetrf('U', N, af, N, ipiv, work, 64, info)
  if (info /= 0) stop 'zhetrf failed upper neg prec'
  y = (0.0d0, 0.0d0)
  y0 = y
  colequ = .false.
  c = 1.0d0
  ithresh = 30
  prec_type = -1
  call run_case('U', 'upper_neg_prec_type')
  prec_type = 1

contains

  subroutine build_a()
    a = (0.0d0, 0.0d0)
    a(1)  = (4.0d0, 0.0d0)
    a(6)  = (6.0d0, 0.0d0)
    a(11) = (5.0d0, 0.0d0)
    a(16) = (7.0d0, 0.0d0)
    a(5)  = (1.0d0, 2.0d0);  a(2)  = (1.0d0, -2.0d0)
    a(9)  = (3.0d0, -1.0d0); a(3)  = (3.0d0, 1.0d0)
    a(13) = (0.5d0, 0.5d0);  a(4)  = (0.5d0, -0.5d0)
    a(10) = (2.0d0, 1.0d0);  a(7)  = (2.0d0, -1.0d0)
    a(14) = (1.0d0, -2.0d0); a(8)  = (1.0d0, 2.0d0)
    a(15) = (3.0d0, 0.5d0);  a(12) = (3.0d0, -0.5d0)
  end subroutine

  subroutine build_b()
    b = (0.0d0, 0.0d0)
    b(1) = (1.0d0, 0.0d0); b(2) = (2.0d0, 1.0d0)
    b(3) = (-1.0d0, 3.0d0); b(4) = (0.5d0, -0.5d0)
    b(5) = (0.0d0, 1.0d0); b(6) = (1.0d0, 0.0d0)
    b(7) = (2.0d0, -1.0d0); b(8) = (-1.0d0, 2.0d0)
  end subroutine

  subroutine run_case(uplo, name)
    character(len=1), intent(in) :: uplo
    character(len=*), intent(in) :: name
    integer :: k

    do k = 1, nrhs * N_ERR_BNDS
      err_bnds_norm(k) = 1.0d0
      err_bnds_comp(k) = 1.0d0
    end do
    berr_out = 0.0d0
    info = 0
    call zla_herfsx_extended(prec_type, uplo, N, nrhs, a, N, af, N, &
         ipiv, colequ, c, b, N, y, N, berr_out, n_norms, &
         err_bnds_norm, err_bnds_comp, res, ayb, dy, y_tail, &
         rcond, ithresh, rthresh, dz_ub, ignore_cwise, info)

    call begin_test(name)
    call print_int('N', N)
    call print_int('nrhs', nrhs)
    call print_int('ithresh', ithresh)
    call print_int('colequ', merge(1, 0, colequ))
    call print_array('A', a_r, 2*N*N)
    call print_array('AF', af_r, 2*N*N)
    call print_int_array('IPIV', ipiv, N)
    call print_array('B', b_r, 2*N*nrhs)
    call print_array('Y0', y0_r, 2*N*nrhs)
    call print_array('c', c, N)
    call print_int('info', info)
    call print_array('y', y_r, 2*N*nrhs)
    call print_array('berr_out', berr_out, nrhs)
    call print_array('err_bnds_norm', err_bnds_norm, nrhs*N_ERR_BNDS)
    call print_array('err_bnds_comp', err_bnds_comp, nrhs*N_ERR_BNDS)
    call end_test()
  end subroutine

end program

! XBLAS stubs (ticket 0144). The reference ZLA_PORFSX_EXTENDED calls the
! extended-precision BLAS_ZHEMV_X / BLAS_ZHEMV2_X, which reference LAPACK does
! not ship. The JS port computes every residual with plain ZHEMV on Y alone
! (Y_TAIL is not added: in base precision A*Y_TAIL is below the rounding
! error of A*Y), so both stubs do the same.
subroutine BLAS_ZHEMV_X(uplo, n, alpha, a, lda, x, incx, beta, y, incy, prec_type)
  implicit none
  integer :: uplo, n, lda, incx, incy, prec_type
  complex*16 :: alpha, beta
  complex*16 :: a(lda, *), x(*), y(*)
  call ZHEMV(merge('U', 'L', uplo == 121), n, alpha, a, lda, x, incx, beta, y, incy)
end subroutine

subroutine BLAS_ZHEMV2_X(uplo, n, alpha, a, lda, x, x_tail, incx, beta, y, incy, prec_type)
  implicit none
  integer :: uplo, n, lda, incx, incy, prec_type
  complex*16 :: alpha, beta
  complex*16 :: a(lda, *), x(*), x_tail(*), y(*)
  call ZHEMV(merge('U', 'L', uplo == 121), n, alpha, a, lda, x, incx, beta, y, incy)
end subroutine
