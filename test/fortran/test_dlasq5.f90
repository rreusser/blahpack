program test_dlasq5
  use test_utils
  implicit none

  double precision :: z(40), dmin, dmin1, dmin2, dn, dnm1, dnm2
  double precision :: tau, sigma, eps
  integer :: i

  ! Machine epsilon
  eps = 2.220446049250313D-016

  ! Test 1: basic operation, n=5, pp=0, tau=0.1, ieee=.true.
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 5.0d0;  z(14) = 0.2d0;  z(15) = 5.0d0;  z(16) = 0.2d0
  z(17) = 1.0d0;  z(18) = 0.0d0;  z(19) = 1.0d0;  z(20) = 0.0d0

  tau = 0.1d0
  sigma = 1.0d0

  call dlasq5(1, 5, z, 0, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .true., eps)

  call begin_test('basic_ieee_pp0')
  call print_array('z', z, 20)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Test 2: pp=1, ieee=.true.
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 5.0d0;  z(14) = 0.2d0;  z(15) = 5.0d0;  z(16) = 0.2d0
  z(17) = 1.0d0;  z(18) = 0.0d0;  z(19) = 1.0d0;  z(20) = 0.0d0

  tau = 0.1d0
  sigma = 1.0d0

  call dlasq5(1, 5, z, 1, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .true., eps)

  call begin_test('basic_ieee_pp1')
  call print_array('z', z, 20)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Test 3: quick return (n0 - i0 - 1 <= 0)
  z = 0.0d0
  z(1) = 1.0d0; z(2) = 0.5d0; z(3) = 1.0d0; z(4) = 0.5d0
  tau = 0.1d0; sigma = 1.0d0
  dmin = -999.0d0; dmin1 = -999.0d0; dmin2 = -999.0d0
  dn = -999.0d0; dnm1 = -999.0d0; dnm2 = -999.0d0

  call dlasq5(1, 2, z, 0, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .true., eps)

  call begin_test('quick_return')
  call print_scalar('dmin', dmin)
  call print_scalar('dn', dn)
  call end_test()

  ! Test 4: tau=0, pp=0, ieee=.true.
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 5.0d0;  z(14) = 0.2d0;  z(15) = 5.0d0;  z(16) = 0.2d0
  z(17) = 1.0d0;  z(18) = 0.0d0;  z(19) = 1.0d0;  z(20) = 0.0d0

  tau = 0.0d0
  sigma = 1.0d0

  call dlasq5(1, 5, z, 0, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .true., eps)

  call begin_test('tau_zero_ieee_pp0')
  call print_array('z', z, 20)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Test 5: non-IEEE, pp=0
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 5.0d0;  z(14) = 0.2d0;  z(15) = 5.0d0;  z(16) = 0.2d0
  z(17) = 1.0d0;  z(18) = 0.0d0;  z(19) = 1.0d0;  z(20) = 0.0d0

  tau = 0.1d0
  sigma = 1.0d0

  call dlasq5(1, 5, z, 0, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .false., eps)

  call begin_test('non_ieee_pp0')
  call print_array('z', z, 20)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Test 6: tau_zero, non-IEEE, pp=0
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 5.0d0;  z(14) = 0.2d0;  z(15) = 5.0d0;  z(16) = 0.2d0
  z(17) = 1.0d0;  z(18) = 0.0d0;  z(19) = 1.0d0;  z(20) = 0.0d0

  tau = 0.0d0
  sigma = 1.0d0

  call dlasq5(1, 5, z, 0, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .false., eps)

  call begin_test('tau_zero_non_ieee_pp0')
  call print_array('z', z, 20)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Test 7: tau_zero, non-IEEE, pp=1
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 5.0d0;  z(14) = 0.2d0;  z(15) = 5.0d0;  z(16) = 0.2d0
  z(17) = 1.0d0;  z(18) = 0.0d0;  z(19) = 1.0d0;  z(20) = 0.0d0

  tau = 0.0d0
  sigma = 1.0d0

  call dlasq5(1, 5, z, 1, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .false., eps)

  call begin_test('tau_zero_non_ieee_pp1')
  call print_array('z', z, 20)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Test 8: n0=4, smaller problem
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 5.0d0;  z(14) = 0.2d0;  z(15) = 5.0d0;  z(16) = 0.2d0

  tau = 0.2d0
  sigma = 0.5d0

  call dlasq5(1, 4, z, 0, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .true., eps)

  call begin_test('n4_ieee_pp0')
  call print_array('z', z, 16)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Test 9: n0=3, minimal problem
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0

  tau = 0.1d0
  sigma = 0.5d0

  call dlasq5(1, 3, z, 0, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .true., eps)

  call begin_test('n3_ieee_pp0')
  call print_array('z', z, 12)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Test 10: non-IEEE, pp=1, tau != 0
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 5.0d0;  z(14) = 0.2d0;  z(15) = 5.0d0;  z(16) = 0.2d0
  z(17) = 1.0d0;  z(18) = 0.0d0;  z(19) = 1.0d0;  z(20) = 0.0d0

  tau = 0.1d0
  sigma = 1.0d0

  call dlasq5(1, 5, z, 1, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .false., eps)

  call begin_test('non_ieee_pp1')
  call print_array('z', z, 20)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Test 11: tau=0, IEEE, pp=1
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 5.0d0;  z(14) = 0.2d0;  z(15) = 5.0d0;  z(16) = 0.2d0
  z(17) = 1.0d0;  z(18) = 0.0d0;  z(19) = 1.0d0;  z(20) = 0.0d0

  tau = 0.0d0
  sigma = 1.0d0

  call dlasq5(1, 5, z, 1, tau, sigma, dmin, dmin1, dmin2, dn, &
              dnm1, dnm2, .true., eps)

  call begin_test('tau_zero_ieee_pp1')
  call print_array('z', z, 20)
  call print_scalar('dmin', dmin)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dnm1', dnm1)
  call print_scalar('dnm2', dnm2)
  call end_test()

  ! Cases mutation-testing the tau = 0 set-up and the non-IEEE loop.
  ! Output slots start at 7 so a skipped store shows.

  ! tau = 0, n0 = 3 (no loop): EMIN is Z(5) as set up, stored to Z(12)
  z = 7.0d0
  z(1) = 4.0d0; z(3) = 1.0d0; z(5) = 3.0d0; z(7) = 0.5d0; z(9) = 2.0d0
  call run_case('tau_zero_n3_ieee_pp0', 3, 0, 0.0d0, 1.0d0, .true.)

  ! tau = 0, non-IEEE, a negative q(1): returns in the first loop step
  ! with DMIN1 = -Z(1) as set up
  z = 7.0d0
  z(1) = -1.0d0; z(3) = 1.0d0; z(5) = 3.0d0; z(7) = 0.5d0
  z(9) = 2.0d0; z(11) = 0.3d0; z(13) = 5.0d0; z(15) = 0.2d0; z(17) = 1.0d0
  call run_case('tau_zero_non_ieee_negq1_pp0', 5, 0, 0.0d0, 1.0d0, .false.)

  ! tau /= 0, non-IEEE, pp = 1: every step runs; the loop's e's set EMIN
  z = 7.0d0
  z(2) = 4.0d0; z(4) = 1.0d0; z(6) = 3.0d0; z(8) = 0.5d0
  z(10) = 2.0d0; z(12) = 0.3d0; z(14) = 5.0d0; z(16) = 0.2d0; z(18) = 1.0d0
  call run_case('non_ieee_full_pp1', 5, 1, 0.1d0, 1.0d0, .false.)

contains

  subroutine run_case(name, n0, pp, tau0, sigma0, ieee)
    character(*), intent(in) :: name
    integer, intent(in) :: n0, pp
    double precision, intent(in) :: tau0, sigma0
    logical, intent(in) :: ieee
    double precision :: zin(20)
    zin = z(1:20)
    ! An early RETURN leaves the outputs it has not reached as they were
    dmin = -999.0d0; dmin1 = -999.0d0; dmin2 = -999.0d0
    dn = -999.0d0; dnm1 = -999.0d0; dnm2 = -999.0d0
    ! DLASQ5 may reset TAU: pass a variable, not the constant argument
    tau = tau0
    sigma = sigma0
    call dlasq5(1, n0, z, pp, tau, sigma, dmin, dmin1, dmin2, dn, &
                dnm1, dnm2, ieee, eps)
    call begin_test(name)
    call print_int('n0', n0)
    call print_int('pp', pp)
    call print_scalar('tau', tau0)
    call print_scalar('sigma', sigma0)
    if (ieee) then
      call print_int('ieee', 1)
    else
      call print_int('ieee', 0)
    end if
    call print_array('zin', zin, 20)
    call print_array('z', z, 20)
    call print_scalar('dmin', dmin)
    call print_scalar('dmin1', dmin1)
    call print_scalar('dmin2', dmin2)
    call print_scalar('dn', dn)
    call print_scalar('dnm1', dnm1)
    call print_scalar('dnm2', dnm2)
    call end_test()
  end subroutine

end program
