program test_dlasq3
  use test_utils
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf, ieee_quiet_nan, ieee_is_nan
  implicit none

  double precision :: z(80), dmin, dmin1, dmin2, dn, dn1, dn2
  double precision :: sigma, desig, qmax, tau, g
  integer :: i0, n0, pp, nfail, iter, ndiv, ttype, k
  integer :: znan(16)
  logical :: ieee
  double precision :: tolv, tol2v, dv, dnm1v
  double precision, external :: dlamch

  ! ============================================================
  ! Test 1: N0 < I0 — immediate return
  ! ============================================================
  z = 0.0d0
  z(1) = 4.0d0; z(2) = 1.0d0; z(3) = 4.0d0; z(4) = 1.0d0

  i0 = 2; n0 = 1; pp = 0
  dmin = 0.5d0; sigma = 0.0d0; desig = 0.0d0; qmax = 4.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 0.5d0; dmin2 = 0.5d0
  dn = 0.5d0; dn1 = 0.5d0; dn2 = 0.5d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('n0_lt_i0')
  call print_int('n0', n0)
  call print_int('pp', pp)
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_int('nfail', nfail)
  call print_int('iter', iter)
  call print_int('ndiv', ndiv)
  call end_test()

  ! ============================================================
  ! Test 2: N0 == I0 — deflate single eigenvalue
  ! ============================================================
  z = 0.0d0
  z(1) = 4.0d0; z(2) = 1.0d0; z(3) = 4.0d0; z(4) = 1.0d0

  i0 = 1; n0 = 1; pp = 0
  dmin = 0.5d0; sigma = 1.0d0; desig = 0.0d0; qmax = 4.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 0.5d0; dmin2 = 0.5d0
  dn = 0.5d0; dn1 = 0.5d0; dn2 = 0.5d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('n0_eq_i0')
  call print_int('n0', n0)
  call print_scalar('z1', z(1))
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_int('iter', iter)
  call end_test()

  ! ============================================================
  ! Test 3: N0 == I0+1 — 2-eigenvalue deflation
  ! ============================================================
  z = 0.0d0
  ! Set up a 2-element qd array (pp=0)
  z(1) = 4.0d0; z(2) = 0.5d0; z(3) = 4.0d0; z(4) = 0.5d0
  z(5) = 3.0d0; z(6) = 0.0d0; z(7) = 3.0d0; z(8) = 0.0d0

  i0 = 1; n0 = 2; pp = 0
  dmin = 0.5d0; sigma = 1.0d0; desig = 0.0d0; qmax = 4.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 0.5d0; dmin2 = 0.5d0
  dn = 3.0d0; dn1 = 4.0d0; dn2 = 0.5d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('n0_eq_i0_plus_1')
  call print_int('n0', n0)
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_array('z', z, 8)
  call print_int('iter', iter)
  call end_test()

  ! ============================================================
  ! Test 4: Basic N=4 with IEEE arithmetic, pp=0, positive data
  ! This exercises the main dqds path: label 50 → dlasq4 → dlasq5
  ! ============================================================
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 1.0d0;  z(14) = 0.0d0;  z(15) = 1.0d0;  z(16) = 0.0d0

  i0 = 1; n0 = 4; pp = 0
  dmin = 1.0d0; sigma = 0.0d0; desig = 0.0d0; qmax = 4.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 1.0d0; dmin2 = 2.0d0
  dn = 1.0d0; dn1 = 2.0d0; dn2 = 3.0d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('basic_n4_pp0')
  call print_int('n0', n0)
  call print_int('pp', pp)
  call print_scalar('dmin', dmin)
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_scalar('qmax', qmax)
  call print_int('nfail', nfail)
  call print_int('iter', iter)
  call print_int('ndiv', ndiv)
  call print_int('ttype', ttype)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dn1', dn1)
  call print_scalar('dn2', dn2)
  call print_scalar('g', g)
  call print_scalar('tau', tau)
  call print_array('z', z, 16)
  call end_test()

  ! ============================================================
  ! Test 5: N=5 with pp=0, larger problem
  ! ============================================================
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 5.0d0;  z(10) = 0.3d0;  z(11) = 5.0d0;  z(12) = 0.3d0
  z(13) = 2.0d0;  z(14) = 0.2d0;  z(15) = 2.0d0;  z(16) = 0.2d0
  z(17) = 1.5d0;  z(18) = 0.0d0;  z(19) = 1.5d0;  z(20) = 0.0d0

  i0 = 1; n0 = 5; pp = 0
  dmin = 1.5d0; sigma = 0.0d0; desig = 0.0d0; qmax = 5.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 1.5d0; dmin2 = 2.0d0
  dn = 1.5d0; dn1 = 2.0d0; dn2 = 5.0d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('basic_n5_pp0')
  call print_int('n0', n0)
  call print_int('pp', pp)
  call print_scalar('dmin', dmin)
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_scalar('qmax', qmax)
  call print_int('nfail', nfail)
  call print_int('iter', iter)
  call print_int('ndiv', ndiv)
  call print_int('ttype', ttype)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dn1', dn1)
  call print_scalar('dn2', dn2)
  call print_scalar('g', g)
  call print_scalar('tau', tau)
  call print_array('z', z, 20)
  call end_test()

  ! ============================================================
  ! Test 6: pp=2 gets reset to 0
  ! ============================================================
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 1.0d0;  z(14) = 0.0d0;  z(15) = 1.0d0;  z(16) = 0.0d0

  i0 = 1; n0 = 4; pp = 2
  dmin = 1.0d0; sigma = 0.0d0; desig = 0.0d0; qmax = 4.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 1.0d0; dmin2 = 2.0d0
  dn = 1.0d0; dn1 = 2.0d0; dn2 = 3.0d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('pp2_reset')
  call print_int('n0', n0)
  call print_int('pp', pp)
  call print_scalar('dmin', dmin)
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_int('nfail', nfail)
  call print_int('iter', iter)
  call print_int('ndiv', ndiv)
  call print_int('ttype', ttype)
  call print_scalar('tau', tau)
  call print_array('z', z, 16)
  call end_test()

  ! ============================================================
  ! Test 7: dmin <= 0 triggers reversal path
  ! ============================================================
  z = 0.0d0
  z(1)  = 1.0d0;  z(2)  = 0.5d0;  z(3)  = 1.0d0;  z(4)  = 0.5d0
  z(5)  = 2.0d0;  z(6)  = 0.3d0;  z(7)  = 2.0d0;  z(8)  = 0.3d0
  z(9)  = 3.0d0;  z(10) = 0.2d0;  z(11) = 3.0d0;  z(12) = 0.2d0
  z(13) = 4.0d0;  z(14) = 0.0d0;  z(15) = 4.0d0;  z(16) = 0.0d0

  i0 = 1; n0 = 4; pp = 0
  dmin = -0.1d0; sigma = 0.0d0; desig = 0.0d0; qmax = 4.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 1.0d0; dmin2 = 2.0d0
  dn = 4.0d0; dn1 = 3.0d0; dn2 = 2.0d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('dmin_negative_reversal')
  call print_int('n0', n0)
  call print_int('pp', pp)
  call print_scalar('dmin', dmin)
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_scalar('qmax', qmax)
  call print_int('nfail', nfail)
  call print_int('iter', iter)
  call print_int('ndiv', ndiv)
  call print_int('ttype', ttype)
  call print_scalar('dmin1', dmin1)
  call print_scalar('dmin2', dmin2)
  call print_scalar('dn', dn)
  call print_scalar('dn1', dn1)
  call print_scalar('dn2', dn2)
  call print_scalar('tau', tau)
  call print_array('z', z, 16)
  call end_test()

  ! ============================================================
  ! Test 8: non-IEEE arithmetic
  ! ============================================================
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  z(13) = 1.0d0;  z(14) = 0.0d0;  z(15) = 1.0d0;  z(16) = 0.0d0

  i0 = 1; n0 = 4; pp = 0
  dmin = 1.0d0; sigma = 0.0d0; desig = 0.0d0; qmax = 4.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .false.
  ttype = 0; dmin1 = 1.0d0; dmin2 = 2.0d0
  dn = 1.0d0; dn1 = 2.0d0; dn2 = 3.0d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('non_ieee')
  call print_int('n0', n0)
  call print_int('pp', pp)
  call print_scalar('dmin', dmin)
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_int('nfail', nfail)
  call print_int('iter', iter)
  call print_int('ndiv', ndiv)
  call print_int('ttype', ttype)
  call print_scalar('tau', tau)
  call print_array('z', z, 16)
  call end_test()

  ! ============================================================
  ! Test 9: deflation of last eigenvalue (E(N0-1) negligible)
  ! ============================================================
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.3d0;  z(11) = 2.0d0;  z(12) = 0.3d0
  ! Make E(N0-1) = z(14) = z(nn-5) very small to trigger deflation
  z(13) = 5.0d0;  z(14) = 1.0d-30;  z(15) = 5.0d0;  z(16) = 1.0d-30
  z(17) = 1.0d0;  z(18) = 0.0d0;  z(19) = 1.0d0;  z(20) = 0.0d0

  i0 = 1; n0 = 5; pp = 0
  dmin = 1.0d0; sigma = 0.0d0; desig = 0.0d0; qmax = 5.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 1.0d0; dmin2 = 2.0d0
  dn = 1.0d0; dn1 = 5.0d0; dn2 = 2.0d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('deflation_last')
  call print_int('n0', n0)
  call print_int('pp', pp)
  call print_scalar('dmin', dmin)
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_int('nfail', nfail)
  call print_int('iter', iter)
  call print_int('ndiv', ndiv)
  call print_int('ttype', ttype)
  call print_scalar('tau', tau)
  call print_array('z', z, 20)
  call end_test()

  ! ============================================================
  ! Test 10: N=3 minimal problem with deflation first
  ! ============================================================
  z = 0.0d0
  z(1)  = 4.0d0;  z(2)  = 1.0d0;  z(3)  = 4.0d0;  z(4)  = 1.0d0
  z(5)  = 3.0d0;  z(6)  = 0.5d0;  z(7)  = 3.0d0;  z(8)  = 0.5d0
  z(9)  = 2.0d0;  z(10) = 0.0d0;  z(11) = 2.0d0;  z(12) = 0.0d0

  i0 = 1; n0 = 3; pp = 0
  dmin = 2.0d0; sigma = 0.0d0; desig = 0.0d0; qmax = 4.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 2.0d0; dmin2 = 3.0d0
  dn = 2.0d0; dn1 = 3.0d0; dn2 = 4.0d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  call begin_test('n3_minimal')
  call print_int('n0', n0)
  call print_scalar('dmin', dmin)
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_int('nfail', nfail)
  call print_int('iter', iter)
  call print_int('ndiv', ndiv)
  call print_int('ttype', ttype)
  call print_scalar('tau', tau)
  call print_array('z', z, 12)
  call end_test()

  ! ============================================================
  ! Test 11: infinite first q (ticket 0058). gfortran's MIN in DLASQ5 returns
  ! the non-NaN operand, so DMIN is not NaN: DLASQ3 takes a shift (TTYPE = -3,
  ! TAU = 0.5) and returns DMIN = Inf. NaN entries of Z print as 0, flagged in
  ! z_nan; DMIN prints as dmin_is_inf.
  ! ============================================================
  z = 0.0d0
  z(1) = ieee_value( 0.0d0, ieee_positive_inf ); z(2) = z(1); z(3) = 1.0d0; z(4) = 1.0d0
  z(5) = 3.0d0; z(6) = 3.0d0; z(7) = 0.5d0; z(8) = 0.5d0
  z(9) = 2.0d0; z(10) = 2.0d0; z(11) = 0.25d0; z(12) = 0.25d0
  z(13) = 1.0d0; z(14) = 1.0d0; z(15) = 0.0d0; z(16) = 0.0d0

  i0 = 1; n0 = 4; pp = 0
  dmin = 1.0d0; sigma = 1.0d0; desig = 0.25d0; qmax = 10.0d0
  nfail = 0; iter = 0; ndiv = 0; ieee = .true.
  ttype = 0; dmin1 = 2.0d0; dmin2 = 1.0d0
  dn = 1.0d0; dn1 = 2.0d0; dn2 = 3.0d0; g = 0.0d0; tau = 0.0d0

  call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
              iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)

  do k = 1, 16
    znan(k) = 0
    if (ieee_is_nan(z(k))) then
      znan(k) = 1
      z(k) = 0.0d0
    end if
  end do
  if (z(1) > 1.0d300) z(1) = -1.0d0
  if (z(2) > 1.0d300) z(2) = -1.0d0

  call begin_test('inf_q1_minnum')
  call print_int('n0', n0)
  call print_int('dmin_is_inf', merge(1, 0, dmin > 1.0d300))
  call print_scalar('sigma', sigma)
  call print_scalar('desig', desig)
  call print_int('nfail', nfail)
  call print_int('iter', iter)
  call print_int('ndiv', ndiv)
  call print_int('ttype', ttype)
  call print_scalar('tau', tau)
  call print_array('z', z, 16)
  call print_int_array('z_nan', znan, 16)
  call end_test()

  ! ============================================================
  ! Cases mutation-testing the deflation tests, the 2-eigenvalue
  ! formula, the reversal, and the hidden-convergence test. Each
  ! starts from qd_base (q = 4,3,2,1; e = .5,.3,.2,0 in both copies).
  ! A slot set to 7 is never read: a skipped store shows.
  ! ============================================================
  tolv = dlamch('P')*100.0d0
  tol2v = tolv*tolv

  ! E(N0-1) negligible with PP = 1: deflate one, Z(9) = Z(10) + SIGMA,
  ! then two more by the 2x2 formula
  z = 7.0d0
  z(2) = 4.0d0; z(4) = 1.0d0; z(6) = 3.0d0; z(8) = 0.0d0; z(10) = 2.0d0
  call set_state(3, 1, .true.)
  sigma = 0.5d0
  call run_case('deflate1_pp1')

  ! 2x2: Z(NN-3) > Z(NN-7) swaps them, then the S <= T formula
  z = 7.0d0
  z(1) = 1.0d0; z(3) = 0.5d0; z(5) = 3.0d0
  call set_state(2, 0, .true.)
  sigma = 0.25d0
  call run_case('two_by_two_swap')

  ! 2x2: Z(NN-3) = +0, Z(NN-7) = -0, SIGMA = -0: no swap (+0 > -0 is
  ! false), so the signs of the deflated values show which went where
  z = 7.0d0
  z(1) = -0.0d0; z(3) = 0.0d0; z(5) = 0.0d0
  call set_state(2, 0, .true.)
  sigma = -0.0d0
  call run_case('two_by_two_signed_zeros')

  ! 2x2: Z(NN-5) = Z(NN-3)*TOL2 exactly: the formula is skipped
  z = 7.0d0
  z(1) = 0.0d0; z(3) = -tol2v; z(5) = -1.0d0
  call set_state(2, 0, .true.)
  sigma = 0.0d0
  call run_case('two_by_two_tol2_tie')

  ! Z(NN-5) = TOL2*(SIGMA+Z(NN-3)) exactly: E(N0-1) is negligible
  call qd_base()
  call set_state(4, 0, .true.)
  sigma = 0.5d0
  z(11) = tol2v*(sigma + z(13))
  call run_case('deflate_tie_nn5')

  ! Z(NN-2*PP-4) = TOL2*Z(NN-7) exactly: E(N0-1) is negligible
  call qd_base()
  call set_state(4, 0, .true.)
  sigma = 0.5d0
  z(12) = tol2v*z(9)
  call run_case('deflate_tie_nn4')

  ! Z(NN-9) = TOL2*SIGMA exactly: E(N0-2) is negligible
  call qd_base()
  call set_state(4, 0, .true.)
  sigma = 0.5d0
  z(7) = tol2v*sigma
  call run_case('deflate_tie_nn9')

  ! Z(NN-2*PP-8) = TOL2*Z(NN-11) exactly: E(N0-2) is negligible
  call qd_base()
  call set_state(4, 0, .true.)
  sigma = 0.5d0
  z(8) = tol2v*z(5)
  call run_case('deflate_tie_nn8')

  ! DMIN = 0 and CBIAS*Z(1) = Z(13) exactly: no reversal
  call qd_base()
  z(1) = 2.0d0; z(2) = 2.0d0; z(13) = 3.0d0; z(14) = 3.0d0
  call set_state(4, 0, .true.)
  dmin = 0.0d0
  call run_case('reverse_tie')

  ! DMIN = 0 and q(1) < 0: reversed (N0-I0 <= 4 also copies the end
  ! e's); then non-IEEE DLASQ5 returns at the first negative d, and
  ! the hidden-convergence test (Z(12) = 0, DN tiny) ends the step,
  ! so the reversed Z(15), Z(16) and QMAX are not overwritten
  z = 7.0d0
  z(1) = -2.0d0; z(2) = -2.0d0; z(3) = 0.4d0; z(4) = 0.0d0
  z(5) = 1.0d0; z(6) = 1.0d0; z(7) = 0.3d0; z(8) = 0.2d0
  z(9) = 3.0d0; z(10) = 3.0d0; z(11) = 0.25d0; z(12) = 0.5d0
  z(13) = -1.0d0; z(14) = -1.0d0; z(15) = -5.0d0; z(16) = -3.0d0
  call set_state(4, 0, .false.)
  dmin = 0.0d0; sigma = 1.0d0; qmax = 0.5d0
  ! DLASQ5's early RETURN leaves DMIN2, DN, DN1, DN2 as DLASQ3 had them:
  ! DN is below TOL*SIGMA, and DMIN2 is the reversal's MIN
  dmin2 = 2.0d0; dn = 1.0d-20; dn1 = 0.5d0; dn2 = 0.25d0
  call run_case('reverse_short_hidden_convergence')

  ! N0 = 3, case 6 shift TAU = DMIN/4 = TOL*(1+2**-10); Z(7) is DLASQ5's
  ! DNM1 and SIGMA = 1-DNM1, so the first sweep ends with
  ! Z(8) = TOL = TOL*(SIGMA+DN1) exactly and -TOL*SIGMA < DN < 0: the
  ! hidden-convergence test fails by a tie, and TAU is retried
  z = 7.0d0
  z(1) = 1.0d0; z(3) = 1.0d0; z(5) = 1.5d0; z(9) = 2.0d0*tolv
  z(4) = 0.5d0; z(8) = 0.5d0
  call set_state(3, 0, .true.)
  dmin = 4.0d0*tolv*(1.0d0 + 2.0d0**(-10))
  dn = 1.0d0; dn1 = 1.0d0; dn2 = 1.0d0
  tau = 0.25d0*dmin
  dv = z(1) - tau
  dnm1v = z(5)*(dv/(dv + z(3))) - tau
  z(7) = dnm1v
  sigma = 1.0d0 - dnm1v
  tau = 0.0d0
  call run_case('hidden_convergence_tie')

  ! q(1) = NaN and DMIN = 0: TAU = 0, so DLASQ5's DMIN is NaN and the
  ! step goes through DLASQ6 (label 80). NaN entries print as 0, flagged.
  call qd_base()
  z(1) = ieee_value(z(1), ieee_quiet_nan); z(2) = z(1)
  call set_state(4, 0, .true.)
  dmin = 0.0d0; sigma = 0.5d0
  call run_case_nan('nan_q1_tau_zero')

  ! I0 = 2, N0 = 6, DMIN = DN: DLASQ4's case 4 runs its DO 10 loop
  ! down to its I0-dependent bound, so the shift depends on I0
  z = 0.0d0
  z(1:24) = (/ 3.5d0, 3.5d0, 2.5d0, 2.5d0, 8.25d0, 8.25d0, 0.75d0, &
    0.75d0, 5.5d0, 5.5d0, 1.5d0, 1.5d0, 4.5d0, 4.5d0, 2.25d0, 2.25d0, &
    7.0d0, 7.0d0, 0.125d0, 0.125d0, 2.5d0, 2.5d0, 2.75d0, 2.75d0 /)
  call set_state(6, 0, .true.)
  i0 = 2
  dmin = 1.0d0; dmin1 = 0.5d0; dmin2 = 0.5d0
  dn = 1.0d0; dn1 = 2.0d0; dn2 = 0.5d0
  call run_case('i0_2_case4_loop')

contains

  subroutine run_case_nan(name)
    character(*), intent(in) :: name
    double precision :: r(11)
    integer :: zm(24), rm(11), j
    call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
                iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)
    r = (/ dmin, sigma, desig, qmax, dmin1, dmin2, dn, dn1, dn2, g, tau /)
    do j = 1, 11
      rm(j) = merge(1, 0, ieee_is_nan(r(j)))
      if (rm(j) == 1) r(j) = 0.0d0
    end do
    do j = 1, 24
      zm(j) = merge(1, 0, ieee_is_nan(z(j)))
      if (zm(j) == 1) z(j) = 0.0d0
    end do
    call begin_test(name)
    call print_int('n0', n0)
    call print_int('pp', pp)
    call print_int('nfail', nfail)
    call print_int('iter', iter)
    call print_int('ndiv', ndiv)
    call print_int('ttype', ttype)
    call print_array('reals', r, 11)
    call print_int_array('reals_nan', rm, 11)
    call print_array('z', z, 24)
    call print_int_array('z_nan', zm, 24)
    call end_test()
  end subroutine

  subroutine qd_base()
    z = 0.0d0
    z(1) = 4.0d0; z(2) = 4.0d0; z(3) = 0.5d0; z(4) = 0.5d0
    z(5) = 3.0d0; z(6) = 3.0d0; z(7) = 0.3d0; z(8) = 0.3d0
    z(9) = 2.0d0; z(10) = 2.0d0; z(11) = 0.2d0; z(12) = 0.2d0
    z(13) = 1.0d0; z(14) = 1.0d0; z(15) = 0.0d0; z(16) = 0.0d0
  end subroutine

  subroutine set_state(n0v, ppv, ieeev)
    integer, intent(in) :: n0v, ppv
    logical, intent(in) :: ieeev
    i0 = 1; n0 = n0v; pp = ppv; ieee = ieeev
    dmin = 1.0d0; sigma = 0.0d0; desig = 0.0d0; qmax = 4.0d0
    nfail = 0; iter = 0; ndiv = 0; ttype = 0
    dmin1 = 1.0d0; dmin2 = 2.0d0; dn = 1.0d0; dn1 = 2.0d0; dn2 = 3.0d0
    g = 0.0d0; tau = 0.0d0
  end subroutine

  subroutine run_case(name)
    character(*), intent(in) :: name
    double precision :: zin(24), r(16)
    integer :: ri(5)
    zin = z(1:24)
    r = (/ dmin, sigma, desig, qmax, dmin1, dmin2, dn, dn1, dn2, g, tau, &
           0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0 /)
    ri = (/ n0, pp, ttype, merge(1, 0, ieee), 0 /)
    call dlasq3(i0, n0, z, pp, dmin, sigma, desig, qmax, nfail, &
                iter, ndiv, ieee, ttype, dmin1, dmin2, dn, dn1, dn2, g, tau)
    call begin_test(name)
    call print_int_array('in_ints', ri, 4)
    call print_array('in_reals', r, 11)
    call print_array('zin', zin, 24)
    call print_int('n0', n0)
    call print_int('pp', pp)
    call print_int('nfail', nfail)
    call print_int('iter', iter)
    call print_int('ndiv', ndiv)
    call print_int('ttype', ttype)
    call print_scalar('dmin', dmin)
    call print_scalar('sigma', sigma)
    call print_scalar('desig', desig)
    call print_scalar('qmax', qmax)
    call print_scalar('dmin1', dmin1)
    call print_scalar('dmin2', dmin2)
    call print_scalar('dn', dn)
    call print_scalar('dn1', dn1)
    call print_scalar('dn2', dn2)
    call print_scalar('g', g)
    call print_scalar('tau', tau)
    call print_array('z', z, 24)
    call end_test()
  end subroutine

end program
