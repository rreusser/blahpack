program test_dgsvj1
  use test_utils
  implicit none
  double precision :: a(256), v(256), d(20), sva(20), work(256)
  double precision :: eps, sfmin, tol
  integer :: info, i
  integer :: m, n, n1, mv, lda, ldv
  ! Buffers for the reference cases below, which print inputs and outputs
  double precision :: aa(400), a0(400), vv(400), v0(400), dd(20), d0(20)
  double precision :: ss(20), s0(20), ww(20)
  integer :: nsw

  eps = 2.220446049250313d-16
  sfmin = 2.2250738585072014d-308
  tol = 1.0d-10

  ! Test 1: JOBV='N', M=4, N=3, n1=1 — first column rotated against next two
  m = 4
  n = 3
  n1 = 1
  lda = 4
  ldv = 1
  mv = 0
  a = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0; a(7) = 7.0d0; a(8) = 8.0d0
  a(9) = 9.0d0; a(10) = 10.0d0; a(11) = 11.0d0; a(12) = 12.0d0
  d(1) = 1.0d0; d(2) = 1.0d0; d(3) = 1.0d0
  sva(1) = sqrt(1.0d0+4.0d0+9.0d0+16.0d0)
  sva(2) = sqrt(25.0d0+36.0d0+49.0d0+64.0d0)
  sva(3) = sqrt(81.0d0+100.0d0+121.0d0+144.0d0)
  v = 0.0d0
  work = 0.0d0
  call dgsvj1('N', m, n, n1, a, lda, d, sva, mv, v, ldv, eps, sfmin, tol, 5, work, m, info)
  call begin_test('novec_4x3_n1_1')
  call print_array('a', a, 12)
  call print_array('d', d, 3)
  call print_array('sva', sva, 3)
  call print_int('info', info)
  call end_test()

  ! Test 2: JOBV='V', M=5, N=4, n1=2 — first 2 cols rotated against last 2
  m = 5
  n = 4
  n1 = 2
  lda = 5
  ldv = 4
  mv = 0
  a = 0.0d0
  do i = 1, 20
    a(i) = dble(mod(i*7, 11)) - 5.0d0
  end do
  d(1:4) = 1.0d0
  do i = 1, 4
    sva(i) = sqrt(a((i-1)*5+1)**2 + a((i-1)*5+2)**2 + a((i-1)*5+3)**2 + a((i-1)*5+4)**2 + a((i-1)*5+5)**2)
  end do
  v = 0.0d0
  v(1) = 1.0d0; v(6) = 1.0d0; v(11) = 1.0d0; v(16) = 1.0d0
  work = 0.0d0
  call dgsvj1('V', m, n, n1, a, lda, d, sva, mv, v, ldv, eps, sfmin, tol, 5, work, m, info)
  call begin_test('vec_5x4_n1_2')
  call print_array('a', a, 20)
  call print_array('v', v, 16)
  call print_array('d', d, 4)
  call print_array('sva', sva, 4)
  call print_int('info', info)
  call end_test()

  ! Test 3: JOBV='A', apply, mv=3, n1=1
  m = 4
  n = 3
  n1 = 1
  lda = 4
  ldv = 3
  mv = 3
  a = 0.0d0
  a(1) = 2.0d0; a(2) = 1.0d0; a(3) = 0.0d0; a(4) = 0.0d0
  a(5) = 1.0d0; a(6) = 2.0d0; a(7) = 1.0d0; a(8) = 0.0d0
  a(9) = 0.0d0; a(10) = 1.0d0; a(11) = 2.0d0; a(12) = 1.0d0
  d(1) = 1.0d0; d(2) = 1.0d0; d(3) = 1.0d0
  sva(1) = sqrt(5.0d0)
  sva(2) = sqrt(6.0d0)
  sva(3) = sqrt(6.0d0)
  v = 0.0d0
  v(1) = 1.0d0; v(5) = 1.0d0; v(9) = 1.0d0
  work = 0.0d0
  call dgsvj1('A', m, n, n1, a, lda, d, sva, mv, v, ldv, eps, sfmin, tol, 3, work, m, info)
  call begin_test('apply_4x3_n1_1')
  call print_array('a', a, 12)
  call print_array('v', v, 9)
  call print_array('d', d, 3)
  call print_array('sva', sva, 3)
  call print_int('info', info)
  call end_test()

  ! Test 4: Wider N > KBL, n1=4 to exercise nblr-by-nblc tiling.
  ! KBL = min(8,N) = 8; with N=12, n1=4 we get nblr=1, nblc=1.
  ! Use n1=5 with N=14 to get nblr=1, nblc=2.
  m = 14
  n = 14
  n1 = 5
  lda = 14
  ldv = 14
  mv = 0
  a = 0.0d0
  do i = 1, m * n
    a(i) = dble(mod(i*37 + 13, 29)) - 14.0d0 + sin(dble(i)*0.11d0)
  end do
  d(1:n) = 1.0d0
  do i = 1, n
    sva(i) = sqrt(sum(a((i-1)*lda+1:(i-1)*lda+m)**2))
  end do
  v = 0.0d0
  do i = 1, n
    v((i-1)*ldv+i) = 1.0d0
  end do
  work = 0.0d0
  call dgsvj1('V', m, n, n1, a, lda, d, sva, mv, v, ldv, eps, sfmin, tol, 4, work, m, info)
  call begin_test('vec_14x14_block')
  call print_array('a', a, m*n)
  call print_array('v', v, n*n)
  call print_array('d', d, n)
  call print_array('sva', sva, n)
  call print_int('info', info)
  call end_test()

  ! Test 5: JOBV='N', n1=N (no off-diagonal block exists; nblr=2, nblc=0).
  m = 6
  n = 4
  n1 = 4
  lda = 6
  ldv = 1
  mv = 0
  a = 0.0d0
  do i = 1, 24
    a(i) = sin(dble(i) * 0.7d0) + 0.5d0
  end do
  d(1:4) = 1.0d0
  do i = 1, 4
    sva(i) = sqrt(sum(a((i-1)*6+1:(i-1)*6+6)**2))
  end do
  v = 0.0d0
  work = 0.0d0
  call dgsvj1('N', m, n, n1, a, lda, d, sva, mv, v, ldv, eps, sfmin, tol, 3, work, m, info)
  call begin_test('novec_n1_eq_n')
  call print_array('a', a, 24)
  call print_array('d', d, 4)
  call print_array('sva', sva, 4)
  call print_int('info', info)
  call end_test()

  ! Test 6: JOBV='N', n1=0 (no first block; entire N rotated against itself, except: also empty).
  ! Actually n1=0 → emptsw = 0; the p loop runs over igl..min(igl+kbl-1,n1=0) → empty.
  ! So this is effectively a quick return.
  m = 4
  n = 3
  n1 = 0
  lda = 4
  ldv = 1
  mv = 0
  a = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0; a(7) = 7.0d0; a(8) = 8.0d0
  a(9) = 9.0d0; a(10) = 10.0d0; a(11) = 11.0d0; a(12) = 12.0d0
  d(1) = 1.0d0; d(2) = 1.0d0; d(3) = 1.0d0
  sva(1) = sqrt(1.0d0+4.0d0+9.0d0+16.0d0)
  sva(2) = sqrt(25.0d0+36.0d0+49.0d0+64.0d0)
  sva(3) = sqrt(81.0d0+100.0d0+121.0d0+144.0d0)
  v = 0.0d0
  work = 0.0d0
  call dgsvj1('N', m, n, n1, a, lda, d, sva, mv, v, ldv, eps, sfmin, tol, 2, work, m, info)
  call begin_test('novec_n1_0')
  call print_array('a', a, 12)
  call print_array('d', d, 3)
  call print_array('sva', sva, 3)
  call print_int('info', info)
  call end_test()

  ! ---------------------------------------------------------------------
  ! Reference cases: each prints the inputs (a0, d0, sva0, v0) and every
  ! output, so a JS test can rerun the exact input and compare A, V, D, SVA
  ! and INFO.
  ! ---------------------------------------------------------------------
  tol = 1.0d-13; nsw = 1
  ! Fast rotations (|THETA| > BIGTHETA): pair (1,3) has AAPP = 1e9 against
  ! AAQQ = 1 (SVA(3) shrinks), pair (2,4) AAPP = 1 against AAQQ = 1e9 (AAPP
  ! shrinks); cosine 0.6, every other pair orthogonal
  aa = 0.0d0; dd = 1.0d0
  aa(1) = 1.0d9; aa(6) = 1.0d0; aa(9) = 0.6d0; aa(11) = 0.8d0
  aa(14) = 6.0d8; aa(16) = 8.0d8
  call runv('ref1_fast', 'V', 4, 4, 2)
  ! Gram-Schmidt steps (norm ratio 1e300, beyond 1/SMALL): pair (1,4)
  ! updates column p, pair (2,3) column q; cosine 0.6
  aa = 0.0d0
  aa(1) = 1.0d-150; aa(6) = 1.0d150; aa(10) = 0.6d-150; aa(11) = 0.8d-150
  aa(13) = 0.6d150; aa(16) = 0.8d150
  call runv('ref1_gs', 'V', 4, 4, 2)
  ! The convergence test with MXAAPQ < N*TOL but N*MXAAPQ*MXSINJ >= TOL, so
  ! that MXSINJ decides it: the run stops at NSWEEP (INFO = NSWEEP-1) rather
  ! than converging; MXSINJ from a rotation's SN, then from a fast rotation's
  ! T, which needs N**2*|T| >= 1 with |T| < SQRT(EPS)/2: EPS = 0.01 (an
  ! argument of DGSVJ1) makes BIGTHETA = 10
  tol = 0.1d0; nsw = 2
  call gen(4, 4, 0); dd = 1.0d0
  call runv('ref2_conv_sn', 'V', 4, 4, 2)
  eps = 1.0d-2; tol = 0.05d0
  call gen(7, 5, 12); dd = 1.0d0
  call runv('ref2_conv_t', 'V', 7, 5, 3)
  eps = 2.220446049250313d-16

contains

  subroutine gen(mm, nn, seed)
    integer, intent(in) :: mm, nn, seed
    integer :: k
    aa = 0.0d0
    do k = 0, mm*nn - 1
      aa(k+1) = dble(mod(k*37 + 11 + seed, 23)) - 11.0d0 + 0.1d0*dble(mod(k, 7))
    end do
  end subroutine

  ! Runs DGSVJ1 on aa(1:mm*nn), dd(1:nn), with SVA = ||A(:,j)||*D(j) and
  ! V = I (JOBV='V').
  subroutine runv(name, jobv, mm, nn, nn1)
    character(len=*), intent(in) :: name
    character(len=1), intent(in) :: jobv
    integer, intent(in) :: mm, nn, nn1
    integer :: k, nv
    double precision :: dnrm2
    external :: dnrm2
    do k = 1, nn
      ss(k) = dnrm2(mm, aa((k-1)*mm+1), 1)*dd(k)
    end do
    vv = 0.0d0
    do k = 1, nn
      vv((k-1)*nn+k) = 1.0d0
    end do
    nv = nn*nn
    a0(1:mm*nn) = aa(1:mm*nn); d0(1:nn) = dd(1:nn); s0(1:nn) = ss(1:nn)
    v0(1:nv) = vv(1:nv)
    ww = 0.0d0
    call dgsvj1(jobv, mm, nn, nn1, aa, mm, dd, ss, 0, vv, nn, eps, sfmin, &
                tol, nsw, ww, mm, info)
    call begin_test(name)
    call print_char('jobv', jobv)
    call print_int('M', mm)
    call print_int('N', nn)
    call print_int('n1', nn1)
    call print_int('nsweep', nsw)
    call print_scalar('tol', tol)
    call print_scalar('eps', eps)
    call print_array('a0', a0, mm*nn)
    call print_array('d0', d0, nn)
    call print_array('sva0', s0, nn)
    call print_array('v0', v0, nv)
    call print_array('a', aa, mm*nn)
    call print_array('d', dd, nn)
    call print_array('sva', ss, nn)
    call print_array('v', vv, nv)
    call print_int('info', info)
    call end_test()
  end subroutine

end program
