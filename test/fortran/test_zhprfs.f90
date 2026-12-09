program test_zhprfs
  use test_utils
  implicit none

  integer, parameter :: NMAX = 4, LWMAX = 256
  complex*16 :: AP(NMAX*(NMAX+1)/2), AFP(NMAX*(NMAX+1)/2)
  complex*16 :: B(NMAX, 2), X(NMAX, 2), WORK(LWMAX)
  double precision :: FERR(2), BERR(2), RWORK(NMAX)
  double precision :: X_r(2*NMAX*2), B_r(2*NMAX*2)
  double precision :: AP_r(2*NMAX*(NMAX+1)/2), AFP_r(2*NMAX*(NMAX+1)/2)
  equivalence (X, X_r)
  equivalence (B, B_r)
  equivalence (AP, AP_r)
  equivalence (AFP, AFP_r)
  integer :: IPIV(NMAX), INFO, n, nrhs, nap

  ! Test 1: Upper, 3x3, 1 RHS
  n = 3
  nrhs = 1
  nap = n*(n+1)/2
  AP(1) = (4.0d0, 0.0d0)
  AP(2) = (1.0d0, 2.0d0)
  AP(3) = (6.0d0, 0.0d0)
  AP(4) = (3.0d0, -1.0d0)
  AP(5) = (2.0d0, 1.0d0)
  AP(6) = (5.0d0, 0.0d0)
  AFP(1:nap) = AP(1:nap)
  call ZHPTRF('U', n, AFP, IPIV, INFO)
  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  X(:,1) = B(:,1)
  call ZHPTRS('U', n, nrhs, AFP, IPIV, X, NMAX, INFO)
  call ZHPRFS('U', n, nrhs, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('upper_3x3')
  call print_int('info', INFO)
  call print_int('N', n)
  call print_int('nrhs', nrhs)
  call print_array('AP', AP_r, 2*nap)
  call print_array('AFP', AFP_r, 2*nap)
  call print_int_array('IPIV', IPIV, n)
  call print_array('B', B_r, 2*NMAX*nrhs)
  call print_array('X', X_r, 2*NMAX*nrhs)
  call print_array('ferr', FERR, nrhs)
  call print_array('berr', BERR, nrhs)
  call end_test()

  ! Test 2: Lower, 3x3, 1 RHS (same matrix, lower triangle stored)
  n = 3
  nrhs = 1
  nap = n*(n+1)/2
  AP(1) = (4.0d0, 0.0d0)
  AP(2) = (1.0d0, -2.0d0)
  AP(3) = (3.0d0, 1.0d0)
  AP(4) = (6.0d0, 0.0d0)
  AP(5) = (2.0d0, -1.0d0)
  AP(6) = (5.0d0, 0.0d0)
  AFP(1:nap) = AP(1:nap)
  call ZHPTRF('L', n, AFP, IPIV, INFO)
  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  X(:,1) = B(:,1)
  call ZHPTRS('L', n, nrhs, AFP, IPIV, X, NMAX, INFO)
  call ZHPRFS('L', n, nrhs, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('lower_3x3')
  call print_int('info', INFO)
  call print_int('N', n)
  call print_int('nrhs', nrhs)
  call print_array('AP', AP_r, 2*nap)
  call print_array('AFP', AFP_r, 2*nap)
  call print_int_array('IPIV', IPIV, n)
  call print_array('B', B_r, 2*NMAX*nrhs)
  call print_array('X', X_r, 2*NMAX*nrhs)
  call print_array('ferr', FERR, nrhs)
  call print_array('berr', BERR, nrhs)
  call end_test()

  ! Test 3: Upper, 3x3, 2 RHS
  n = 3
  nrhs = 2
  nap = n*(n+1)/2
  AP(1) = (4.0d0, 0.0d0)
  AP(2) = (1.0d0, 2.0d0)
  AP(3) = (6.0d0, 0.0d0)
  AP(4) = (3.0d0, -1.0d0)
  AP(5) = (2.0d0, 1.0d0)
  AP(6) = (5.0d0, 0.0d0)
  AFP(1:nap) = AP(1:nap)
  call ZHPTRF('U', n, AFP, IPIV, INFO)
  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  B(1,2) = (0.0d0, 1.0d0)
  B(2,2) = (1.0d0, 0.0d0)
  B(3,2) = (2.0d0, -1.0d0)
  X(:,1) = B(:,1)
  X(:,2) = B(:,2)
  call ZHPTRS('U', n, nrhs, AFP, IPIV, X, NMAX, INFO)
  call ZHPRFS('U', n, nrhs, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('upper_3x3_2rhs')
  call print_int('info', INFO)
  call print_int('N', n)
  call print_int('nrhs', nrhs)
  call print_array('AP', AP_r, 2*nap)
  call print_array('AFP', AFP_r, 2*nap)
  call print_int_array('IPIV', IPIV, n)
  call print_array('B', B_r, 2*NMAX*nrhs)
  call print_array('X', X_r, 2*NMAX*nrhs)
  call print_array('ferr', FERR, nrhs)
  call print_array('berr', BERR, nrhs)
  call end_test()

  ! Test 4: N=0
  FERR(1) = 999.0d0
  BERR(1) = 999.0d0
  call ZHPRFS('U', 0, 1, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('n0')
  call print_int('info', INFO)
  call print_array('ferr', FERR, 1)
  call print_array('berr', BERR, 1)
  call end_test()

  ! Test 5: N=1
  n = 1
  nrhs = 1
  nap = 1
  AP(1) = (5.0d0, 0.0d0)
  AFP(1) = (5.0d0, 0.0d0)
  IPIV(1) = 1
  B(1,1) = (10.0d0, 5.0d0)
  X(1,1) = (2.0d0, 1.0d0)
  call ZHPRFS('U', n, nrhs, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('n1')
  call print_int('info', INFO)
  call print_int('N', n)
  call print_int('nrhs', nrhs)
  call print_array('AP', AP_r, 2*nap)
  call print_array('AFP', AFP_r, 2*nap)
  call print_int_array('IPIV', IPIV, n)
  call print_array('B', B_r, 2*NMAX*nrhs)
  call print_array('X', X_r, 2*NMAX*nrhs)
  call print_array('ferr', FERR, nrhs)
  call print_array('berr', BERR, nrhs)
  call end_test()

  call safe1('U', 'safe1_upper')
  call safe1('L', 'safe1_lower')

contains

  subroutine safe1(uplo, name)

  ! N=5; row and column 3 decouple and X(3) = B(3) = 0, so
  ! (|op(A)||X|+|B|)(3) = 0 and BERR takes the SAFE1 branch (BERR = 1).
  ! X starts as the true solution plus a perturbation.
    character, intent(in) :: uplo
    character(len=*), intent(in) :: name
    integer, parameter :: nn = 5, iz = 3, np = nn*(nn+1)/2
    complex*16 :: a(nn,nn), af(nn,nn), ap(np), afp(np), bb(nn), xx(nn), x0(nn), xt(nn)
    double precision :: fe(1), be(1)
    complex*16 :: wk(2*nn)
    double precision :: rwk(nn), fl(2*nn*nn)
    integer :: ipv(nn), inf, i, j
    a = 0.0d0
    ap = 0.0d0
    do j = 1, nn
      do i = 1, j
        if ( i == j ) then
          a(i,j) = dcmplx(6.0d0 + dble(i), 0.0d0)
        else
          a(i,j) = dcmplx(0.5d0*dble(i) - 0.3d0*dble(j) + 0.75d0, 0.2d0*dble(i) - 0.1d0*dble(j) + 0.3d0)
        end if
        if ( i /= j .and. ( i == iz .or. j == iz ) ) a(i,j) = 0.0d0
        if ( i /= j ) a(j,i) = conjg(a(i,j))
      end do
    end do
    do j = 1, nn
      do i = 1, nn
        if ( uplo == 'U' .and. i <= j ) ap( i + (j*(j-1))/2 ) = a(i,j)
        if ( uplo == 'L' .and. i >= j ) ap( i + ((j-1)*(2*nn-j))/2 ) = a(i,j)
      end do
    end do
    afp = ap
    call zhptrf(uplo, nn, afp, ipv, inf)
    if ( inf /= 0 ) stop 'factor failed'
    xt = (/ (1.0d0,0.5d0), (-2.0d0,1.0d0), (3.0d0,-0.25d0), (-1.5d0,-1.0d0), (2.0d0,0.75d0) /)
    xt(iz) = 0.0d0
    bb = matmul( a, xt )
    do i = 1, nn
      xx(i) = xt(i) + 1.0d-3 * dble(i) * (-1.0d0)**i
    end do
    xx(iz) = 0.0d0
    x0 = xx
    call zhprfs(uplo, nn, 1, ap, afp, ipv, bb, nn, xx, nn, fe, be, wk, rwk, inf)
    call begin_test(name)
    call zflat(ap, fl, np)
    call print_array('ap', fl, 2*np)
    call zflat(afp, fl, np)
    call print_array('afp', fl, 2*np)
    call print_int_array('ipiv', ipv, nn)
    call zflat(bb, fl, nn)
    call print_array('b', fl, 2*nn)
    call zflat(x0, fl, nn)
    call print_array('x0', fl, 2*nn)
    call zflat(xx, fl, nn)
    call print_array('x', fl, 2*nn)
    call print_array('ferr', fe, 1)
    call print_array('berr', be, 1)
    call print_int('info', inf)
    call end_test()
  end subroutine safe1

  subroutine zflat(z, r, n)
    integer, intent(in) :: n
    complex*16, intent(in) :: z(n)
    double precision, intent(out) :: r(2*n)
    integer :: k
    do k = 1, n
      r(2*k-1) = dble(z(k))
      r(2*k) = dimag(z(k))
    end do
  end subroutine zflat

end program
