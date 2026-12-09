program test_zsprfs
  use test_utils
  implicit none

  integer, parameter :: NMAX = 4
  integer, parameter :: APMAX = NMAX*(NMAX+1)/2
  integer, parameter :: NRHSMAX = 2
  complex*16 :: AP(APMAX), AFP(APMAX), B(NMAX, NRHSMAX), X(NMAX, NRHSMAX)
  complex*16 :: WORK(2*NMAX)
  double precision :: FERR(NRHSMAX), BERR(NRHSMAX), RWORK(NMAX)
  double precision :: AP_r(2*APMAX), AFP_r(2*APMAX)
  equivalence (AP, AP_r)
  equivalence (AFP, AFP_r)
  complex*16 :: Bpk(NMAX*NRHSMAX), Xpk(NMAX*NRHSMAX), Xinit(NMAX*NRHSMAX)
  double precision :: Bpk_r(2*NMAX*NRHSMAX), Xpk_r(2*NMAX*NRHSMAX)
  double precision :: Xinit_r(2*NMAX*NRHSMAX)
  equivalence (Bpk, Bpk_r)
  equivalence (Xpk, Xpk_r)
  equivalence (Xinit, Xinit_r)
  integer :: IPIV(NMAX), INFO, n, nrhs, nn, i, j

  ! Test 1: Upper, 3x3, 1 RHS
  n = 3
  nrhs = 1
  nn = n*(n+1)/2
  AP = (0.0d0, 0.0d0)
  ! Upper packed: (1,1), (1,2), (2,2), (1,3), (2,3), (3,3)
  AP(1) = (4.0d0, 1.0d0)
  AP(2) = (1.0d0, 2.0d0)
  AP(3) = (5.0d0, -1.0d0)
  AP(4) = (2.0d0, -1.0d0)
  AP(5) = (3.0d0, 1.0d0)
  AP(6) = (6.0d0, 2.0d0)

  B(1,1) = (1.0d0, 0.5d0)
  B(2,1) = (2.0d0, -1.0d0)
  B(3,1) = (0.0d0, 1.0d0)

  AFP(1:nn) = AP(1:nn)
  call ZSPTRF('U', n, AFP, IPIV, INFO)
  if (INFO .ne. 0) stop 'ZSPTRF failed test 1'

  ! Store B flat
  do j = 1, nrhs
    do i = 1, n
      Bpk(i + (j-1)*n) = B(i, j)
    end do
  end do

  ! Solve initial X = AFP \ B
  X(1:n, 1:nrhs) = B(1:n, 1:nrhs)
  call ZSPTRS('U', n, nrhs, AFP, IPIV, X, NMAX, INFO)

  ! Save initial X
  do j = 1, nrhs
    do i = 1, n
      Xinit(i + (j-1)*n) = X(i, j)
    end do
  end do

  ! Call ZSPRFS
  call ZSPRFS('U', n, nrhs, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)

  ! Store refined X flat
  do j = 1, nrhs
    do i = 1, n
      Xpk(i + (j-1)*n) = X(i, j)
    end do
  end do

  call begin_test('upper_3x3')
  call print_int('info', INFO)
  call print_array('AP', AP_r, 2*nn)
  call print_array('AFP', AFP_r, 2*nn)
  call print_int_array('ipiv', IPIV, n)
  call print_array('B', Bpk_r, 2*n*nrhs)
  call print_array('Xinit', Xinit_r, 2*n*nrhs)
  call print_array('X', Xpk_r, 2*n*nrhs)
  call print_array('ferr', FERR, nrhs)
  call print_array('berr', BERR, nrhs)
  call end_test()

  ! Test 2: Lower, 3x3, 1 RHS
  n = 3
  nrhs = 1
  nn = n*(n+1)/2
  AP = (0.0d0, 0.0d0)
  ! Lower packed: (1,1), (2,1), (3,1), (2,2), (3,2), (3,3)
  AP(1) = (4.0d0, 1.0d0)
  AP(2) = (1.0d0, 2.0d0)
  AP(3) = (2.0d0, -1.0d0)
  AP(4) = (5.0d0, -1.0d0)
  AP(5) = (3.0d0, 1.0d0)
  AP(6) = (6.0d0, 2.0d0)

  B(1,1) = (1.0d0, 0.5d0)
  B(2,1) = (2.0d0, -1.0d0)
  B(3,1) = (0.0d0, 1.0d0)

  AFP(1:nn) = AP(1:nn)
  call ZSPTRF('L', n, AFP, IPIV, INFO)
  if (INFO .ne. 0) stop 'ZSPTRF failed test 2'

  do j = 1, nrhs
    do i = 1, n
      Bpk(i + (j-1)*n) = B(i, j)
    end do
  end do

  X(1:n, 1:nrhs) = B(1:n, 1:nrhs)
  call ZSPTRS('L', n, nrhs, AFP, IPIV, X, NMAX, INFO)

  do j = 1, nrhs
    do i = 1, n
      Xinit(i + (j-1)*n) = X(i, j)
    end do
  end do

  call ZSPRFS('L', n, nrhs, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)

  do j = 1, nrhs
    do i = 1, n
      Xpk(i + (j-1)*n) = X(i, j)
    end do
  end do

  call begin_test('lower_3x3')
  call print_int('info', INFO)
  call print_array('AP', AP_r, 2*nn)
  call print_array('AFP', AFP_r, 2*nn)
  call print_int_array('ipiv', IPIV, n)
  call print_array('B', Bpk_r, 2*n*nrhs)
  call print_array('Xinit', Xinit_r, 2*n*nrhs)
  call print_array('X', Xpk_r, 2*n*nrhs)
  call print_array('ferr', FERR, nrhs)
  call print_array('berr', BERR, nrhs)
  call end_test()

  ! Test 3: Upper, 3x3, 2 RHS (NRHS > 1)
  n = 3
  nrhs = 2
  nn = n*(n+1)/2
  AP = (0.0d0, 0.0d0)
  AP(1) = (4.0d0, 1.0d0)
  AP(2) = (1.0d0, 2.0d0)
  AP(3) = (5.0d0, -1.0d0)
  AP(4) = (2.0d0, -1.0d0)
  AP(5) = (3.0d0, 1.0d0)
  AP(6) = (6.0d0, 2.0d0)

  B(1,1) = (1.0d0, 0.5d0)
  B(2,1) = (2.0d0, -1.0d0)
  B(3,1) = (0.0d0, 1.0d0)
  B(1,2) = (0.5d0, 0.0d0)
  B(2,2) = (-1.0d0, 2.0d0)
  B(3,2) = (1.0d0, -0.5d0)

  AFP(1:nn) = AP(1:nn)
  call ZSPTRF('U', n, AFP, IPIV, INFO)
  if (INFO .ne. 0) stop 'ZSPTRF failed test 3'

  do j = 1, nrhs
    do i = 1, n
      Bpk(i + (j-1)*n) = B(i, j)
    end do
  end do

  X(1:n, 1:nrhs) = B(1:n, 1:nrhs)
  call ZSPTRS('U', n, nrhs, AFP, IPIV, X, NMAX, INFO)

  do j = 1, nrhs
    do i = 1, n
      Xinit(i + (j-1)*n) = X(i, j)
    end do
  end do

  call ZSPRFS('U', n, nrhs, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)

  do j = 1, nrhs
    do i = 1, n
      Xpk(i + (j-1)*n) = X(i, j)
    end do
  end do

  call begin_test('upper_3x3_2rhs')
  call print_int('info', INFO)
  call print_array('AP', AP_r, 2*nn)
  call print_array('AFP', AFP_r, 2*nn)
  call print_int_array('ipiv', IPIV, n)
  call print_array('B', Bpk_r, 2*n*nrhs)
  call print_array('Xinit', Xinit_r, 2*n*nrhs)
  call print_array('X', Xpk_r, 2*n*nrhs)
  call print_array('ferr', FERR, nrhs)
  call print_array('berr', BERR, nrhs)
  call end_test()

  ! Test 4: N=0
  FERR = 99.0d0
  BERR = 99.0d0
  call ZSPRFS('U', 0, 1, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('n0')
  call print_int('info', INFO)
  call print_array('ferr', FERR, 1)
  call print_array('berr', BERR, 1)
  call end_test()

  ! Test 5: N=1
  n = 1
  nrhs = 1
  AP(1) = (3.0d0, 1.0d0)
  B(1,1) = (1.0d0, 1.0d0)

  AFP(1) = AP(1)
  call ZSPTRF('U', n, AFP, IPIV, INFO)
  if (INFO .ne. 0) stop 'ZSPTRF failed test 5'

  do j = 1, nrhs
    do i = 1, n
      Bpk(i + (j-1)*n) = B(i, j)
    end do
  end do

  X(1:n, 1:nrhs) = B(1:n, 1:nrhs)
  call ZSPTRS('U', n, nrhs, AFP, IPIV, X, NMAX, INFO)

  do j = 1, nrhs
    do i = 1, n
      Xinit(i + (j-1)*n) = X(i, j)
    end do
  end do

  call ZSPRFS('U', n, nrhs, AP, AFP, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)

  do j = 1, nrhs
    do i = 1, n
      Xpk(i + (j-1)*n) = X(i, j)
    end do
  end do

  call begin_test('n1')
  call print_int('info', INFO)
  call print_array('AP', AP_r, 2)
  call print_array('AFP', AFP_r, 2)
  call print_int_array('ipiv', IPIV, n)
  call print_array('B', Bpk_r, 2*n*nrhs)
  call print_array('Xinit', Xinit_r, 2*n*nrhs)
  call print_array('X', Xpk_r, 2*n*nrhs)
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
          a(i,j) = dcmplx(6.0d0 + dble(i), 0.5d0)
        else
          a(i,j) = dcmplx(0.5d0*dble(i) - 0.3d0*dble(j) + 0.75d0, 0.2d0*dble(i) - 0.1d0*dble(j) + 0.3d0)
        end if
        if ( i /= j .and. ( i == iz .or. j == iz ) ) a(i,j) = 0.0d0
        if ( i /= j ) a(j,i) = a(i,j)
      end do
    end do
    do j = 1, nn
      do i = 1, nn
        if ( uplo == 'U' .and. i <= j ) ap( i + (j*(j-1))/2 ) = a(i,j)
        if ( uplo == 'L' .and. i >= j ) ap( i + ((j-1)*(2*nn-j))/2 ) = a(i,j)
      end do
    end do
    afp = ap
    call zsptrf(uplo, nn, afp, ipv, inf)
    if ( inf /= 0 ) stop 'factor failed'
    xt = (/ (1.0d0,0.5d0), (-2.0d0,1.0d0), (3.0d0,-0.25d0), (-1.5d0,-1.0d0), (2.0d0,0.75d0) /)
    xt(iz) = 0.0d0
    bb = matmul( a, xt )
    do i = 1, nn
      xx(i) = xt(i) + 1.0d-3 * dble(i) * (-1.0d0)**i
    end do
    xx(iz) = 0.0d0
    x0 = xx
    call zsprfs(uplo, nn, 1, ap, afp, ipv, bb, nn, xx, nn, fe, be, wk, rwk, inf)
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
