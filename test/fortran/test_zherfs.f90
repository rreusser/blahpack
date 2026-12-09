program test_zherfs
  use test_utils
  implicit none

  integer, parameter :: NMAX = 4, LWMAX = 256
  complex*16 :: A(NMAX, NMAX), AF(NMAX, NMAX), B(NMAX, 2), X(NMAX, 2)
  complex*16 :: WORK(LWMAX)
  double precision :: FERR(2), BERR(2), RWORK(NMAX)
  double precision :: X_r(2*NMAX*2)
  equivalence (X, X_r)
  integer :: IPIV(NMAX), INFO, n, nrhs

  ! Test 1: Upper, Hermitian, 4x4, 1 RHS
  n = 4
  nrhs = 1
  A = (0.0d0, 0.0d0)
  ! Hermitian: diag is real, A(i,j) = conj(A(j,i))
  A(1,1) = (4.0d0, 0.0d0)
  A(1,2) = (1.0d0, 2.0d0)
  A(1,3) = (3.0d0, -1.0d0)
  A(1,4) = (0.5d0, 0.5d0)
  A(2,2) = (6.0d0, 0.0d0)
  A(2,3) = (2.0d0, 1.0d0)
  A(2,4) = (1.0d0, -2.0d0)
  A(3,3) = (5.0d0, 0.0d0)
  A(3,4) = (3.0d0, 0.5d0)
  A(4,4) = (7.0d0, 0.0d0)
  AF = A
  call ZHETRF('U', n, AF, NMAX, IPIV, WORK, LWMAX, INFO)
  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  B(4,1) = (0.5d0, -0.5d0)
  X(:,1) = B(:,1)
  call ZHETRS('U', n, nrhs, AF, NMAX, IPIV, X, NMAX, INFO)
  call ZHERFS('U', n, nrhs, A, NMAX, AF, NMAX, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('upper_4x4')
  call print_int('info', INFO)
  call print_array('X', X_r, 2*n)
  call print_array('ferr', FERR, 1)
  call print_array('berr', BERR, 1)
  call end_test()

  ! Test 2: Lower, Hermitian, 4x4, 1 RHS
  n = 4
  nrhs = 1
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 0.0d0)
  A(2,1) = (1.0d0, -2.0d0)
  A(2,2) = (6.0d0, 0.0d0)
  A(3,1) = (3.0d0, 1.0d0)
  A(3,2) = (2.0d0, -1.0d0)
  A(3,3) = (5.0d0, 0.0d0)
  A(4,1) = (0.5d0, -0.5d0)
  A(4,2) = (1.0d0, 2.0d0)
  A(4,3) = (3.0d0, -0.5d0)
  A(4,4) = (7.0d0, 0.0d0)
  AF = A
  call ZHETRF('L', n, AF, NMAX, IPIV, WORK, LWMAX, INFO)
  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  B(4,1) = (0.5d0, -0.5d0)
  X(:,1) = B(:,1)
  call ZHETRS('L', n, nrhs, AF, NMAX, IPIV, X, NMAX, INFO)
  call ZHERFS('L', n, nrhs, A, NMAX, AF, NMAX, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('lower_4x4')
  call print_int('info', INFO)
  call print_array('X', X_r, 2*n)
  call print_array('ferr', FERR, 1)
  call print_array('berr', BERR, 1)
  call end_test()

  ! Test 3: Upper, 4x4, 2 RHS
  n = 4
  nrhs = 2
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 0.0d0)
  A(1,2) = (1.0d0, 2.0d0)
  A(1,3) = (3.0d0, -1.0d0)
  A(1,4) = (0.5d0, 0.5d0)
  A(2,2) = (6.0d0, 0.0d0)
  A(2,3) = (2.0d0, 1.0d0)
  A(2,4) = (1.0d0, -2.0d0)
  A(3,3) = (5.0d0, 0.0d0)
  A(3,4) = (3.0d0, 0.5d0)
  A(4,4) = (7.0d0, 0.0d0)
  AF = A
  call ZHETRF('U', n, AF, NMAX, IPIV, WORK, LWMAX, INFO)
  B(1,1) = (1.0d0, 0.0d0)
  B(2,1) = (2.0d0, 1.0d0)
  B(3,1) = (-1.0d0, 3.0d0)
  B(4,1) = (0.5d0, -0.5d0)
  B(1,2) = (0.0d0, 1.0d0)
  B(2,2) = (1.0d0, 0.0d0)
  B(3,2) = (2.0d0, -1.0d0)
  B(4,2) = (-1.0d0, 2.0d0)
  X(:,1) = B(:,1)
  X(:,2) = B(:,2)
  call ZHETRS('U', n, nrhs, AF, NMAX, IPIV, X, NMAX, INFO)
  call ZHERFS('U', n, nrhs, A, NMAX, AF, NMAX, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('upper_4x4_2rhs')
  call print_int('info', INFO)
  call print_array('X', X_r, 2*NMAX*nrhs)
  call print_array('ferr', FERR, nrhs)
  call print_array('berr', BERR, nrhs)
  call end_test()

  ! Test 4: N=0
  call ZHERFS('U', 0, 1, A, NMAX, AF, NMAX, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('n0')
  call print_int('info', INFO)
  call print_array('ferr', FERR, 1)
  call print_array('berr', BERR, 1)
  call end_test()

  ! Test 5: N=1
  n = 1
  nrhs = 1
  A(1,1) = (5.0d0, 0.0d0)
  AF(1,1) = (5.0d0, 0.0d0)
  IPIV(1) = 1
  B(1,1) = (10.0d0, 5.0d0)
  X(1,1) = (2.0d0, 1.0d0)
  call ZHERFS('U', n, nrhs, A, NMAX, AF, NMAX, IPIV, B, NMAX, X, NMAX, &
              FERR, BERR, WORK, RWORK, INFO)
  call begin_test('n1')
  call print_int('info', INFO)
  call print_array('X', X_r, 2*n)
  call print_array('ferr', FERR, 1)
  call print_array('berr', BERR, 1)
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
    af = a
    call zhetf2(uplo, nn, af, nn, ipv, inf)
    if ( inf /= 0 ) stop 'factor failed'
    xt = (/ (1.0d0,0.5d0), (-2.0d0,1.0d0), (3.0d0,-0.25d0), (-1.5d0,-1.0d0), (2.0d0,0.75d0) /)
    xt(iz) = 0.0d0
    bb = matmul( a, xt )
    do i = 1, nn
      xx(i) = xt(i) + 1.0d-3 * dble(i) * (-1.0d0)**i
    end do
    xx(iz) = 0.0d0
    x0 = xx
    call zherfs(uplo, nn, 1, a, nn, af, nn, ipv, bb, nn, xx, nn, fe, be, wk, rwk, inf)
    call begin_test(name)
    call zflat(a, fl, nn*nn)
    call print_array('a', fl, 2*nn*nn)
    call zflat(af, fl, nn*nn)
    call print_array('af', fl, 2*nn*nn)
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
