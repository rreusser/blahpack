program test_zporfs
  use test_utils
  implicit none

  integer, parameter :: MAXN = 10
  complex*16 :: a(MAXN*MAXN), af(MAXN*MAXN), b(MAXN*MAXN), x(MAXN*MAXN)
  complex*16 :: work(2*MAXN)
  double precision :: a_r(2*MAXN*MAXN), af_r(2*MAXN*MAXN)
  double precision :: b_r(2*MAXN*MAXN), x_r(2*MAXN*MAXN)
  equivalence (a, a_r)
  equivalence (af, af_r)
  equivalence (b, b_r)
  equivalence (x, x_r)
  double precision :: ferr(MAXN), berr(MAXN), rwork(MAXN)
  integer :: info, n, nrhs

  ! ============================================================
  ! Test 1: basic 3x3 upper, single RHS
  ! A = [[4, 1+i, 0], [1-i, 3, 1], [0, 1, 2]]  (HPD)
  ! ============================================================
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)

  b(1) = (1.0d0, 0.0d0); b(2) = (1.0d0, 0.0d0); b(3) = (1.0d0, 0.0d0)

  af = a
  call zpotrf('U', n, af, n, info)
  if (info /= 0) stop 'zpotrf failed'

  x(1:n) = b(1:n)
  call zpotrs('U', n, nrhs, af, n, x, n, info)
  if (info /= 0) stop 'zpotrs failed'

  call zporfs('U', n, nrhs, a, n, af, n, b, n, x, n, ferr, berr, &
              work, rwork, info)
  call begin_test('basic_upper_3x3')
  call print_int('info', info)
  call print_array('x', x_r, 2*n)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call end_test()

  ! ============================================================
  ! Test 2: basic 3x3 lower, single RHS
  ! ============================================================
  n = 3
  nrhs = 1
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)

  b(1) = (1.0d0, 0.0d0); b(2) = (1.0d0, 0.0d0); b(3) = (1.0d0, 0.0d0)

  af = a
  call zpotrf('L', n, af, n, info)
  if (info /= 0) stop 'zpotrf failed'

  x(1:n) = b(1:n)
  call zpotrs('L', n, nrhs, af, n, x, n, info)
  if (info /= 0) stop 'zpotrs failed'

  call zporfs('L', n, nrhs, a, n, af, n, b, n, x, n, ferr, berr, &
              work, rwork, info)
  call begin_test('basic_lower_3x3')
  call print_int('info', info)
  call print_array('x', x_r, 2*n)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call end_test()

  ! ============================================================
  ! Test 3: multiple RHS (3x3 upper, 2 columns)
  ! ============================================================
  n = 3
  nrhs = 2
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (3.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (2.0d0, 0.0d0)

  b(1) = (1.0d0, 0.0d0); b(2) = (2.0d0, 1.0d0); b(3) = (3.0d0, 0.0d0)
  b(4) = (4.0d0, 0.0d0); b(5) = (5.0d0, -1.0d0); b(6) = (6.0d0, 0.0d0)

  af = a
  call zpotrf('U', n, af, n, info)
  if (info /= 0) stop 'zpotrf failed'

  x = b
  call zpotrs('U', n, nrhs, af, n, x, n, info)
  if (info /= 0) stop 'zpotrs failed'

  call zporfs('U', n, nrhs, a, n, af, n, b, n, x, n, ferr, berr, &
              work, rwork, info)
  call begin_test('multi_rhs_3x3')
  call print_int('info', info)
  call print_array('x', x_r, 2*n*nrhs)
  call print_array('ferr', ferr, nrhs)
  call print_array('berr', berr, nrhs)
  call end_test()

  ! ============================================================
  ! Test 4: N=0 quick return
  ! ============================================================
  call zporfs('U', 0, 1, a, 1, af, 1, b, 1, x, 1, ferr, berr, &
              work, rwork, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call print_array('ferr', ferr, 1)
  call print_array('berr', berr, 1)
  call end_test()

  ! ============================================================
  ! Test 5: NRHS=0 quick return
  ! ============================================================
  call zporfs('U', 3, 0, a, 3, af, 3, b, 3, x, 3, ferr, berr, &
              work, rwork, info)
  call begin_test('nrhs_zero')
  call print_int('info', info)
  call end_test()

  call safe1('U', 'safe1_upper')
  call safe1('L', 'safe1_lower')

contains

  subroutine c2r(z, r, m)
    integer, intent(in) :: m
    complex*16, intent(in) :: z(m)
    double precision, intent(out) :: r(2*m)
    integer :: k
    do k = 1, m
      r(2*k-1) = dble(z(k))
      r(2*k) = dimag(z(k))
    end do
  end subroutine c2r

  subroutine safe1(uplo, name)
    ! Row and column 2 decoupled with B(2) = 0, so X(2) = 0 and
    ! (|A||X|+|B|)(2) = 0: BERR takes the SAFE1 branch.
    character, intent(in) :: uplo
    character(len=*), intent(in) :: name
    complex*16 :: a(3,3), af(3,3), b(3), x(3), x0(3), wk(6)
    double precision :: fe(1), be(1), rw(3), r18(18), r6(6)
    integer :: inf
    a = (0.0d0, 0.0d0)
    a(1,1) = (4.0d0, 0.0d0); a(1,3) = (1.0d0, 1.0d0)
    a(2,2) = (5.0d0, 0.0d0)
    a(3,1) = (1.0d0, -1.0d0); a(3,3) = (6.0d0, 0.0d0)
    b = (/ (1.0d0, 0.5d0), (0.0d0, 0.0d0), (2.0d0, -1.0d0) /)
    af = a
    call ZPOTRF(uplo, 3, af, 3, inf)
    if (inf /= 0) stop 'zpotrf failed'
    x = b
    call ZPOTRS(uplo, 3, 1, af, 3, x, 3, inf)
    x0 = x
    call ZPORFS(uplo, 3, 1, a, 3, af, 3, b, 3, x, 3, fe, be, wk, rw, inf)
    call begin_test(name)
    call c2r(a, r18, 9)
    call print_array('a', r18, 18)
    call c2r(af, r18, 9)
    call print_array('af', r18, 18)
    call c2r(b, r6, 3)
    call print_array('b', r6, 6)
    call c2r(x0, r6, 3)
    call print_array('x0', r6, 6)
    call c2r(x, r6, 3)
    call print_array('x', r6, 6)
    call print_array('ferr', fe, 1)
    call print_array('berr', be, 1)
    call print_int('info', inf)
    call end_test()
  end subroutine safe1

end program
