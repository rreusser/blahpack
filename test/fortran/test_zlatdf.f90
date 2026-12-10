program test_zlatdf
  use test_utils
  implicit none
  double precision :: nz
  double precision :: bits_r(32)

  integer, parameter :: NMAX = 4
  complex*16 :: Z(NMAX,NMAX), RHS(NMAX)
  double precision :: RDSUM, RDSCAL
  integer :: IPIV(NMAX), JPIV(NMAX), INFO, N

  ! NOTE: The reference ZLATDF has MAXDIM=2, which causes buffer overflows
  ! for N>2 (undersized RWORK for ZGECON). We call ZLATDF only for N<=2,
  ! and use a manually-inlined implementation with correct workspace for N>2.

  ! Large workspace for manual IJOB=2 implementation
  complex*16 :: WORK(4*NMAX), XM(NMAX), XP(NMAX)
  double precision :: RWORK(2*NMAX), RTEMP, SCALE_OUT
  complex*16 :: CONE, TEMP, ZDOTC
  double precision :: DZASUM

  ! Temp arrays for packing and printing via EQUIVALENCE
  complex*16 :: Rpk(NMAX)
  double precision :: Rpk_r(2*NMAX)
  equivalence (Rpk, Rpk_r)

  integer :: i, is
  integer :: icase, j, seed, ijob
  character(len=32) :: cname
  complex*16 :: Z0(NMAX,NMAX), RHS0(NMAX)
  double precision :: Z0_r(2*NMAX*NMAX), RHS0_r(2*NMAX)
  equivalence (Z0, Z0_r)
  equivalence (RHS0, RHS0_r)
  double precision :: sc

  CONE = (1.0d0, 0.0d0)

  ! ========================================
  ! Test 1: IJOB=2, 2x2 system (safe to call ZLATDF)
  ! ========================================
  N = 2
  Z(1,1) = (4.0d0, 1.0d0);  Z(1,2) = (3.0d0, -1.0d0)
  Z(2,1) = (2.0d0, 0.5d0);  Z(2,2) = (1.0d0, 2.0d0)
  call ZGETC2(N, Z, NMAX, IPIV, JPIV, INFO)
  RHS(1) = (1.0d0, 0.5d0);  RHS(2) = (-1.0d0, 1.0d0)
  RDSUM = 0.0d0; RDSCAL = 1.0d0
  call ZLATDF(2, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)

  do i = 1, N
    Rpk(i) = RHS(i)
  end do
  call begin_test('ijob2_2x2')
  call print_array('rhs', Rpk_r, 2*N)
  call print_scalar('rdsum', RDSUM)
  call print_scalar('rdscal', RDSCAL)
  call end_test()

  ! ========================================
  ! Test 2: IJOB=5, 2x2 system (safe to call ZLATDF)
  ! ========================================
  N = 2
  Z(1,1) = (4.0d0, 1.0d0);  Z(1,2) = (3.0d0, -1.0d0)
  Z(2,1) = (2.0d0, 0.5d0);  Z(2,2) = (1.0d0, 2.0d0)
  call ZGETC2(N, Z, NMAX, IPIV, JPIV, INFO)
  RHS(1) = (1.0d0, 0.5d0);  RHS(2) = (-1.0d0, 1.0d0)
  RDSUM = 0.0d0; RDSCAL = 1.0d0
  call ZLATDF(5, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)

  do i = 1, N
    Rpk(i) = RHS(i)
  end do
  call begin_test('ijob5_2x2')
  call print_array('rhs', Rpk_r, 2*N)
  call print_scalar('rdsum', RDSUM)
  call print_scalar('rdscal', RDSCAL)
  call end_test()

  ! ========================================
  ! Test 3: IJOB=2, 3x3 system (manual - correct workspace)
  ! ========================================
  N = 3
  Z(1,1) = (5.0d0, 1.0d0);  Z(1,2) = (7.0d0, -2.0d0);  Z(1,3) = (6.0d0, 0.5d0)
  Z(2,1) = (7.0d0, 0.0d0);  Z(2,2) = (10.0d0, 1.0d0);   Z(2,3) = (8.0d0, -1.0d0)
  Z(3,1) = (6.0d0, -1.0d0); Z(3,2) = (8.0d0, 0.5d0);    Z(3,3) = (10.0d0, 2.0d0)
  call ZGETC2(N, Z, NMAX, IPIV, JPIV, INFO)
  RHS(1) = (1.0d0, -0.5d0); RHS(2) = (-1.0d0, 1.0d0); RHS(3) = (0.5d0, 0.0d0)
  RDSUM = 1.0d0; RDSCAL = 1.0d0

  ! Manual IJOB=2 implementation with correct workspace
  call ZGECON('I', N, Z, NMAX, 1.0d0, RTEMP, WORK, RWORK, INFO)
  call ZCOPY(N, WORK(N+1), 1, XM, 1)
  call ZLASWP(1, XM, NMAX, 1, N-1, IPIV, -1)
  TEMP = CONE / SQRT(ZDOTC(N, XM, 1, XM, 1))
  call ZSCAL(N, TEMP, XM, 1)
  call ZCOPY(N, XM, 1, XP, 1)
  call ZAXPY(N, CONE, RHS, 1, XP, 1)
  call ZAXPY(N, -CONE, XM, 1, RHS, 1)
  call ZGESC2(N, Z, NMAX, RHS, IPIV, JPIV, SCALE_OUT)
  call ZGESC2(N, Z, NMAX, XP, IPIV, JPIV, SCALE_OUT)
  if (DZASUM(N, XP, 1) .GT. DZASUM(N, RHS, 1)) then
    call ZCOPY(N, XP, 1, RHS, 1)
  end if
  call ZLASSQ(N, RHS, 1, RDSCAL, RDSUM)

  do i = 1, N
    Rpk(i) = RHS(i)
  end do
  call begin_test('ijob2_3x3')
  call print_array('rhs', Rpk_r, 2*N)
  call print_scalar('rdsum', RDSUM)
  call print_scalar('rdscal', RDSCAL)
  call end_test()

  ! ========================================
  ! Test 4: IJOB=5, 3x3 system (safe - look-ahead path doesn't use RWORK)
  ! ========================================
  N = 3
  Z(1,1) = (5.0d0, 1.0d0);  Z(1,2) = (7.0d0, -2.0d0);  Z(1,3) = (6.0d0, 0.5d0)
  Z(2,1) = (7.0d0, 0.0d0);  Z(2,2) = (10.0d0, 1.0d0);   Z(2,3) = (8.0d0, -1.0d0)
  Z(3,1) = (6.0d0, -1.0d0); Z(3,2) = (8.0d0, 0.5d0);    Z(3,3) = (10.0d0, 2.0d0)
  call ZGETC2(N, Z, NMAX, IPIV, JPIV, INFO)
  RHS(1) = (1.0d0, -0.5d0); RHS(2) = (-1.0d0, 1.0d0); RHS(3) = (0.5d0, 0.0d0)
  RDSUM = 1.0d0; RDSCAL = 1.0d0
  call ZLATDF(5, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)

  do i = 1, N
    Rpk(i) = RHS(i)
  end do
  call begin_test('ijob5_3x3')
  call print_array('rhs', Rpk_r, 2*N)
  call print_scalar('rdsum', RDSUM)
  call print_scalar('rdscal', RDSCAL)
  call end_test()

  ! ========================================
  ! Test 5: IJOB=2, 4x4 system (manual - correct workspace)
  ! ========================================
  N = 4
  Z(1,1) = (5.0d0, 1.0d0);  Z(1,2) = (7.0d0, -2.0d0)
  Z(1,3) = (6.0d0, 0.5d0);  Z(1,4) = (5.0d0, -1.0d0)
  Z(2,1) = (7.0d0, 0.0d0);  Z(2,2) = (10.0d0, 1.0d0)
  Z(2,3) = (8.0d0, -1.0d0); Z(2,4) = (7.0d0, 0.5d0)
  Z(3,1) = (6.0d0, -1.0d0); Z(3,2) = (8.0d0, 0.5d0)
  Z(3,3) = (10.0d0, 2.0d0); Z(3,4) = (9.0d0, -0.5d0)
  Z(4,1) = (5.0d0, 0.5d0);  Z(4,2) = (7.0d0, -1.0d0)
  Z(4,3) = (9.0d0, 1.0d0);  Z(4,4) = (10.0d0, 3.0d0)
  call ZGETC2(N, Z, NMAX, IPIV, JPIV, INFO)
  RHS(1) = (1.0d0, -0.5d0); RHS(2) = (-1.0d0, 1.0d0)
  RHS(3) = (2.0d0, 0.0d0);  RHS(4) = (-0.5d0, 0.5d0)
  RDSUM = 0.0d0; RDSCAL = 1.0d0

  ! Manual IJOB=2 implementation with correct workspace
  call ZGECON('I', N, Z, NMAX, 1.0d0, RTEMP, WORK, RWORK, INFO)
  call ZCOPY(N, WORK(N+1), 1, XM, 1)
  call ZLASWP(1, XM, NMAX, 1, N-1, IPIV, -1)
  TEMP = CONE / SQRT(ZDOTC(N, XM, 1, XM, 1))
  call ZSCAL(N, TEMP, XM, 1)
  call ZCOPY(N, XM, 1, XP, 1)
  call ZAXPY(N, CONE, RHS, 1, XP, 1)
  call ZAXPY(N, -CONE, XM, 1, RHS, 1)
  call ZGESC2(N, Z, NMAX, RHS, IPIV, JPIV, SCALE_OUT)
  call ZGESC2(N, Z, NMAX, XP, IPIV, JPIV, SCALE_OUT)
  if (DZASUM(N, XP, 1) .GT. DZASUM(N, RHS, 1)) then
    call ZCOPY(N, XP, 1, RHS, 1)
  end if
  call ZLASSQ(N, RHS, 1, RDSCAL, RDSUM)

  do i = 1, N
    Rpk(i) = RHS(i)
  end do
  call begin_test('ijob2_4x4')
  call print_array('rhs', Rpk_r, 2*N)
  call print_scalar('rdsum', RDSUM)
  call print_scalar('rdscal', RDSCAL)
  call end_test()

  ! ========================================
  ! Test 6: IJOB=5, 4x4 system (safe - look-ahead path doesn't use RWORK)
  ! ========================================
  N = 4
  Z(1,1) = (5.0d0, 1.0d0);  Z(1,2) = (7.0d0, -2.0d0)
  Z(1,3) = (6.0d0, 0.5d0);  Z(1,4) = (5.0d0, -1.0d0)
  Z(2,1) = (7.0d0, 0.0d0);  Z(2,2) = (10.0d0, 1.0d0)
  Z(2,3) = (8.0d0, -1.0d0); Z(2,4) = (7.0d0, 0.5d0)
  Z(3,1) = (6.0d0, -1.0d0); Z(3,2) = (8.0d0, 0.5d0)
  Z(3,3) = (10.0d0, 2.0d0); Z(3,4) = (9.0d0, -0.5d0)
  Z(4,1) = (5.0d0, 0.5d0);  Z(4,2) = (7.0d0, -1.0d0)
  Z(4,3) = (9.0d0, 1.0d0);  Z(4,4) = (10.0d0, 3.0d0)
  call ZGETC2(N, Z, NMAX, IPIV, JPIV, INFO)
  RHS(1) = (1.0d0, -0.5d0); RHS(2) = (-1.0d0, 1.0d0)
  RHS(3) = (2.0d0, 0.0d0);  RHS(4) = (-0.5d0, 0.5d0)
  RDSUM = 0.0d0; RDSCAL = 1.0d0
  call ZLATDF(5, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)

  do i = 1, N
    Rpk(i) = RHS(i)
  end do
  call begin_test('ijob5_4x4')
  call print_array('rhs', Rpk_r, 2*N)
  call print_scalar('rdsum', RDSUM)
  call print_scalar('rdscal', RDSCAL)
  call end_test()

  ! ========================================
  ! Complex modulus (ticket 0146): SPLUS and SMINU are sums of ABS of complex
  ! entries (libm hypot); here they differ in the last bit, deciding RHS
  ! ========================================
  N = 2
  Z(1,1) = (1.0d0, 0.0d0);  Z(1,2) = (0.2d0, -0.6d0)
  Z(2,1) = (0.0d0, 0.0d0);  Z(2,2) = (1.0d0, 0.0d0)
  IPIV(1) = 1; IPIV(2) = 2; JPIV(1) = 1; JPIV(2) = 2
  RHS(1) = (0.5d0, 0.5d0);  RHS(2) = (0.0d0, 0.0d0)
  RDSUM = 0.0d0; RDSCAL = 1.0d0
  call ZLATDF(5, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)

  do i = 1, N
    Rpk(i) = RHS(i)
  end do
  call begin_test('complex_modulus_lookahead')
  call print_array('rhs', Rpk_r, 2*N)
  call print_scalar('rdsum', RDSUM)
  call print_scalar('rdscal', RDSCAL)
  call end_test()

  ! ========================================
  ! U part scaled by 1e-160 (|Z(I,I)|**2 underflows) and by 1e160
  ! (|Z(I,I)|**2 overflows): TEMP = CONE / Z(I,I) (ticket 0143)
  ! ========================================
  do is = 1, 2
    if ( is == 1 ) then
      sc = 1.0d-160
    else
      sc = 1.0d160
    end if
    N = 2
    Z(1,1) = sc*(1.0d0, 0.5d0);  Z(1,2) = sc*(0.2d0, -0.6d0)
    Z(2,1) = (0.3d0, 0.1d0);     Z(2,2) = sc*(0.7d0, -0.4d0)
    IPIV(1) = 1; IPIV(2) = 2; JPIV(1) = 1; JPIV(2) = 2
    RHS(1) = (0.5d0, 0.5d0);  RHS(2) = (0.25d0, -1.0d0)
    RDSUM = 0.0d0; RDSCAL = 1.0d0
    call ZLATDF(5, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)
    do i = 1, N
      Rpk(i) = RHS(i)
    end do
    if ( is == 1 ) then
      call begin_test('tiny_diagonal')
    else
      call begin_test('huge_diagonal')
    end if
    call print_array('rhs', Rpk_r, 2*N)
    call print_scalar('rdsum', RDSUM)
    call print_scalar('rdscal', RDSCAL)
    call end_test()
  end do
  ! ========================================
  ! IJOB=2 with Z near 1e200: every |XM(I)|**2 underflows, so
  ! TEMP = CONE / SQRT( ZDOTC( N, XM, 1, XM, 1 ) ) divides by zero
  ! ========================================
  N = 2
  Z(1,1) = (1.0d200, 0.0d0);  Z(1,2) = (0.0d0, 0.0d0)
  Z(2,1) = (0.0d0, 0.0d0);    Z(2,2) = (1.0d200, 0.0d0)
  IPIV(1) = 1; IPIV(2) = 2; JPIV(1) = 1; JPIV(2) = 2
  RHS(1) = (0.5d0, 0.5d0);  RHS(2) = (0.25d0, -1.0d0)
  RDSUM = 0.0d0; RDSCAL = 1.0d0
  call ZLATDF(2, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)
  do i = 1, N
    Rpk(i) = RHS(i)
  end do
  call begin_test('nullvector_underflow')
  call print_array('rhs', Rpk_r, 2*N)
  call print_scalar('rdsum', RDSUM)
  call print_scalar('rdscal', RDSCAL)
  call end_test()

  ! ========================================
  ! Look-ahead path with IPIV(N-1) /= N-1: the row interchange before the
  ! last one must still be applied (Z holds L = I and U = I)
  ! ========================================
  N = 3
  Z = (0.0d0, 0.0d0)
  Z(1,1) = (1.0d0, 0.0d0); Z(2,2) = (1.0d0, 0.0d0); Z(3,3) = (1.0d0, 0.0d0)
  IPIV(1) = 1; IPIV(2) = 3; IPIV(3) = 3
  JPIV(1) = 1; JPIV(2) = 2; JPIV(3) = 3
  RHS(1) = (0.5d0, 0.25d0); RHS(2) = (2.0d0, -1.0d0); RHS(3) = (-3.0d0, 0.5d0)
  RDSUM = 0.0d0; RDSCAL = 1.0d0
  call ZLATDF(5, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)

  do i = 1, N
    Rpk(i) = RHS(i)
  end do
  call begin_test('lookahead_row_interchange')
  call print_array('rhs', Rpk_r, 2*N)
  call print_scalar('rdsum', RDSUM)
  call print_scalar('rdscal', RDSCAL)
  call end_test()

  ! Signed zeros (ticket 0152): WORK(N) = RHS(N) + CONE and BP = RHS(J) + CONE keep CONE's +0 imaginary part
  nz = -0.0d0
  N = 1
  Z(1,1) = dcmplx(-1.0d0, 0.0d0)
  IPIV(1) = 1; JPIV(1) = 1
  RHS(1) = dcmplx(0.5d0, nz)
  RDSUM = 0.0d0; RDSCAL = 1.0d0
  call ZLATDF(5, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)
  call begin_test('zlatdf_signed_zeros_1x1')
  bits_r(1) = dble(RHS(1)); bits_r(2) = dimag(RHS(1))
  call print_bits('rhs', bits_r, 2)
  call end_test()

  N = 2
  Z(1,1) = (4.0d0, 1.0d0);  Z(1,2) = (3.0d0, -1.0d0)
  Z(2,1) = (2.0d0, 0.5d0);  Z(2,2) = (1.0d0, 2.0d0)
  call ZGETC2(N, Z, NMAX, IPIV, JPIV, INFO)
  RHS(1) = dcmplx(1.0d0, nz);  RHS(2) = dcmplx(-1.0d0, nz)
  RDSUM = 0.0d0; RDSCAL = 1.0d0
  call ZLATDF(5, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)
  call begin_test('zlatdf_signed_zeros_2x2')
  do i = 1, N
    bits_r(2*i-1) = dble(RHS(i)); bits_r(2*i) = dimag(RHS(i))
  end do
  call print_bits('rhs', bits_r, 4)
  call print_bits('rdsum', (/ RDSUM /), 1)
  call print_bits('rdscal', (/ RDSCAL /), 1)
  call end_test()

  ! Battery (ticket 0152): real integer matrices stored as complex, right-hand
  ! sides of +-1 and +-2 with zero imaginary parts of either sign, both IJOB.
  ! The reference's -CONE (PMONE, and ZAXPY( N, -CONE, XM, ... )) is (-1, -0),
  ! and with real data the sign of each zero imaginary part of RHS depends on it.
  seed = 4242
  do icase = 1, 48
    ! IJOB = 2 only for N = 2: the reference's XM and XP are MAXDIM = 2 long.
    N = 2 + mod(icase - 1, 3)
    ijob = 5
    if (mod(icase, 4) == 0) then
      ijob = 2
      N = 2
    end if
    Z0 = (0.0d0, 0.0d0)
    do j = 1, N
      do i = 1, N
        seed = mod(seed * 1103515245 + 12345, 2147483647); if (seed < 0) seed = seed + 2147483647
        Z0(i, j) = dcmplx(dble(mod(seed / 13, 7) - 3), 0.0d0)
      end do
    end do
    RHS0 = (0.0d0, 0.0d0)
    do i = 1, N
      seed = mod(seed * 1103515245 + 12345, 2147483647); if (seed < 0) seed = seed + 2147483647
      nz = 0.0d0
      if (mod(seed / 101, 2) == 1) nz = -0.0d0
      RHS0(i) = dcmplx(dble(mod(seed / 13, 2) + 1) * dble(1 - 2 * mod(seed / 7, 2)), nz)
    end do
    Z = Z0
    call ZGETC2(N, Z, NMAX, IPIV, JPIV, INFO)
    Z0 = Z
    RHS = RHS0
    RDSUM = 0.0d0; RDSCAL = 1.0d0
    call ZLATDF(ijob, N, Z, NMAX, RHS, RDSUM, RDSCAL, IPIV, JPIV)
    write(cname, '(a,i0)') 'real_battery_', icase
    call begin_test(trim(cname))
    call print_int('ijob', ijob)
    call print_int('n', N)
    call print_array('z', Z0_r, 2*NMAX*NMAX)
    call print_int_array('ipiv', IPIV, N)
    call print_int_array('jpiv', JPIV, N)
    call print_array('rhs_in', RHS0_r, 2*N)
    do i = 1, N
      bits_r(2*i-1) = dble(RHS(i)); bits_r(2*i) = dimag(RHS(i))
    end do
    call print_bits('rhs', bits_r, 2*N)
    call print_bits('rdsum', (/ RDSUM /), 1)
    call print_bits('rdscal', (/ RDSCAL /), 1)
    call end_test()
  end do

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
