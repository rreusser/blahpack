program test_zlahef_rook
  use test_utils
  implicit none
  ! Signed-zero cases (ticket 0152)
  double precision :: nz
  complex*16 :: sza4(4,4), sze4(4), szw4(4,4), szap4(10)
  complex*16 :: sza2(2,2), sze2(2), szw2(2,2), szap2(3)
  double precision :: sza4_r(32), sze4_r(8), szap4_r(20)
  double precision :: sza2_r(8), sze2_r(4), szap2_r(6)
  equivalence (sza4, sza4_r)
  equivalence (sze4, sze4_r)
  equivalence (szap4, szap4_r)
  equivalence (sza2, sza2_r)
  equivalence (sze2, sze2_r)
  equivalence (szap2, szap2_r)
  integer :: szip4(4), szip2(2), szinfo, szkb, szi, szj, szp
  ! Ticket 0147 case
  complex*16 :: AZ(3, 3), WZ(3, 2), EZ(3)
  double precision :: AZ_r(18), EZ_r(6)
  equivalence (AZ, AZ_r)
  equivalence (EZ, EZ_r)
  integer :: IPZ(3), infoz, kbz

  complex*16 :: A6(6, 6), W6(6, 3)
  double precision :: A6_r(72)
  equivalence (A6, A6_r)
  complex*16 :: A4(4, 4), W4(4, 4)
  double precision :: A4_r(32)
  equivalence (A4, A4_r)
  complex*16 :: A5(5, 5), W5(5, 5), W5_3(5, 3)
  double precision :: A5_r(50)
  equivalence (A5, A5_r)
  integer :: IPIV(6), INFO, kb

  ! Test 1: Lower, 6x6 Hermitian, NB=3 (partial panel)
  A6 = (0.0d0, 0.0d0)
  A6(1,1) = (0.01d0, 0.0d0)
  A6(2,1) = (5.0d0, -1.0d0)
  A6(2,2) = (0.02d0, 0.0d0)
  A6(3,1) = (1.0d0, 1.0d0)
  A6(3,2) = (2.0d0, -1.0d0)
  A6(3,3) = (8.0d0, 0.0d0)
  A6(4,1) = (0.5d0, -0.5d0)
  A6(4,2) = (1.0d0, 1.0d0)
  A6(4,3) = (3.0d0, 0.0d0)
  A6(4,4) = (7.0d0, 0.0d0)
  A6(5,1) = (2.0d0, 0.0d0)
  A6(5,2) = (1.5d0, -0.5d0)
  A6(5,3) = (0.0d0, 2.0d0)
  A6(5,4) = (1.0d0, 0.5d0)
  A6(5,5) = (6.0d0, 0.0d0)
  A6(6,1) = (1.0d0, -1.0d0)
  A6(6,2) = (0.0d0, -3.0d0)
  A6(6,3) = (1.0d0, 0.0d0)
  A6(6,4) = (2.0d0, -2.0d0)
  A6(6,5) = (0.5d0, 1.0d0)
  A6(6,6) = (5.0d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_ROOK('L', 6, 3, kb, A6, 6, IPIV, W6, 6, INFO)
  call begin_test('lower_6x6_nb3')
  call print_int('n', 6)
  call print_int('nb', 3)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A6_r, 72)
  call print_int_array('ipiv', IPIV, 6)
  call end_test()

  ! Test 2: Upper, 6x6 Hermitian, NB=3
  A6 = (0.0d0, 0.0d0)
  A6(1,1) = (0.01d0, 0.0d0)
  A6(1,2) = (5.0d0, 1.0d0)
  A6(2,2) = (0.02d0, 0.0d0)
  A6(1,3) = (1.0d0, -1.0d0)
  A6(2,3) = (2.0d0, 1.0d0)
  A6(3,3) = (8.0d0, 0.0d0)
  A6(1,4) = (0.5d0, 0.5d0)
  A6(2,4) = (1.0d0, -1.0d0)
  A6(3,4) = (3.0d0, 0.0d0)
  A6(4,4) = (7.0d0, 0.0d0)
  A6(1,5) = (2.0d0, 0.0d0)
  A6(2,5) = (1.5d0, 0.5d0)
  A6(3,5) = (0.0d0, -2.0d0)
  A6(4,5) = (1.0d0, -0.5d0)
  A6(5,5) = (6.0d0, 0.0d0)
  A6(1,6) = (1.0d0, 1.0d0)
  A6(2,6) = (0.0d0, 3.0d0)
  A6(3,6) = (1.0d0, 0.0d0)
  A6(4,6) = (2.0d0, 2.0d0)
  A6(5,6) = (0.5d0, -1.0d0)
  A6(6,6) = (5.0d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_ROOK('U', 6, 3, kb, A6, 6, IPIV, W6, 6, INFO)
  call begin_test('upper_6x6_nb3')
  call print_int('n', 6)
  call print_int('nb', 3)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A6_r, 72)
  call print_int_array('ipiv', IPIV, 6)
  call end_test()

  ! Test 3: Lower, 4x4 Hermitian, NB=8 (full factorization, well-conditioned)
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.0d0)
  A4(2,1) = (1.0d0, 0.5d0)
  A4(2,2) = (3.0d0, 0.0d0)
  A4(3,1) = (2.0d0, -1.0d0)
  A4(3,2) = (0.5d0, -0.2d0)
  A4(3,3) = (5.0d0, 0.0d0)
  A4(4,1) = (0.5d0, 0.1d0)
  A4(4,2) = (1.0d0, 0.3d0)
  A4(4,3) = (0.2d0, -0.4d0)
  A4(4,4) = (6.0d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_ROOK('L', 4, 8, kb, A4, 4, IPIV, W4, 4, INFO)
  call begin_test('lower_4x4_full_nb8')
  call print_int('n', 4)
  call print_int('nb', 8)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A4_r, 32)
  call print_int_array('ipiv', IPIV, 4)
  call end_test()

  ! Test 4: Upper, 4x4 Hermitian, NB=8 (full factorization)
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.0d0)
  A4(1,2) = (1.0d0, -0.5d0)
  A4(2,2) = (3.0d0, 0.0d0)
  A4(1,3) = (2.0d0, 1.0d0)
  A4(2,3) = (0.5d0, 0.2d0)
  A4(3,3) = (5.0d0, 0.0d0)
  A4(1,4) = (0.5d0, -0.1d0)
  A4(2,4) = (1.0d0, -0.3d0)
  A4(3,4) = (0.2d0, 0.4d0)
  A4(4,4) = (6.0d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_ROOK('U', 4, 8, kb, A4, 4, IPIV, W4, 4, INFO)
  call begin_test('upper_4x4_full_nb8')
  call print_int('n', 4)
  call print_int('nb', 8)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A4_r, 32)
  call print_int_array('ipiv', IPIV, 4)
  call end_test()

  ! Test 5: Lower 5x5 with rook chase (small diagonal, growing off-diagonal)
  ! to force 2x2 pivots and rook search iterations (P != K)
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.1d0, 0.0d0)
  A5(2,1) = (1.0d0, 0.5d0)
  A5(2,2) = (0.1d0, 0.0d0)
  A5(3,1) = (2.0d0, -1.0d0)
  A5(3,2) = (5.0d0, 1.0d0)
  A5(3,3) = (0.1d0, 0.0d0)
  A5(4,1) = (3.0d0, 0.5d0)
  A5(4,2) = (10.0d0, -2.0d0)
  A5(4,3) = (50.0d0, 1.0d0)
  A5(4,4) = (0.1d0, 0.0d0)
  A5(5,1) = (4.0d0, -0.3d0)
  A5(5,2) = (20.0d0, 1.0d0)
  A5(5,3) = (100.0d0, 0.5d0)
  A5(5,4) = (500.0d0, -1.0d0)
  A5(5,5) = (0.1d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_ROOK('L', 5, 8, kb, A5, 5, IPIV, W5, 5, INFO)
  call begin_test('lower_5x5_chase_full')
  call print_int('n', 5)
  call print_int('nb', 8)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A5_r, 50)
  call print_int_array('ipiv', IPIV, 5)
  call end_test()

  ! Test 6: Upper 5x5 with rook chase
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.1d0, 0.0d0)
  A5(1,2) = (1.0d0, -0.5d0)
  A5(2,2) = (0.1d0, 0.0d0)
  A5(1,3) = (2.0d0, 1.0d0)
  A5(2,3) = (5.0d0, -1.0d0)
  A5(3,3) = (0.1d0, 0.0d0)
  A5(1,4) = (3.0d0, -0.5d0)
  A5(2,4) = (10.0d0, 2.0d0)
  A5(3,4) = (50.0d0, -1.0d0)
  A5(4,4) = (0.1d0, 0.0d0)
  A5(1,5) = (4.0d0, 0.3d0)
  A5(2,5) = (20.0d0, -1.0d0)
  A5(3,5) = (100.0d0, -0.5d0)
  A5(4,5) = (500.0d0, 1.0d0)
  A5(5,5) = (0.1d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_ROOK('U', 5, 8, kb, A5, 5, IPIV, W5, 5, INFO)
  call begin_test('upper_5x5_chase_full')
  call print_int('n', 5)
  call print_int('nb', 8)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A5_r, 50)
  call print_int_array('ipiv', IPIV, 5)
  call end_test()

  ! Test 7: Lower 5x5 chase, NB=3 partial panel (exercises rectangular update)
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.1d0, 0.0d0)
  A5(2,1) = (1.0d0, 0.5d0)
  A5(2,2) = (0.1d0, 0.0d0)
  A5(3,1) = (2.0d0, -1.0d0)
  A5(3,2) = (5.0d0, 1.0d0)
  A5(3,3) = (0.1d0, 0.0d0)
  A5(4,1) = (3.0d0, 0.5d0)
  A5(4,2) = (10.0d0, -2.0d0)
  A5(4,3) = (50.0d0, 1.0d0)
  A5(4,4) = (0.1d0, 0.0d0)
  A5(5,1) = (4.0d0, -0.3d0)
  A5(5,2) = (20.0d0, 1.0d0)
  A5(5,3) = (100.0d0, 0.5d0)
  A5(5,4) = (500.0d0, -1.0d0)
  A5(5,5) = (0.1d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_ROOK('L', 5, 3, kb, A5, 5, IPIV, W5_3, 5, INFO)
  call begin_test('lower_5x5_chase_nb3')
  call print_int('n', 5)
  call print_int('nb', 3)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A5_r, 50)
  call print_int_array('ipiv', IPIV, 5)
  call end_test()

  ! Test 8: Upper 5x5 chase, NB=3 partial panel
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.1d0, 0.0d0)
  A5(1,2) = (1.0d0, -0.5d0)
  A5(2,2) = (0.1d0, 0.0d0)
  A5(1,3) = (2.0d0, 1.0d0)
  A5(2,3) = (5.0d0, -1.0d0)
  A5(3,3) = (0.1d0, 0.0d0)
  A5(1,4) = (3.0d0, -0.5d0)
  A5(2,4) = (10.0d0, 2.0d0)
  A5(3,4) = (50.0d0, -1.0d0)
  A5(4,4) = (0.1d0, 0.0d0)
  A5(1,5) = (4.0d0, 0.3d0)
  A5(2,5) = (20.0d0, -1.0d0)
  A5(3,5) = (100.0d0, -0.5d0)
  A5(4,5) = (500.0d0, 1.0d0)
  A5(5,5) = (0.1d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_ROOK('U', 5, 3, kb, A5, 5, IPIV, W5_3, 5, INFO)
  call begin_test('upper_5x5_chase_nb3')
  call print_int('n', 5)
  call print_int('nb', 3)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A5_r, 50)
  call print_int_array('ipiv', IPIV, 5)
  call end_test()


  ! Ticket 0147: the trailing update passes -CONE = (-1, -0); the zero update
  ! of A(3,3), whose real part is -0, leaves +0 there, where ALPHA = (-1, +0)
  ! would keep -0.
  AZ = (0.0d0, 0.0d0)
  AZ(2,2) = (-0.25d0, 0.0d0)
  AZ(3,2) = (0.1875d0, 0.25d0)
  AZ(3,3) = dcmplx(-0.0d0, 1.0d0)
  WZ = (0.0d0, 0.0d0)
  EZ = (0.0d0, 0.0d0)
  IPZ = 0
  call begin_test('negcone_lower_3x3_nb2')
  call print_array('A0', AZ_r, 18)
  call zlahef_rook('L', 3, 2, kbz, AZ, 3, IPZ, WZ, 3, infoz)
  call print_array('A', AZ_r, 18)
  call print_int_array('ipiv', IPZ, 3)
  call print_int('info', infoz)
  call print_int('kb', kbz)
  call end_test()

  ! Ticket 0143: the small-diagonal LCG matrix of test_zlahef.f90 scaled by
  ! 2**(-550) (about 2.7e-166) and 2**550 (about 3.7e165). Its 2x2 pivots
  ! divide by D21, whose squared modulus underflows to 0 (tiny) or overflows
  ! (huge); gfortran's complex division does neither.
  call lcg_scaled_case('lower_12_nb12_tiny', 'L', 12, 12, 2.0d0**(-550))
  call lcg_scaled_case('upper_12_nb12_tiny', 'U', 12, 12, 2.0d0**(-550))
  call lcg_scaled_case('lower_12_nb12_huge', 'L', 12, 12, 2.0d0**550)
  call lcg_scaled_case('upper_12_nb12_huge', 'U', 12, 12, 2.0d0**550)


  ! Signed zeros at the mixed real/complex sites (ticket 0152): gfortran
  ! evaluates a DOUBLE PRECISION times or into a COMPLEX*16 value as the
  ! complex operation with ( r, +0 ). Inputs are set at run time and the
  ! outputs printed as IEEE bit patterns.
  nz = -0.0d0
  ! upper
  sza4 = (0.0d0, 0.0d0)
  sza4(1,1) = dcmplx(-0.3d0, 0.0d0)
  sza4(1,2) = dcmplx(-3.0d0, nz)
  sza4(1,3) = dcmplx(1.5d0, 0.0d0)
  sza4(1,4) = dcmplx(-2.0d0, 0.0d0)
  sza4(2,2) = dcmplx(2.0d0, 0.0d0)
  sza4(2,3) = dcmplx(-0.5d0, nz)
  sza4(2,4) = dcmplx(-1.0d0, nz)
  sza4(3,3) = dcmplx(-0.05d0, 0.0d0)
  sza4(3,4) = dcmplx(4.0d0, nz)
  sza4(4,4) = dcmplx(-0.1d0, 0.0d0)
  do szj = 1, 4
    do szi = szj + 1, 4
      sza4(szi,szj) = dconjg(sza4(szj,szi))
    end do
  end do
  sze4 = (0.0d0, 0.0d0); szw4 = (0.0d0, 0.0d0); szip4 = 0; szkb = 0
  call zlahef_rook('U', 4, 4, szkb, sza4, 4, szip4, szw4, 4, szinfo)
  call begin_test('zlahef_rook_signed_zeros_upper')
  call print_bits('a', sza4_r, 32)
  call print_int('kb', szkb)
  call print_int_array('ipiv', szip4, 4)
  call print_int('info', szinfo)
  call end_test()
  ! lower
  sza4 = (0.0d0, 0.0d0)
  sza4(1,1) = dcmplx(-0.1d0, 0.0d0)
  sza4(1,2) = dcmplx(4.0d0, nz)
  sza4(1,3) = dcmplx(-1.0d0, nz)
  sza4(1,4) = dcmplx(-2.0d0, 0.0d0)
  sza4(2,2) = dcmplx(-0.05d0, 0.0d0)
  sza4(2,3) = dcmplx(-0.5d0, nz)
  sza4(2,4) = dcmplx(1.5d0, 0.0d0)
  sza4(3,3) = dcmplx(2.0d0, 0.0d0)
  sza4(3,4) = dcmplx(-3.0d0, nz)
  sza4(4,4) = dcmplx(-0.3d0, 0.0d0)
  do szj = 1, 4
    do szi = szj + 1, 4
      sza4(szi,szj) = dconjg(sza4(szj,szi))
    end do
  end do
  sze4 = (0.0d0, 0.0d0); szw4 = (0.0d0, 0.0d0); szip4 = 0; szkb = 0
  call zlahef_rook('L', 4, 4, szkb, sza4, 4, szip4, szw4, 4, szinfo)
  call begin_test('zlahef_rook_signed_zeros_lower')
  call print_bits('a', sza4_r, 32)
  call print_int('kb', szkb)
  call print_int_array('ipiv', szip4, 4)
  call print_int('info', szinfo)
  call end_test()
  ! tiny_upper
  sza2 = (0.0d0, 0.0d0)
  sza2(1,1) = dcmplx(1.0d-310, 0.0d0)
  sza2(1,2) = dcmplx(-5.0d-311, nz)
  sza2(2,2) = dcmplx(2.0d-310, 0.0d0)
  do szj = 1, 2
    do szi = szj + 1, 2
      sza2(szi,szj) = dconjg(sza2(szj,szi))
    end do
  end do
  sze2 = (0.0d0, 0.0d0); szw2 = (0.0d0, 0.0d0); szip2 = 0; szkb = 0
  call zlahef_rook('U', 2, 2, szkb, sza2, 2, szip2, szw2, 2, szinfo)
  call begin_test('zlahef_rook_signed_zeros_tiny_upper')
  call print_bits('a', sza2_r, 8)
  call print_int('kb', szkb)
  call print_int_array('ipiv', szip2, 2)
  call print_int('info', szinfo)
  call end_test()
  ! tiny_lower
  sza2 = (0.0d0, 0.0d0)
  sza2(1,1) = dcmplx(1.0d-310, 0.0d0)
  sza2(1,2) = dcmplx(-5.0d-311, 0.0d0)
  sza2(2,2) = dcmplx(2.0d-310, 0.0d0)
  do szj = 1, 2
    do szi = szj + 1, 2
      sza2(szi,szj) = dconjg(sza2(szj,szi))
    end do
  end do
  sze2 = (0.0d0, 0.0d0); szw2 = (0.0d0, 0.0d0); szip2 = 0; szkb = 0
  call zlahef_rook('L', 2, 2, szkb, sza2, 2, szip2, szw2, 2, szinfo)
  call begin_test('zlahef_rook_signed_zeros_tiny_lower')
  call print_bits('a', sza2_r, 8)
  call print_int('kb', szkb)
  call print_int_array('ipiv', szip2, 2)
  call print_int('info', szinfo)
  call end_test()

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

  ! The LCG matrix of test_zlahef.f90's lcg_case with a 1e-3 diagonal, every
  ! entry times s.
  subroutine lcg_scaled_case(name, uplo, n, nb, s)
    character(len=*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: n, nb
    double precision, intent(in) :: s
    complex*16, allocatable :: C(:,:), WW(:,:)
    double precision, allocatable :: C_r(:)
    integer, allocatable :: IP(:)
    integer :: ii, jj, kb2, info2
    double precision :: xx, rr, mm
    allocate(C(n,n), WW(n,nb), C_r(2*n*n), IP(n))
    xx = 1.0d0
    C = (0.0d0, 0.0d0)
    do jj = 1, n
      do ii = 1, jj
        xx = mod(xx*16807.0d0, 2147483647.0d0)
        rr = xx/2147483647.0d0 - 0.5d0
        xx = mod(xx*16807.0d0, 2147483647.0d0)
        mm = xx/2147483647.0d0 - 0.5d0
        if (ii == jj) then
          C(ii,jj) = dcmplx(rr*1.0d-3*s, 0.0d0)
        else
          C(ii,jj) = dcmplx(rr*s, mm*s)
          C(jj,ii) = dcmplx(rr*s, -mm*s)
        end if
      end do
    end do
    IP = 0
    WW = (0.0d0, 0.0d0)
    call ZLAHEF_ROOK(uplo, n, nb, kb2, C, n, IP, WW, n, info2)
    do jj = 1, n
      do ii = 1, n
        C_r(2*((jj-1)*n+ii)-1) = dble(C(ii,jj))
        C_r(2*((jj-1)*n+ii)) = dimag(C(ii,jj))
      end do
    end do
    call begin_test(name)
    call print_int('n', n)
    call print_int('nb', nb)
    call print_int('kb', kb2)
    call print_int('info', info2)
    call print_array('A', C_r, 2*n*n)
    call print_int_array('ipiv', IP, n)
    call end_test()
    deallocate(C, WW, C_r, IP)
  end subroutine

end program
