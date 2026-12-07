program test_zhetf2_rook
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

  integer, parameter :: NMAX = 6
  complex*16 :: A(NMAX, NMAX)
  double precision :: A_r(2*NMAX*NMAX)
  equivalence (A, A_r)
  integer :: IPIV(NMAX), INFO, n

  ! Test 1: Upper, 4x4 Hermitian
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 0.0d0)
  A(1,2) = (1.0d0, 2.0d0)
  A(1,3) = (3.0d0, -1.0d0)
  A(1,4) = (0.5d0, 0.5d0)
  A(2,2) = (5.0d0, 0.0d0)
  A(2,3) = (2.0d0, 1.0d0)
  A(2,4) = (1.0d0, -2.0d0)
  A(3,3) = (7.0d0, 0.0d0)
  A(3,4) = (3.0d0, 0.0d0)
  A(4,4) = (6.0d0, 0.0d0)
  call ZHETF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('upper_4x4')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 2: Lower, 4x4 Hermitian
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 0.0d0)
  A(2,1) = (1.0d0, -2.0d0)
  A(2,2) = (5.0d0, 0.0d0)
  A(3,1) = (3.0d0, 1.0d0)
  A(3,2) = (2.0d0, -1.0d0)
  A(3,3) = (7.0d0, 0.0d0)
  A(4,1) = (0.5d0, -0.5d0)
  A(4,2) = (1.0d0, 2.0d0)
  A(4,3) = (3.0d0, 0.0d0)
  A(4,4) = (6.0d0, 0.0d0)
  call ZHETF2_ROOK('L', n, A, NMAX, IPIV, INFO)
  call begin_test('lower_4x4')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 3: N=0
  call ZHETF2_ROOK('U', 0, A, NMAX, IPIV, INFO)
  call begin_test('n0')
  call print_int('info', INFO)
  call end_test()

  ! Test 4: N=1
  n = 1
  A(1,1) = (3.0d0, 0.0d0)
  call ZHETF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('n1')
  call print_int('info', INFO)
  call print_int_array('ipiv', IPIV, n)
  call print_array('A', A_r, 2)
  call end_test()

  ! Test 5: Singular upper (zero on diagonal)
  n = 3
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.0d0, 0.0d0)
  A(1,2) = (1.0d0, 1.0d0)
  A(1,3) = (2.0d0, 0.0d0)
  A(2,2) = (3.0d0, 0.0d0)
  A(2,3) = (1.0d0, 1.0d0)
  A(3,3) = (2.0d0, 0.0d0)
  call ZHETF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('singular_upper')
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 6: Lower, 6x6 — small diagonal forces 2x2 pivots
  n = 6
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.01d0, 0.0d0)
  A(2,1) = (5.0d0, -1.0d0)
  A(2,2) = (0.02d0, 0.0d0)
  A(3,1) = (1.0d0, 1.0d0)
  A(3,2) = (2.0d0, -1.0d0)
  A(3,3) = (8.0d0, 0.0d0)
  A(4,1) = (0.5d0, -0.5d0)
  A(4,2) = (1.0d0, 1.0d0)
  A(4,3) = (3.0d0, 0.0d0)
  A(4,4) = (7.0d0, 0.0d0)
  A(5,1) = (2.0d0, 0.0d0)
  A(5,2) = (1.5d0, -0.5d0)
  A(5,3) = (0.0d0, 2.0d0)
  A(5,4) = (1.0d0, 0.5d0)
  A(5,5) = (6.0d0, 0.0d0)
  A(6,1) = (1.0d0, -1.0d0)
  A(6,2) = (0.0d0, -3.0d0)
  A(6,3) = (1.0d0, 0.0d0)
  A(6,4) = (2.0d0, -2.0d0)
  A(6,5) = (0.5d0, 1.0d0)
  A(6,6) = (5.0d0, 0.0d0)
  call ZHETF2_ROOK('L', n, A, NMAX, IPIV, INFO)
  call begin_test('lower_6x6')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 7: Upper, 6x6 (same matrix, upper stored)
  n = 6
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.01d0, 0.0d0)
  A(1,2) = (5.0d0, 1.0d0)
  A(2,2) = (0.02d0, 0.0d0)
  A(1,3) = (1.0d0, -1.0d0)
  A(2,3) = (2.0d0, 1.0d0)
  A(3,3) = (8.0d0, 0.0d0)
  A(1,4) = (0.5d0, 0.5d0)
  A(2,4) = (1.0d0, -1.0d0)
  A(3,4) = (3.0d0, 0.0d0)
  A(4,4) = (7.0d0, 0.0d0)
  A(1,5) = (2.0d0, 0.0d0)
  A(2,5) = (1.5d0, 0.5d0)
  A(3,5) = (0.0d0, -2.0d0)
  A(4,5) = (1.0d0, -0.5d0)
  A(5,5) = (6.0d0, 0.0d0)
  A(1,6) = (1.0d0, 1.0d0)
  A(2,6) = (0.0d0, 3.0d0)
  A(3,6) = (1.0d0, 0.0d0)
  A(4,6) = (2.0d0, 2.0d0)
  A(5,6) = (0.5d0, -1.0d0)
  A(6,6) = (5.0d0, 0.0d0)
  call ZHETF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('upper_6x6')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test 8: Upper, 5x5: a 2x2 pivot at K = 5 (K > 2) with distinct diagonals 0.4, 0.7
  n = 5
  A = (0.0d0, 0.0d0)
  A(1,1) = (9.0d0, 0.0d0)
  A(2,2) = (8.0d0, 0.0d0)
  A(3,3) = (7.0d0, 0.0d0)
  A(4,4) = (0.4d0, 0.0d0)
  A(5,5) = (0.7d0, 0.0d0)
  A(1,2) = (1.0d0, 0.5d0)
  A(1,3) = (0.5d0, -1.0d0)
  A(2,3) = (2.0d0, 1.0d0)
  A(1,4) = (3.0d0, 1.0d0)
  A(2,4) = (1.0d0, -2.0d0)
  A(3,4) = (0.5d0, 0.5d0)
  A(1,5) = (0.5d0, 2.0d0)
  A(2,5) = (1.0d0, 1.0d0)
  A(3,5) = (2.0d0, -1.0d0)
  A(4,5) = (10.0d0, -5.0d0)
  call ZHETF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('upper_5x5_2x2')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test: Upper 3x3, a 2x2 pivot whose D is DLAPY2 of A(2,3) = (1, -1.5),
  ! which differs in the last bit from its modulus (ticket 0150)
  n = 3
  A = (0.0d0, 0.0d0)
  A(1,1) = (9.0d0, 0.0d0)
  A(2,2) = (0.1d0, 0.0d0)
  A(3,3) = (0.2d0, 0.0d0)
  A(1,2) = (1.0d0, 0.5d0)
  A(1,3) = (0.5d0, -1.0d0)
  A(2,3) = (1.0d0, -1.5d0)
  call ZHETF2_ROOK('U', n, A, NMAX, IPIV, INFO)
  call begin_test('dlapy2_upper_3x3')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()

  ! Test: Lower 3x3, a 2x2 pivot whose D is DLAPY2 of A(2,1) = (1, -1.5),
  ! which differs in the last bit from its modulus (ticket 0150)
  n = 3
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.1d0, 0.0d0)
  A(2,2) = (0.2d0, 0.0d0)
  A(3,3) = (9.0d0, 0.0d0)
  A(2,1) = (1.0d0, -1.5d0)
  A(3,1) = (1.0d0, 0.5d0)
  A(3,2) = (0.5d0, -1.0d0)
  call ZHETF2_ROOK('L', n, A, NMAX, IPIV, INFO)
  call begin_test('dlapy2_lower_3x3')
  call print_int('n', n)
  call print_int('info', INFO)
  call print_array('A', A_r, 2*NMAX*n)
  call print_int_array('ipiv', IPIV, n)
  call end_test()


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
  call zhetf2_rook('U', 4, sza4, 4, szip4, szinfo)
  call begin_test('zhetf2_rook_signed_zeros_upper')
  call print_bits('a', sza4_r, 32)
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
  call zhetf2_rook('L', 4, sza4, 4, szip4, szinfo)
  call begin_test('zhetf2_rook_signed_zeros_lower')
  call print_bits('a', sza4_r, 32)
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
  call zhetf2_rook('U', 2, sza2, 2, szip2, szinfo)
  call begin_test('zhetf2_rook_signed_zeros_tiny_upper')
  call print_bits('a', sza2_r, 8)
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
  call zhetf2_rook('L', 2, sza2, 2, szip2, szinfo)
  call begin_test('zhetf2_rook_signed_zeros_tiny_lower')
  call print_bits('a', sza2_r, 8)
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

end program
