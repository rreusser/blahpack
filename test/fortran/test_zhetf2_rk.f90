program test_zhetf2_rk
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

  complex*16 :: A4(4,4), A5(5,5), A3(3,3), A1(1,1)
  complex*16 :: E4(4), E5(5), E3(3), E1(1)
  double precision :: A4_r(32), A5_r(50), A3_r(18), A1_r(2)
  double precision :: E4_r(8), E5_r(10), E3_r(6), E1_r(2)
  equivalence (A4, A4_r)
  equivalence (A5, A5_r)
  equivalence (A3, A3_r)
  equivalence (A1, A1_r)
  equivalence (E4, E4_r)
  equivalence (E5, E5_r)
  equivalence (E3, E3_r)
  equivalence (E1, E1_r)
  integer :: ipiv4(4), ipiv5(5), ipiv3(3), ipiv1(1), info

  ! Test 1: Upper 4x4 Hermitian (diagonal real)
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.0d0)
  A4(1,2) = (1.0d0, 2.0d0)
  A4(2,2) = (5.0d0, 0.0d0)
  A4(1,3) = (3.0d0, -1.0d0)
  A4(2,3) = (2.0d0, 1.0d0)
  A4(3,3) = (7.0d0, 0.0d0)
  A4(1,4) = (0.5d0, 0.5d0)
  A4(2,4) = (1.0d0, -2.0d0)
  A4(3,4) = (3.0d0, 0.0d0)
  A4(4,4) = (6.0d0, 0.0d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zhetf2_rk('U', 4, A4, 4, E4, ipiv4, info)
  call begin_test('upper_4x4')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 2: Lower 4x4 Hermitian (mirror of test 1, conjugate)
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.0d0)
  A4(2,1) = (1.0d0, -2.0d0)
  A4(2,2) = (5.0d0, 0.0d0)
  A4(3,1) = (3.0d0, 1.0d0)
  A4(3,2) = (2.0d0, -1.0d0)
  A4(3,3) = (7.0d0, 0.0d0)
  A4(4,1) = (0.5d0, -0.5d0)
  A4(4,2) = (1.0d0, 2.0d0)
  A4(4,3) = (3.0d0, 0.0d0)
  A4(4,4) = (6.0d0, 0.0d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zhetf2_rk('L', 4, A4, 4, E4, ipiv4, info)
  call begin_test('lower_4x4')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 3: Indefinite upper 4x4 (zero diagonal forces 2x2 pivots)
  A4 = (0.0d0, 0.0d0)
  A4(1,2) = (1.0d0, 1.0d0)
  A4(1,3) = (2.0d0, -1.0d0)
  A4(2,3) = (4.0d0, 2.0d0)
  A4(1,4) = (3.0d0, 0.5d0)
  A4(2,4) = (5.0d0, -1.0d0)
  A4(3,4) = (6.0d0, 1.5d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zhetf2_rk('U', 4, A4, 4, E4, ipiv4, info)
  call begin_test('indef_upper_4x4')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 4: Indefinite lower 4x4
  A4 = (0.0d0, 0.0d0)
  A4(2,1) = (1.0d0, -1.0d0)
  A4(3,1) = (2.0d0, 1.0d0)
  A4(3,2) = (4.0d0, -2.0d0)
  A4(4,1) = (3.0d0, -0.5d0)
  A4(4,2) = (5.0d0, 1.0d0)
  A4(4,3) = (6.0d0, -1.5d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zhetf2_rk('L', 4, A4, 4, E4, ipiv4, info)
  call begin_test('indef_lower_4x4')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 5: N=1
  A1(1,1) = (5.0d0, 0.0d0)
  E1 = (0.0d0, 0.0d0); ipiv1 = 0
  call zhetf2_rk('L', 1, A1, 1, E1, ipiv1, info)
  call begin_test('n1_lower')
  call print_array('a', A1_r, 2)
  call print_array('e', E1_r, 2)
  call print_int_array('ipiv', ipiv1, 1)
  call print_int('info', info)
  call end_test()

  ! Test 6: Singular (zero column) lower
  A3 = (0.0d0, 0.0d0)
  A3(1,1) = (1.0d0, 0.0d0)
  A3(3,3) = (2.0d0, 0.0d0)
  E3 = (0.0d0, 0.0d0); ipiv3 = 0
  call zhetf2_rk('L', 3, A3, 3, E3, ipiv3, info)
  call begin_test('singular_lower')
  call print_array('a', A3_r, 18)
  call print_array('e', E3_r, 6)
  call print_int_array('ipiv', ipiv3, 3)
  call print_int('info', info)
  call end_test()

  ! Test 7: Upper 5x5 with rook-cycle forcing pivots
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.03d0, 0.0d0)
  A5(1,2) = (0.06d0, 0.01d0); A5(2,2) = (3.0d0, 0.0d0)
  A5(1,3) = (0.05d0, -0.01d0); A5(2,3) = (0.1d0, 0.02d0); A5(3,3) = (2.0d0, 0.0d0)
  A5(1,4) = (200.0d0, 1.0d0); A5(2,4) = (0.2d0, -0.1d0); A5(3,4) = (0.4d0, 0.2d0); A5(4,4) = (0.02d0, 0.0d0)
  A5(1,5) = (100.0d0, -2.0d0); A5(2,5) = (0.3d0, 0.1d0); A5(3,5) = (0.5d0, -0.2d0); A5(4,5) = (100.0d0, 1.0d0); A5(5,5) = (0.01d0, 0.0d0)
  E5 = (0.0d0, 0.0d0); ipiv5 = 0
  call zhetf2_rk('U', 5, A5, 5, E5, ipiv5, info)
  call begin_test('rook_upper_5x5')
  call print_array('a', A5_r, 50)
  call print_array('e', E5_r, 10)
  call print_int_array('ipiv', ipiv5, 5)
  call print_int('info', info)
  call end_test()

  ! Test 8: Lower 5x5 mirror of test 7
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.01d0, 0.0d0); A5(2,1) = (0.3d0, -0.1d0); A5(3,1) = (0.5d0, 0.2d0); A5(4,1) = (100.0d0, -1.0d0); A5(5,1) = (100.0d0, 2.0d0)
  A5(2,2) = (0.02d0, 0.0d0); A5(3,2) = (0.4d0, -0.2d0); A5(4,2) = (0.2d0, 0.1d0); A5(5,2) = (200.0d0, -1.0d0)
  A5(3,3) = (2.0d0, 0.0d0); A5(4,3) = (0.1d0, -0.02d0); A5(5,3) = (0.05d0, 0.01d0)
  A5(4,4) = (3.0d0, 0.0d0); A5(5,4) = (0.06d0, -0.01d0)
  A5(5,5) = (0.03d0, 0.0d0)
  E5 = (0.0d0, 0.0d0); ipiv5 = 0
  call zhetf2_rk('L', 5, A5, 5, E5, ipiv5, info)
  call begin_test('rook_lower_5x5')
  call print_array('a', A5_r, 50)
  call print_array('e', E5_r, 10)
  call print_int_array('ipiv', ipiv5, 5)
  call print_int('info', info)
  call end_test()

  ! Test 9: Singular upper (info > 0)
  A3 = (0.0d0, 0.0d0)
  A3(1,1) = (1.0d0, 0.0d0)
  A3(3,3) = (2.0d0, 0.0d0)
  E3 = (0.0d0, 0.0d0); ipiv3 = 0
  call zhetf2_rk('U', 3, A3, 3, E3, ipiv3, info)
  call begin_test('singular_upper')
  call print_array('a', A3_r, 18)
  call print_array('e', E3_r, 6)
  call print_int_array('ipiv', ipiv3, 3)
  call print_int('info', info)
  call end_test()

  ! Test 10: 5x5 well-conditioned indefinite upper to exercise 2x2 update loop
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.1d0, 0.0d0)
  A5(1,2) = (2.0d0, 1.0d0); A5(2,2) = (0.1d0, 0.0d0)
  A5(1,3) = (3.0d0, -1.0d0); A5(2,3) = (4.0d0, 1.0d0); A5(3,3) = (0.1d0, 0.0d0)
  A5(1,4) = (5.0d0, 2.0d0); A5(2,4) = (6.0d0, -1.0d0); A5(3,4) = (7.0d0, 1.5d0); A5(4,4) = (0.1d0, 0.0d0)
  A5(1,5) = (8.0d0, -0.5d0); A5(2,5) = (9.0d0, 0.5d0); A5(3,5) = (10.0d0, -1.5d0); A5(4,5) = (11.0d0, 2.0d0); A5(5,5) = (0.1d0, 0.0d0)
  E5 = (0.0d0, 0.0d0); ipiv5 = 0
  call zhetf2_rk('U', 5, A5, 5, E5, ipiv5, info)
  call begin_test('indef_big_upper')
  call print_array('a', A5_r, 50)
  call print_array('e', E5_r, 10)
  call print_int_array('ipiv', ipiv5, 5)
  call print_int('info', info)
  call end_test()

  ! Test 11: lower mirror
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.1d0, 0.0d0); A5(2,1) = (2.0d0, -1.0d0); A5(3,1) = (3.0d0, 1.0d0); A5(4,1) = (5.0d0, -2.0d0); A5(5,1) = (8.0d0, 0.5d0)
  A5(2,2) = (0.1d0, 0.0d0); A5(3,2) = (4.0d0, -1.0d0); A5(4,2) = (6.0d0, 1.0d0); A5(5,2) = (9.0d0, -0.5d0)
  A5(3,3) = (0.1d0, 0.0d0); A5(4,3) = (7.0d0, -1.5d0); A5(5,3) = (10.0d0, 1.5d0)
  A5(4,4) = (0.1d0, 0.0d0); A5(5,4) = (11.0d0, -2.0d0)
  A5(5,5) = (0.1d0, 0.0d0)
  E5 = (0.0d0, 0.0d0); ipiv5 = 0
  call zhetf2_rk('L', 5, A5, 5, E5, ipiv5, info)
  call begin_test('indef_big_lower')
  call print_array('a', A5_r, 50)
  call print_array('e', E5_r, 10)
  call print_int_array('ipiv', ipiv5, 5)
  call print_int('info', info)
  call end_test()

  ! Test: Upper 3x3, a 2x2 pivot whose D is DLAPY2 of A(2,3) = (1, -1.5),
  ! which differs in the last bit from its modulus (ticket 0150)
  A3 = (0.0d0, 0.0d0)
  A3(1,1) = (9.0d0, 0.0d0)
  A3(2,2) = (0.1d0, 0.0d0)
  A3(3,3) = (0.2d0, 0.0d0)
  A3(1,2) = (1.0d0, 0.5d0)
  A3(1,3) = (0.5d0, -1.0d0)
  A3(2,3) = (1.0d0, -1.5d0)
  E3 = (0.0d0, 0.0d0); ipiv3 = 0
  call zhetf2_rk('U', 3, A3, 3, E3, ipiv3, info)
  call begin_test('dlapy2_upper_3x3')
  call print_array('a', A3_r, 18)
  call print_array('e', E3_r, 6)
  call print_int_array('ipiv', ipiv3, 3)
  call print_int('info', info)
  call end_test()

  ! Test: Lower 3x3, a 2x2 pivot whose D is DLAPY2 of A(2,1) = (1, -1.5),
  ! which differs in the last bit from its modulus (ticket 0150)
  A3 = (0.0d0, 0.0d0)
  A3(1,1) = (0.1d0, 0.0d0)
  A3(2,2) = (0.2d0, 0.0d0)
  A3(3,3) = (9.0d0, 0.0d0)
  A3(2,1) = (1.0d0, -1.5d0)
  A3(3,1) = (1.0d0, 0.5d0)
  A3(3,2) = (0.5d0, -1.0d0)
  E3 = (0.0d0, 0.0d0); ipiv3 = 0
  call zhetf2_rk('L', 3, A3, 3, E3, ipiv3, info)
  call begin_test('dlapy2_lower_3x3')
  call print_array('a', A3_r, 18)
  call print_array('e', E3_r, 6)
  call print_int_array('ipiv', ipiv3, 3)
  call print_int('info', info)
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
  call zhetf2_rk('U', 4, sza4, 4, sze4, szip4, szinfo)
  call begin_test('zhetf2_rk_signed_zeros_upper')
  call print_bits('a', sza4_r, 32)
  call print_bits('e', sze4_r, 8)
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
  call zhetf2_rk('L', 4, sza4, 4, sze4, szip4, szinfo)
  call begin_test('zhetf2_rk_signed_zeros_lower')
  call print_bits('a', sza4_r, 32)
  call print_bits('e', sze4_r, 8)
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
  call zhetf2_rk('U', 2, sza2, 2, sze2, szip2, szinfo)
  call begin_test('zhetf2_rk_signed_zeros_tiny_upper')
  call print_bits('a', sza2_r, 8)
  call print_bits('e', sze2_r, 4)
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
  call zhetf2_rk('L', 2, sza2, 2, sze2, szip2, szinfo)
  call begin_test('zhetf2_rk_signed_zeros_tiny_lower')
  call print_bits('a', sza2_r, 8)
  call print_bits('e', sze2_r, 4)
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

end program test_zhetf2_rk
