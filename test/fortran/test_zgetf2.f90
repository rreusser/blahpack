program test_zgetf2
  use test_utils
  implicit none
  double precision :: a_r(200)
  complex*16 :: a(100)
  equivalence (a, a_r)
  integer :: ipiv(10), info

  ! Test 1: 3x3 non-singular complex matrix
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 1.0d0); a(2) = (4.0d0, 2.0d0); a(3) = (8.0d0, 3.0d0)
  a(4) = (1.0d0, 0.5d0); a(5) = (3.0d0, 1.0d0); a(6) = (7.0d0, 2.0d0)
  a(7) = (1.0d0, 0.1d0); a(8) = (3.0d0, 0.5d0); a(9) = (9.0d0, 1.0d0)
  ipiv = 0
  call zgetf2(3, 3, a, 3, ipiv, info)
  call begin_test('3x3')
  call print_array('a', a_r, 18)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 2: 4x4 well-conditioned complex matrix
  a = (0.0d0, 0.0d0)
  a(1) = (10.0d0, 1.0d0); a(2) = (1.0d0, 2.0d0); a(3) = (2.0d0, -1.0d0); a(4) = (3.0d0, 0.5d0)
  a(5) = (1.0d0, -1.0d0); a(6) = (12.0d0, 2.0d0); a(7) = (1.0d0, 3.0d0); a(8) = (2.0d0, -0.5d0)
  a(9) = (2.0d0, 0.5d0); a(10) = (3.0d0, -1.0d0); a(11) = (15.0d0, 1.0d0); a(12) = (1.0d0, 2.0d0)
  a(13) = (1.0d0, 1.0d0); a(14) = (2.0d0, 0.5d0); a(15) = (3.0d0, -2.0d0); a(16) = (20.0d0, 3.0d0)
  ipiv = 0
  call zgetf2(4, 4, a, 4, ipiv, info)
  call begin_test('4x4')
  call print_array('a', a_r, 32)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 3: 4x3 tall matrix (M > N)
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 1.0d0); a(2) = (0.0d0, 0.5d0); a(3) = (1.0d0, 0.2d0); a(4) = (0.0d0, 0.1d0)
  a(5) = (1.0d0, 0.3d0); a(6) = (3.0d0, 1.0d0); a(7) = (0.0d0, 0.4d0); a(8) = (1.0d0, 0.5d0)
  a(9) = (0.0d0, 0.1d0); a(10) = (1.0d0, 0.6d0); a(11) = (4.0d0, 2.0d0); a(12) = (2.0d0, 1.0d0)
  ipiv = 0
  call zgetf2(4, 3, a, 4, ipiv, info)
  call begin_test('4x3_tall')
  call print_array('a', a_r, 24)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 4: 3x4 wide matrix (N > M)
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 0.5d0); a(2) = (3.0d0, 1.0d0); a(3) = (2.0d0, 0.3d0)
  a(4) = (4.0d0, 2.0d0); a(5) = (1.0d0, 0.1d0); a(6) = (5.0d0, 1.5d0)
  a(7) = (2.0d0, 1.0d0); a(8) = (6.0d0, 3.0d0); a(9) = (3.0d0, 0.2d0)
  a(10) = (1.0d0, 0.0d0); a(11) = (2.0d0, 1.0d0); a(12) = (0.0d0, 0.5d0)
  ipiv = 0
  call zgetf2(3, 4, a, 3, ipiv, info)
  call begin_test('3x4_wide')
  call print_array('a', a_r, 24)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 5: singular matrix (INFO > 0)
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 0.0d0); a(2) = (0.0d0, 0.0d0); a(3) = (0.0d0, 0.0d0)
  a(4) = (0.0d0, 0.0d0); a(5) = (0.0d0, 0.0d0); a(6) = (0.0d0, 0.0d0)
  a(7) = (0.0d0, 0.0d0); a(8) = (0.0d0, 0.0d0); a(9) = (1.0d0, 0.0d0)
  ipiv = 0
  call zgetf2(3, 3, a, 3, ipiv, info)
  call begin_test('singular')
  call print_array('a', a_r, 18)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 6: N=0 quick return
  call zgetf2(3, 0, a, 3, ipiv, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call end_test()

  ! Test 7: M=0 quick return
  call zgetf2(0, 3, a, 1, ipiv, info)
  call begin_test('m_zero')
  call print_int('info', info)
  call end_test()

  ! Test 8: 1x1
  a(1) = (5.0d0, 3.0d0)
  ipiv = 0
  call zgetf2(1, 1, a, 1, ipiv, info)
  call begin_test('1x1')
  call print_array('a', a_r, 2)
  call print_int_array('ipiv', ipiv, 1)
  call print_int('info', info)
  call end_test()

  ! Test 9: signed zero through ZGERU with alpha = -ONE (ticket 0147):
  ! L(2,1) = 0 and A(2,2) = (-0, -0), so the update's zero product keeps
  ! the sign of -ONE's imaginary part, which is -0.
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 0.0d0); a(2) = (0.0d0, 0.0d0)
  a(3) = (1.0d0, 0.0d0); a(4) = dcmplx( -0.0d0, -0.0d0 )
  ipiv = 0
  call zgetf2(2, 2, a, 2, ipiv, info)
  call begin_test('negcone_signed_zero')
  call print_array('a', a_r, 8)
  call print_int_array('ipiv', ipiv, 2)
  call print_int('info', info)
  call end_test()

end program
