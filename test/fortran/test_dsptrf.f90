program test_dsptrf
  use test_utils
  implicit none
  double precision :: ap(100)
  integer :: ipiv(10), info

  ! Test 1: 3x3 symmetric positive definite, UPLO='U'
  ! A = [ 4  2  1;
  !       2  5  3;
  !       1  3  6 ]
  ! Upper packed (column-major): A(1,1), A(1,2), A(2,2), A(1,3), A(2,3), A(3,3)
  ap = 0.0d0
  ap(1) = 4.0d0  ! A(1,1)
  ap(2) = 2.0d0  ! A(1,2)
  ap(3) = 5.0d0  ! A(2,2)
  ap(4) = 1.0d0  ! A(1,3)
  ap(5) = 3.0d0  ! A(2,3)
  ap(6) = 6.0d0  ! A(3,3)
  ipiv = 0
  call dsptrf('U', 3, ap, ipiv, info)
  call begin_test('3x3_upper_spd')
  call print_array('ap', ap, 6)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 2: 3x3 symmetric positive definite, UPLO='L'
  ! Same matrix A, lower packed: A(1,1), A(2,1), A(3,1), A(2,2), A(3,2), A(3,3)
  ap = 0.0d0
  ap(1) = 4.0d0  ! A(1,1)
  ap(2) = 2.0d0  ! A(2,1)
  ap(3) = 1.0d0  ! A(3,1)
  ap(4) = 5.0d0  ! A(2,2)
  ap(5) = 3.0d0  ! A(3,2)
  ap(6) = 6.0d0  ! A(3,3)
  ipiv = 0
  call dsptrf('L', 3, ap, ipiv, info)
  call begin_test('3x3_lower_spd')
  call print_array('ap', ap, 6)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 3: 4x4 symmetric indefinite (forces 2x2 pivots), UPLO='U'
  ! A = [ 0  1  2  3;
  !       1  0  4  5;
  !       2  4  0  6;
  !       3  5  6  0 ]
  ! Upper packed: A(1,1), A(1,2), A(2,2), A(1,3), A(2,3), A(3,3), A(1,4), A(2,4), A(3,4), A(4,4)
  ap = 0.0d0
  ap(1) = 0.0d0   ! A(1,1)
  ap(2) = 1.0d0   ! A(1,2)
  ap(3) = 0.0d0   ! A(2,2)
  ap(4) = 2.0d0   ! A(1,3)
  ap(5) = 4.0d0   ! A(2,3)
  ap(6) = 0.0d0   ! A(3,3)
  ap(7) = 3.0d0   ! A(1,4)
  ap(8) = 5.0d0   ! A(2,4)
  ap(9) = 6.0d0   ! A(3,4)
  ap(10) = 0.0d0  ! A(4,4)
  ipiv = 0
  call dsptrf('U', 4, ap, ipiv, info)
  call begin_test('4x4_indef_upper')
  call print_array('ap', ap, 10)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 4: 4x4 symmetric indefinite, UPLO='L'
  ! Same matrix, lower packed: A(1,1), A(2,1), A(3,1), A(4,1), A(2,2), A(3,2), A(4,2), A(3,3), A(4,3), A(4,4)
  ap = 0.0d0
  ap(1) = 0.0d0   ! A(1,1)
  ap(2) = 1.0d0   ! A(2,1)
  ap(3) = 2.0d0   ! A(3,1)
  ap(4) = 3.0d0   ! A(4,1)
  ap(5) = 0.0d0   ! A(2,2)
  ap(6) = 4.0d0   ! A(3,2)
  ap(7) = 5.0d0   ! A(4,2)
  ap(8) = 0.0d0   ! A(3,3)
  ap(9) = 6.0d0   ! A(4,3)
  ap(10) = 0.0d0  ! A(4,4)
  ipiv = 0
  call dsptrf('L', 4, ap, ipiv, info)
  call begin_test('4x4_indef_lower')
  call print_array('ap', ap, 10)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 5: N=0 quick return
  ipiv = 0
  call dsptrf('L', 0, ap, ipiv, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call end_test()

  ! Test 6: N=1
  ap(1) = 5.0d0
  ipiv = 0
  call dsptrf('L', 1, ap, ipiv, info)
  call begin_test('n_one')
  call print_array('ap', ap, 1)
  call print_int_array('ipiv', ipiv, 1)
  call print_int('info', info)
  call end_test()

  ! Test 7: singular matrix INFO>0
  ap(1) = 0.0d0
  ap(2) = 0.0d0
  ap(3) = 0.0d0
  ipiv = 0
  call dsptrf('L', 2, ap, ipiv, info)
  call begin_test('singular')
  call print_array('ap', ap, 3)
  call print_int_array('ipiv', ipiv, 2)
  call print_int('info', info)
  call end_test()

  ! Test 8: 4x4 tridiagonal, UPLO='L' (1x1 pivots expected)
  ! A = [ 2 -1  0  0;
  !      -1  2 -1  0;
  !       0 -1  2 -1;
  !       0  0 -1  2 ]
  ! Lower packed: A(1,1), A(2,1), A(3,1), A(4,1), A(2,2), A(3,2), A(4,2), A(3,3), A(4,3), A(4,4)
  ap = 0.0d0
  ap(1) = 2.0d0    ! A(1,1)
  ap(2) = -1.0d0   ! A(2,1)
  ap(3) = 0.0d0    ! A(3,1)
  ap(4) = 0.0d0    ! A(4,1)
  ap(5) = 2.0d0    ! A(2,2)
  ap(6) = -1.0d0   ! A(3,2)
  ap(7) = 0.0d0    ! A(4,2)
  ap(8) = 2.0d0    ! A(3,3)
  ap(9) = -1.0d0   ! A(4,3)
  ap(10) = 2.0d0   ! A(4,4)
  ipiv = 0
  call dsptrf('L', 4, ap, ipiv, info)
  call begin_test('4x4_tridiag_lower')
  call print_array('ap', ap, 10)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 9: 4x4 tridiagonal, UPLO='U'
  ! Same matrix, upper packed: A(1,1), A(1,2), A(2,2), A(1,3), A(2,3), A(3,3), A(1,4), A(2,4), A(3,4), A(4,4)
  ap = 0.0d0
  ap(1) = 2.0d0    ! A(1,1)
  ap(2) = -1.0d0   ! A(1,2)
  ap(3) = 2.0d0    ! A(2,2)
  ap(4) = 0.0d0    ! A(1,3)
  ap(5) = -1.0d0   ! A(2,3)
  ap(6) = 2.0d0    ! A(3,3)
  ap(7) = 0.0d0    ! A(1,4)
  ap(8) = 0.0d0    ! A(2,4)
  ap(9) = -1.0d0   ! A(3,4)
  ap(10) = 2.0d0   ! A(4,4)
  ipiv = 0
  call dsptrf('U', 4, ap, ipiv, info)
  call begin_test('4x4_tridiag_upper')
  call print_array('ap', ap, 10)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 10: N=1 singular
  ap(1) = 0.0d0
  ipiv = 0
  call dsptrf('U', 1, ap, ipiv, info)
  call begin_test('n_one_singular')
  call print_array('ap', ap, 1)
  call print_int_array('ipiv', ipiv, 1)
  call print_int('info', info)
  call end_test()

  ! 6x6_rank2_upper: 6x6 indefinite, non-dyadic values, small diagonal: 2x2 pivots
  ! drive the rank-2 update A(i,j) = (A(i,j) - A(i,k)*WK) - A(i,k-1)*WKM1
  ap = 0.0d0
  ap(1) = -0.0049985912535333030d0
  ap(2) = -0.48958330966512831d0
  ap(3) = 0.0010089579951059813d0
  ap(4) = -0.90390121389827749d0
  ap(5) = 0.33229801165047029d0
  ap(6) = 0.0044126535390562631d0
  ap(7) = 1.2831714398847762d0
  ap(8) = -1.0376098565699579d0
  ap(9) = -1.0088593712816292d0
  ap(10) = 0.0032447212693489727d0
  ap(11) = 1.4912383608246400d0
  ap(12) = -0.55686962027422604d0
  ap(13) = 1.6922920510835444d0
  ap(14) = 0.45250256112893233d0
  ap(15) = 0.0046230943080145370d0
  ap(16) = 0.12803287612182709d0
  ap(17) = -1.5514510204556635d0
  ap(18) = -1.3373007983375811d0
  ap(19) = 1.4854823402760002d0
  ap(20) = -1.0983069812638253d0
  ap(21) = 0.00014747540240524161d0
  ipiv = 0
  call dsptrf('U', 6, ap, ipiv, info)
  call begin_test('6x6_rank2_upper')
  call print_array('ap', ap, 21)
  call print_int_array('ipiv', ipiv, 6)
  call print_int('info', info)
  call end_test()

  ! 6x6_rank2_lower: 6x6 indefinite, non-dyadic values, small diagonal: 2x2 pivots
  ! drive the rank-2 update A(i,j) = (A(i,j) - A(i,k)*WK) - A(i,k+1)*WKP1
  ap = 0.0d0
  ap(1) = -0.0049985912535333030d0
  ap(2) = -0.48958330966512831d0
  ap(3) = -0.90390121389827749d0
  ap(4) = 1.2831714398847762d0
  ap(5) = 1.4912383608246400d0
  ap(6) = 0.12803287612182709d0
  ap(7) = 0.0010089579951059813d0
  ap(8) = 0.33229801165047029d0
  ap(9) = -1.0376098565699579d0
  ap(10) = -0.55686962027422604d0
  ap(11) = -1.5514510204556635d0
  ap(12) = 0.0044126535390562631d0
  ap(13) = -1.0088593712816292d0
  ap(14) = 1.6922920510835444d0
  ap(15) = -1.3373007983375811d0
  ap(16) = 0.0032447212693489727d0
  ap(17) = 0.45250256112893233d0
  ap(18) = 1.4854823402760002d0
  ap(19) = 0.0046230943080145370d0
  ap(20) = -1.0983069812638253d0
  ap(21) = 0.00014747540240524161d0
  ipiv = 0
  call dsptrf('L', 6, ap, ipiv, info)
  call begin_test('6x6_rank2_lower')
  call print_array('ap', ap, 21)
  call print_int_array('ipiv', ipiv, 6)
  call print_int('info', info)
  call end_test()

  ! Pivot decided by the off-column part of ROWMAX: at the first step the
  ! largest entry of row IMAX lies outside the column being eliminated
  ! (A(2,3) = 10 for UPLO='U', A(3,2) = 10 for UPLO='L'), so ROWMAX = 10
  ! selects a 2x2 pivot, where the in-column part alone (ROWMAX = 1) would
  ! select a 1x1 pivot. UPLO='L' is the same matrix with rows and columns
  ! reversed.
  ! A = [ 2    0.5  0.2  0.3;
  !       0.5  3    10   0.4;
  !       0.2  10   1    1;
  !       0.3  0.4  1    0.01 ]
  ap = 0.0d0
  ap(1) = 2.0d0; ap(2) = 0.5d0; ap(3) = 3.0d0; ap(4) = 0.2d0
  ap(5) = 10.0d0; ap(6) = 1.0d0; ap(7) = 0.3d0; ap(8) = 0.4d0
  ap(9) = 1.0d0; ap(10) = 0.01d0
  ipiv = 0
  call dsptrf('U', 4, ap, ipiv, info)
  call begin_test('4x4_offcol_rowmax_upper')
  call print_array('ap', ap, 10)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ap = 0.0d0
  ap(1) = 0.01d0; ap(2) = 1.0d0; ap(3) = 0.4d0; ap(4) = 0.3d0
  ap(5) = 1.0d0; ap(6) = 10.0d0; ap(7) = 0.2d0; ap(8) = 3.0d0
  ap(9) = 0.5d0; ap(10) = 2.0d0
  ipiv = 0
  call dsptrf('L', 4, ap, ipiv, info)
  call begin_test('4x4_offcol_rowmax_lower')
  call print_array('ap', ap, 10)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

end program
