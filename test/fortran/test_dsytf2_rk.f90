program test_dsytf2_rk
  use test_utils
  implicit none
  double precision :: a(100)
  double precision :: e(10)
  integer :: ipiv(10), info
  ! Battery (ticket 0110): every UPLO over input families that reach each
  ! pivot choice of the rook search.
  integer :: iseed, fam, ic, iu, ik, irep
  character :: cu
  integer, parameter :: ns(4) = (/ 3, 5, 8, 12 /)
  integer, parameter :: ldx(4) = (/ 0, 1, 0, 2 /)

  ! Test 1: 4x4 symmetric tridiagonal, UPLO='L'
  a = 0.0d0
  a(1) = 2.0d0; a(2) = -1.0d0; a(3) = 0.0d0; a(4) = 0.0d0
  a(5) = 0.0d0; a(6) = 2.0d0; a(7) = -1.0d0; a(8) = 0.0d0
  a(9) = 0.0d0; a(10) = 0.0d0; a(11) = 2.0d0; a(12) = -1.0d0
  a(13) = 0.0d0; a(14) = 0.0d0; a(15) = 0.0d0; a(16) = 2.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('L', 4, a, 4, e, ipiv, info)
  call begin_test('4x4_lower')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 2: 4x4 symmetric tridiagonal, UPLO='U'
  a = 0.0d0
  a(1) = 2.0d0; a(2) = 0.0d0; a(3) = 0.0d0; a(4) = 0.0d0
  a(5) = -1.0d0; a(6) = 2.0d0; a(7) = 0.0d0; a(8) = 0.0d0
  a(9) = 0.0d0; a(10) = -1.0d0; a(11) = 2.0d0; a(12) = 0.0d0
  a(13) = 0.0d0; a(14) = 0.0d0; a(15) = -1.0d0; a(16) = 2.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('U', 4, a, 4, e, ipiv, info)
  call begin_test('4x4_upper')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 3: 4x4 indefinite (zero diagonal -> forces 2x2 pivots), UPLO='L'
  a = 0.0d0
  a(1) = 0.0d0; a(2) = 1.0d0; a(3) = 2.0d0; a(4) = 3.0d0
  a(5) = 0.0d0; a(6) = 0.0d0; a(7) = 4.0d0; a(8) = 5.0d0
  a(9) = 0.0d0; a(10) = 0.0d0; a(11) = 0.0d0; a(12) = 6.0d0
  a(13) = 0.0d0; a(14) = 0.0d0; a(15) = 0.0d0; a(16) = 0.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('L', 4, a, 4, e, ipiv, info)
  call begin_test('4x4_indef_lower')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 4: 4x4 indefinite, UPLO='U'
  a = 0.0d0
  a(1) = 0.0d0; a(2) = 0.0d0; a(3) = 0.0d0; a(4) = 0.0d0
  a(5) = 1.0d0; a(6) = 0.0d0; a(7) = 0.0d0; a(8) = 0.0d0
  a(9) = 2.0d0; a(10) = 4.0d0; a(11) = 0.0d0; a(12) = 0.0d0
  a(13) = 3.0d0; a(14) = 5.0d0; a(15) = 6.0d0; a(16) = 0.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('U', 4, a, 4, e, ipiv, info)
  call begin_test('4x4_indef_upper')
  call print_array('a', a, 16)
  call print_array('e', e, 4)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 5: N=1, lower
  a = 0.0d0; a(1) = 5.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('L', 1, a, 1, e, ipiv, info)
  call begin_test('n1_lower')
  call print_array('a', a, 1)
  call print_array('e', e, 1)
  call print_int_array('ipiv', ipiv, 1)
  call print_int('info', info)
  call end_test()

  ! Test 6: 5x5 well-conditioned mixed signs, UPLO='L'
  a = 0.0d0
  ! Column 1
  a(1)=4.0d0;  a(2)=1.0d0;  a(3)=-2.0d0; a(4)=0.5d0; a(5)=1.5d0
  ! Column 2
  a(6)=0.0d0;  a(7)=-3.0d0; a(8)=1.0d0;  a(9)=2.0d0; a(10)=0.0d0
  ! Column 3
  a(11)=0.0d0; a(12)=0.0d0; a(13)=5.0d0; a(14)=-1.0d0; a(15)=0.5d0
  ! Column 4
  a(16)=0.0d0; a(17)=0.0d0; a(18)=0.0d0; a(19)=2.0d0; a(20)=1.0d0
  ! Column 5
  a(21)=0.0d0; a(22)=0.0d0; a(23)=0.0d0; a(24)=0.0d0; a(25)=-4.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('L', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_lower')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 7: 5x5 same matrix, UPLO='U'
  a = 0.0d0
  ! Upper triangle column-major: column j has entries i=1..j
  ! A(1,1)=4
  a(1) = 4.0d0
  ! A(1,2)=1, A(2,2)=-3
  a(6) = 1.0d0; a(7) = -3.0d0
  ! A(1,3)=-2, A(2,3)=1, A(3,3)=5
  a(11) = -2.0d0; a(12) = 1.0d0; a(13) = 5.0d0
  ! A(1,4)=0.5, A(2,4)=2, A(3,4)=-1, A(4,4)=2
  a(16) = 0.5d0; a(17) = 2.0d0; a(18) = -1.0d0; a(19) = 2.0d0
  ! A(1,5)=1.5, A(2,5)=0, A(3,5)=0.5, A(4,5)=1, A(5,5)=-4
  a(21) = 1.5d0; a(22) = 0.0d0; a(23) = 0.5d0; a(24) = 1.0d0; a(25) = -4.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('U', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_upper')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 8: 5x5 forcing non-trivial pivots, UPLO='L'
  ! Small diagonal with a large off-diagonal column
  ! This should trigger both 2x2 blocks and row swaps
  a = 0.0d0
  a(1)=0.1d0;  a(2)=10.0d0; a(3)=2.0d0;  a(4)=3.0d0;  a(5)=1.0d0
  a(6)=0.0d0;  a(7)=0.2d0;  a(8)=1.0d0;  a(9)=-2.0d0; a(10)=4.0d0
  a(11)=0.0d0; a(12)=0.0d0; a(13)=0.3d0; a(14)=5.0d0; a(15)=-1.0d0
  a(16)=0.0d0; a(17)=0.0d0; a(18)=0.0d0; a(19)=0.4d0; a(20)=6.0d0
  a(21)=0.0d0; a(22)=0.0d0; a(23)=0.0d0; a(24)=0.0d0; a(25)=0.5d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('L', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_pivots_lower')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 9: 5x5 small diagonal, UPLO='U'
  a = 0.0d0
  ! A(1,1)=0.1
  a(1) = 0.1d0
  ! col 2: A(1,2)=10, A(2,2)=0.2
  a(6) = 10.0d0; a(7) = 0.2d0
  ! col 3: A(1,3)=2, A(2,3)=1, A(3,3)=0.3
  a(11) = 2.0d0; a(12) = 1.0d0; a(13) = 0.3d0
  ! col 4: A(1,4)=3, A(2,4)=-2, A(3,4)=5, A(4,4)=0.4
  a(16) = 3.0d0; a(17) = -2.0d0; a(18) = 5.0d0; a(19) = 0.4d0
  ! col 5: A(1,5)=1, A(2,5)=4, A(3,5)=-1, A(4,5)=6, A(5,5)=0.5
  a(21) = 1.0d0; a(22) = 4.0d0; a(23) = -1.0d0; a(24) = 6.0d0; a(25) = 0.5d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('U', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_pivots_upper')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 10: singular (zero column) to trigger info > 0, UPLO='L'
  a = 0.0d0
  a(1)=1.0d0; a(2)=0.0d0; a(3)=0.0d0
  a(4)=0.0d0; a(5)=0.0d0; a(6)=0.0d0
  a(7)=0.0d0; a(8)=0.0d0; a(9)=2.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('L', 3, a, 3, e, ipiv, info)
  call begin_test('3x3_singular_lower')
  call print_array('a', a, 9)
  call print_array('e', e, 3)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 11: singular UPLO='U'
  a = 0.0d0
  a(1)=1.0d0
  a(4)=0.0d0; a(5)=0.0d0
  a(7)=0.0d0; a(8)=0.0d0; a(9)=2.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('U', 3, a, 3, e, ipiv, info)
  call begin_test('3x3_singular_upper')
  call print_array('a', a, 9)
  call print_array('e', e, 3)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 12: upper 1x1 pivot with actual swap.
  ! A(5,5) tiny, A(1,1) large, A(1,5) large forces kp=0 swap with kk=4
  a = 0.0d0
  a(1)=9.0d0
  a(6)=0.5d0; a(7)=8.0d0
  a(11)=0.1d0; a(12)=0.2d0; a(13)=7.0d0
  a(16)=0.3d0; a(17)=0.4d0; a(18)=0.6d0; a(19)=6.0d0
  a(21)=10.0d0; a(22)=0.7d0; a(23)=0.8d0; a(24)=0.9d0; a(25)=0.01d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('U', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_swap1x1_upper')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 13: lower version of the same
  a = 0.0d0
  a(1)=0.01d0; a(2)=0.7d0; a(3)=0.8d0; a(4)=0.9d0; a(5)=10.0d0
  a(6)=0.0d0; a(7)=6.0d0; a(8)=0.6d0; a(9)=0.4d0; a(10)=0.3d0
  a(11)=0.0d0; a(12)=0.0d0; a(13)=7.0d0; a(14)=0.2d0; a(15)=0.1d0
  a(16)=0.0d0; a(17)=0.0d0; a(18)=0.0d0; a(19)=8.0d0; a(20)=0.5d0
  a(21)=0.0d0; a(22)=0.0d0; a(23)=0.0d0; a(24)=0.0d0; a(25)=9.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('L', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_swap1x1_lower')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 14: upper 2x2 pivot with p != k swap (rook iteration cycles)
  ! A(4,4)=A(5,5)=0 (tiny), A(4,5) large, A(3,5) large, A(1,4) large, A(1,1) moderate
  a = 0.0d0
  a(1)=3.0d0
  a(6)=0.1d0; a(7)=2.5d0
  a(11)=0.2d0; a(12)=0.3d0; a(13)=2.0d0
  a(16)=20.0d0; a(17)=0.4d0; a(18)=0.5d0; a(19)=0.02d0
  a(21)=0.6d0; a(22)=0.7d0; a(23)=30.0d0; a(24)=25.0d0; a(25)=0.01d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('U', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_rook_upper')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 15: lower 2x2 pivot with p != k swap (rook iteration cycles)
  a = 0.0d0
  a(1)=0.01d0; a(2)=25.0d0; a(3)=30.0d0; a(4)=0.7d0; a(5)=0.6d0
  a(6)=0.0d0; a(7)=0.02d0; a(8)=0.5d0; a(9)=0.4d0; a(10)=20.0d0
  a(11)=0.0d0; a(12)=0.0d0; a(13)=2.0d0; a(14)=0.3d0; a(15)=0.2d0
  a(16)=0.0d0; a(17)=0.0d0; a(18)=0.0d0; a(19)=2.5d0; a(20)=0.1d0
  a(21)=0.0d0; a(22)=0.0d0; a(23)=0.0d0; a(24)=0.0d0; a(25)=3.0d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('L', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_rook_lower')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 16: lower rook cycle -> p != k first swap
  ! A(1,1)=tiny, A(2,1)=100 large, A(2,5)=200 larger, A(5,1)=100
  ! rook cycles: imax=2 -> case 4 -> imax=5 -> case 3 with p=2, k=1, p!=k
  a = 0.0d0
  a(1)=0.01d0; a(2)=100.0d0; a(3)=0.5d0; a(4)=0.3d0; a(5)=100.0d0
  a(6)=0.0d0;  a(7)=0.02d0;  a(8)=0.4d0; a(9)=0.2d0; a(10)=200.0d0
  a(11)=0.0d0; a(12)=0.0d0;  a(13)=2.0d0; a(14)=0.1d0; a(15)=0.05d0
  a(16)=0.0d0; a(17)=0.0d0;  a(18)=0.0d0; a(19)=3.0d0; a(20)=0.06d0
  a(21)=0.0d0; a(22)=0.0d0;  a(23)=0.0d0; a(24)=0.0d0; a(25)=0.03d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('L', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_rook_cycle_lower')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! Test 17: upper rook cycle -> p != k first swap (mirrored)
  a = 0.0d0
  ! Column 1: A(1,1) = 0.03
  a(1)=0.03d0
  ! Column 2: A(1,2)=0.06, A(2,2)=3
  a(6)=0.06d0; a(7)=3.0d0
  ! Column 3: A(1,3)=0.05, A(2,3)=0.1, A(3,3)=2
  a(11)=0.05d0; a(12)=0.1d0; a(13)=2.0d0
  ! Column 4: A(1,4)=200, A(2,4)=0.2, A(3,4)=0.4, A(4,4)=0.02
  a(16)=200.0d0; a(17)=0.2d0; a(18)=0.4d0; a(19)=0.02d0
  ! Column 5: A(1,5)=100, A(2,5)=0.3, A(3,5)=0.5, A(4,5)=100, A(5,5)=0.01
  a(21)=100.0d0; a(22)=0.3d0; a(23)=0.5d0; a(24)=100.0d0; a(25)=0.01d0
  ipiv = 0; e = 0.0d0
  call dsytf2_rk('U', 5, a, 5, e, ipiv, info)
  call begin_test('5x5_rook_cycle_upper')
  call print_array('a', a, 25)
  call print_array('e', e, 5)
  call print_int_array('ipiv', ipiv, 5)
  call print_int('info', info)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs; the unused
  ! triangle and the rows past N are 0 here and poisoned by the JS test.
  ! Families (entry): 1 diagonally dominant (1x1, no interchange); 2 zero
  ! diagonal (2x2 pivots); 3 tiny diagonal; 4 log-spread off-diagonals and
  ! small diagonal (the rook search loops); 5 one row/column of large
  ! entries (the pivot is the first, middle or last row/column); 6 one zero
  ! row/column (INFO > 0); 7 log-uniform over 1e-8..1e8; 8 small integers
  ! (exact ties in |a_ij|); 9 every entry below SFMIN (the divide branch);
  ! 10 log-uniform around SFMIN; 11 rank one from small integers (a zero
  ! trailing column after the first step).
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 11
    do iu = 1, 2
      cu = 'U'; if (iu == 2) cu = 'L'
      do ik = 1, 4
        irep = mod(ik - 1, 3) + 1
        call run_case(fam, irep, cu, ns(ik), ns(ik) + ldx(ik))
      end do
    end do
  end do
  call run_case(1, 1, 'U', 1, 1)
  call run_case(1, 1, 'L', 1, 2)
  call run_case(6, 1, 'U', 1, 1)
  call run_case(6, 1, 'L', 1, 1)
  call run_case(2, 1, 'U', 2, 3)
  call run_case(2, 1, 'L', 2, 2)

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant from the code. Tags give base.js line, occurrence, mutant.
  ! ALPHA = (1 + SQRT(17)) / 8 = 0.6403882032022076 makes the exact ties.
  call run_given('103-1-bnd', 'U', 2, (/ &
    0.5d0, -1.0d0, -1.0d0, -0.6403882032022076d0 /))
  call run_given('124-1-bnd', 'U', 4, (/ &
    0.0d0, 2.0d0, -1.0d0, 0.0d0, &
      2.0d0, 0.0d0, -2.0d0, -1.0d0, &
      -1.0d0, -2.0d0, 1.2807764064044151d0, 0.0d0, &
      0.0d0, -1.0d0, 0.0d0, 0.0d0 /))
  call run_given('131-1-bnd', 'U', 2, (/ &
    1.2807764064044151d0, 2.0d0, 2.0d0, 0.5d0 /))
  call run_given('142-1-del', 'U', 4, (/ &
    1.0d0, 3.0d0, 3.0d0, 1.0d0, &
      3.0d0, 1.0d0, 2.0d0, 1.0d0, &
      3.0d0, 2.0d0, 0.6403882032022076d0, -2.0d0, &
      1.0d0, 1.0d0, -2.0d0, 1.0d0 /))
  call run_given('277-1-bnd', 'L', 2, (/ &
    -1.2807764064044151d0, 2.0d0, 2.0d0, -1.2807764064044151d0 /))
  call run_given('294-1-bnd', 'L', 4, (/ &
    0.5d0, 1.0d0, 2.0d0, 2.0d0, &
      1.0d0, 1.2807764064044151d0, 3.0d0, 2.0d0, &
      2.0d0, 3.0d0, 0.5d0, 3.0d0, &
      2.0d0, 2.0d0, 3.0d0, -0.6403882032022076d0 /))
  call run_given('300-1-bnd', 'L', 2, (/ &
    0.0d0, 2.0d0, 2.0d0, -1.2807764064044151d0 /))
  call run_given('303-1-bnd', 'L', 4, (/ &
    0.0d0, 0.0d0, 2.0d0, 1.0d0, &
      0.0d0, 0.5d0, 1.0d0, 3.0d0, &
      2.0d0, 1.0d0, 0.0d0, 3.0d0, &
      1.0d0, 3.0d0, 3.0d0, 0.0d0 /))
  call run_given('309-1-del', 'L', 4, (/ &
    -0.6403882032022076d0, 1.0d0, -2.0d0, 2.0d0, &
      1.0d0, 0.0d0, -2.0d0, 3.0d0, &
      -2.0d0, -2.0d0, 0.6403882032022076d0, 3.0d0, &
      2.0d0, 3.0d0, 3.0d0, 0.0d0 /))

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  double precision function sgnrand(lo, hi)
    ! Random sign times 10**U(lo, hi).
    double precision, intent(in) :: lo, hi
    double precision :: ex
    ex = lo + (hi - lo) * urand()
    sgnrand = 10.0d0**ex
    if (urand() < 0.5d0) sgnrand = -sgnrand
  end function

  double precision function moder()
    moder = 2.0d0 * urand() - 1.0d0
  end function

  double precision function entry(f, isdiag, sp)
    ! sp: this entry is in the family's special row/column.
    integer, intent(in) :: f
    logical, intent(in) :: isdiag, sp
    entry = moder()
    select case (f)
    case (1)
      if (isdiag) entry = sign(13.0d0 + urand(), urand() - 0.5d0)
    case (2)
      if (isdiag) entry = 0.0d0
    case (3)
      if (isdiag) entry = 1.0d-3 * moder()
    case (4)
      if (isdiag) then
        entry = sgnrand(-3.0d0, -1.0d0)
      else
        entry = sgnrand(-3.0d0, 3.0d0)
      end if
    case (5)
      if (isdiag) then
        entry = 0.1d0 * moder()
        if (sp) entry = 0.01d0 * moder()
      else if (sp) then
        entry = sgnrand(2.0d0, 3.0d0)
      end if
    case (6)
      if (sp) entry = 0.0d0
    case (7)
      entry = sgnrand(-8.0d0, 8.0d0)
    case (8)
      entry = dble(nint(5.0d0 * urand() - 2.5d0))
      if (isdiag) entry = dble(nint(3.0d0 * urand() - 1.5d0))
    case (9)
      entry = sgnrand(-312.0d0, -308.0d0)
    case (10)
      entry = sgnrand(-312.0d0, -300.0d0)
    end select
  end function

  subroutine run_case(f, rep, cu, n, lda)
    integer, intent(in) :: f, rep, n, lda
    character, intent(in) :: cu
    double precision :: s(12, 12), v(12)
    integer :: i, j, jsp
    character(len=64) :: nm
    jsp = 1
    if (rep == 2) jsp = (n + 1) / 2
    if (rep == 3) jsp = n
    s = 0.0d0
    if (f == 11) then
      do i = 1, n
        v(i) = dble(nint(6.0d0 * urand() - 3.0d0))
      end do
      do j = 1, n
        do i = 1, n
          s(i, j) = v(i) * v(j)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          s(i, j) = entry(f, i == j, i == jsp .or. j == jsp)
          s(j, i) = s(i, j)
        end do
      end do
    end if
    write(nm, '(A,I0,A,I0,A,A)') '_f', f, 'r', rep, '_', cu
    call finish(nm, cu, n, lda, s)
  end subroutine

  subroutine print_vals(name, arr, n)
    ! print_array, with an infinity written as 1e999 (JSON.parse reads it
    ! back as Infinity) and a NaN as the string "NaN".
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    integer :: i
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do i = 1, n
      if (i > 1) write(*, '(A)', advance='no') ','
      if (arr(i) /= arr(i)) then
        write(*, '(A)', advance='no') '"NaN"'
      else if (arr(i) > huge(arr(i))) then
        write(*, '(A)', advance='no') '1e999'
      else if (arr(i) < -huge(arr(i))) then
        write(*, '(A)', advance='no') '-1e999'
      else
        write(*, '(ES25.17E3)', advance='no') arr(i)
      end if
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

  subroutine finish(tag, cu, n, lda, s)
    ! Store the UPLO triangle of S with leading dimension LDA, factor, print.
    character(*), intent(in) :: tag
    integer, intent(in) :: n, lda
    character, intent(in) :: cu
    double precision, intent(in) :: s(12, 12)
    double precision :: a0(196), af(196), ef(14)
    integer :: i, j, inf, ip(14)
    character(len=80) :: nm
    a0 = 0.0d0
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          a0(i + (j - 1) * lda) = s(i, j)
        end if
      end do
    end do
    af = a0
    ef = -7.0d0
    ip = 0
    call dsytf2_rk(cu, n, af, lda, ef, ip, inf)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_int('N', n)
    call print_int('lda', lda)
    call print_vals('A0', a0, lda * n)
    call print_vals('A', af, lda * n)
    call print_vals('e', ef, n)
    call print_int_array('ipiv', ip, n)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, n, av)
    ! A case found by mutating base.js (ticket 0110): the symmetric A as N*N,
    ! column-major (only the UPLO triangle is used; stored with LDA = N + 1).
    character(*), intent(in) :: tag
    integer, intent(in) :: n
    character, intent(in) :: cu
    double precision, intent(in) :: av(*)
    double precision :: s(12, 12)
    integer :: i, j
    s = 0.0d0
    do j = 1, n
      do i = 1, n
        s(i, j) = av(i + (j - 1) * n)
      end do
    end do
    call finish('_' // tag // '_' // cu, cu, n, n + 1, s)
  end subroutine

end program test_dsytf2_rk
