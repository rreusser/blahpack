program test_zsytf2_rk
  use test_utils
  implicit none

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
  ! Battery (ticket 0110): every UPLO over input families that reach each
  ! pivot choice of the rook search.
  integer :: iseed, fam, ic, iu, ik, irep
  character :: cu
  integer, parameter :: ns(4) = (/ 3, 5, 8, 12 /)
  integer, parameter :: ldx(4) = (/ 0, 1, 0, 2 /)
  double precision, parameter :: PI2 = 6.283185307179586d0

  ! Test 1: Upper 4x4 complex symmetric
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.5d0)
  A4(1,2) = (1.0d0, 2.0d0); A4(2,2) = (5.0d0, -0.5d0)
  A4(1,3) = (3.0d0, -1.0d0); A4(2,3) = (2.0d0, 1.0d0); A4(3,3) = (7.0d0, 1.0d0)
  A4(1,4) = (0.5d0, 0.5d0); A4(2,4) = (1.0d0, -2.0d0); A4(3,4) = (3.0d0, 0.0d0); A4(4,4) = (6.0d0, -1.0d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zsytf2_rk('U', 4, A4, 4, E4, ipiv4, info)
  call begin_test('upper_4x4')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 2: Lower 4x4 complex symmetric
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.5d0)
  A4(2,1) = (1.0d0, 2.0d0); A4(2,2) = (5.0d0, -0.5d0)
  A4(3,1) = (3.0d0, -1.0d0); A4(3,2) = (2.0d0, 1.0d0); A4(3,3) = (7.0d0, 1.0d0)
  A4(4,1) = (0.5d0, 0.5d0); A4(4,2) = (1.0d0, -2.0d0); A4(4,3) = (3.0d0, 0.0d0); A4(4,4) = (6.0d0, -1.0d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zsytf2_rk('L', 4, A4, 4, E4, ipiv4, info)
  call begin_test('lower_4x4')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 3: Indefinite upper 4x4 with zero diagonal
  A4 = (0.0d0, 0.0d0)
  A4(1,2) = (1.0d0, 1.0d0)
  A4(1,3) = (2.0d0, -1.0d0)
  A4(2,3) = (4.0d0, 2.0d0)
  A4(1,4) = (3.0d0, 0.5d0)
  A4(2,4) = (5.0d0, -1.0d0)
  A4(3,4) = (6.0d0, 1.5d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zsytf2_rk('U', 4, A4, 4, E4, ipiv4, info)
  call begin_test('indef_upper_4x4')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 4: Indefinite lower 4x4
  A4 = (0.0d0, 0.0d0)
  A4(2,1) = (1.0d0, 1.0d0)
  A4(3,1) = (2.0d0, -1.0d0)
  A4(3,2) = (4.0d0, 2.0d0)
  A4(4,1) = (3.0d0, 0.5d0)
  A4(4,2) = (5.0d0, -1.0d0)
  A4(4,3) = (6.0d0, 1.5d0)
  E4 = (0.0d0, 0.0d0); ipiv4 = 0
  call zsytf2_rk('L', 4, A4, 4, E4, ipiv4, info)
  call begin_test('indef_lower_4x4')
  call print_array('a', A4_r, 32)
  call print_array('e', E4_r, 8)
  call print_int_array('ipiv', ipiv4, 4)
  call print_int('info', info)
  call end_test()

  ! Test 5: N=1
  A1(1,1) = (5.0d0, 1.0d0)
  E1 = (0.0d0, 0.0d0); ipiv1 = 0
  call zsytf2_rk('L', 1, A1, 1, E1, ipiv1, info)
  call begin_test('n1_lower')
  call print_array('a', A1_r, 2)
  call print_array('e', E1_r, 2)
  call print_int_array('ipiv', ipiv1, 1)
  call print_int('info', info)
  call end_test()

  ! Test 6: Singular lower (info > 0)
  A3 = (0.0d0, 0.0d0)
  A3(1,1) = (1.0d0, 0.0d0)
  A3(3,3) = (2.0d0, 0.0d0)
  E3 = (0.0d0, 0.0d0); ipiv3 = 0
  call zsytf2_rk('L', 3, A3, 3, E3, ipiv3, info)
  call begin_test('singular_lower')
  call print_array('a', A3_r, 18)
  call print_array('e', E3_r, 6)
  call print_int_array('ipiv', ipiv3, 3)
  call print_int('info', info)
  call end_test()

  ! Test 7: Singular upper (info > 0)
  A3 = (0.0d0, 0.0d0)
  A3(1,1) = (1.0d0, 0.0d0)
  A3(3,3) = (2.0d0, 0.0d0)
  E3 = (0.0d0, 0.0d0); ipiv3 = 0
  call zsytf2_rk('U', 3, A3, 3, E3, ipiv3, info)
  call begin_test('singular_upper')
  call print_array('a', A3_r, 18)
  call print_array('e', E3_r, 6)
  call print_int_array('ipiv', ipiv3, 3)
  call print_int('info', info)
  call end_test()

  ! Test 8: Upper 5x5 tiny diagonal forcing rook cycles/swaps
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.03d0, 0.01d0)
  A5(1,2) = (0.06d0, 0.01d0); A5(2,2) = (3.0d0, -0.5d0)
  A5(1,3) = (0.05d0, -0.01d0); A5(2,3) = (0.1d0, 0.02d0); A5(3,3) = (2.0d0, 0.5d0)
  A5(1,4) = (200.0d0, 1.0d0); A5(2,4) = (0.2d0, -0.1d0); A5(3,4) = (0.4d0, 0.2d0); A5(4,4) = (0.02d0, 0.0d0)
  A5(1,5) = (100.0d0, -2.0d0); A5(2,5) = (0.3d0, 0.1d0); A5(3,5) = (0.5d0, -0.2d0); A5(4,5) = (100.0d0, 1.0d0); A5(5,5) = (0.01d0, 0.0d0)
  E5 = (0.0d0, 0.0d0); ipiv5 = 0
  call zsytf2_rk('U', 5, A5, 5, E5, ipiv5, info)
  call begin_test('rook_upper_5x5')
  call print_array('a', A5_r, 50)
  call print_array('e', E5_r, 10)
  call print_int_array('ipiv', ipiv5, 5)
  call print_int('info', info)
  call end_test()

  ! Test 9: Lower 5x5 mirror
  A5 = (0.0d0, 0.0d0)
  A5(1,1) = (0.01d0, 0.0d0); A5(2,1) = (0.3d0, -0.1d0); A5(3,1) = (0.5d0, 0.2d0); A5(4,1) = (100.0d0, -1.0d0); A5(5,1) = (100.0d0, 2.0d0)
  A5(2,2) = (0.02d0, 0.0d0); A5(3,2) = (0.4d0, -0.2d0); A5(4,2) = (0.2d0, 0.1d0); A5(5,2) = (200.0d0, -1.0d0)
  A5(3,3) = (2.0d0, 0.5d0); A5(4,3) = (0.1d0, -0.02d0); A5(5,3) = (0.05d0, 0.01d0)
  A5(4,4) = (3.0d0, -0.5d0); A5(5,4) = (0.06d0, -0.01d0)
  A5(5,5) = (0.03d0, 0.01d0)
  E5 = (0.0d0, 0.0d0); ipiv5 = 0
  call zsytf2_rk('L', 5, A5, 5, E5, ipiv5, info)
  call begin_test('rook_lower_5x5')
  call print_array('a', A5_r, 50)
  call print_array('e', E5_r, 10)
  call print_int_array('ipiv', ipiv5, 5)
  call print_int('info', info)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs (re/im pairs,
  ! column-major with LDA); the unused triangle and the rows past N are 0
  ! here and poisoned by the JS test. Entries have a random modulus and
  ! phase (exactly real or imaginary 30% of the time). Families (entry):
  ! 1 diagonally dominant (1x1, no interchange); 2 zero diagonal (2x2
  ! pivots); 3 tiny diagonal; 4 log-spread off-diagonals and small diagonal
  ! (the rook search loops); 5 one row/column of large entries (the pivot is
  ! the first, middle or last row/column); 6 one zero row/column (INFO > 0);
  ! 7 log-uniform over 1e-8..1e8; 8 small Gaussian integers (exact ties in
  ! CABS1 = |re| + |im| between different re/im splits); 9 every entry below
  ! SFMIN (the divide branch); 10 log-uniform around SFMIN; 11 rank one from
  ! small Gaussian integers (a zero trailing column after the first step);
  ! 12 tiny diagonal and huge off-diagonals (the 2x2 pivot's complex
  ! divisions at extreme magnitudes, ticket 0143); 13 log-uniform over
  ! 1e-300..1e300.
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 13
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
  ! named mutant from the code. Tags give the base.js line and the mutant
  ! (bnd: a comparison made strict or loose; del: a deleted statement).
  ! ALPHA = (1 + SQRT(17)) / 8 = 0.6403882032022076 makes the exact ties in
  ! CABS1, between entries split differently into real and imaginary parts;
  ! 1.668805393880401d-308 + 5.562684646268003d-309 is exactly SFMIN.
  call run_given('141-bnd', 'U', 5, (/ &
    0.6403882032022076d0, 0.6403882032022076d0, 0.0d0, -0.5d0, 0.0d0, 0.0d0, -0.125d0, -0.125d0, -1.0d0, 0.0d0, &
    0.0d0, -0.5d0, 3.0d0, 0.0d0, 0.0d0, -1.2807764064044151d0, 0.0d0, -3.0d0, -0.25d0, 0.0d0, &
    0.0d0, 0.0d0, 0.0d0, -1.2807764064044151d0, 0.0d0, 0.25d0, 0.0d0, -0.5d0, 0.25d0, 0.0d0, &
    -0.125d0, -0.125d0, 0.0d0, -3.0d0, 0.0d0, -0.5d0, 1.2807764064044151d0, 0.0d0, -1.0d0, 0.0d0, &
    -1.0d0, 0.0d0, -0.25d0, 0.0d0, 0.25d0, 0.0d0, -1.0d0, 0.0d0, 0.0d0, -0.6403882032022076d0 /))
  call run_given('159-bnd', 'U', 5, (/ &
    -2.0d0, -2.0d0, 1.0d0, 1.0d0, 0.0d0, -0.5d0, 4.0d0, 0.0d0, 0.0d0, 0.6403882032022076d0, &
    1.0d0, 1.0d0, -0.25d0, -0.25d0, -0.6403882032022076d0, -0.6403882032022076d0, -2.0d0, 0.0d0, 0.0d0, 1.0d0, &
    0.0d0, -0.5d0, -0.6403882032022076d0, -0.6403882032022076d0, 0.6403882032022076d0, 0.6403882032022076d0, -0.25d0, 0.0d0, 0.0d0, -1.0d0, &
    4.0d0, 0.0d0, -2.0d0, 0.0d0, -0.25d0, 0.0d0, 2.0d0, 2.0d0, 0.0d0, 0.25d0, &
    0.0d0, 0.6403882032022076d0, 0.0d0, 1.0d0, 0.0d0, -1.0d0, 0.0d0, 0.25d0, 0.0d0, 0.5d0 /))
  call run_given('167-bnd', 'U', 4, (/ &
    1.5d0, 1.5d0, 1.2807764064044151d0, 0.0d0, 0.0d0, 0.25d0, 0.6403882032022076d0, 0.0d0, &
    1.2807764064044151d0, 0.0d0, -1.2807764064044151d0, 0.0d0, -0.6403882032022076d0, 0.6403882032022076d0, -1.0d0, 1.0d0, &
    0.0d0, 0.25d0, -0.6403882032022076d0, 0.6403882032022076d0, 0.0d0, -1.0d0, 1.2807764064044151d0, 0.0d0, &
    0.6403882032022076d0, 0.0d0, -1.0d0, 1.0d0, 1.2807764064044151d0, 0.0d0, 0.0d0, 0.25d0 /))
  call run_given('170-bnd', 'U', 4, (/ &
    0.5d0, 0.0d0, 0.0d0, 0.5d0, 0.0d0, -0.25d0, 0.0d0, 0.0d0, &
    0.0d0, 0.5d0, 0.3201941016011038d0, -0.3201941016011038d0, -2.0d0, -2.0d0, 0.0d0, -4.0d0, &
    0.0d0, -0.25d0, -2.0d0, -2.0d0, -0.6403882032022076d0, 0.0d0, 0.0d0, 0.0d0, &
    0.0d0, 0.0d0, 0.0d0, -4.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0 /))
  call run_given('176-del', 'U', 5, (/ &
    -0.25d0, 0.0d0, 1.0d0, 0.0d0, -0.6403882032022076d0, -0.6403882032022076d0, 0.25d0, -0.25d0, 0.5d0, 0.5d0, &
    1.0d0, 0.0d0, -0.25d0, 0.0d0, 0.25d0, -0.25d0, -0.6403882032022076d0, 0.6403882032022076d0, -0.25d0, 0.0d0, &
    -0.6403882032022076d0, -0.6403882032022076d0, 0.25d0, -0.25d0, -0.25d0, 0.0d0, 0.0d0, -1.2807764064044151d0, 0.0d0, 1.0d0, &
    0.25d0, -0.25d0, -0.6403882032022076d0, 0.6403882032022076d0, 0.0d0, -1.2807764064044151d0, -3.0d0, 0.0d0, -0.25d0, 0.0d0, &
    0.5d0, 0.5d0, -0.25d0, 0.0d0, 0.0d0, 1.0d0, -0.25d0, 0.0d0, -0.25d0, 0.0d0 /))
  call run_given('47-bnd', 'U', 4, (/ &
    0.0d0, -1.2807764064044151d0, 3.0d0, 0.0d0, -2.0d0, 2.0d0, -2.0d0, 2.0d0, &
    3.0d0, 0.0d0, 0.0d0, 4.0d0, -1.5d0, 1.5d0, -1.5d0, -1.5d0, &
    -2.0d0, 2.0d0, -1.5d0, 1.5d0, -1.0d0, 1.0d0, 0.0d0, 0.5d0, &
    -2.0d0, 2.0d0, -1.5d0, -1.5d0, 0.0d0, 0.5d0, 0.0d0, 0.0d0 /))
  call run_given('386-bnd', 'L', 3, (/ &
    -0.6403882032022076d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, -1.0d0, &
    0.0d0, 0.0d0, 1.0d0, 0.0d0, -0.125d0, 0.125d0, &
    0.0d0, -1.0d0, -0.125d0, 0.125d0, -3.0d0, 0.0d0 /))
  call run_given('404-bnd', 'L', 5, (/ &
    -0.25d0, 0.0d0, -0.5d0, 0.0d0, -0.3201941016011038d0, -0.3201941016011038d0, -0.5d0, 0.0d0, -0.5d0, 0.0d0, &
    -0.5d0, 0.0d0, 0.5d0, 0.5d0, 0.0d0, 1.0d0, -0.6403882032022076d0, 0.0d0, 0.3201941016011038d0, 0.3201941016011038d0, &
    -0.3201941016011038d0, -0.3201941016011038d0, 0.0d0, 1.0d0, -0.5d0, 0.0d0, -1.0d0, 0.0d0, 0.0d0, -1.0d0, &
    -0.5d0, 0.0d0, -0.6403882032022076d0, 0.0d0, -1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, -2.0d0, &
    -0.5d0, 0.0d0, 0.3201941016011038d0, 0.3201941016011038d0, 0.0d0, -1.0d0, 0.0d0, -2.0d0, 0.0d0, 1.2807764064044151d0 /))
  call run_given('411-bnd', 'L', 3, (/ &
    -0.25d0, 0.25d0, 0.6403882032022076d0, -0.6403882032022076d0, 0.0d0, -1.0d0, &
    0.6403882032022076d0, -0.6403882032022076d0, 0.0d0, 1.2807764064044151d0, 1.0d0, -1.0d0, &
    0.0d0, -1.0d0, 1.0d0, -1.0d0, 0.0d0, -0.25d0 /))
  call run_given('414-bnd', 'L', 4, (/ &
    -0.3201941016011038d0, 0.3201941016011038d0, 0.6403882032022076d0, 0.0d0, 0.5d0, 0.0d0, 0.0d0, 1.2807764064044151d0, &
    0.6403882032022076d0, 0.0d0, 0.0d0, -4.0d0, 1.0d0, 1.0d0, 0.0d0, 0.0d0, &
    0.5d0, 0.0d0, 1.0d0, 1.0d0, 0.25d0, 0.0d0, 1.0d0, -1.0d0, &
    0.0d0, 1.2807764064044151d0, 0.0d0, 0.0d0, 1.0d0, -1.0d0, -0.25d0, 0.0d0 /))
  call run_given('420-del', 'L', 5, (/ &
    0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.25d0, -0.25d0, 0.0d0, 0.0d0, 0.5d0, -0.5d0, &
    0.0d0, 0.0d0, 0.0d0, 0.6403882032022076d0, -4.0d0, 0.0d0, -2.0d0, 0.0d0, 0.0d0, -4.0d0, &
    0.25d0, -0.25d0, -4.0d0, 0.0d0, 0.0d0, -0.25d0, 0.0d0, -4.0d0, 0.5d0, -0.5d0, &
    0.0d0, 0.0d0, -2.0d0, 0.0d0, 0.0d0, -4.0d0, -4.0d0, 0.0d0, -0.5d0, 0.0d0, &
    0.5d0, -0.5d0, 0.0d0, -4.0d0, 0.5d0, -0.5d0, -0.5d0, 0.0d0, -0.25d0, 0.0d0 /))
  call run_given('246-bnd', 'U', 2, (/ &
    1.0d0, 0.5d0, 3d-309, 2.1d-309, &
    3d-309, 2.1d-309, 1.668805393880401d-308, 5.562684646268003d-309 /))
  call run_given('484-bnd', 'L', 2, (/ &
    1.668805393880401d-308, 5.562684646268003d-309, 3d-309, 2.1d-309, &
    3d-309, 2.1d-309, 1.0d0, 0.5d0 /))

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

  complex*16 function phased(m)
    ! Modulus |m| with a random phase: exactly real or imaginary 30% of the time.
    double precision, intent(in) :: m
    double precision :: u, th
    u = urand()
    th = PI2 * urand()
    if (u < 0.15d0) then
      phased = dcmplx(m, 0.0d0)
    else if (u < 0.3d0) then
      phased = dcmplx(0.0d0, m)
    else
      phased = dcmplx(abs(m) * cos(th), abs(m) * sin(th))
    end if
  end function

  complex*16 function gint(lo, hi)
    ! A Gaussian integer with both parts in lo..hi.
    integer, intent(in) :: lo, hi
    double precision :: re
    re = dble(lo + int((hi - lo + 1) * urand()))
    gint = dcmplx(re, dble(lo + int((hi - lo + 1) * urand())))
  end function

  complex*16 function entry(f, isdiag, sp)
    ! sp: this entry is in the family's special row/column.
    integer, intent(in) :: f
    logical, intent(in) :: isdiag, sp
    double precision :: m
    m = moder()
    select case (f)
    case (1)
      if (isdiag) m = 13.0d0 + urand()
    case (2)
      if (isdiag) m = 0.0d0
    case (3)
      if (isdiag) m = 1.0d-3 * moder()
    case (4)
      if (isdiag) then
        m = sgnrand(-3.0d0, -1.0d0)
      else
        m = sgnrand(-3.0d0, 3.0d0)
      end if
    case (5)
      if (isdiag) then
        m = 0.1d0 * moder()
        if (sp) m = 0.01d0 * moder()
      else if (sp) then
        m = sgnrand(2.0d0, 3.0d0)
      end if
    case (6)
      if (sp) m = 0.0d0
    case (7)
      m = sgnrand(-8.0d0, 8.0d0)
    case (8)
      if (isdiag) then
        entry = gint(-1, 1)
      else
        entry = gint(-2, 2)
      end if
      return
    case (9)
      m = sgnrand(-312.0d0, -308.0d0)
    case (10)
      m = sgnrand(-312.0d0, -300.0d0)
    case (12)
      if (isdiag) then
        m = sgnrand(-300.0d0, -150.0d0)
      else
        m = sgnrand(150.0d0, 307.0d0)
      end if
    case (13)
      m = sgnrand(-300.0d0, 300.0d0)
    end select
    entry = phased(m)
  end function

  subroutine run_case(f, rep, cu, n, lda)
    integer, intent(in) :: f, rep, n, lda
    character, intent(in) :: cu
    complex*16 :: s(12, 12), v(12)
    integer :: i, j, jsp
    character(len=64) :: nm
    jsp = 1
    if (rep == 2) jsp = (n + 1) / 2
    if (rep == 3) jsp = n
    s = (0.0d0, 0.0d0)
    if (f == 11) then
      do i = 1, n
        v(i) = gint(-3, 3)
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
    complex*16, intent(in) :: s(12, 12)
    complex*16 :: a0(196), af(196), ef(14)
    double precision :: a0r(392), afr(392), efr(28)
    integer :: i, j, inf, ip(14)
    character(len=80) :: nm
    a0 = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          a0(i + (j - 1) * lda) = s(i, j)
        end if
      end do
    end do
    af = a0
    ef = (-7.0d0, -7.0d0)
    ip = 0
    call zsytf2_rk(cu, n, af, lda, ef, ip, inf)
    do i = 1, lda * n
      a0r(2 * i - 1) = dble(a0(i))
      a0r(2 * i) = dimag(a0(i))
      afr(2 * i - 1) = dble(af(i))
      afr(2 * i) = dimag(af(i))
    end do
    do i = 1, n
      efr(2 * i - 1) = dble(ef(i))
      efr(2 * i) = dimag(ef(i))
    end do
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_int('N', n)
    call print_int('lda', lda)
    call print_vals('A0', a0r, 2 * lda * n)
    call print_vals('A', afr, 2 * lda * n)
    call print_vals('e', efr, 2 * n)
    call print_int_array('ipiv', ip, n)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, n, av)
    ! A case found by mutating base.js (ticket 0110): the symmetric A as N*N
    ! re/im pairs, column-major (only the UPLO triangle is used; stored with
    ! LDA = N + 1).
    character(*), intent(in) :: tag
    integer, intent(in) :: n
    character, intent(in) :: cu
    double precision, intent(in) :: av(*)
    complex*16 :: s(12, 12)
    integer :: i, j
    s = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        s(i, j) = dcmplx(av(2 * (i + (j - 1) * n) - 1), av(2 * (i + (j - 1) * n)))
      end do
    end do
    call finish('_' // tag // '_' // cu, cu, n, n + 1, s)
  end subroutine

end program test_zsytf2_rk
