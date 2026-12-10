program test_zhetri_3x
  use test_utils
  implicit none

  integer, parameter :: NMAX = 6
  complex*16 :: A(NMAX, NMAX), E(NMAX), WORK_RK(NMAX*32)
  complex*16 :: WORK_3X((NMAX+8)*9)
  double precision :: A_r(2*NMAX*NMAX), E_r(2*NMAX)
  equivalence (A, A_r)
  equivalence (E, E_r)
  integer :: IPIV(NMAX), INFO, n, LWORK_RK, nb
  integer :: icase, i, j, seed
  integer, parameter :: NBS(4) = (/ 1, 2, 3, 6 /)
  character(len=1) :: uplo
  character(len=32) :: cname

  LWORK_RK = NMAX * 32

  ! Test 1: 4x4 upper Hermitian positive-definite-ish (1x1 pivots only), nb=2
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 0.0d0)
  A(1,2) = (1.0d0, 2.0d0);   A(2,2) = (5.0d0, 0.0d0)
  A(1,3) = (3.0d0, -1.0d0);  A(2,3) = (2.0d0, 1.0d0);   A(3,3) = (6.0d0, 0.0d0)
  A(1,4) = (0.5d0, 0.5d0);   A(2,4) = (1.0d0, -2.0d0);  A(3,4) = (3.0d0, 0.0d0);  A(4,4) = (8.0d0, 0.0d0)
  call ZHETRF_RK('U', n, A, NMAX, E, IPIV, WORK_RK, LWORK_RK, INFO)
  call begin_test('4x4_upper_def_nb2')
  call print_int('info_trf', INFO)
  call print_array('a_factored', A_r, 2*NMAX*n)
  call print_array('e', E_r, 2*n)
  call print_int_array('ipiv', IPIV, n)
  nb = 2
  call ZHETRI_3X('U', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call print_array('a_inv', A_r, 2*NMAX*n)
  call end_test()

  ! Test 2: 4x4 lower Hermitian positive-definite-ish (1x1 pivots), nb=2
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (4.0d0, 0.0d0)
  A(2,1) = (1.0d0, -2.0d0);  A(2,2) = (5.0d0, 0.0d0)
  A(3,1) = (3.0d0, 1.0d0);   A(3,2) = (2.0d0, -1.0d0); A(3,3) = (6.0d0, 0.0d0)
  A(4,1) = (0.5d0, -0.5d0);  A(4,2) = (1.0d0, 2.0d0);  A(4,3) = (3.0d0, 0.0d0);  A(4,4) = (8.0d0, 0.0d0)
  call ZHETRF_RK('L', n, A, NMAX, E, IPIV, WORK_RK, LWORK_RK, INFO)
  call begin_test('4x4_lower_def_nb2')
  call print_int('info_trf', INFO)
  call print_array('a_factored', A_r, 2*NMAX*n)
  call print_array('e', E_r, 2*n)
  call print_int_array('ipiv', IPIV, n)
  nb = 2
  call ZHETRI_3X('L', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call print_array('a_inv', A_r, 2*NMAX*n)
  call end_test()

  ! Test 3: 4x4 upper indefinite (forces 2x2 pivots), nb=2. Zero diagonal drives 2x2 selection.
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.0d0, 0.0d0)
  A(1,2) = (1.0d0, 1.0d0);   A(2,2) = (0.0d0, 0.0d0)
  A(1,3) = (2.0d0, 0.0d0);   A(2,3) = (4.0d0, -1.0d0);  A(3,3) = (0.0d0, 0.0d0)
  A(1,4) = (3.0d0, 2.0d0);   A(2,4) = (5.0d0, 1.0d0);   A(3,4) = (6.0d0, 0.0d0);   A(4,4) = (0.0d0, 0.0d0)
  call ZHETRF_RK('U', n, A, NMAX, E, IPIV, WORK_RK, LWORK_RK, INFO)
  call begin_test('4x4_upper_indef_nb2')
  call print_int('info_trf', INFO)
  call print_array('a_factored', A_r, 2*NMAX*n)
  call print_array('e', E_r, 2*n)
  call print_int_array('ipiv', IPIV, n)
  nb = 2
  call ZHETRI_3X('U', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call print_array('a_inv', A_r, 2*NMAX*n)
  call end_test()

  ! Test 4: 4x4 lower indefinite, nb=2
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (0.0d0, 0.0d0)
  A(2,1) = (1.0d0, -1.0d0); A(2,2) = (0.0d0, 0.0d0)
  A(3,1) = (2.0d0, 0.0d0);  A(3,2) = (4.0d0, 1.0d0);  A(3,3) = (0.0d0, 0.0d0)
  A(4,1) = (3.0d0, -2.0d0); A(4,2) = (5.0d0, -1.0d0); A(4,3) = (6.0d0, 0.0d0); A(4,4) = (0.0d0, 0.0d0)
  call ZHETRF_RK('L', n, A, NMAX, E, IPIV, WORK_RK, LWORK_RK, INFO)
  call begin_test('4x4_lower_indef_nb2')
  call print_int('info_trf', INFO)
  call print_array('a_factored', A_r, 2*NMAX*n)
  call print_array('e', E_r, 2*n)
  call print_int_array('ipiv', IPIV, n)
  nb = 2
  call ZHETRI_3X('L', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call print_array('a_inv', A_r, 2*NMAX*n)
  call end_test()

  ! Test 5: 5x5 lower mixed pivots, nb=2
  n = 5
  A = (0.0d0, 0.0d0)
  A(1,1) = (1.0d0, 0.0d0)
  A(2,1) = (2.0d0, -1.0d0); A(2,2) = (0.0d0, 0.0d0)
  A(3,1) = (0.0d0, 0.0d0);  A(3,2) = (3.0d0, 1.0d0); A(3,3) = (4.0d0, 0.0d0)
  A(4,1) = (1.0d0, -2.0d0); A(4,2) = (0.0d0, 0.0d0); A(4,3) = (2.0d0, -1.0d0); A(4,4) = (0.0d0, 0.0d0)
  A(5,1) = (1.0d0, 0.0d0);  A(5,2) = (2.0d0, 0.0d0); A(5,3) = (0.0d0, 0.0d0);  A(5,4) = (1.0d0, -1.0d0); A(5,5) = (5.0d0, 0.0d0)
  call ZHETRF_RK('L', n, A, NMAX, E, IPIV, WORK_RK, LWORK_RK, INFO)
  call begin_test('5x5_lower_mixed_nb2')
  call print_int('info_trf', INFO)
  call print_array('a_factored', A_r, 2*NMAX*n)
  call print_array('e', E_r, 2*n)
  call print_int_array('ipiv', IPIV, n)
  nb = 2
  call ZHETRI_3X('L', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call print_array('a_inv', A_r, 2*NMAX*n)
  call end_test()

  ! Test 6: 5x5 upper mixed pivots, nb=3
  n = 5
  A = (0.0d0, 0.0d0)
  A(1,1) = (1.0d0, 0.0d0)
  A(1,2) = (2.0d0, 1.0d0);  A(2,2) = (0.0d0, 0.0d0)
  A(1,3) = (0.0d0, 0.0d0);  A(2,3) = (3.0d0, -1.0d0); A(3,3) = (4.0d0, 0.0d0)
  A(1,4) = (1.0d0, 2.0d0);  A(2,4) = (0.0d0, 0.0d0);  A(3,4) = (2.0d0, 1.0d0);  A(4,4) = (0.0d0, 0.0d0)
  A(1,5) = (1.0d0, 0.0d0);  A(2,5) = (2.0d0, 0.0d0);  A(3,5) = (0.0d0, 0.0d0);  A(4,5) = (1.0d0, 1.0d0); A(5,5) = (5.0d0, 0.0d0)
  call ZHETRF_RK('U', n, A, NMAX, E, IPIV, WORK_RK, LWORK_RK, INFO)
  call begin_test('5x5_upper_mixed_nb3')
  call print_int('info_trf', INFO)
  call print_array('a_factored', A_r, 2*NMAX*n)
  call print_array('e', E_r, 2*n)
  call print_int_array('ipiv', IPIV, n)
  nb = 3
  call ZHETRI_3X('U', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call print_array('a_inv', A_r, 2*NMAX*n)
  call end_test()

  ! Test 7: N=1 trivial
  n = 1
  A(1,1) = (5.0d0, 0.0d0)
  E(1) = (0.0d0, 0.0d0)
  IPIV(1) = 1
  call begin_test('n_one_lower')
  nb = 2
  call ZHETRI_3X('L', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call print_array('a_inv', A_r, 2*NMAX*n)
  call end_test()

  ! Test 8: N=0 quick return
  n = 0
  call begin_test('n_zero')
  nb = 2
  call ZHETRI_3X('L', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call end_test()

  ! Test 9: 4x4 lower, 1x1 pivots then a 2x2 pivot in rows 3:4 (nonzero D diagonal,
  ! complex E), nb=2: the 2x2 block of inv(D) multiplies L21 of the first block.
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (10.0d0, 0.0d0)
  A(2,1) = (1.0d0, 1.0d0);  A(2,2) = (9.0d0, 0.0d0)
  A(3,1) = (0.5d0, -1.0d0); A(3,2) = (1.0d0, 0.5d0); A(3,3) = (0.3d0, 0.0d0)
  A(4,1) = (1.0d0, 2.0d0);  A(4,2) = (0.5d0, 0.5d0); A(4,3) = (4.0d0, -3.0d0); A(4,4) = (-0.2d0, 0.0d0)
  call ZHETRF_RK('L', n, A, NMAX, E, IPIV, WORK_RK, LWORK_RK, INFO)
  call begin_test('4x4_lower_tail2x2_nb2')
  call print_int('info_trf', INFO)
  call print_array('a_factored', A_r, 2*NMAX*n)
  call print_array('e', E_r, 2*n)
  call print_int_array('ipiv', IPIV, n)
  nb = 2
  call ZHETRI_3X('L', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call print_array('a_inv', A_r, 2*NMAX*n)
  call end_test()

  ! Battery: real symmetric indefinite matrices stored as complex (every
  ! imaginary part +0), n = 6, nb = 1, 2, 3 and 6 (one block), both
  ! triangles. Small integer
  ! entries and a sparse diagonal force 2x2 pivots, many with D < 0, whose
  ! inv(D) diagonal then has a -0 imaginary part; with real data the sign
  ! of every zero in A_inv depends on it (ticket 0152).
  seed = 12345
  n = 6
  do icase = 1, 48
    if (mod(icase, 2) == 1) then
      uplo = 'U'
    else
      uplo = 'L'
    end if
    nb = NBS(1 + mod((icase - 1) / 2, 4))
    A = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, j
        seed = mod(seed * 1103515245 + 12345, 2147483647)
        if (seed < 0) seed = seed + 2147483647
        if (i == j) then
          if (mod(seed / 7, 3) == 0) then
            A(i, i) = dcmplx(dble(mod(seed / 13, 7) - 3), 0.0d0)
          end if
        else if (uplo == 'U') then
          A(i, j) = dcmplx(dble(mod(seed / 13, 7) - 3), 0.0d0)
        else
          A(j, i) = dcmplx(dble(mod(seed / 13, 7) - 3), 0.0d0)
        end if
      end do
    end do
    call ZHETRF_RK(uplo, n, A, NMAX, E, IPIV, WORK_RK, LWORK_RK, INFO)
    if (INFO /= 0) cycle
    write(cname, '(a,a,a,i0,a,i0)') 'real_', uplo, '_nb', nb, '_', icase
    call begin_test(trim(cname))
    if (uplo == 'U') then
      call print_int('upper', 1)
    else
      call print_int('upper', 0)
    end if
    call print_int('n', n)
    call print_int('nb', nb)
    call print_int('info_trf', INFO)
    call print_array('a_factored', A_r, 2*NMAX*n)
    call print_array('e', E_r, 2*n)
    call print_int_array('ipiv', IPIV, n)
    call ZHETRI_3X(uplo, n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
    call print_int('info', INFO)
    call print_array('a_inv', A_r, 2*NMAX*n)
    call end_test()
  end do

  ! Lower, one block (nb = 6 >= n = 4), ending in a 2x2 pivot with D < 0:
  ! the lower pass runs the block bottom-up, so that pivot's inv(D) is read
  ! first (ticket 0152).
  n = 4
  A = (0.0d0, 0.0d0)
  A(1,1) = (5.0d0, 0.0d0)
  A(2,1) = (1.0d0, 0.0d0);  A(2,2) = (4.0d0, 0.0d0)
  A(3,1) = (0.0d0, 0.0d0);  A(3,2) = (-1.0d0, 0.0d0); A(3,3) = (0.0d0, 0.0d0)
  A(4,1) = (1.0d0, 0.0d0);  A(4,2) = (0.0d0, 0.0d0);  A(4,3) = (3.0d0, 0.0d0); A(4,4) = (0.0d0, 0.0d0)
  call ZHETRF_RK('L', n, A, NMAX, E, IPIV, WORK_RK, LWORK_RK, INFO)
  call begin_test('real_L_nb6_tail2x2')
  call print_int('upper', 0)
  call print_int('n', n)
  call print_int('nb', 6)
  call print_int('info_trf', INFO)
  call print_array('a_factored', A_r, 2*NMAX*n)
  call print_array('e', E_r, 2*n)
  call print_int_array('ipiv', IPIV, n)
  nb = 6
  call ZHETRI_3X('L', n, A, NMAX, E, IPIV, WORK_3X, nb, INFO)
  call print_int('info', INFO)
  call print_array('a_inv', A_r, 2*NMAX*n)
  call end_test()

end program
