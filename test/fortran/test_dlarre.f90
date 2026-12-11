program test_dlarre
  use test_utils
  implicit none

  integer, parameter :: NMAX = 24
  double precision :: D0(NMAX), E0(NMAX)
  double precision :: EPS
  integer :: I, N
  double precision :: DLAMCH
  external :: DLAMCH

  EPS = DLAMCH('P')

  ! N = 0: quick return
  call run('n0', 'A', 0, D0, E0, 0.0d0, 0.0d0, 1, 0, EPS, .true.)

  ! N = 1
  D0(1) = 3.5d0
  E0(1) = 7.0d0
  call run('n1_all', 'A', 1, D0, E0, 0.0d0, 0.0d0, 1, 1, EPS, .true.)
  call run('n1_value_in', 'V', 1, D0, E0, 3.0d0, 4.0d0, 1, 1, EPS, .true.)
  call run('n1_value_out', 'V', 1, D0, E0, 4.0d0, 5.0d0, 1, 1, EPS, .true.)
  call run('n1_index', 'I', 1, D0, E0, 0.0d0, 0.0d0, 1, 1, EPS, .true.)

  ! N = 2
  D0(1) = 1.0d0
  D0(2) = 3.0d0
  E0(1) = 0.5d0
  call run('n2_all', 'A', 2, D0, E0, 0.0d0, 0.0d0, 1, 2, EPS, .true.)

  ! N = 5, irregular
  N = 5
  do I = 1, N
    D0(I) = 2.0d0 + sin(dble(I))
    E0(I) = 0.5d0 + 0.25d0*cos(dble(I))
  end do
  call run('n5_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)
  call run('n5_all_abs', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, -EPS, .false.)
  call run('n5_index_1_1', 'I', N, D0, E0, 0.0d0, 0.0d0, 1, 1, EPS, .true.)
  call run('n5_index_2_4', 'I', N, D0, E0, 0.0d0, 0.0d0, 2, 4, EPS, .true.)
  call run('n5_index_5_5', 'I', N, D0, E0, 0.0d0, 0.0d0, 5, 5, EPS, .true.)
  call run('n5_index_all', 'I', N, D0, E0, 0.0d0, 0.0d0, 1, 5, EPS, .true.)
  call run('n5_value', 'V', N, D0, E0, 1.5d0, 2.8d0, 1, N, EPS, .true.)
  call run('n5_value_wide', 'V', N, D0, E0, -10.0d0, 10.0d0, 1, N, EPS, .true.)
  call run('n5_value_bad', 'V', N, D0, E0, 2.0d0, 1.0d0, 1, N, EPS, .true.)

  ! N = 8, with splits: a singleton first block, a block of 3, a block of 4
  N = 8
  do I = 1, N
    D0(I) = dble(I) + 0.3d0*sin(dble(3*I))
    E0(I) = 0.7d0 + 0.1d0*cos(dble(2*I))
  end do
  E0(1) = 0.0d0
  E0(4) = 1.0d-300
  call run('split_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)
  call run('split_index', 'I', N, D0, E0, 0.0d0, 0.0d0, 1, 5, EPS, .true.)
  call run('split_index_mid', 'I', N, D0, E0, 0.0d0, 0.0d0, 3, 3, EPS, .true.)
  call run('split_value', 'V', N, D0, E0, 0.5d0, 4.6d0, 1, N, EPS, .true.)
  call run('split_value_noblk', 'V', N, D0, E0, 5.5d0, 20.0d0, 1, N, EPS, .true.)

  ! Wilkinson W11+: pairs of nearly equal eigenvalues
  N = 11
  do I = 1, N
    D0(I) = abs(dble(I - 6))
    E0(I) = 1.0d0
  end do
  call run('wilk11_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)
  call run('wilk11_index_hi', 'I', N, D0, E0, 0.0d0, 0.0d0, 8, 11, EPS, .true.)
  call run('wilk11_index_lo', 'I', N, D0, E0, 0.0d0, 0.0d0, 1, 3, EPS, .true.)
  call run('wilk11_value', 'V', N, D0, E0, 3.0d0, 6.0d0, 1, N, EPS, .true.)
  call run('wilk11_value_many', 'V', N, D0, E0, -2.0d0, 4.5d0, 1, N, EPS, .true.)

  ! Glued Wilkinson: two W6+ copies glued by a small off-diagonal
  N = 12
  do I = 1, 6
    D0(I) = abs(dble(I) - 3.5d0)
    D0(I+6) = D0(I)
    E0(I) = 1.0d0
    E0(I+6) = 1.0d0
  end do
  E0(6) = 1.0d-8
  call run('glued_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)
  call run('glued_index', 'I', N, D0, E0, 0.0d0, 0.0d0, 4, 9, EPS, .true.)

  ! Eigenvalues clustered toward the top: shift from the right end
  N = 7
  D0(1) = -20.0d0
  D0(2) = 5.0d0
  D0(3) = 5.1d0
  D0(4) = 5.2d0
  D0(5) = 5.3d0
  D0(6) = 5.4d0
  D0(7) = 5.5d0
  do I = 1, N
    E0(I) = 0.05d0
  end do
  call run('right_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)
  call run('right_index', 'I', N, D0, E0, 0.0d0, 0.0d0, 3, 6, EPS, .true.)
  call run('right_value', 'V', N, D0, E0, 5.05d0, 5.45d0, 1, N, EPS, .true.)

  ! Negative definite: all eigenvalues negative
  N = 6
  do I = 1, N
    D0(I) = -4.0d0 - dble(I)
    E0(I) = 1.0d0
  end do
  call run('negdef_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)
  call run('negdef_index', 'I', N, D0, E0, 0.0d0, 0.0d0, 5, 6, EPS, .true.)

  ! 1-2-1 matrix (well separated eigenvalues), index from the right side
  N = 10
  do I = 1, N
    D0(I) = 2.0d0
    E0(I) = -1.0d0
  end do
  call run('toeplitz_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)
  call run('toeplitz_index_hi', 'I', N, D0, E0, 0.0d0, 0.0d0, 9, 10, EPS, .true.)
  call run('toeplitz_value_hi', 'V', N, D0, E0, 3.0d0, 5.0d0, 1, N, EPS, .true.)

  ! Index range on a split matrix with a singleton block inside the range
  N = 6
  D0(1) = 1.0d0
  D0(2) = 2.0d0
  D0(3) = 10.0d0
  D0(4) = 3.0d0
  D0(5) = 4.0d0
  D0(6) = 5.0d0
  E0(1) = 0.3d0
  E0(2) = 0.0d0
  E0(3) = 0.0d0
  E0(4) = 0.4d0
  E0(5) = 0.2d0
  call run('singleton_index', 'I', N, D0, E0, 0.0d0, 0.0d0, 3, 6, EPS, .true.)
  call run('singleton_value', 'V', N, D0, E0, 1.5d0, 11.0d0, 1, N, EPS, .true.)

  ! Bisection with the shift at the left end of a cluster (TAU from the left gap)
  N = 6
  D0(1:6) = (/ 2.0d0, 3.0d0, 3.5d0, 2.5d0, 2.0d0, 1.0d0 /)
  E0(1:5) = (/ 1.0d0, 1.0d0, 1.0d0, 2.5d0, 1.0d0 /)
  call run('bisect_left', 'V', N, D0, E0, 0.5d0, 3.0d0, 1, N, EPS, .true.)

  ! The first shift gives too much element growth: the shift is retreated and retried
  N = 4
  D0(1:4) = (/ 1.5d0, 0.5d0, 1.0d0, 1.0d0 /)
  E0(1:3) = (/ 2.5d0, 2.0d0, 0.5d0 /)
  call run('retry_shift', 'I', N, D0, E0, 0.0d0, 0.0d0, 2, 3, EPS, .true.)
  N = 7
  D0(1:7) = (/ 0.5d0, 2.5d0, 2.0d0, 3.0d0, 1.5d0, 0.0d0, 4.0d0 /)
  E0(1:6) = (/ 2.0d0, 2.0d0, 1.0d0, 1.0d0, 2.0d0, 2.5d0 /)
  call run('retry_shift_7', 'I', N, D0, E0, 0.0d0, 0.0d0, 1, 2, EPS, .true.)

  ! Singular positive semidefinite T = B^T B (B bidiagonal with a zero on its diagonal): the dqds
  ! shift at the Gerschgorin bound gives an indefinite L D L^T, so the shift is retreated by TAU
  N = 7
  D0(1:7) = (/ 0.32054655327578985d0, 0.3616669258351557d0, 0.6055039733502099d0, &
    0.015116428313888264d0, 1.0701472844203863d0, 0.2143766336940871d0, &
    0.4031856199063668d0 /)
  E0(1:6) = (/ -0.0005870499545608254d0, -0.2788934001759884d0, 0.07682479091755567d0, &
    0d0, -0.20993750492533536d0, 0.08505063902595111d0 /)
  call run('semidef_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)
  D0(1:7) = (/ 0.7140742063416496d0, 0.35078390641866264d0, 0.6686072679960944d0, &
    0.7631246558666511d0, 0.2578393513655932d0, 0.12131337442957602d0, &
    1.2326066268911973d0 /)
  E0(1:6) = (/ 0.38268194849761983d0, -0.04849190313592544d0, 0.5696682662323838d0, &
    -0.20919461649358695d0, -0.10631079072624061d0, 0d0 /)
  call run('semidef2_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)
  call run('semidef2_index', 'I', N, D0, E0, 0.0d0, 0.0d0, 2, 7, EPS, .true.)

  ! A singleton block before the semidefinite block above
  N = 8
  D0(1) = -3.0d0
  E0(1) = 0.0d0
  D0(2:8) = (/ 0.7140742063416496d0, 0.35078390641866264d0, 0.6686072679960944d0, &
    0.7631246558666511d0, 0.2578393513655932d0, 0.12131337442957602d0, &
    1.2326066268911973d0 /)
  E0(2:7) = (/ 0.38268194849761983d0, -0.04849190313592544d0, 0.5696682662323838d0, &
    -0.20919461649358695d0, -0.10631079072624061d0, 0.0d0 /)
  call run('semidef2_split_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)

  ! Two 1-2-1 blocks: bisection refines the top two eigenvalues of each
  N = 20
  do I = 1, 10
    D0(I) = 2.0d0
    D0(I+10) = 2.25d0
    E0(I) = -1.0d0
    E0(I+10) = -1.0d0
  end do
  E0(10) = 0.0d0
  call run('twoblock_value', 'V', N, D0, E0, 3.5d0, 4.5d0, 1, N, EPS, .true.)
  call run('twoblock_index', 'I', N, D0, E0, 0.0d0, 0.0d0, 17, 20, EPS, .true.)

  ! Path-graph Laplacian: singular, its Gerschgorin bound 0 is an eigenvalue, and the last pivot of
  ! L D L^T = T - 0*I is exactly zero
  N = 5
  do I = 1, N
    D0(I) = 2.0d0
    E0(I) = -1.0d0
  end do
  D0(1) = 1.0d0
  D0(N) = 1.0d0
  call run('laplacian_all', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)

  ! Interval end points that equal an eigenvalue: (VL, VU] excludes VL and includes VU
  D0(1) = 3.5d0
  call run('n1_value_at_vl', 'V', 1, D0, E0, 3.5d0, 4.0d0, 1, 1, EPS, .true.)
  call run('n1_value_at_vu', 'V', 1, D0, E0, 3.0d0, 3.5d0, 1, 1, EPS, .true.)
  N = 6
  D0(1:6) = (/ 1.0d0, 2.0d0, 10.0d0, 3.0d0, 4.0d0, 5.0d0 /)
  E0(1:5) = (/ 0.3d0, 0.0d0, 0.0d0, 0.4d0, 0.2d0 /)
  call run('singleton_value_at_vu', 'V', N, D0, E0, 1.5d0, 10.0d0, 1, N, EPS, .true.)
  call run('singleton_value_at_vl', 'V', N, D0, E0, 10.0d0, 20.0d0, 1, N, EPS, .true.)

  ! Wilkinson W7+, eigenvalues 2 to 4 by bisection
  N = 7
  do I = 1, N
    D0(I) = abs(dble(I - 4))
    E0(I) = 1.0d0
  end do
  call run('wilk7_index', 'I', N, D0, E0, 0.0d0, 0.0d0, 2, 4, EPS, .true.)

  ! A singleton block that DLARRE's test D > VL keeps and DLARRD's test VL < D - PIVMIN drops
  ! (PIVMIN = SAFMIN*EMAX**2 is about 2E-8 here): the eigenvalue lists of the two disagree, and
  ! the reference stores the singleton over the first slot of the next block
  N = 5
  D0(1:5) = (/ 1.0d0, 1.5d0, 1.5d0, 0.0d0, 0.0d0 /)
  E0(1:4) = (/ 0.0d0, 0.25d0, 0.0d0, 1.0d150 /)
  call run('misaligned_singleton', 'V', N, D0, E0, 1.0d0 - 1.0d-8, 2.0d0, 1, N, EPS, .true.)

  ! Bisection block whose first shift, at the left end, has too much element growth: the
  ! retry moves SIGMA left by TAU = MAX(WGAP(WBEGIN), AVGAP)/2
  N = 10
  D0(1:10) = (/ 4.0d0, 0.5d0, 3.0d0, 0.5d0, 0.5d0, 3.0d0, 3.0d0, 1.0d0, 2.0d0, 2.5d0 /)
  E0(1:9) = (/ 0.5d0, 2.0d0, 1.5d0, 1.0d0, 1.0d0, 1.0d0, 1.5d0, 1.5d0, 1.0d0 /)
  call run('retry_bisect_left', 'I', N, D0, E0, 0.0d0, 0.0d0, 2, 4, EPS, .true.)

  ! A large diagonal shift (2**36): WERR(WBEGIN), about SQRT(EPS)*|W|, exceeds the gaps, so
  ! TAU = WERR(WBEGIN); the shifts SIGMA and SIGMA-TAU are both rejected for element growth, and
  ! the third try, SIGMA-TAU-2*TAU, is accepted
  N = 7
  D0(1:7) = (/ 2.5d0, 2.5d0, 1.5d0, 3.5d0, 3.5d0, 0.5d0, 0.5d0 /)
  D0(1:7) = D0(1:7) + 68719476736.0d0
  E0(1:6) = (/ 3.0d0, 3.0d0, 1.5d0, 1.5d0, 1.0d0, 1.0d0 /)
  call run('retry_twice_werr', 'I', N, D0, E0, 0.0d0, 0.0d0, 5, 6, EPS, .true.)

  ! The same at the right end (shift 2**29): TAU = WERR(WEND), one retry
  N = 12
  D0(1:12) = (/ 1.0d0, 0.5d0, 1.5d0, 1.0d0, 2.5d0, 3.0d0, 3.0d0, 3.0d0, 3.0d0, 2.5d0, &
    0.5d0, 0.5d0 /)
  D0(1:12) = D0(1:12) + 536870912.0d0
  E0(1:11) = (/ 2.5d0, 0.5d0, 2.5d0, 2.0d0, 3.0d0, 3.0d0, 1.0d0, 0.5d0, 1.0d0, 1.5d0, 2.0d0 /)
  call run('retry_right_werr', 'I', N, D0, E0, 0.0d0, 0.0d0, 1, 3, EPS, .true.)

  ! All eigenvalues near -9E11 with a spread of a few units: the computed Gerschgorin bound
  ! rounds past the extreme eigenvalue, the dqds shift there is indefinite, and the retry
  ! TAU = 2*EPS*|SIGMA| exceeds SPDIAM*EPS*N + 2*PIVMIN
  N = 6
  D0(1:6) = (/ -892568272897.1437d0, -892568272897.8142d0, -892568272897.545d0, &
    -892568272898.0634d0, -892568272898.5101d0, -892568272897.3213d0 /)
  E0(1:5) = (/ -1.1437301635742188d0, -0.6704998016357422d0, -0.8745231926441193d0, &
    -1.1888631582260132d0, 1.3212584257125854d0 /)
  call run('retry_dqds_large_shift', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, EPS, .true.)

contains

  subroutine run(name, range, n, d0, e0, vl0, vu0, il, iu, thresh, tryrac)
    character(*), intent(in) :: name
    character, intent(in) :: range
    integer, intent(in) :: n, il, iu
    double precision, intent(in) :: d0(*), e0(*), vl0, vu0, thresh
    logical, intent(in) :: tryrac
    double precision :: D(NMAX), E(NMAX), E2(NMAX), W(NMAX), WERR(NMAX), WGAP(NMAX)
    double precision :: GERS(2*NMAX), WORK(6*NMAX)
    integer :: ISPLIT(NMAX), IBLOCK(NMAX), INDEXW(NMAX), IWORK(5*NMAX)
    double precision :: VL, VU, RTOL1, RTOL2, PIVMIN
    integer :: NSPLIT, M, INFO, J, NP

    D = 0.0d0
    E = 0.0d0
    E2 = 0.0d0
    W = 0.0d0
    WERR = 0.0d0
    WGAP = 0.0d0
    GERS = 0.0d0
    WORK = 0.0d0
    ISPLIT = 0
    IBLOCK = 0
    INDEXW = 0
    IWORK = 0
    PIVMIN = 0.0d0
    do J = 1, n
      D(J) = d0(J)
    end do
    do J = 1, n - 1
      E(J) = e0(J)
      E2(J) = E(J)**2
    end do
    VL = vl0
    VU = vu0
    if( tryrac ) then
      RTOL1 = sqrt(EPS)
      RTOL2 = max( sqrt(EPS)*5.0d-3, 4.0d0*EPS )
    else
      RTOL1 = 4.0d0*EPS
      RTOL2 = 4.0d0*EPS
    end if

    call DLARRE( range, n, VL, VU, il, iu, D, E, E2, RTOL1, RTOL2, thresh, &
                 NSPLIT, ISPLIT, M, W, WERR, WGAP, IBLOCK, INDEXW, GERS, &
                 PIVMIN, WORK, IWORK, INFO )

    NP = max( n, 1 )
    call begin_test(name)
    call print_char('range', range)
    call print_int('n', n)
    call print_int('il', il)
    call print_int('iu', iu)
    call print_scalar('vl0', vl0)
    call print_scalar('vu0', vu0)
    call print_scalar('spltol', thresh)
    call print_array('d0', d0, NP)
    call print_array('e0', e0, NP)
    call print_int('info', INFO)
    call print_int('nsplit', NSPLIT)
    call print_int('m', M)
    call print_scalar('vl', VL)
    call print_scalar('vu', VU)
    call print_scalar('pivmin', PIVMIN)
    call print_scalar('rtol1', RTOL1)
    call print_scalar('rtol2', RTOL2)
    call print_int_array('isplit', ISPLIT, NP)
    call print_array('d', D, NP)
    call print_array('e', E, NP)
    call print_array('e2', E2, NP)
    call print_array('w', W, NP)
    call print_array('werr', WERR, NP)
    call print_array('wgap', WGAP, NP)
    call print_int_array('iblock', IBLOCK, NP)
    call print_int_array('indexw', INDEXW, NP)
    call print_array('gers', GERS, 2*NP)
    call end_test()
  end subroutine

end program
