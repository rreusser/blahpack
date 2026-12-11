program test_dstemr
  use test_utils
  implicit none

  integer, parameter :: NMAX = 60
  double precision :: D0(NMAX), E0(NMAX)
  double precision :: D(NMAX), E(NMAX), W(NMAX), Z(NMAX, NMAX), WORK(18*NMAX)
  integer :: ISUPPZ(2*NMAX), IWORK(10*NMAX)
  integer :: I, N, M, INFO
  double precision :: X(2*NMAX)
  integer :: ISEED4(4)
  logical :: TRYRAC

  ! N = 0: quick return
  call run('n0', 'V', 'A', 0, D0, E0, 0.0d0, 0.0d0, 1, 0, .true.)

  ! N = 1
  D0(1) = 3.5d0
  E0(1) = 7.0d0
  call run('n1_all_v', 'V', 'A', 1, D0, E0, 0.0d0, 0.0d0, 1, 1, .true.)
  call run('n1_all_n', 'N', 'A', 1, D0, E0, 0.0d0, 0.0d0, 1, 1, .true.)
  call run('n1_value_in', 'V', 'V', 1, D0, E0, 3.0d0, 4.0d0, 1, 1, .true.)
  call run('n1_value_out', 'V', 'V', 1, D0, E0, 4.0d0, 5.0d0, 1, 1, .true.)
  call run('n1_value_edge', 'V', 'V', 1, D0, E0, 3.5d0, 5.0d0, 1, 1, .true.)
  call run('n1_index', 'V', 'I', 1, D0, E0, 0.0d0, 0.0d0, 1, 1, .true.)
  call run('n1_value_top', 'V', 'V', 1, D0, E0, 3.0d0, 3.5d0, 1, 1, .true.)

  ! N = 2 (DLAE2 / DLAEV2)
  D0(1) = 1.0d0
  D0(2) = 3.0d0
  E0(1) = 0.5d0
  call run('n2_all_v', 'V', 'A', 2, D0, E0, 0.0d0, 0.0d0, 1, 2, .true.)
  call run('n2_all_n', 'N', 'A', 2, D0, E0, 0.0d0, 0.0d0, 1, 2, .true.)
  call run('n2_value_lo', 'V', 'V', 2, D0, E0, 0.0d0, 2.0d0, 1, 2, .true.)
  call run('n2_value_hi', 'V', 'V', 2, D0, E0, 2.0d0, 4.0d0, 1, 2, .true.)
  call run('n2_index_1', 'V', 'I', 2, D0, E0, 0.0d0, 0.0d0, 1, 1, .true.)
  call run('n2_index_2', 'V', 'I', 2, D0, E0, 0.0d0, 0.0d0, 2, 2, .true.)
  call run('n2_index_2_n', 'N', 'I', 2, D0, E0, 0.0d0, 0.0d0, 2, 2, .true.)
  ! Larger eigenvalue first in absolute value is negative: no swap
  D0(1) = -3.0d0
  D0(2) = 1.0d0
  E0(1) = 0.5d0
  call run('n2_neg_v', 'V', 'A', 2, D0, E0, 0.0d0, 0.0d0, 1, 2, .true.)
  call run('n2_neg_n', 'N', 'A', 2, D0, E0, 0.0d0, 0.0d0, 1, 2, .true.)
  ! Diagonal 2x2: SN = 0 (support is one row)
  D0(1) = 2.0d0
  D0(2) = 5.0d0
  E0(1) = 0.0d0
  call run('n2_diag', 'V', 'A', 2, D0, E0, 0.0d0, 0.0d0, 1, 2, .true.)
  D0(1) = 5.0d0
  D0(2) = 2.0d0
  call run('n2_diag_rev', 'V', 'A', 2, D0, E0, 0.0d0, 0.0d0, 1, 2, .true.)
  ! Value ranges with an end exactly at an eigenvalue (2 and 5)
  call run('n2_diag_val_25', 'V', 'V', 2, D0, E0, 2.0d0, 5.0d0, 1, 2, .true.)
  call run('n2_diag_val_12', 'V', 'V', 2, D0, E0, 1.0d0, 2.0d0, 1, 2, .true.)
  call run('n2_diag_val_56', 'V', 'V', 2, D0, E0, 5.0d0, 6.0d0, 1, 2, .true.)
  ! Equal eigenvalues: R1 = R2, no swap
  D0(1) = 2.0d0
  D0(2) = 2.0d0
  call run('n2_equal', 'V', 'A', 2, D0, E0, 0.0d0, 0.0d0, 1, 2, .true.)

  ! N = 5, irregular
  N = 5
  do I = 1, N
    D0(I) = 2.0d0 + sin(dble(I))
    E0(I) = 0.5d0 + 0.25d0*cos(dble(I))
  end do
  call run('n5_all_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('n5_all_n', 'N', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('n5_all_v_norac', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .false.)
  call run('n5_all_n_norac', 'N', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .false.)
  call run('n5_index_v', 'V', 'I', N, D0, E0, 0.0d0, 0.0d0, 2, 4, .true.)
  call run('n5_index_n', 'N', 'I', N, D0, E0, 0.0d0, 0.0d0, 2, 4, .true.)
  call run('n5_value_v', 'V', 'V', N, D0, E0, 1.5d0, 2.8d0, 1, N, .true.)
  call run('n5_value_n', 'N', 'V', N, D0, E0, 1.5d0, 2.8d0, 1, N, .true.)
  call run('n5_value_empty', 'V', 'V', N, D0, E0, 10.0d0, 20.0d0, 1, N, .true.)

  ! Relatively robust (graded, diagonally dominant): DLARRR accepts, DLARRJ refines
  N = 6
  do I = 1, N
    D0(I) = 10.0d0**(I-1)
    E0(I) = 0.1d0 * 10.0d0**(I-1)
  end do
  call run('graded_all_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('graded_all_n', 'N', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('graded_index_v', 'V', 'I', N, D0, E0, 0.0d0, 0.0d0, 2, 5, .true.)
  call run('graded_value_n', 'N', 'V', N, D0, E0, 5.0d0, 2000.0d0, 1, N, .true.)
  call run('graded_all_v_norac', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .false.)
  ! Only the last row breaks the relative-robustness test of DLARRR
  D0(N) = 10.0d0
  call run('graded_lastbad_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)

  ! Splits: a singleton first block, a block of 3, a block of 4; spectra interleave
  N = 8
  do I = 1, N
    D0(I) = dble(9 - I) + 0.3d0*sin(dble(3*I))
    E0(I) = 0.7d0 + 0.1d0*cos(dble(2*I))
  end do
  E0(1) = 0.0d0
  E0(4) = 1.0d-300
  call run('split_all_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('split_all_n', 'N', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('split_index_v', 'V', 'I', N, D0, E0, 0.0d0, 0.0d0, 2, 6, .true.)
  call run('split_value_v', 'V', 'V', N, D0, E0, 2.5d0, 6.6d0, 1, N, .true.)
  call run('split_value_n', 'N', 'V', N, D0, E0, 2.5d0, 6.6d0, 1, N, .false.)

  ! Split graded blocks with TRYRAC: DLARRJ runs block by block
  N = 7
  D0(1:7) = (/ 1.0d0, 10.0d0, 100.0d0, 0.5d0, 5.0d0, 50.0d0, 500.0d0 /)
  E0(1:6) = (/ 0.1d0, 1.0d0, 0.0d0, 0.05d0, 0.5d0, 5.0d0 /)
  call run('split_graded_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('split_graded_n', 'N', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('split_graded_idx', 'V', 'I', N, D0, E0, 0.0d0, 0.0d0, 4, 7, .true.)
  call run('split_graded_val', 'V', 'V', N, D0, E0, 20.0d0, 600.0d0, 1, N, .true.)
  ! The first block has no eigenvalue in the range
  call run('split_graded_val_hi', 'V', 'V', N, D0, E0, 200.0d0, 600.0d0, 1, N, .true.)
  call run('split_graded_val_hi_n', 'N', 'V', N, D0, E0, 200.0d0, 600.0d0, 1, N, .true.)

  ! Wilkinson W11+: pairs of nearly equal eigenvalues (clusters)
  N = 11
  do I = 1, N
    D0(I) = abs(dble(I - 6))
    E0(I) = 1.0d0
  end do
  call run('wilk11_all_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('wilk11_all_n', 'N', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('wilk11_index_v', 'V', 'I', N, D0, E0, 0.0d0, 0.0d0, 8, 11, .true.)
  call run('wilk11_value_v', 'V', 'V', N, D0, E0, 3.0d0, 6.0d0, 1, N, .true.)
  call run('wilk11_index_top_n', 'N', 'I', N, D0, E0, 0.0d0, 0.0d0, 11, 11, .false.)

  ! Glued Wilkinson: two W6+ copies glued by a small off-diagonal
  N = 12
  do I = 1, 6
    D0(I) = abs(dble(I) - 3.5d0)
    D0(I+6) = D0(I)
    E0(I) = 1.0d0
    E0(I+6) = 1.0d0
  end do
  E0(6) = 1.0d-8
  call run('glued_all_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('glued_index_v', 'V', 'I', N, D0, E0, 0.0d0, 0.0d0, 4, 9, .true.)

  ! 1-2-1 matrix
  N = 10
  do I = 1, N
    D0(I) = 2.0d0
    E0(I) = -1.0d0
  end do
  call run('toeplitz_all_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('toeplitz_value_v', 'V', 'V', N, D0, E0, 3.0d0, 5.0d0, 1, N, .false.)

  ! Tiny norm: scaled up by RMIN / TNRM
  N = 5
  do I = 1, N
    D0(I) = 1.0d-160 * (2.0d0 + sin(dble(I)))
    E0(I) = 1.0d-160 * (0.5d0 + 0.25d0*cos(dble(I)))
  end do
  call run('tiny_all_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('tiny_value_n', 'N', 'V', N, D0, E0, 1.5d-160, 2.8d-160, 1, N, .true.)

  ! Huge norm: scaled down by RMAX / TNRM
  do I = 1, N
    D0(I) = 1.0d100 * (2.0d0 + sin(dble(I)))
    E0(I) = 1.0d100 * (0.5d0 + 0.25d0*cos(dble(I)))
  end do
  call run('huge_all_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('huge_value_v', 'V', 'V', N, D0, E0, 1.5d100, 2.8d100, 1, N, .true.)

  ! Only the last diagonal element is huge: it alone sets the scaling
  N = 5
  D0(1:5) = (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0, 1.0d100 /)
  E0(1:4) = 0.5d0
  call run('huge_last_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)

  ! Subnormal, relatively robust matrix of order 60: scaled up, and DLARRJ's
  ! iteration limit comes from the scaled norm
  N = 60
  do I = 1, N
    D0(I) = (dble(I) + 0.37d0*sin(dble(I-1))) * 1.0d-313
    E0(I) = 0.1d0 * (1.0d0 + 0.5d0*cos(dble(I-1))) * 1.0d-313
  end do
  call run('subnormal_idx_v', 'V', 'I', N, D0, E0, 0.0d0, 0.0d0, 1, 1, .true.)

  ! One block with two eigenvalues near 3 (2e-15 apart) that come out of
  ! DLARRE in decreasing order: with NSPLIT = 1 they are not sorted
  N = 11
  D0(1:11) = (/ 4.0d0, 4.0d0, 4.0d0, 3.0d0, 3.0d0, 4.0d0, 3.0d0, 4.0d0, &
                4.0d0, 2.0d0, 3.0d0 /)
  E0(1:10) = (/ 0.3240269733704752d0, 0.4935706660587204d0, &
                0.3108412787834375d0, 4.187162916263176d-9, &
                0.0868667406434504d0, 9.273372967389121d-10, &
                2.2490182575997984d-9, 9.872645274676684d-9, &
                5.657224755574588d-9, 2.6105125120889922d-9 /)
  call run('unsorted_n', 'N', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)

  ! Zero matrix (TNRM = 0: no scaling)
  N = 4
  do I = 1, N
    D0(I) = 0.0d0
    E0(I) = 0.0d0
  end do
  call run('zero_all_v', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)

  ! Glued Wilkinson W21+ blocks (DLARNV seed 70) where DLARRF finds no new
  ! representation for a cluster: DLARRV fails with -2, INFO = 22
  N = 48
  ISEED4 = (/ 70, 4, 7, 1 /)
  call DLARNV( 1, ISEED4, 2*N, X )
  do I = 1, N
    D0(I) = dble(abs(mod(I-1,21)-10))
    E0(I) = 1.0d0
    if (mod(I,21)==0) E0(I) = 10.0d0**(-X(I)*14)
  end do
  call run('dlarrv_fails', 'V', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)
  call run('dlarrv_fails_n', 'N', 'A', N, D0, E0, 0.0d0, 0.0d0, 1, N, .true.)

  ! Workspace query (LWORK = -1) and Z-column query (NZC = -1)
  N = 5
  do I = 1, N
    D0(I) = 2.0d0 + sin(dble(I))
    E0(I) = 0.5d0 + 0.25d0*cos(dble(I))
  end do
  call query('query_lwork_v', 'V', 'A', -1, N, 0.0d0, 0.0d0, 1, N)
  call query('query_lwork_n', 'N', 'A', -1, N, 0.0d0, 0.0d0, 1, N)
  call query('query_nzc_all', 'V', 'A', 18*NMAX, -1, 0.0d0, 0.0d0, 1, N)
  call query('query_nzc_index', 'V', 'I', 18*NMAX, -1, 0.0d0, 0.0d0, 2, 4)
  call query('query_nzc_value', 'V', 'V', 18*NMAX, -1, 1.5d0, 2.8d0, 1, N)
  call query('query_nzc_novec', 'N', 'V', 18*NMAX, -1, 1.5d0, 2.8d0, 1, N)
  ! Only the last row has an eigenvalue in the range
  D0(1:5) = (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0, 10.0d0 /)
  E0(1:4) = 0.1d0
  call query('query_nzc_value_last', 'V', 'V', 18*NMAX, -1, 5.0d0, 11.0d0, 1, N)

contains

  subroutine run(name, jobz, range, nn, D0, E0, vl, vu, il, iu, rac)
    character(len=*), intent(in) :: name
    character, intent(in) :: jobz, range
    integer, intent(in) :: nn, il, iu
    double precision, intent(in) :: D0(*), E0(*), vl, vu
    logical, intent(in) :: rac
    double precision :: zp(NMAX*NMAX)
    integer :: j, k, nzc

    D = 0.0d0
    E = 0.0d0
    W = 0.0d0
    Z = 0.0d0
    ISUPPZ = 0
    if (nn > 0) then
      D(1:nn) = D0(1:nn)
      E(1:nn) = E0(1:nn)
      E(nn) = 0.0d0
    end if
    nzc = max(1, nn)
    TRYRAC = rac
    M = -1
    call DSTEMR(jobz, range, nn, D, E, vl, vu, il, iu, M, W, Z, NMAX, &
      nzc, ISUPPZ, TRYRAC, WORK, 18*NMAX, IWORK, 10*NMAX, INFO)
    call begin_test(name)
    call print_char('jobz', jobz)
    call print_char('range', range)
    call print_int('n', nn)
    call print_array('d_in', D0, nn)
    call print_array('e_in', E0, max(nn-1, 0))
    call print_scalar('vl', vl)
    call print_scalar('vu', vu)
    call print_int('il', il)
    call print_int('iu', iu)
    if (rac) then
      call print_int('tryrac_in', 1)
    else
      call print_int('tryrac_in', 0)
    end if
    call print_int('info', INFO)
    call print_int('m', M)
    call print_array('w_all', W, nn)
    if (TRYRAC) then
      call print_int('tryrac', 1)
    else
      call print_int('tryrac', 0)
    end if
    if (M > 0) then
      call print_array('w', W, M)
      k = 0
      do j = 1, M
        zp(k+1:k+nn) = Z(1:nn, j)
        k = k + nn
      end do
      if (jobz == 'V') then
        call print_array('z', zp, nn*M)
        call print_int_array('isuppz', ISUPPZ, 2*M)
      end if
    end if
    call print_scalar('work1', WORK(1))
    call print_int('iwork1', IWORK(1))
    call end_test()
  end subroutine

  subroutine query(name, jobz, range, lw, nzc, vl, vu, il, iu)
    character(len=*), intent(in) :: name
    character, intent(in) :: jobz, range
    integer, intent(in) :: lw, nzc, il, iu
    double precision, intent(in) :: vl, vu
    integer :: nn

    nn = 5
    D(1:nn) = D0(1:nn)
    E(1:nn) = E0(1:nn)
    WORK(1) = 0.0d0
    IWORK(1) = 0
    Z(1,1) = 0.0d0
    TRYRAC = .true.
    M = -1
    call DSTEMR(jobz, range, nn, D, E, vl, vu, il, iu, M, W, Z, NMAX, &
      nzc, ISUPPZ, TRYRAC, WORK, lw, IWORK, 10*NMAX, INFO)
    call begin_test(name)
    call print_char('jobz', jobz)
    call print_char('range', range)
    call print_int('n', nn)
    call print_array('d_in', D0, nn)
    call print_array('e_in', E0, nn-1)
    call print_scalar('vl', vl)
    call print_scalar('vu', vu)
    call print_int('il', il)
    call print_int('iu', iu)
    call print_int('lwork', lw)
    call print_int('nzc', nzc)
    call print_int('info', INFO)
    call print_int('m', M)
    call print_scalar('work1', WORK(1))
    call print_int('iwork1', IWORK(1))
    call print_scalar('z11', Z(1,1))
    call end_test()
  end subroutine

end program
