program test_zstemr
  ! ZSTEMR on small symmetric tridiagonal matrices: every JOBZ/RANGE pair,
  ! the N = 0, 1, 2 paths, split and clustered spectra, TRYRAC true and
  ! false, scaling of tiny and huge matrices, and the NZC = -1 query.
  ! Each case prints INFO, M, W(1:M), Z(1:N,1:M) (packed, interleaved re/im),
  ! ISUPPZ(1:2*M), TRYRAC on exit, D and E on exit, WORK(1) and IWORK(1);
  ! and the inputs (D_IN, E_IN with E_IN(N) printed as given but set to 0).
  use test_utils
  implicit none

  integer, parameter :: NMAX = 32
  double precision :: d0(NMAX), e0(NMAX)
  integer :: i

  ! N = 0: quick return.
  call run_case('n0', 'V', 'A', 0, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)

  ! N = 1.
  d0(1) = 2.5d0
  call run_case('n1_v_a', 'V', 'A', 1, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 1)
  call run_case('n1_n_a', 'N', 'A', 1, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)
  call run_case('n1_v_i', 'V', 'I', 1, d0, e0, 0.0d0, 0.0d0, 1, 1, .true., 1)
  call run_case('n1_v_v_in', 'V', 'V', 1, d0, e0, 2.0d0, 3.0d0, 0, 0, .true., 1)
  call run_case('n1_v_v_out', 'V', 'V', 1, d0, e0, 3.0d0, 4.0d0, 0, 0, .true., 1)
  call run_case('n1_v_v_edge', 'V', 'V', 1, d0, e0, 2.5d0, 4.0d0, 0, 0, .true., 1)

  ! N = 2: DLAE2 / DLAEV2.
  d0(1) = 1.0d0; d0(2) = 3.0d0; e0(1) = 0.5d0
  call run_case('n2_v_a', 'V', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 2)
  call run_case('n2_n_a', 'N', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)
  call run_case('n2_v_i1', 'V', 'I', 2, d0, e0, 0.0d0, 0.0d0, 1, 1, .true., 1)
  call run_case('n2_v_i2', 'V', 'I', 2, d0, e0, 0.0d0, 0.0d0, 2, 2, .true., 1)
  call run_case('n2_v_v_lo', 'V', 'V', 2, d0, e0, 0.0d0, 2.0d0, 0, 0, .true., 2)
  call run_case('n2_v_v_hi', 'V', 'V', 2, d0, e0, 2.0d0, 5.0d0, 0, 0, .true., 2)
  call run_case('n2_v_v_none', 'V', 'V', 2, d0, e0, 5.0d0, 6.0d0, 0, 0, .true., 2)
  call run_case('n2_n_v_hi', 'N', 'V', 2, d0, e0, 2.0d0, 5.0d0, 0, 0, .true., 0)
  ! Larger eigenvalue (in magnitude) negative: DLAE2's RT1 < RT2, swapped.
  d0(1) = -3.0d0; d0(2) = 1.0d0; e0(1) = 0.5d0
  call run_case('n2_swap_v_a', 'V', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 2)
  call run_case('n2_swap_n_a', 'N', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)
  call run_case('n2_swap_v_i2', 'V', 'I', 2, d0, e0, 0.0d0, 0.0d0, 2, 2, .true., 1)
  ! Diagonal: SN = 0 (vector e_2 first) and CS = 0.
  d0(1) = 3.0d0; d0(2) = 1.0d0; e0(1) = 0.0d0
  call run_case('n2_diag_sn0', 'V', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 2)
  d0(1) = 1.0d0; d0(2) = 3.0d0; e0(1) = 0.0d0
  call run_case('n2_diag_cs0', 'V', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 2)
  d0(1) = -1.0d0; d0(2) = -3.0d0; e0(1) = 0.0d0
  call run_case('n2_diag_swap', 'V', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 2)

  ! N = 1: VU equal to the eigenvalue (the interval is closed on the right).
  d0(1) = 2.5d0
  call run_case('n1_v_v_upper', 'V', 'V', 1, d0, e0, 2.0d0, 2.5d0, 0, 0, .true., 1)
  ! N = 2 with equal eigenvalues: R1 = R2.
  d0(1) = 2.0d0; d0(2) = 2.0d0; e0(1) = 0.0d0
  call run_case('n2_equal_v_a', 'V', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 2)
  call run_case('n2_equal_n_a', 'N', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)
  ! N = 2 diagonal with exact eigenvalues 1 and 3 at the ends of (VL, VU].
  d0(1) = 1.0d0; d0(2) = 3.0d0; e0(1) = 0.0d0
  call run_case('n2_exact_v_13', 'V', 'V', 2, d0, e0, 1.0d0, 3.0d0, 0, 0, .true., 2)
  call run_case('n2_exact_v_01', 'V', 'V', 2, d0, e0, 0.0d0, 1.0d0, 0, 0, .true., 2)
  call run_case('n2_exact_v_34', 'V', 'V', 2, d0, e0, 3.0d0, 4.0d0, 0, 0, .true., 2)
  call run_case('n2_exact_n_13', 'N', 'V', 2, d0, e0, 1.0d0, 3.0d0, 0, 0, .true., 0)

  ! Zero matrix: TNRM = 0, no scaling.
  do i = 1, 3
    d0(i) = 0.0d0
    e0(i) = 0.0d0
  end do
  call run_case('n3_zero_v_a', 'V', 'A', 3, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 3)
  ! Diagonal with equal eigenvalues (three 1x1 blocks): ties in the sort.
  do i = 1, 3
    d0(i) = 2.0d0
  end do
  call run_case('n3_diag_equal_v_a', 'V', 'A', 3, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 3)
  ! Diagonal in decreasing order: the sort swaps the first and last vectors.
  d0(1) = 3.0d0; d0(2) = 2.0d0; d0(3) = 1.0d0
  call run_case('n3_diag_desc_v_a', 'V', 'A', 3, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 3)
  call run_case('n3_diag_desc_n_a', 'N', 'A', 3, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)

  ! 6x6 irregular, well separated eigenvalues.
  do i = 1, 6
    d0(i) = 2.0d0 + sin(dble(i))
    e0(i) = 0.5d0 + 0.3d0*cos(dble(i))
  end do
  call run_case('n6_v_a', 'V', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 6)
  call run_case('n6_v_a_norac', 'V', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .false., 6)
  call run_case('n6_n_a', 'N', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)
  call run_case('n6_n_a_norac', 'N', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .false., 0)
  call run_case('n6_v_i', 'V', 'I', 6, d0, e0, 0.0d0, 0.0d0, 2, 4, .true., 3)
  call run_case('n6_n_i', 'N', 'I', 6, d0, e0, 0.0d0, 0.0d0, 2, 4, .true., 0)
  call run_case('n6_v_v', 'V', 'V', 6, d0, e0, 1.5d0, 3.0d0, 0, 0, .true., 6)
  call run_case('n6_n_v', 'N', 'V', 6, d0, e0, 1.5d0, 3.0d0, 0, 0, .true., 0)
  call run_case('n6_v_v_none', 'V', 'V', 6, d0, e0, 10.0d0, 11.0d0, 0, 0, .true., 6)
  call run_case('n6_n_v_none', 'N', 'V', 6, d0, e0, 10.0d0, 11.0d0, 0, 0, .true., 0)
  ! NZC = -1: workspace/size query of the number of columns of Z.
  call run_case('n6_query_a', 'V', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., -1)
  call run_case('n6_query_v', 'V', 'V', 6, d0, e0, 1.5d0, 3.0d0, 0, 0, .true., -1)
  call run_case('n6_query_i', 'V', 'I', 6, d0, e0, 0.0d0, 0.0d0, 2, 4, .true., -1)
  call run_case('n6_query_n', 'N', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., -1)

  ! Zero diagonal: DLARRR rejects relative accuracy (TRYRAC set false).
  do i = 1, 5
    d0(i) = 0.0d0
    e0(i) = 1.0d0
  end do
  call run_case('n5_zero_diag_v', 'V', 'A', 5, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 5)
  call run_case('n5_zero_diag_n', 'N', 'A', 5, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)

  ! 9x9 that splits into blocks of sizes 4, 1 and 4: the final sort.
  do i = 1, 9
    d0(i) = 1.0d0 + 0.5d0*dble(i) + 0.1d0*sin(dble(3*i))
    e0(i) = 0.4d0 + 0.2d0*cos(dble(2*i))
  end do
  e0(4) = 0.0d0
  e0(5) = 0.0d0
  d0(5) = 2.0d0
  call run_case('n9_split_v_a', 'V', 'A', 9, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 9)
  call run_case('n9_split_n_a', 'N', 'A', 9, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)
  call run_case('n9_split_v_a_norac', 'V', 'A', 9, d0, e0, 0.0d0, 0.0d0, 0, 0, .false., 9)
  call run_case('n9_split_n_a_norac', 'N', 'A', 9, d0, e0, 0.0d0, 0.0d0, 0, 0, .false., 0)
  call run_case('n9_split_v_i', 'V', 'I', 9, d0, e0, 0.0d0, 0.0d0, 3, 7, .true., 5)
  call run_case('n9_split_n_i', 'N', 'I', 9, d0, e0, 0.0d0, 0.0d0, 3, 7, .true., 0)
  call run_case('n9_split_v_v', 'V', 'V', 9, d0, e0, 2.2d0, 4.0d0, 0, 0, .true., 9)
  call run_case('n9_split_n_v', 'N', 'V', 9, d0, e0, 2.2d0, 4.0d0, 0, 0, .true., 0)
  ! Only the first block's eigenvalues are in (VL, VU]: blocks with no
  ! eigenvalue in the TRYRAC refinement loop.
  call run_case('n9_split_v_v_first', 'V', 'V', 9, d0, e0, 1.0d0, 2.6d0, 0, 0, .true., 9)

  ! Wilkinson W21+: close pairs of eigenvalues (clusters, new RRRs).
  do i = 1, 21
    d0(i) = abs(dble(11 - i))
    e0(i) = 1.0d0
  end do
  call run_case('wilk21_v_a', 'V', 'A', 21, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 21)
  call run_case('wilk21_n_a', 'N', 'A', 21, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)
  call run_case('wilk21_v_i', 'V', 'I', 21, d0, e0, 0.0d0, 0.0d0, 15, 21, .true., 7)

  ! W21+ shifted up by 3 (positive definite): clusters with TRYRAC kept.
  do i = 1, 21
    d0(i) = abs(dble(11 - i)) + 3.0d0
    e0(i) = 1.0d0
  end do
  call run_case('wilk21p3_v_a', 'V', 'A', 21, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 21)
  call run_case('wilk21p3_n_a', 'N', 'A', 21, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)
  call run_case('wilk21p3_v_v', 'V', 'V', 21, d0, e0, 10.0d0, 14.5d0, 0, 0, .true., 21)

  ! Two Wilkinson W7+ glued by a tiny off-diagonal: tight clusters.
  do i = 1, 7
    d0(i) = abs(dble(4 - i))
    d0(i+7) = abs(dble(4 - i))
    e0(i) = 1.0d0
    e0(i+7) = 1.0d0
  end do
  e0(7) = 1.0d-7
  call run_case('glued_w7_v_a', 'V', 'A', 14, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 14)
  call run_case('glued_w7_n_a', 'N', 'A', 14, d0, e0, 0.0d0, 0.0d0, 0, 0, .false., 0)

  ! Tiny norm (below RMIN): scaled up, eigenvalues scaled back.
  do i = 1, 6
    d0(i) = 1.0d-150*(2.0d0 + sin(dble(i)))
    e0(i) = 1.0d-150*(0.5d0 + 0.3d0*cos(dble(i)))
  end do
  call run_case('n6_tiny_v_v', 'V', 'V', 6, d0, e0, 1.5d-150, 3.0d-150, 0, 0, .true., 6)
  call run_case('n6_tiny_n_a', 'N', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)

  ! Tiny norm whose largest entry is the last diagonal element.
  do i = 1, 6
    d0(i) = 1.0d-150*(2.0d0 + sin(dble(i)))
    e0(i) = 1.0d-150*(0.5d0 + 0.3d0*cos(dble(i)))
  end do
  d0(6) = 7.0d-150
  call run_case('n6_tiny_last_v_a', 'V', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 6)
  call run_case('n6_tiny_last_n_a', 'N', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)

  ! Norm near underflow (1e-300): scaled up by about 1e154.
  do i = 1, 6
    d0(i) = 1.0d-300*(2.0d0 + sin(dble(i)))
    e0(i) = 1.0d-300*(0.5d0 + 0.3d0*cos(dble(i)))
  end do
  call run_case('n6_under_v_a', 'V', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 6)
  call run_case('n6_under_n_a', 'N', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)
  call run_case('n6_under_v_i', 'V', 'I', 6, d0, e0, 0.0d0, 0.0d0, 1, 3, .true., 3)

  ! Norm near the underflow threshold (subnormal off-diagonal): the iteration
  ! limit of DLARRJ, set by the rescaled norm, binds.
  do i = 1, 12
    d0(i) = 1.243160108788123d-308*(abs(dble(7 - i)) + 2.0d0)
    e0(i) = 1.243160108788123d-308
  end do
  call run_case('n12_subnormal_v_a', 'V', 'A', 12, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 12)
  call run_case('n12_subnormal_n_a', 'N', 'A', 12, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)

  ! One block with two eigenvalues near 3 (2e-15 apart) that come out of
  ! DLARRE in decreasing order: with NSPLIT = 1 they are not sorted.
  d0(1:11) = (/ 4.0d0, 4.0d0, 4.0d0, 3.0d0, 3.0d0, 4.0d0, 3.0d0, 4.0d0, &
                4.0d0, 2.0d0, 3.0d0 /)
  e0(1:11) = (/ 0.3240269733704752d0, 0.4935706660587204d0, &
                0.3108412787834375d0, 4.187162916263176d-9, &
                0.0868667406434504d0, 9.273372967389121d-10, &
                2.2490182575997984d-9, 9.872645274676684d-9, &
                5.657224755574588d-9, 2.6105125120889922d-9, 0.0d0 /)
  call run_case('n11_unsorted_n_a', 'N', 'A', 11, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)

  ! Relatively robust but for a zero last diagonal element (DLARRR on all N rows).
  do i = 1, 6
    d0(i) = 2.0d0 + sin(dble(i))
    e0(i) = 0.5d0 + 0.3d0*cos(dble(i))
  end do
  d0(6) = 0.0d0
  call run_case('n6_lastzero_v_a', 'V', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 6)
  call run_case('n6_lastzero_n_a', 'N', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 0)

  ! Huge norm (above RMAX): scaled down.
  do i = 1, 6
    d0(i) = 1.0d100*(2.0d0 + sin(dble(i)))
    e0(i) = 1.0d100*(0.5d0 + 0.3d0*cos(dble(i)))
  end do
  call run_case('n6_huge_v_a', 'V', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, .true., 6)
  call run_case('n6_huge_n_v', 'N', 'V', 6, d0, e0, 1.5d100, 3.0d100, 0, 0, .true., 0)

contains

  subroutine run_case(name, jobz, range, n, din, ein, vl, vu, il, iu, rac, nzc)
    character(*), intent(in) :: name
    character, intent(in) :: jobz, range
    integer, intent(in) :: n, il, iu, nzc
    double precision, intent(in) :: din(*), ein(*), vl, vu
    logical, intent(in) :: rac
    double precision :: d(NMAX), e(NMAX), w(NMAX), work(18*NMAX)
    complex*16 :: z(NMAX, NMAX)
    double precision :: zp(2*NMAX*NMAX)
    integer :: isuppz(2*NMAX), iwork(10*NMAX), m, info, i, j, k, ldz
    logical :: tryrac

    d = 0.0d0
    e = 0.0d0
    w = 0.0d0
    work = 0.0d0
    iwork = 0
    isuppz = 0
    z = (0.0d0, 0.0d0)
    m = -1
    do j = 1, n
      d(j) = din(j)
      e(j) = ein(j)
    end do
    if (n > 0) e(n) = 0.0d0
    tryrac = rac
    ldz = NMAX
    call ZSTEMR(jobz, range, n, d, e, vl, vu, il, iu, m, w, z, ldz, nzc, &
                isuppz, tryrac, work, 18*NMAX, iwork, 10*NMAX, info)
    call begin_test(name)
    if (n > 0) then
      call print_array('d_in', din, n)
      call print_array('e_in', ein, n)
    end if
    call print_scalar('vl', vl)
    call print_scalar('vu', vu)
    call print_int('il', il)
    call print_int('iu', iu)
    call print_char('jobz', jobz)
    call print_char('range', range)
    if (rac) then
      call print_int('tryrac_in', 1)
    else
      call print_int('tryrac_in', 0)
    end if
    call print_int('info', info)
    call print_int('n', n)
    call print_int('nzc', nzc)
    call print_int('m', m)
    if (tryrac) then
      call print_int('tryrac', 1)
    else
      call print_int('tryrac', 0)
    end if
    call print_scalar('work1', work(1))
    call print_int('iwork1', iwork(1))
    if (nzc == -1) then
      call print_scalar('z11re', dble(z(1,1)))
      call print_scalar('z11im', aimag(z(1,1)))
    else if (m > 0) then
      call print_array('w', w, m)
      if (jobz == 'V') then
        k = 0
        do j = 1, m
          do i = 1, n
            zp(k+1) = dble(z(i,j))
            zp(k+2) = aimag(z(i,j))
            k = k + 2
          end do
        end do
        call print_array('z', zp, 2*n*m)
        call print_int_array('isuppz', isuppz, 2*m)
      end if
    end if
    if (n == 1 .and. jobz == 'V' .and. nzc /= -1) then
      call print_scalar('z11re', dble(z(1,1)))
      call print_int_array('isuppz2', isuppz, 2)
    end if
    if (n > 0) then
      call print_array('d', d, n)
      call print_array('e', e, n)
    end if
    call end_test()
  end subroutine

end program
