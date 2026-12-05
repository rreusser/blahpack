program test_zlarft
  use test_utils
  implicit none

  complex*16 :: V(25), T(9), tau(5)
  double precision :: V_real(50), T_real(18), tau_real(10)
  equivalence (V, V_real)
  equivalence (T, T_real)
  equivalence (tau, tau_real)
  integer :: i

  ! Test 1: Forward, Columnwise, n=4, k=2
  ! V is 4x2 (unit lower triangular in first k rows):
  !   V = [1    0   ]
  !       [v1   1   ]
  !       [v1   v2  ]
  !       [v1   v2  ]
  V = (0.0d0, 0.0d0)
  V(1) = (1.0d0, 0.0d0)  ! V(1,1)
  V(2) = (0.3d0, 0.2d0)  ! V(2,1)
  V(3) = (-0.5d0, 0.1d0) ! V(3,1)
  V(4) = (0.4d0, -0.3d0) ! V(4,1)
  V(5) = (0.0d0, 0.0d0)  ! V(1,2)
  V(6) = (1.0d0, 0.0d0)  ! V(2,2)
  V(7) = (0.6d0, -0.4d0) ! V(3,2)
  V(8) = (-0.2d0, 0.5d0) ! V(4,2)
  tau(1) = (1.2d0, -0.3d0)
  tau(2) = (1.5d0, 0.4d0)
  T = (0.0d0, 0.0d0)
  call zlarft('F', 'C', 4, 2, V, 4, tau, T, 3)
  call begin_test('zlarft_fwd_col')
  call print_array('T', T_real, 12)
  call end_test()

  ! Test 2: Forward, Columnwise, n=5, k=3
  V = (0.0d0, 0.0d0)
  ! Column 1
  V(1) = (1.0d0, 0.0d0)
  V(2) = (0.2d0, 0.1d0)
  V(3) = (-0.3d0, 0.4d0)
  V(4) = (0.5d0, -0.2d0)
  V(5) = (0.1d0, 0.6d0)
  ! Column 2
  V(6) = (0.0d0, 0.0d0)
  V(7) = (1.0d0, 0.0d0)
  V(8) = (0.4d0, -0.5d0)
  V(9) = (-0.1d0, 0.3d0)
  V(10) = (0.7d0, 0.2d0)
  ! Column 3
  V(11) = (0.0d0, 0.0d0)
  V(12) = (0.0d0, 0.0d0)
  V(13) = (1.0d0, 0.0d0)
  V(14) = (0.3d0, 0.1d0)
  V(15) = (-0.2d0, 0.8d0)
  tau(1) = (1.1d0, 0.2d0)
  tau(2) = (1.3d0, -0.1d0)
  tau(3) = (1.6d0, 0.5d0)
  T = (0.0d0, 0.0d0)
  call zlarft('F', 'C', 5, 3, V, 5, tau, T, 3)
  call begin_test('zlarft_fwd_col_5x3')
  call print_array('T', T_real, 18)
  call end_test()

  ! Test 3: tau(1)=0 (first reflector is identity)
  V = (0.0d0, 0.0d0)
  V(1) = (1.0d0, 0.0d0)
  V(2) = (0.3d0, 0.2d0)
  V(3) = (-0.5d0, 0.1d0)
  V(4) = (0.4d0, -0.3d0)
  V(5) = (0.0d0, 0.0d0)
  V(6) = (1.0d0, 0.0d0)
  V(7) = (0.6d0, -0.4d0)
  V(8) = (-0.2d0, 0.5d0)
  tau(1) = (0.0d0, 0.0d0)
  tau(2) = (1.5d0, 0.4d0)
  T = (0.0d0, 0.0d0)
  call zlarft('F', 'C', 4, 2, V, 4, tau, T, 3)
  call begin_test('zlarft_tau_zero')
  call print_array('T', T_real, 12)
  call end_test()

  ! Test 4: Backward, Columnwise, n=4, k=2
  ! For backward:
  !   V = [v1   v2  ]
  !       [v1   v2  ]
  !       [ 1   v2  ]
  !       [ 0    1  ]
  V = (0.0d0, 0.0d0)
  V(1) = (0.3d0, 0.2d0)  ! V(1,1)
  V(2) = (-0.5d0, 0.1d0) ! V(2,1)
  V(3) = (1.0d0, 0.0d0)  ! V(3,1)
  V(4) = (0.0d0, 0.0d0)  ! V(4,1)
  V(5) = (0.6d0, -0.4d0) ! V(1,2)
  V(6) = (-0.2d0, 0.5d0) ! V(2,2)
  V(7) = (0.4d0, -0.3d0) ! V(3,2)
  V(8) = (1.0d0, 0.0d0)  ! V(4,2)
  tau(1) = (1.2d0, -0.3d0)
  tau(2) = (1.5d0, 0.4d0)
  T = (0.0d0, 0.0d0)
  call zlarft('B', 'C', 4, 2, V, 4, tau, T, 3)
  call begin_test('zlarft_bwd_col')
  call print_array('T', T_real, 12)
  call end_test()

  ! Test 5: Forward, Rowwise, n=4, k=2
  ! V is 2x4 (unit upper triangular in first k columns):
  !   V = [ 1   v1  v1  v1 ]
  !       [ 0    1  v2  v2 ]
  ! Stored col-major in memory with LDV=2
  V = (0.0d0, 0.0d0)
  V(1) = (1.0d0, 0.0d0)  ! V(1,1)
  V(2) = (0.0d0, 0.0d0)  ! V(2,1)
  V(3) = (0.3d0, 0.2d0)  ! V(1,2)
  V(4) = (1.0d0, 0.0d0)  ! V(2,2)
  V(5) = (-0.5d0, 0.1d0) ! V(1,3)
  V(6) = (0.6d0, -0.4d0) ! V(2,3)
  V(7) = (0.4d0, -0.3d0) ! V(1,4)
  V(8) = (-0.2d0, 0.5d0) ! V(2,4)
  tau(1) = (1.2d0, -0.3d0)
  tau(2) = (1.5d0, 0.4d0)
  T = (0.0d0, 0.0d0)
  call zlarft('F', 'R', 4, 2, V, 2, tau, T, 3)
  call begin_test('zlarft_fwd_row')
  call print_array('T', T_real, 12)
  call end_test()

  ! Test 6: Backward, Rowwise, n=4, k=2
  ! V is 2x4 (unit lower triangular in last k columns):
  !   V = [ v1  v1  1   0 ]
  !       [ v2  v2  v2  1 ]
  V = (0.0d0, 0.0d0)
  V(1) = (0.3d0, 0.2d0)   ! V(1,1)
  V(2) = (0.6d0, -0.4d0)  ! V(2,1)
  V(3) = (-0.5d0, 0.1d0)  ! V(1,2)
  V(4) = (-0.2d0, 0.5d0)  ! V(2,2)
  V(5) = (1.0d0, 0.0d0)   ! V(1,3)
  V(6) = (0.4d0, -0.3d0)  ! V(2,3)
  V(7) = (0.0d0, 0.0d0)   ! V(1,4)
  V(8) = (1.0d0, 0.0d0)   ! V(2,4)
  tau(1) = (1.2d0, -0.3d0)
  tau(2) = (1.5d0, 0.4d0)
  T = (0.0d0, 0.0d0)
  call zlarft('B', 'R', 4, 2, V, 2, tau, T, 3)
  call begin_test('zlarft_bwd_row')
  call print_array('T', T_real, 12)
  call end_test()

  ! Recursive cases (LAPACK 3.12.1 splits K in halves): K = 5, 8, 13 with
  ! N > K for every DIRECT/STOREV combination. The unit diagonal and the
  ! unused triangle of V hold 99+99i so that any read of them shows up in T.
  call run_case('F', 'C', 9, 5, 'zlarft_rec_fwd_col_9x5')
  call run_case('F', 'R', 9, 5, 'zlarft_rec_fwd_row_9x5')
  call run_case('B', 'C', 9, 5, 'zlarft_rec_bwd_col_9x5')
  call run_case('B', 'R', 9, 5, 'zlarft_rec_bwd_row_9x5')
  call run_case('F', 'C', 11, 8, 'zlarft_rec_fwd_col_11x8')
  call run_case('F', 'R', 11, 8, 'zlarft_rec_fwd_row_11x8')
  call run_case('B', 'C', 11, 8, 'zlarft_rec_bwd_col_11x8')
  call run_case('B', 'R', 11, 8, 'zlarft_rec_bwd_row_11x8')
  call run_case('F', 'C', 17, 13, 'zlarft_rec_fwd_col_17x13')
  call run_case('F', 'R', 17, 13, 'zlarft_rec_fwd_row_17x13')
  call run_case('B', 'C', 17, 13, 'zlarft_rec_bwd_col_17x13')
  call run_case('B', 'R', 17, 13, 'zlarft_rec_bwd_row_17x13')

contains

  subroutine run_case(direct, storev, n, k, name)
    character, intent(in) :: direct, storev
    integer, intent(in) :: n, k
    character(*), intent(in) :: name
    complex*16 :: VV(400), TT(169), TTAU(13)
    double precision :: VV_r(800), TT_r(338), TTAU_r(26)
    equivalence (VV, VV_r)
    equivalence (TT, TT_r)
    equivalence (TTAU, TTAU_r)
    integer :: i, j, d, ldv
    ! Compact storage: LDV = N (STOREV='C', N-by-K) or K (STOREV='R', K-by-N),
    ! LDT = K, so the printed arrays are exactly the JS column-major arrays.
    if (storev == 'C') then
      ldv = n
    else
      ldv = k
    end if
    VV = (0.0d0, 0.0d0)
    TT = (0.0d0, 0.0d0)
    do j = 1, k
      TTAU(j) = dcmplx(1.0d0 + dble(mod(3*j, 7)) / 8.0d0, dble(mod(2*j, 5)) / 8.0d0 - 0.25d0)
      if (direct == 'F') then
        d = j
      else
        d = n - k + j
      end if
      do i = 1, n
        if ((direct == 'F' .and. i <= d) .or. (direct == 'B' .and. i >= d)) then
          call setv(storev, VV, ldv, i, j, dcmplx(99.0d0, 99.0d0))
        else
          call setv(storev, VV, ldv, i, j, dcmplx(dble(mod(5*i + 3*j, 11)) / 8.0d0 - 0.625d0, &
               dble(mod(2*i + 7*j, 9)) / 8.0d0 - 0.5d0))
        end if
      end do
    end do
    call ZLARFT(direct, storev, n, k, VV, ldv, TTAU, TT, k)
    call begin_test(name)
    call print_array('V', VV_r, 2*n*k)
    call print_array('TAU', TTAU_r, 2*k)
    call print_array('T', TT_r, 2*k*k)
    call end_test()
  end subroutine

  subroutine setv(storev, VV, ldv, i, j, val)
    character, intent(in) :: storev
    complex*16, intent(inout) :: VV(*)
    integer, intent(in) :: ldv, i, j
    complex*16, intent(in) :: val
    if (storev == 'C') then
      VV(i + (j-1)*ldv) = val
    else
      VV(j + (i-1)*ldv) = val
    end if
  end subroutine

end program
