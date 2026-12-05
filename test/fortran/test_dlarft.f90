program test_dlarft
  use test_utils
  implicit none

  double precision :: V(6, 6), TAU(3), T(3, 3)

  ! Test 1: Forward, Columnwise, 5x3
  V = 0.0d0
  V(1,1) = 1.0d0
  V(2,1) = 0.5d0; V(2,2) = 1.0d0
  V(3,1) = 0.25d0; V(3,2) = 0.5d0; V(3,3) = 1.0d0
  V(4,1) = 0.125d0; V(4,2) = 0.25d0; V(4,3) = 0.5d0
  V(5,1) = 0.0625d0; V(5,2) = 0.125d0; V(5,3) = 0.25d0

  TAU(1) = 1.2d0; TAU(2) = 1.5d0; TAU(3) = 1.1d0
  T = 0.0d0
  call DLARFT('F', 'C', 5, 3, V, 6, TAU, T, 3)
  call begin_test('fwd_col_5x3')
  call print_matrix('T', T, 3, 3, 3)
  call end_test()

  ! Test 2: Forward, Columnwise, 3x2
  V = 0.0d0
  V(1,1) = 1.0d0
  V(2,1) = 2.0d0; V(2,2) = 1.0d0
  V(3,1) = 3.0d0; V(3,2) = 4.0d0

  TAU(1) = 0.8d0; TAU(2) = 1.2d0
  T = 0.0d0
  call DLARFT('F', 'C', 3, 2, V, 6, TAU, T, 3)
  call begin_test('fwd_col_3x2')
  call print_matrix('T', T, 3, 2, 2)
  call end_test()

  ! Test 3: Backward, Columnwise, 5x2
  V = 0.0d0
  V(1,1) = 0.5d0; V(1,2) = 0.25d0
  V(2,1) = 0.25d0; V(2,2) = 0.125d0
  V(3,1) = 0.125d0; V(3,2) = 0.0625d0
  V(4,1) = 1.0d0; V(4,2) = 0.0d0
  V(5,1) = 0.0d0; V(5,2) = 1.0d0

  TAU(1) = 1.5d0; TAU(2) = 0.9d0
  T = 0.0d0
  call DLARFT('B', 'C', 5, 2, V, 6, TAU, T, 3)
  call begin_test('bwd_col_5x2')
  call print_matrix('T', T, 3, 2, 2)
  call end_test()

  ! Test 4: tau=0 for one reflector
  V = 0.0d0
  V(1,1) = 1.0d0
  V(2,1) = 0.5d0; V(2,2) = 1.0d0
  V(3,1) = 0.25d0; V(3,2) = 0.5d0

  TAU(1) = 1.2d0; TAU(2) = 0.0d0
  T = 0.0d0
  call DLARFT('F', 'C', 3, 2, V, 6, TAU, T, 3)
  call begin_test('fwd_col_tau_zero')
  call print_matrix('T', T, 3, 2, 2)
  call end_test()

  ! Test 5: Forward, Row-wise, 5x3
  ! V is K x N = 3 x 5, upper unit triangular in first K columns
  V = 0.0d0
  V(1,1) = 1.0d0; V(1,2) = 0.5d0; V(1,3) = 0.25d0; V(1,4) = 0.125d0; V(1,5) = 0.0625d0
  V(2,2) = 1.0d0; V(2,3) = 0.5d0; V(2,4) = 0.25d0; V(2,5) = 0.125d0
  V(3,3) = 1.0d0; V(3,4) = 0.5d0; V(3,5) = 0.25d0

  TAU(1) = 1.2d0; TAU(2) = 1.5d0; TAU(3) = 1.1d0
  T = 0.0d0
  call DLARFT('F', 'R', 5, 3, V, 6, TAU, T, 3)
  call begin_test('fwd_row_5x3')
  call print_matrix('T', T, 3, 3, 3)
  call end_test()

  ! Test 6: Forward, Row-wise, 3x2
  V = 0.0d0
  V(1,1) = 1.0d0; V(1,2) = 2.0d0; V(1,3) = 3.0d0
  V(2,2) = 1.0d0; V(2,3) = 4.0d0

  TAU(1) = 0.8d0; TAU(2) = 1.2d0
  T = 0.0d0
  call DLARFT('F', 'R', 3, 2, V, 6, TAU, T, 3)
  call begin_test('fwd_row_3x2')
  call print_matrix('T', T, 3, 2, 2)
  call end_test()

  ! Test 7: Backward, Row-wise, 5x2
  ! V is K x N = 2 x 5, unit triangular at right (columns N-K..N-1)
  V = 0.0d0
  V(1,1) = 0.5d0; V(1,2) = 0.25d0; V(1,3) = 0.125d0; V(1,4) = 1.0d0; V(1,5) = 0.0d0
  V(2,1) = 0.25d0; V(2,2) = 0.125d0; V(2,3) = 0.0625d0; V(2,4) = 0.0d0; V(2,5) = 1.0d0

  TAU(1) = 1.5d0; TAU(2) = 0.9d0
  T = 0.0d0
  call DLARFT('B', 'R', 5, 2, V, 6, TAU, T, 3)
  call begin_test('bwd_row_5x2')
  call print_matrix('T', T, 3, 2, 2)
  call end_test()

  ! Test 8: Backward, Columnwise, tau=0 for first reflector
  V = 0.0d0
  V(1,1) = 0.5d0; V(1,2) = 0.25d0
  V(2,1) = 0.25d0; V(2,2) = 0.125d0
  V(3,1) = 0.125d0; V(3,2) = 0.0625d0
  V(4,1) = 1.0d0; V(4,2) = 0.0d0
  V(5,1) = 0.0d0; V(5,2) = 1.0d0

  TAU(1) = 0.0d0; TAU(2) = 0.9d0
  T = 0.0d0
  call DLARFT('B', 'C', 5, 2, V, 6, TAU, T, 3)
  call begin_test('bwd_col_tau_zero')
  call print_matrix('T', T, 3, 2, 2)
  call end_test()

  ! Recursive cases (LAPACK 3.12.1 splits K in halves): K = 5, 8, 13 with
  ! N > K for every DIRECT/STOREV combination. The unit diagonal and the
  ! unused triangle of V hold 99 so that any read of them shows up in T.
  call run_case('F', 'C', 9, 5, 'rec_fwd_col_9x5')
  call run_case('F', 'R', 9, 5, 'rec_fwd_row_9x5')
  call run_case('B', 'C', 9, 5, 'rec_bwd_col_9x5')
  call run_case('B', 'R', 9, 5, 'rec_bwd_row_9x5')
  call run_case('F', 'C', 11, 8, 'rec_fwd_col_11x8')
  call run_case('F', 'R', 11, 8, 'rec_fwd_row_11x8')
  call run_case('B', 'C', 11, 8, 'rec_bwd_col_11x8')
  call run_case('B', 'R', 11, 8, 'rec_bwd_row_11x8')
  call run_case('F', 'C', 17, 13, 'rec_fwd_col_17x13')
  call run_case('F', 'R', 17, 13, 'rec_fwd_row_17x13')
  call run_case('B', 'C', 17, 13, 'rec_bwd_col_17x13')
  call run_case('B', 'R', 17, 13, 'rec_bwd_row_17x13')

contains

  subroutine run_case(direct, storev, n, k, name)
    character, intent(in) :: direct, storev
    integer, intent(in) :: n, k
    character(*), intent(in) :: name
    double precision :: VV(20, 20), TT(13, 13), TTAU(13)
    integer :: i, j, d
    ! Logical reflector entries: VV holds reflector j's vector as column j
    ! (STOREV='C', N-by-K) or row j (STOREV='R', K-by-N).
    VV = 0.0d0
    TT = 0.0d0
    do j = 1, k
      TTAU(j) = 1.0d0 + dble(mod(3*j, 7)) / 8.0d0
      if (direct == 'F') then
        d = j
      else
        d = n - k + j
      end if
      do i = 1, n
        if (i == d) then
          call setv(storev, VV, i, j, 99.0d0)
        else if ((direct == 'F' .and. i < d) .or. (direct == 'B' .and. i > d)) then
          call setv(storev, VV, i, j, 99.0d0)
        else
          call setv(storev, VV, i, j, dble(mod(5*i + 3*j, 11)) / 8.0d0 - 0.625d0)
        end if
      end do
    end do
    call DLARFT(direct, storev, n, k, VV, 20, TTAU, TT, 13)
    call begin_test(name)
    if (storev == 'C') then
      call print_matrix('V', VV, 20, n, k)
    else
      call print_matrix('V', VV, 20, k, n)
    end if
    call print_array('TAU', TTAU, k)
    call print_matrix('T', TT, 13, k, k)
    call end_test()
  end subroutine

  subroutine setv(storev, VV, i, j, val)
    character, intent(in) :: storev
    double precision, intent(inout) :: VV(20, 20)
    integer, intent(in) :: i, j
    double precision, intent(in) :: val
    if (storev == 'C') then
      VV(i, j) = val
    else
      VV(j, i) = val
    end if
  end subroutine

end program
