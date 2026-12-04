program test_dlarf1f
  use test_utils
  implicit none

  ! C is filled with C(i,j) = mod(3*i + 7*j, 11) - 5 (exact integers).
  ! Every slot of V that the routine must not read (the implicit unit
  ! element and the gaps between strided elements) holds 999.
  double precision :: C(6, 6), v(20), WORK(6), tau
  integer :: i, j

  ! left_4x3
  C = 0.0d0
  do j = 1, 3
    do i = 1, 4
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  v(2) = 0.5d0
  v(3) = -0.25d0
  v(4) = 0.75d0
  tau = 1.2d0
  call DLARF1F('L', 4, 3, v, 1, tau, C, 6, WORK)
  call begin_test('left_4x3')
  call print_matrix('C', C, 6, 4, 3)
  call print_array('v', v, 4)
  call end_test()

  ! right_3x4
  C = 0.0d0
  do j = 1, 4
    do i = 1, 3
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  v(2) = 0.4d0
  v(3) = -0.6d0
  v(4) = 0.3d0
  tau = 0.9d0
  call DLARF1F('R', 3, 4, v, 1, tau, C, 6, WORK)
  call begin_test('right_3x4')
  call print_matrix('C', C, 6, 3, 4)
  call print_array('v', v, 4)
  call end_test()

  ! left_incv2
  C = 0.0d0
  do j = 1, 3
    do i = 1, 4
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  v(3) = 0.5d0
  v(5) = -0.25d0
  v(7) = 0.75d0
  tau = 1.2d0
  call DLARF1F('L', 4, 3, v, 2, tau, C, 6, WORK)
  call begin_test('left_incv2')
  call print_matrix('C', C, 6, 4, 3)
  call print_array('v', v, 7)
  call end_test()

  ! right_incv3
  C = 0.0d0
  do j = 1, 4
    do i = 1, 3
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  v(4) = 0.4d0
  v(7) = -0.6d0
  v(10) = 0.3d0
  tau = 0.9d0
  call DLARF1F('R', 3, 4, v, 3, tau, C, 6, WORK)
  call begin_test('right_incv3')
  call print_matrix('C', C, 6, 3, 4)
  call print_array('v', v, 10)
  call end_test()

  ! tau_zero
  C = 0.0d0
  do j = 1, 3
    do i = 1, 3
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  v(2) = 0.5d0
  v(3) = 0.25d0
  tau = 0.0d0
  call DLARF1F('L', 3, 3, v, 1, tau, C, 6, WORK)
  call begin_test('tau_zero')
  call print_matrix('C', C, 6, 3, 3)
  call print_array('v', v, 3)
  call end_test()

  ! left_lastv_trim
  C = 0.0d0
  do j = 1, 3
    do i = 1, 5
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  v(2) = 0.5d0
  v(3) = -0.7d0
  v(4) = 0.0d0
  v(5) = 0.0d0
  tau = 1.1d0
  call DLARF1F('L', 5, 3, v, 1, tau, C, 6, WORK)
  call begin_test('left_lastv_trim')
  call print_matrix('C', C, 6, 5, 3)
  call print_array('v', v, 5)
  call end_test()

  ! right_lastv_trim
  C = 0.0d0
  do j = 1, 5
    do i = 1, 3
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  v(2) = -0.5d0
  v(3) = 0.0d0
  v(4) = 0.0d0
  v(5) = 0.0d0
  tau = 1.3d0
  call DLARF1F('R', 3, 5, v, 1, tau, C, 6, WORK)
  call begin_test('right_lastv_trim')
  call print_matrix('C', C, 6, 3, 5)
  call print_array('v', v, 5)
  call end_test()

  ! left_lastv1
  C = 0.0d0
  do j = 1, 3
    do i = 1, 4
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  v(2) = 0.0d0
  v(3) = 0.0d0
  v(4) = 0.0d0
  tau = 1.7d0
  call DLARF1F('L', 4, 3, v, 1, tau, C, 6, WORK)
  call begin_test('left_lastv1')
  call print_matrix('C', C, 6, 4, 3)
  call print_array('v', v, 4)
  call end_test()

  ! right_lastv1
  C = 0.0d0
  do j = 1, 4
    do i = 1, 3
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  v(2) = 0.0d0
  v(3) = 0.0d0
  v(4) = 0.0d0
  tau = 1.7d0
  call DLARF1F('R', 3, 4, v, 1, tau, C, 6, WORK)
  call begin_test('right_lastv1')
  call print_matrix('C', C, 6, 3, 4)
  call print_array('v', v, 4)
  call end_test()

  ! left_lastc_trim
  C = 0.0d0
  do j = 1, 4
    do i = 1, 4
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  C(:, 4) = 0.0d0; C(:, 3) = 0.0d0
  v = 999.0d0
  v(2) = 0.5d0
  v(3) = -0.25d0
  v(4) = 0.75d0
  tau = 1.2d0
  call DLARF1F('L', 4, 4, v, 1, tau, C, 6, WORK)
  call begin_test('left_lastc_trim')
  call print_matrix('C', C, 6, 4, 4)
  call print_array('v', v, 4)
  call end_test()

  ! right_lastc_trim
  C = 0.0d0
  do j = 1, 4
    do i = 1, 4
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  C(4, :) = 0.0d0
  v = 999.0d0
  v(2) = 0.5d0
  v(3) = -0.25d0
  v(4) = 0.75d0
  tau = 0.8d0
  call DLARF1F('R', 4, 4, v, 1, tau, C, 6, WORK)
  call begin_test('right_lastc_trim')
  call print_matrix('C', C, 6, 4, 4)
  call print_array('v', v, 4)
  call end_test()

  ! left_m1
  C = 0.0d0
  do j = 1, 3
    do i = 1, 1
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  tau = 0.6d0
  call DLARF1F('L', 1, 3, v, 1, tau, C, 6, WORK)
  call begin_test('left_m1')
  call print_matrix('C', C, 6, 1, 3)
  call print_array('v', v, 1)
  call end_test()

  ! right_n1
  C = 0.0d0
  do j = 1, 1
    do i = 1, 3
      C(i, j) = dble(mod(3*i + 7*j, 11) - 5)
    end do
  end do
  v = 999.0d0
  tau = 0.6d0
  call DLARF1F('R', 3, 1, v, 1, tau, C, 6, WORK)
  call begin_test('right_n1')
  call print_matrix('C', C, 6, 3, 1)
  call print_array('v', v, 1)
  call end_test()

end program
