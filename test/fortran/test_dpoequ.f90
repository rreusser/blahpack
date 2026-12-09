program test_dpoequ
  use test_utils
  implicit none
  double precision :: a(100), s(10)
  double precision :: scond, amax
  integer :: info, n

  ! Test 1: 3x3 SPD matrix
  n = 3
  a(1) = 4.0d0; a(2) = 1.0d0; a(3) = 0.5d0
  a(4) = 1.0d0; a(5) = 9.0d0; a(6) = 1.0d0
  a(7) = 0.5d0; a(8) = 1.0d0; a(9) = 16.0d0
  call dpoequ(n, a, n, s, scond, amax, info)
  call begin_test('basic')
  call print_array('s', s, n)
  call print_scalar('scond', scond)
  call print_scalar('amax', amax)
  call print_int('info', info)
  call end_test()

  ! Test 2: diagonal matrix with varied scales
  n = 3
  a = 0.0d0
  a(1) = 100.0d0; a(5) = 1.0d0; a(9) = 0.25d0
  call dpoequ(n, a, n, s, scond, amax, info)
  call begin_test('diagonal_varied')
  call print_array('s', s, n)
  call print_scalar('scond', scond)
  call print_scalar('amax', amax)
  call print_int('info', info)
  call end_test()

  ! Test 3: matrix with non-positive diagonal (info > 0)
  n = 3
  a = 0.0d0
  a(1) = 4.0d0; a(5) = -1.0d0; a(9) = 9.0d0
  call dpoequ(n, a, n, s, scond, amax, info)
  call begin_test('non_positive_diag')
  call print_int('info', info)
  call end_test()

  ! Test 4: matrix with zero diagonal element
  n = 3
  a = 0.0d0
  a(1) = 4.0d0; a(5) = 0.0d0; a(9) = 9.0d0
  call dpoequ(n, a, n, s, scond, amax, info)
  call begin_test('zero_diag')
  call print_int('info', info)
  call end_test()

  ! Test 5: n=0 (quick return)
  n = 0
  call dpoequ(n, a, 1, s, scond, amax, info)
  call begin_test('n_zero')
  call print_scalar('scond', scond)
  call print_scalar('amax', amax)
  call print_int('info', info)
  call end_test()

  ! Test 6: n=1
  n = 1
  a(1) = 25.0d0
  call dpoequ(n, a, n, s, scond, amax, info)
  call begin_test('n_one')
  call print_array('s', s, n)
  call print_scalar('scond', scond)
  call print_scalar('amax', amax)
  call print_int('info', info)
  call end_test()

  ! Test 7: identity matrix
  n = 3
  a = 0.0d0
  a(1) = 1.0d0; a(5) = 1.0d0; a(9) = 1.0d0
  call dpoequ(n, a, n, s, scond, amax, info)
  call begin_test('identity')
  call print_array('s', s, n)
  call print_scalar('scond', scond)
  call print_scalar('amax', amax)
  call print_int('info', info)
  call end_test()

  ! Test: NaN on the diagonal. S(1) = NaN seeds SMIN and AMAX; MIN and MAX
  ! (fminnm/fmaxnm) drop it, and the later NaN, so SMIN = 4 and AMAX = 9.
  n = 4
  a = 0.0d0
  a(1) = qnan(); a(6) = 4.0d0; a(11) = qnan(); a(16) = 9.0d0
  call dpoequ(n, a, n, s, scond, amax, info)
  call begin_test('nan_diag')
  call print_masked('s', s, n)
  call print_scalar('scond', scond)
  call print_scalar('amax', amax)
  call print_int('info', info)
  call end_test()

  ! Test: NaN first, then a negative diagonal entry: SMIN = -1 (not NaN), so
  ! the search for a non-positive entry runs and INFO = 2.
  n = 3
  a = 0.0d0
  a(1) = qnan(); a(5) = -1.0d0; a(9) = 4.0d0
  call dpoequ(n, a, n, s, scond, amax, info)
  call begin_test('nan_diag_nonpos')
  call print_scalar('amax', amax)
  call print_int('info', info)
  call end_test()

contains

  ! A quiet NaN, computed at run time (Inf - Inf).
  double precision function qnan()
    double precision :: pinf
    pinf = huge(1d0)
    pinf = pinf*2
    qnan = pinf - pinf
  end function

  ! Prints ARR with each NaN as 0, and a 0/1 mask NAME_nan flagging them.
  subroutine print_masked(name, arr, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    double precision :: v(n)
    integer :: mask(n), i
    do i = 1, n
      mask(i) = 0
      v(i) = arr(i)
      if (arr(i) /= arr(i)) then
        mask(i) = 1
        v(i) = 0.0d0
      end if
    end do
    call print_array(name, v, n)
    call print_int_array(name // '_nan', mask, n)
  end subroutine

end program
