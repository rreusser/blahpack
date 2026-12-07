program test_dspr
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none
  double precision :: ap(20), x(20)

  ! Test 1: upper packed, alpha=1, n=3
  ! Initial AP = upper triangle of I (identity)
  ap = 0.0d0
  ap(1) = 1.0d0; ap(3) = 1.0d0; ap(6) = 1.0d0  ! diag elements at 1,3,6
  x(1:3) = (/1.0d0, 2.0d0, 3.0d0/)
  call dspr('U', 3, 1.0d0, x, 1, ap)
  call begin_test('upper_basic')
  call print_array('ap', ap, 6)
  call end_test()

  ! Test 2: lower packed, alpha=1, n=3
  ap = 0.0d0
  ap(1) = 1.0d0; ap(4) = 1.0d0; ap(6) = 1.0d0  ! diag at 1,4,6
  x(1:3) = (/1.0d0, 2.0d0, 3.0d0/)
  call dspr('L', 3, 1.0d0, x, 1, ap)
  call begin_test('lower_basic')
  call print_array('ap', ap, 6)
  call end_test()

  ! Test 3: alpha=2
  ap = 0.0d0
  x(1:3) = (/1.0d0, 2.0d0, 3.0d0/)
  call dspr('U', 3, 2.0d0, x, 1, ap)
  call begin_test('alpha2')
  call print_array('ap', ap, 6)
  call end_test()

  ! Test 4: n=0
  ap(1) = 99.0d0
  call dspr('U', 0, 1.0d0, x, 1, ap)
  call begin_test('n_zero')
  call print_array('ap', ap, 1)
  call end_test()

  ! Test 5: alpha=0
  ap = 0.0d0; ap(1) = 5.0d0
  x(1:3) = (/1.0d0, 2.0d0, 3.0d0/)
  call dspr('U', 3, 0.0d0, x, 1, ap)
  call begin_test('alpha_zero')
  call print_array('ap', ap, 6)
  call end_test()

  ! Test 6: stride=2
  ap = 0.0d0
  x = 0.0d0
  x(1) = 1.0d0; x(3) = 2.0d0; x(5) = 3.0d0
  call dspr('U', 3, 1.0d0, x, 2, ap)
  call begin_test('stride')
  call print_array('ap', ap, 6)
  call end_test()


  ! Zero-skip cases (ticket 0156): kind 1 = Inf, 2 = NaN in a vector entry that
  ! a skipped (zero) multiplier would hit; kind 3 = -0 in A next to a zero
  ! multiplier. Non-finite and -0 values are made at run time.
  call zs_dspr('zero_skip_upper_inf', 'U', 1)
  call zs_dspr('zero_skip_upper_nan', 'U', 2)
  call zs_dspr('zero_skip_upper_signed_zero', 'U', 3)
  call zs_dspr('zero_skip_lower_inf', 'L', 1)
  call zs_dspr('zero_skip_lower_nan', 'L', 2)
  call zs_dspr('zero_skip_lower_signed_zero', 'L', 3)

contains

  subroutine zs_dspr(name, uplo, kind)
    character(*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: kind
    double precision :: AA(21), xx(6), yy(6), v
    integer :: k
    do k = 1, 21
      AA(k) = 0.5d0 * k
    end do
    xx = (/ 1d0, 0d0, 3d0, -4d0, 0d0, 6d0 /)
    yy = (/ 2d0, 0d0, -1d0, 3d0, 0d0, 5d0 /)
    if (kind == 1) xx(3) = ieee_value(1d0, ieee_positive_inf)
    if (kind == 2) xx(3) = ieee_value(1d0, ieee_quiet_nan)
    if (kind == 3) then
      v = 0d0
      v = -v
      AA = v
      xx(5) = v
      yy(2) = v
    end if
    call dspr(uplo, 6, 2d0, xx, 1, AA)
    call begin_test(name)
    call zs_bits('A', AA, 21)
    call end_test()
  end subroutine

  subroutine zs_bits(name, arr, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    integer(8) :: b
    integer :: k
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do k = 1, n
      if (k > 1) write(*, '(A)', advance='no') ','
      b = transfer(arr(k), b)
      write(*, '(A,Z16.16,A)', advance='no') '"', b, '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

end program
