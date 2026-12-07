program test_dsyr
  use test_utils
  use, intrinsic :: ieee_arithmetic
  implicit none

  ! Zero-skip cases (ticket 0156): kind 1 = Inf, 2 = NaN in a vector entry that
  ! a skipped (zero) multiplier would hit; kind 3 = -0 in A next to a zero
  ! multiplier. Non-finite and -0 values are made at run time.
  call zs_dsyr('zero_skip_upper_inf', 'U', 1)
  call zs_dsyr('zero_skip_upper_nan', 'U', 2)
  call zs_dsyr('zero_skip_upper_signed_zero', 'U', 3)
  call zs_dsyr('zero_skip_lower_inf', 'L', 1)
  call zs_dsyr('zero_skip_lower_nan', 'L', 2)
  call zs_dsyr('zero_skip_lower_signed_zero', 'L', 3)

contains

  subroutine zs_dsyr(name, uplo, kind)
    character(*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: kind
    double precision :: AA(36), xx(6), yy(6), v
    integer :: k
    do k = 1, 36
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
    call dsyr(uplo, 6, 2d0, xx, 1, AA, 6)
    call begin_test(name)
    call zs_bits('A', AA, 36)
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
