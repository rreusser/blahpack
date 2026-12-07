program test_dtbmv
  use test_utils
  implicit none
  double precision :: a(20), x(20)

  ! 4x4 triangular band matrix with K=1
  ! Upper triangle (band storage LDA=2):
  !   [ 2  3  0  0 ]  band: row0=superdiag, row1=diag
  !   [ 0  4  5  0 ]
  !   [ 0  0  6  7 ]
  !   [ 0  0  0  8 ]

  ! Test 1: upper, no-transpose, non-unit
  a = 0.0d0
  a(2) = 2.0d0  ! col1 diag
  a(3) = 3.0d0; a(4) = 4.0d0  ! col2
  a(5) = 5.0d0; a(6) = 6.0d0  ! col3
  a(7) = 7.0d0; a(8) = 8.0d0  ! col4
  x(1:4) = (/1.0d0, 2.0d0, 3.0d0, 4.0d0/)
  call dtbmv('U', 'N', 'N', 4, 1, a, 2, x, 1)
  call begin_test('upper_notrans_nonunit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 2: upper, transpose, non-unit
  x(1:4) = (/1.0d0, 2.0d0, 3.0d0, 4.0d0/)
  call dtbmv('U', 'T', 'N', 4, 1, a, 2, x, 1)
  call begin_test('upper_trans_nonunit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 3: upper, no-transpose, unit diagonal
  x(1:4) = (/1.0d0, 2.0d0, 3.0d0, 4.0d0/)
  call dtbmv('U', 'N', 'U', 4, 1, a, 2, x, 1)
  call begin_test('upper_notrans_unit')
  call print_array('x', x, 4)
  call end_test()

  ! Lower triangle (band storage LDA=2):
  !   [ 2  0  0  0 ]  band: row0=diag, row1=subdiag
  !   [ 3  4  0  0 ]
  !   [ 0  5  6  0 ]
  !   [ 0  0  7  8 ]
  a = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0  ! col1
  a(3) = 4.0d0; a(4) = 5.0d0  ! col2
  a(5) = 6.0d0; a(6) = 7.0d0  ! col3
  a(7) = 8.0d0                  ! col4

  ! Test 4: lower, no-transpose, non-unit
  x(1:4) = (/1.0d0, 2.0d0, 3.0d0, 4.0d0/)
  call dtbmv('L', 'N', 'N', 4, 1, a, 2, x, 1)
  call begin_test('lower_notrans_nonunit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 5: lower, transpose, non-unit
  x(1:4) = (/1.0d0, 2.0d0, 3.0d0, 4.0d0/)
  call dtbmv('L', 'T', 'N', 4, 1, a, 2, x, 1)
  call begin_test('lower_trans_nonunit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 6: n=0
  x(1) = 99.0d0
  call dtbmv('U', 'N', 'N', 0, 1, a, 2, x, 1)
  call begin_test('n_zero')
  call print_array('x', x, 1)
  call end_test()

  ! Test 7: stride=2, upper, no-transpose, non-unit
  a = 0.0d0
  a(2) = 2.0d0
  a(3) = 3.0d0; a(4) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(7) = 7.0d0; a(8) = 8.0d0
  x = 0.0d0
  x(1) = 1.0d0; x(3) = 2.0d0; x(5) = 3.0d0; x(7) = 4.0d0
  call dtbmv('U', 'N', 'N', 4, 1, a, 2, x, 2)
  call begin_test('stride')
  call print_array('x', x, 8)
  call end_test()

  call zs_all()

contains

  ! ZERO SKIPS (ticket 0156): the reference skips the update of a column whose
  ! x entry is zero (IF (X(J).NE.ZERO), no-transpose only). Each case puts an
  ! Inf or NaN (or, for 'sz', a negative diagonal under a -0) in the columns a
  ! zero of x selects. The values are dyadic, so every order of summation gives
  ! the same bits. Inputs are set at run time so gfortran cannot fold them.
  subroutine zs_all()
    character :: uplos(2), transs(2), diags(2)
    character(len=3) :: kinds(3)
    integer :: iu, it, id, ik
    uplos = (/ 'U', 'L' /)
    transs = (/ 'N', 'T' /)
    diags = (/ 'N', 'U' /)
    kinds = (/ 'inf', 'nan', 'sz ' /)
    do iu = 1, 2
      do it = 1, 2
        do id = 1, 2
          do ik = 1, 3
            call zs_case(uplos(iu), transs(it), diags(id), trim(kinds(ik)), 1)
          end do
        end do
      end do
      do ik = 1, 3
        call zs_case(uplos(iu), 'N', 'N', trim(kinds(ik)), 2)
      end do
    end do
  end subroutine

  subroutine zs_matrix(uplo, kind, a)
    character, intent(in) :: uplo
    character(*), intent(in) :: kind
    double precision, intent(out) :: a(6,6)
    double precision :: pinf, qnan, d(6)
    integer :: i, j
    pinf = huge(1d0)
    pinf = pinf*2
    qnan = pinf - pinf
    d = (/ -2d0, -0.5d0, -1d0, 2d0, -0.5d0, -1d0 /)
    do j = 1, 6
      do i = 1, 6
        a(i,j) = 0.25d0*mod(3*i + 5*j, 7) - 0.75d0
      end do
      a(j,j) = d(j)
    end do
    if (uplo == 'U') then
      a(3,4) = 0d0
      a(2,4) = 0d0
      if (kind == 'inf') then
        a(4,6) = pinf
        a(1,2) = -pinf
        a(2,3) = pinf
      else if (kind == 'nan') then
        a(1,3) = qnan
        a(5,5) = qnan
      end if
    else
      a(4,3) = 0d0
      a(5,3) = 0d0
      if (kind == 'inf') then
        a(3,1) = pinf
        a(6,5) = -pinf
        a(5,4) = pinf
      else if (kind == 'nan') then
        a(6,4) = qnan
        a(2,2) = qnan
      end if
    end if
  end subroutine

  subroutine zs_x(uplo, incx, x)
    character, intent(in) :: uplo
    integer, intent(in) :: incx
    double precision, intent(out) :: x(11)
    double precision :: nz, v(6)
    integer :: k
    nz = 0d0
    nz = -nz
    if (uplo == 'U') then
      v = (/ 2d0, 0d0, nz, 1.5d0, 0d0, nz /)
    else
      v = (/ nz, 0d0, 1.5d0, nz, 0d0, 2d0 /)
    end if
    x = 9d0
    do k = 1, 6
      x(1 + (k-1)*incx) = v(k)
    end do
  end subroutine

  function zs_name(uplo, trans, diag, kind, incx) result(name)
    character, intent(in) :: uplo, trans, diag
    character(*), intent(in) :: kind
    integer, intent(in) :: incx
    character(len=40) :: name
    name = 'zs_' // achar(iachar(uplo)+32) // '_' // achar(iachar(trans)+32) // '_' // &
      achar(iachar(diag)+32) // '_' // kind
    if (incx /= 1) name = trim(name) // '_incx2'
  end function

  subroutine print_bits(name, arr, n)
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

  subroutine zs_case(uplo, trans, diag, kind, incx)
    character, intent(in) :: uplo, trans, diag
    character(*), intent(in) :: kind
    integer, intent(in) :: incx
    double precision :: a(6,6), ab(3,6), x(11), x0(11)
    integer :: nx, i, j
    nx = 1 + 5*incx
    call zs_matrix(uplo, kind, a)
    ab = 0d0
    do j = 1, 6
      if (uplo == 'U') then
        do i = max(1, j-2), j
          ab(3+i-j, j) = a(i,j)
        end do
      else
        do i = j, min(6, j+2)
          ab(1+i-j, j) = a(i,j)
        end do
      end if
    end do
    call zs_x(uplo, incx, x)
    x0 = x
    call dtbmv(uplo, trans, diag, 6, 2, ab, 3, x, incx)
    call begin_test(trim(zs_name(uplo, trans, diag, kind, incx)))
    call print_int('incx', incx)
    call print_int('K', 2)
    call print_bits('AB', ab, 18)
    call print_bits('x0', x0, nx)
    call print_bits('x', x, nx)
    call end_test()
  end subroutine

end program
