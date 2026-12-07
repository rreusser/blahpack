program test_dtpsv
  use test_utils
  implicit none
  double precision :: ap(10), x(10)

  ! =============================================
  ! 4x4 upper triangular matrix A:
  !   [2  3  4  5]
  !   [0  6  7  8]
  !   [0  0  9 10]
  !   [0  0  0 11]
  !
  ! Upper packed (column-major):
  !   col1: 2
  !   col2: 3, 6
  !   col3: 4, 7, 9
  !   col4: 5, 8, 10, 11
  ! AP = [2, 3, 6, 4, 7, 9, 5, 8, 10, 11]
  !
  ! x_known = [1, 2, 3, 4]
  ! b = A * x_known:
  !   b(1) = 2*1 + 3*2 + 4*3 + 5*4 = 40
  !   b(2) = 6*2 + 7*3 + 8*4 = 65
  !   b(3) = 9*3 + 10*4 = 67
  !   b(4) = 11*4 = 44
  ! =============================================

  ! Test 1: upper, no-transpose, non-unit, N=4
  ap(1)=2.0d0; ap(2)=3.0d0; ap(3)=6.0d0; ap(4)=4.0d0; ap(5)=7.0d0
  ap(6)=9.0d0; ap(7)=5.0d0; ap(8)=8.0d0; ap(9)=10.0d0; ap(10)=11.0d0
  x(1)=40.0d0; x(2)=65.0d0; x(3)=67.0d0; x(4)=44.0d0
  call dtpsv('U', 'N', 'N', 4, ap, x, 1)
  call begin_test('upper_n_nonunit')
  call print_array('x', x, 4)
  call end_test()

  ! =============================================
  ! 4x4 lower triangular matrix A:
  !   [2  0  0  0]
  !   [3  6  0  0]
  !   [4  7  9  0]
  !   [5  8 10 11]
  !
  ! Lower packed (column-major):
  !   col1: 2, 3, 4, 5
  !   col2: 6, 7, 8
  !   col3: 9, 10
  !   col4: 11
  ! AP = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
  !
  ! x_known = [1, 2, 3, 4]
  ! b = A * x_known:
  !   b(1) = 2*1 = 2
  !   b(2) = 3*1 + 6*2 = 15
  !   b(3) = 4*1 + 7*2 + 9*3 = 45
  !   b(4) = 5*1 + 8*2 + 10*3 + 11*4 = 95
  ! =============================================

  ! Test 2: lower, no-transpose, non-unit, N=4
  ap(1)=2.0d0; ap(2)=3.0d0; ap(3)=4.0d0; ap(4)=5.0d0; ap(5)=6.0d0
  ap(6)=7.0d0; ap(7)=8.0d0; ap(8)=9.0d0; ap(9)=10.0d0; ap(10)=11.0d0
  x(1)=2.0d0; x(2)=15.0d0; x(3)=45.0d0; x(4)=95.0d0
  call dtpsv('L', 'N', 'N', 4, ap, x, 1)
  call begin_test('lower_n_nonunit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 3: upper, transpose, non-unit, N=4
  ! b = A^T * [1,2,3,4]:
  !   b(1) = 2*1 = 2
  !   b(2) = 3*1 + 6*2 = 15
  !   b(3) = 4*1 + 7*2 + 9*3 = 45
  !   b(4) = 5*1 + 8*2 + 10*3 + 11*4 = 95
  ap(1)=2.0d0; ap(2)=3.0d0; ap(3)=6.0d0; ap(4)=4.0d0; ap(5)=7.0d0
  ap(6)=9.0d0; ap(7)=5.0d0; ap(8)=8.0d0; ap(9)=10.0d0; ap(10)=11.0d0
  x(1)=2.0d0; x(2)=15.0d0; x(3)=45.0d0; x(4)=95.0d0
  call dtpsv('U', 'T', 'N', 4, ap, x, 1)
  call begin_test('upper_t_nonunit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 4: lower, transpose, non-unit, N=4
  ! b = A^T * [1,2,3,4] where A is the lower matrix:
  !   b(1) = 2*1 + 3*2 + 4*3 + 5*4 = 40
  !   b(2) = 6*2 + 7*3 + 8*4 = 65
  !   b(3) = 9*3 + 10*4 = 67
  !   b(4) = 11*4 = 44
  ap(1)=2.0d0; ap(2)=3.0d0; ap(3)=4.0d0; ap(4)=5.0d0; ap(5)=6.0d0
  ap(6)=7.0d0; ap(7)=8.0d0; ap(8)=9.0d0; ap(9)=10.0d0; ap(10)=11.0d0
  x(1)=40.0d0; x(2)=65.0d0; x(3)=67.0d0; x(4)=44.0d0
  call dtpsv('L', 'T', 'N', 4, ap, x, 1)
  call begin_test('lower_t_nonunit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 5: upper, no-transpose, unit, N=4
  ! Unit diag A = [1 3 4 5; 0 1 7 8; 0 0 1 10; 0 0 0 1]
  ! b = A * [1,2,3,4]:
  !   b(1) = 1 + 6 + 12 + 20 = 39
  !   b(2) = 2 + 21 + 32 = 55
  !   b(3) = 3 + 40 = 43
  !   b(4) = 4
  ap(1)=99.0d0; ap(2)=3.0d0; ap(3)=99.0d0; ap(4)=4.0d0; ap(5)=7.0d0
  ap(6)=99.0d0; ap(7)=5.0d0; ap(8)=8.0d0; ap(9)=10.0d0; ap(10)=99.0d0
  x(1)=39.0d0; x(2)=55.0d0; x(3)=43.0d0; x(4)=4.0d0
  call dtpsv('U', 'N', 'U', 4, ap, x, 1)
  call begin_test('upper_n_unit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 6: lower, no-transpose, unit, N=4
  ! Unit diag A = [1 0 0 0; 3 1 0 0; 4 7 1 0; 5 8 10 1]
  ! b = A * [1,2,3,4]:
  !   b(1) = 1
  !   b(2) = 3 + 2 = 5
  !   b(3) = 4 + 14 + 3 = 21
  !   b(4) = 5 + 16 + 30 + 4 = 55
  ap(1)=99.0d0; ap(2)=3.0d0; ap(3)=4.0d0; ap(4)=5.0d0; ap(5)=99.0d0
  ap(6)=7.0d0; ap(7)=8.0d0; ap(8)=99.0d0; ap(9)=10.0d0; ap(10)=99.0d0
  x(1)=1.0d0; x(2)=5.0d0; x(3)=21.0d0; x(4)=55.0d0
  call dtpsv('L', 'N', 'U', 4, ap, x, 1)
  call begin_test('lower_n_unit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 7: upper, transpose, unit, N=4
  ! Unit diag A = [1 3 4 5; 0 1 7 8; 0 0 1 10; 0 0 0 1]
  ! b = A^T * [1,2,3,4]:
  !   b(1) = 1
  !   b(2) = 3 + 2 = 5
  !   b(3) = 4 + 14 + 3 = 21
  !   b(4) = 5 + 16 + 30 + 4 = 55
  ap(1)=99.0d0; ap(2)=3.0d0; ap(3)=99.0d0; ap(4)=4.0d0; ap(5)=7.0d0
  ap(6)=99.0d0; ap(7)=5.0d0; ap(8)=8.0d0; ap(9)=10.0d0; ap(10)=99.0d0
  x(1)=1.0d0; x(2)=5.0d0; x(3)=21.0d0; x(4)=55.0d0
  call dtpsv('U', 'T', 'U', 4, ap, x, 1)
  call begin_test('upper_t_unit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 8: lower, transpose, unit, N=4
  ! Unit diag A = [1 0 0 0; 3 1 0 0; 4 7 1 0; 5 8 10 1]
  ! b = A^T * [1,2,3,4]:
  !   b(1) = 1 + 6 + 12 + 20 = 39
  !   b(2) = 2 + 21 + 32 = 55
  !   b(3) = 3 + 40 = 43
  !   b(4) = 4
  ap(1)=99.0d0; ap(2)=3.0d0; ap(3)=4.0d0; ap(4)=5.0d0; ap(5)=99.0d0
  ap(6)=7.0d0; ap(7)=8.0d0; ap(8)=99.0d0; ap(9)=10.0d0; ap(10)=99.0d0
  x(1)=39.0d0; x(2)=55.0d0; x(3)=43.0d0; x(4)=4.0d0
  call dtpsv('L', 'T', 'U', 4, ap, x, 1)
  call begin_test('lower_t_unit')
  call print_array('x', x, 4)
  call end_test()

  ! Test 9: N=0 quick return
  x(1) = 99.0d0
  call dtpsv('U', 'N', 'N', 0, ap, x, 1)
  call begin_test('n_zero')
  call print_array('x', x, 1)
  call end_test()

  ! Test 10: N=1, non-unit diag
  ap(1) = 5.0d0
  x(1) = 15.0d0
  call dtpsv('U', 'N', 'N', 1, ap, x, 1)
  call begin_test('n_one')
  call print_array('x', x, 1)
  call end_test()

  ! Test 11: N=1, unit diag
  ap(1) = 99.0d0
  x(1) = 7.0d0
  call dtpsv('L', 'T', 'U', 1, ap, x, 1)
  call begin_test('n_one_unit')
  call print_array('x', x, 1)
  call end_test()

  ! Test 12: non-unit stride incx=2, upper, no-trans, non-unit, N=4
  ap(1)=2.0d0; ap(2)=3.0d0; ap(3)=6.0d0; ap(4)=4.0d0; ap(5)=7.0d0
  ap(6)=9.0d0; ap(7)=5.0d0; ap(8)=8.0d0; ap(9)=10.0d0; ap(10)=11.0d0
  x = 0.0d0
  x(1)=40.0d0; x(3)=65.0d0; x(5)=67.0d0; x(7)=44.0d0
  call dtpsv('U', 'N', 'N', 4, ap, x, 2)
  call begin_test('stride_2')
  call print_array('x', x, 8)
  call end_test()

  ! Test 13: negative stride incx=-1, lower, no-trans, non-unit, N=4
  ap(1)=2.0d0; ap(2)=3.0d0; ap(3)=4.0d0; ap(4)=5.0d0; ap(5)=6.0d0
  ap(6)=7.0d0; ap(7)=8.0d0; ap(8)=9.0d0; ap(9)=10.0d0; ap(10)=11.0d0
  x = 0.0d0
  x(1)=95.0d0; x(2)=45.0d0; x(3)=15.0d0; x(4)=2.0d0
  call dtpsv('L', 'N', 'N', 4, ap, x, -1)
  call begin_test('neg_stride')
  call print_array('x', x, 4)
  call end_test()

  ! Test 14: upper, no-transpose with zero RHS
  ap(1)=2.0d0; ap(2)=3.0d0; ap(3)=6.0d0; ap(4)=4.0d0; ap(5)=7.0d0
  ap(6)=9.0d0; ap(7)=5.0d0; ap(8)=8.0d0; ap(9)=10.0d0; ap(10)=11.0d0
  x(1)=0.0d0; x(2)=0.0d0; x(3)=0.0d0; x(4)=44.0d0
  call dtpsv('U', 'N', 'N', 4, ap, x, 1)
  call begin_test('upper_n_zeros')
  call print_array('x', x, 4)
  call end_test()

  ! Test 15: lower, transpose, non-unit, stride=2, N=4
  ap(1)=2.0d0; ap(2)=3.0d0; ap(3)=4.0d0; ap(4)=5.0d0; ap(5)=6.0d0
  ap(6)=7.0d0; ap(7)=8.0d0; ap(8)=9.0d0; ap(9)=10.0d0; ap(10)=11.0d0
  x = 0.0d0
  x(1)=40.0d0; x(3)=65.0d0; x(5)=67.0d0; x(7)=44.0d0
  call dtpsv('L', 'T', 'N', 4, ap, x, 2)
  call begin_test('lower_t_stride_2')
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
    double precision :: a(6,6), ap(21), x(11), x0(11)
    integer :: nx, i, j, k
    nx = 1 + 5*incx
    call zs_matrix(uplo, kind, a)
    k = 0
    do j = 1, 6
      if (uplo == 'U') then
        do i = 1, j
          k = k + 1
          ap(k) = a(i,j)
        end do
      else
        do i = j, 6
          k = k + 1
          ap(k) = a(i,j)
        end do
      end if
    end do
    call zs_x(uplo, incx, x)
    x0 = x
    call dtpsv(uplo, trans, diag, 6, ap, x, incx)
    call begin_test(trim(zs_name(uplo, trans, diag, kind, incx)))
    call print_int('incx', incx)
    call print_bits('AP', ap, 21)
    call print_bits('x0', x0, nx)
    call print_bits('x', x, nx)
    call end_test()
  end subroutine

end program
