program test_dtrsv
  use test_utils
  implicit none
  double precision :: a(16), x(10)

  ! Test 1: upper, no-transpose, non-unit diag, N=3
  ! A (upper triangular, col-major):
  !   [2  3  4]
  !   [0  5  6]
  !   [0  0  7]
  ! b = [20, 28, 21] (= A * [1,2,3])
  ! Solve A*x = b => x = [1, 2, 3]
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  x(1) = 20.0d0; x(2) = 28.0d0; x(3) = 21.0d0
  call dtrsv('U', 'N', 'N', 3, a, 3, x, 1)
  call begin_test('upper_n_nonunit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 2: lower, no-transpose, non-unit diag, N=3
  ! A (lower triangular, col-major):
  !   [2  0  0]
  !   [3  5  0]
  !   [4  6  7]
  ! b = [2, 13, 37] (= A * [1,2,3])
  ! Solve A*x = b => x = [1, 2, 3]
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(9) = 7.0d0
  x(1) = 2.0d0; x(2) = 13.0d0; x(3) = 37.0d0
  call dtrsv('L', 'N', 'N', 3, a, 3, x, 1)
  call begin_test('lower_n_nonunit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 3: upper, transpose, non-unit diag, N=3
  ! A^T = [2 0 0; 3 5 0; 4 6 7]
  ! b = [2, 13, 37] (= A^T * [1,2,3])
  ! Solve A^T*x = b => x = [1, 2, 3]
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  x(1) = 2.0d0; x(2) = 13.0d0; x(3) = 37.0d0
  call dtrsv('U', 'T', 'N', 3, a, 3, x, 1)
  call begin_test('upper_t_nonunit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 4: lower, transpose, non-unit diag, N=3
  ! A = [2 0 0; 3 5 0; 4 6 7]
  ! A^T = [2 3 4; 0 5 6; 0 0 7]
  ! b = [20, 28, 21] (= A^T * [1,2,3])
  ! Solve A^T*x = b => x = [1, 2, 3]
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(9) = 7.0d0
  x(1) = 20.0d0; x(2) = 28.0d0; x(3) = 21.0d0
  call dtrsv('L', 'T', 'N', 3, a, 3, x, 1)
  call begin_test('lower_t_nonunit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 5: upper, no-transpose, unit diag, N=3
  ! Unit diag: A = [1 3 4; 0 1 6; 0 0 1]
  ! b = [19, 20, 3] (= A * [1,2,3])
  ! Solve A*x = b => x = [1, 2, 3]
  a = 0.0d0; x = 0.0d0
  a(1) = 99.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 99.0d0; a(8) = 6.0d0
  a(9) = 99.0d0
  x(1) = 19.0d0; x(2) = 20.0d0; x(3) = 3.0d0
  call dtrsv('U', 'N', 'U', 3, a, 3, x, 1)
  call begin_test('upper_n_unit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 6: lower, no-transpose, unit diag, N=3
  ! Unit diag: A = [1 0 0; 3 1 0; 4 6 1]
  ! b = [1, 5, 19] (= A * [1,2,3])
  ! Solve A*x = b => x = [1, 2, 3]
  a = 0.0d0; x = 0.0d0
  a(1) = 99.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 99.0d0; a(6) = 6.0d0
  a(9) = 99.0d0
  x(1) = 1.0d0; x(2) = 5.0d0; x(3) = 19.0d0
  call dtrsv('L', 'N', 'U', 3, a, 3, x, 1)
  call begin_test('lower_n_unit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 7: upper, transpose, unit diag, N=3
  ! Unit diag A = [1 3 4; 0 1 6; 0 0 1]
  ! A^T = [1 0 0; 3 1 0; 4 6 1]
  ! b = [1, 5, 19] (= A^T * [1,2,3])
  ! Solve A^T*x = b => x = [1, 2, 3]
  a = 0.0d0; x = 0.0d0
  a(1) = 99.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 99.0d0; a(8) = 6.0d0
  a(9) = 99.0d0
  x(1) = 1.0d0; x(2) = 5.0d0; x(3) = 19.0d0
  call dtrsv('U', 'T', 'U', 3, a, 3, x, 1)
  call begin_test('upper_t_unit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 8: lower, transpose, unit diag, N=3
  ! Unit diag A = [1 0 0; 3 1 0; 4 6 1]
  ! A^T = [1 3 4; 0 1 6; 0 0 1]
  ! b = [19, 20, 3] (= A^T * [1,2,3])
  ! Solve A^T*x = b => x = [1, 2, 3]
  a = 0.0d0; x = 0.0d0
  a(1) = 99.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 99.0d0; a(6) = 6.0d0
  a(9) = 99.0d0
  x(1) = 19.0d0; x(2) = 20.0d0; x(3) = 3.0d0
  call dtrsv('L', 'T', 'U', 3, a, 3, x, 1)
  call begin_test('lower_t_unit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 9: N=0 quick return
  x(1) = 99.0d0
  call dtrsv('U', 'N', 'N', 0, a, 1, x, 1)
  call begin_test('n_zero')
  call print_array('x', x, 1)
  call end_test()

  ! Test 10: N=1, non-unit diag
  a(1) = 5.0d0
  x(1) = 15.0d0
  call dtrsv('U', 'N', 'N', 1, a, 1, x, 1)
  call begin_test('n_one')
  call print_array('x', x, 1)
  call end_test()

  ! Test 11: non-unit stride incx=2, upper, no-trans, non-unit diag
  ! A same upper 3x3:  [2 3 4; 0 5 6; 0 0 7]
  ! b = [20, 28, 21] at stride 2: x(1)=20, x(3)=28, x(5)=21
  ! Solve => x(1)=1, x(3)=2, x(5)=3
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  x(1) = 20.0d0; x(3) = 28.0d0; x(5) = 21.0d0
  call dtrsv('U', 'N', 'N', 3, a, 3, x, 2)
  call begin_test('stride')
  call print_array('x', x, 6)
  call end_test()

  ! Test 12: negative stride incx=-1, lower, no-trans, non-unit diag
  ! A (lower): [2 0 0; 3 5 0; 4 6 7]
  ! b = [2, 13, 37] => x = [1, 2, 3]
  ! With incx=-1, x stored in reverse: x(3)=b(1), x(2)=b(2), x(1)=b(3)
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(9) = 7.0d0
  x(1) = 37.0d0; x(2) = 13.0d0; x(3) = 2.0d0
  call dtrsv('L', 'N', 'N', 3, a, 3, x, -1)
  call begin_test('neg_stride')
  call print_array('x', x, 3)
  call end_test()

  ! Test 13: larger 4x4 upper, no-transpose, non-unit
  ! A (upper triangular, col-major):
  !   [1  2  3  4]
  !   [0  5  6  7]
  !   [0  0  8  9]
  !   [0  0  0 10]
  ! x = [1, 1, 1, 1] => b = A*x = [10, 18, 17, 10]
  a = 0.0d0; x = 0.0d0
  a(1) = 1.0d0; a(5) = 2.0d0; a(9) = 3.0d0; a(13) = 4.0d0
  a(6) = 5.0d0; a(10) = 6.0d0; a(14) = 7.0d0
  a(11) = 8.0d0; a(15) = 9.0d0
  a(16) = 10.0d0
  x(1) = 10.0d0; x(2) = 18.0d0; x(3) = 17.0d0; x(4) = 10.0d0
  call dtrsv('U', 'N', 'N', 4, a, 4, x, 1)
  call begin_test('upper_n_nonunit_4x4')
  call print_array('x', x, 4)
  call end_test()

  ! Test 14: N=1, unit diag
  a(1) = 99.0d0
  x(1) = 7.0d0
  call dtrsv('L', 'T', 'U', 1, a, 1, x, 1)
  call begin_test('n_one_unit')
  call print_array('x', x, 1)
  call end_test()

  ! Test 15: b has zeros — tests the x(j)!=0 branch skipping
  ! Upper, no-trans, non-unit, N=3
  ! A: [2 3 4; 0 5 6; 0 0 7]
  ! b = [0, 0, 21] => x(3) = 21/7 = 3, x(2) = (0 - 6*3)/5 = -3.6, x(1) = (0 - 3*(-3.6) - 4*3)/2 = -0.6
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  x(1) = 0.0d0; x(2) = 0.0d0; x(3) = 21.0d0
  call dtrsv('U', 'N', 'N', 3, a, 3, x, 1)
  call begin_test('upper_n_zeros')
  call print_array('x', x, 3)
  call end_test()

  call zs_all()
  call zs9_all()
  call zs4_all()
  call zsr_all()
  call ro_all()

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
    double precision :: a(6,6), x(11), x0(11)
    integer :: nx
    nx = 1 + 5*incx
    call zs_matrix(uplo, kind, a)
    call zs_x(uplo, incx, x)
    x0 = x
    call dtrsv(uplo, trans, diag, 6, a, 6, x, incx)
    call begin_test(trim(zs_name(uplo, trans, diag, kind, incx)))
    call print_int('incx', incx)
    call print_bits('A', a, 36)
    call print_bits('x0', x0, nx)
    call print_bits('x', x, nx)
    call end_test()
  end subroutine


  ! Two blocks of four and a remainder (N = 9). Each zero set (1-based rows,
  ! upper; mirrored for lower) puts the only zero unknown of a block at a
  ! different place, so the blocked kernels skip in every position and in
  ! more than one block: a = 8,3,1; b = 9,2; c = 6,5. The zeros are +0: a -0
  ! there would meet zero products of the unskipped columns, whose sign
  ! depends on the order of summation.
  subroutine zs9_all()
    character :: uplos(2), sets(3)
    integer :: iu, is
    uplos = (/ 'U', 'L' /)
    sets = (/ 'a', 'b', 'c' /)
    do iu = 1, 2
      do is = 1, 3
        call zs9_case(uplos(iu), 'N', 'nf', sets(is))
        call zs9_case(uplos(iu), 'U', 'nf', sets(is))
        call zs9_case(uplos(iu), 'N', 'sz', sets(is))
      end do
    end do
  end subroutine

  subroutine zs9_case(uplo, diag, kind, set)
    character, intent(in) :: uplo, diag, set
    character(*), intent(in) :: kind
    double precision :: a(9,9), x(9), x0(9), pinf, qnan, d(9)
    integer :: i, j, k, m, nzr, z(3)
    logical :: inz(9)
    pinf = huge(1d0)
    pinf = pinf*2
    qnan = pinf - pinf
    d = (/ -2d0, -0.5d0, -1d0, 2d0, -0.5d0, -1d0, 4d0, -0.25d0, -1d0 /)
    do j = 1, 9
      do i = 1, 9
        a(i,j) = 0.25d0*mod(3*i + 5*j, 7) - 0.75d0
      end do
      a(j,j) = d(j)
      x(j) = 0.5d0*mod(2*j, 5) - 1.25d0
    end do
    if (set == 'a') then
      nzr = 3
      z = (/ 8, 3, 1 /)
    else if (set == 'b') then
      nzr = 2
      z = (/ 9, 2, 0 /)
    else
      nzr = 2
      z = (/ 6, 5, 0 /)
    end if
    if (uplo == 'L') then
      do m = 1, nzr
        z(m) = 10 - z(m)
      end do
    end if
    inz = .false.
    do m = 1, nzr
      inz(z(m)) = .true.
    end do
    do m = 1, nzr
      k = z(m)
      x(k) = 0d0
      do j = 1, 9
        if (.not. inz(j)) then
          if ((uplo == 'U' .and. j > k) .or. (uplo == 'L' .and. j < k)) a(k,j) = 0d0
        end if
      end do
      if (kind == 'nf') then
        if (m == 1) a(k,k) = qnan
        if (uplo == 'U') then
          if (k > 1) a(1,k) = pinf
          if (k > 2) a(k-1,k) = qnan
          if (k > 3) a(k-2,k) = -pinf
        else
          if (k < 9) a(9,k) = pinf
          if (k < 8) a(k+1,k) = qnan
          if (k < 7) a(k+2,k) = -pinf
        end if
      end if
    end do
    x0 = x
    call dtrsv(uplo, 'N', diag, 9, a, 9, x, 1)
    call begin_test('zs_' // achar(iachar(uplo)+32) // '_n_' // achar(iachar(diag)+32) // '_' // kind // '9' // set)
    call print_int('incx', 1)
    call print_bits('A', a, 81)
    call print_bits('x0', x0, 9)
    call print_bits('x', x, 9)
    call end_test()
  end subroutine


  ! One block of four (N = 4) whose last row (upper; first, lower) is a -0
  ! under a negative diagonal with every other product skipped: the
  ! reference keeps the -0.
  subroutine zs4_all()
    call zs4_case('U')
    call zs4_case('L')
  end subroutine

  subroutine zs4_case(uplo)
    character, intent(in) :: uplo
    double precision :: a(4,4), x(4), x0(4), nz
    integer :: i, j
    nz = 0d0
    nz = -nz
    do j = 1, 4
      do i = 1, 4
        a(i,j) = 0.25d0*mod(3*i + 5*j, 7) - 0.75d0
      end do
      a(j,j) = -0.5d0*j
    end do
    if (uplo == 'U') then
      x = (/ 1.5d0, 0d0, 2d0, nz /)
    else
      x = (/ nz, 2d0, 0d0, 1.5d0 /)
    end if
    x0 = x
    call dtrsv(uplo, 'N', 'N', 4, a, 4, x, 1)
    call begin_test('zs_' // achar(iachar(uplo)+32) // '_n_n_sz4')
    call print_int('incx', 1)
    call print_bits('A', a, 16)
    call print_bits('x0', x0, 4)
    call print_bits('x', x, 4)
    call end_test()
  end subroutine


  ! N = 6 with one zero unknown, among the rows the blocks leave over (row 2
  ! upper, 5 lower): the later leftover row must still skip its column.
  subroutine zsr_all()
    call zsr_case('U')
    call zsr_case('L')
  end subroutine

  subroutine zsr_case(uplo)
    character, intent(in) :: uplo
    double precision :: a(6,6), x(6), x0(6), pinf, qnan
    integer :: i, j, k
    pinf = huge(1d0)
    pinf = pinf*2
    qnan = pinf - pinf
    do j = 1, 6
      do i = 1, 6
        a(i,j) = 0.25d0*mod(3*i + 5*j, 7) - 0.75d0
      end do
      a(j,j) = -0.5d0
      x(j) = 0.5d0*j - 1.25d0
    end do
    if (uplo == 'U') then
      k = 2
      do j = k+1, 6
        a(k,j) = 0d0
      end do
      a(1,k) = pinf
    else
      k = 5
      do j = 1, k-1
        a(k,j) = 0d0
      end do
      a(6,k) = pinf
    end if
    a(k,k) = qnan
    x(k) = 0d0
    x0 = x
    call dtrsv(uplo, 'N', 'N', 6, a, 6, x, 1)
    call begin_test('zs_' // achar(iachar(uplo)+32) // '_n_n_nfr')
    call print_int('incx', 1)
    call print_bits('A', a, 36)
    call print_bits('x0', x0, 6)
    call print_bits('x', x, 6)
    call end_test()
  end subroutine

  ! REFERENCE ORDER (ticket 0133): the kernel computes every unknown in the
  ! reference's order, so its results match bit for bit. Mixed magnitudes and
  ! near-cancellation make any other order show in the last bits. The sizes
  ! reach the 4x4 corners, the four-wide rectangles over several blocks, and
  ! the leftover rows with a remainder of 3, 1, 2 and 0. Inputs are set at run
  ! time from a generator, so gfortran cannot fold them.
  subroutine ro_all()
    character :: uplos(2), transs(2), diags(2)
    integer :: iu, it, id
    integer(8) :: seed
    uplos = (/ 'U', 'L' /)
    transs = (/ 'N', 'T' /)
    diags = (/ 'N', 'U' /)
    seed = 20260133_8
    do iu = 1, 2
      do it = 1, 2
        do id = 1, 2
          call ro_case(uplos(iu), transs(it), diags(id), 'mixed', 7, seed)
          call ro_case(uplos(iu), transs(it), diags(id), 'mixed', 13, seed)
          call ro_case(uplos(iu), transs(it), diags(id), 'cancel', 6, seed)
          call ro_case(uplos(iu), transs(it), diags(id), 'cancel', 16, seed)
        end do
      end do
    end do
  end subroutine

  function ro_rnd(seed) result(r)
    integer(8), intent(inout) :: seed
    double precision :: r
    seed = mod(seed*16807_8, 2147483647_8)
    r = dble(seed) / 2147483647d0
  end function

  function ro_sgn(seed) result(s)
    integer(8), intent(inout) :: seed
    double precision :: s
    s = 1d0
    if (ro_rnd(seed) < 0.5d0) s = -1d0
  end function

  function ro_val(kind, seed) result(v)
    character(*), intent(in) :: kind
    integer(8), intent(inout) :: seed
    double precision :: v, s
    s = ro_sgn(seed)
    if (kind == 'mixed') then
      v = s * 10d0**(8d0*ro_rnd(seed) - 4d0)
    else
      v = s * (1d0 + 1d-3*ro_rnd(seed))
    end if
  end function

  subroutine ro_case(uplo, trans, diag, kind, n, seed)
    character, intent(in) :: uplo, trans, diag
    character(*), intent(in) :: kind
    integer, intent(in) :: n
    integer(8), intent(inout) :: seed
    double precision :: a(n,n), x(n), x0(n)
    character(len=8) :: tag
    integer :: i, j
    do j = 1, n
      do i = 1, n
        if (i == j) then
          a(i,j) = ro_sgn(seed) * (1d0 + 2d0*ro_rnd(seed))
        else if ((uplo == 'U' .and. i < j) .or. (uplo == 'L' .and. i > j)) then
          a(i,j) = 0.5d0 * ro_val(kind, seed)
        else
          a(i,j) = 0d0
        end if
      end do
    end do
    do i = 1, n
      if (kind == 'mixed') then
        x(i) = ro_val(kind, seed)
      else
        x(i) = ro_sgn(seed) * (1d0 + ro_rnd(seed))
        if (ro_rnd(seed) < 0.5d0) x(i) = 1d8 * x(i)
      end if
    end do
    x0 = x
    call dtrsv(uplo, trans, diag, n, a, n, x, 1)
    write(tag, '(I0)') n
    call begin_test('refOrder_' // achar(iachar(uplo)+32) // '_' // achar(iachar(trans)+32) // '_' // &
      achar(iachar(diag)+32) // '_' // kind // trim(tag))
    call print_int('n', n)
    call print_bits('A', a, n*n)
    call print_bits('x0', x0, n)
    call print_bits('x', x, n)
    call end_test()
  end subroutine

end program
