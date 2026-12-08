program test_dtrmv
  use test_utils
  implicit none
  double precision :: a(16), x(10)

  ! Test 1: upper, no-transpose, non-unit diag, N=3
  ! A (upper triangular, col-major):
  !   [2  3  4]
  !   [0  5  6]
  !   [0  0  7]
  ! x = [1, 2, 3]
  ! x := A*x => x(1) = 2*1+3*2+4*3 = 20, x(2) = 5*2+6*3 = 28, x(3) = 7*3 = 21
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  call dtrmv('U', 'N', 'N', 3, a, 3, x, 1)
  call begin_test('upper_n_nonunit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 2: lower, no-transpose, non-unit diag, N=3
  ! A (lower triangular, col-major):
  !   [2  0  0]
  !   [3  5  0]
  !   [4  6  7]
  ! x = [1, 2, 3]
  ! x := A*x => x(1) = 2*1 = 2, x(2) = 3*1+5*2 = 13, x(3) = 4*1+6*2+7*3 = 37
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(9) = 7.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  call dtrmv('L', 'N', 'N', 3, a, 3, x, 1)
  call begin_test('lower_n_nonunit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 3: upper, transpose, non-unit diag, N=3
  ! A^T * x where A is upper triangular
  ! A^T = [2 0 0; 3 5 0; 4 6 7]
  ! x = [1, 2, 3]
  ! x := A^T*x => x(1) = 2*1 = 2, x(2) = 3*1+5*2 = 13, x(3) = 4*1+6*2+7*3 = 37
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  call dtrmv('U', 'T', 'N', 3, a, 3, x, 1)
  call begin_test('upper_t_nonunit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 4: lower, transpose, non-unit diag, N=3
  ! A^T = [2 3 4; 0 5 6; 0 0 7]
  ! x = [1, 2, 3]
  ! x := A^T*x => x(1) = 2*1+3*2+4*3 = 20, x(2) = 5*2+6*3 = 28, x(3) = 7*3 = 21
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(9) = 7.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  call dtrmv('L', 'T', 'N', 3, a, 3, x, 1)
  call begin_test('lower_t_nonunit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 5: upper, no-transpose, unit diag, N=3
  ! Unit diag means diagonal is treated as 1
  ! A = [1 3 4; 0 1 6; 0 0 1]
  ! x = [1, 2, 3]
  ! x := A*x => x(1) = 1*1+3*2+4*3 = 19, x(2) = 1*2+6*3 = 20, x(3) = 1*3 = 3
  a = 0.0d0; x = 0.0d0
  a(1) = 99.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 99.0d0; a(8) = 6.0d0
  a(9) = 99.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  call dtrmv('U', 'N', 'U', 3, a, 3, x, 1)
  call begin_test('upper_n_unit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 6: lower, transpose, unit diag, N=3
  ! Unit diag: A = [1 0 0; 3 1 0; 4 6 1]
  ! A^T = [1 3 4; 0 1 6; 0 0 1]
  ! x = [1, 2, 3]
  ! x := A^T*x => x(1) = 1+6+12 = 19, x(2) = 2+18 = 20, x(3) = 3
  a = 0.0d0; x = 0.0d0
  a(1) = 99.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 99.0d0; a(6) = 6.0d0
  a(9) = 99.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  call dtrmv('L', 'T', 'U', 3, a, 3, x, 1)
  call begin_test('lower_t_unit')
  call print_array('x', x, 3)
  call end_test()

  ! Test 7: N=0 quick return
  x(1) = 99.0d0
  call dtrmv('U', 'N', 'N', 0, a, 1, x, 1)
  call begin_test('n_zero')
  call print_array('x', x, 1)
  call end_test()

  ! Test 8: N=1, non-unit diag
  a(1) = 5.0d0
  x(1) = 3.0d0
  call dtrmv('U', 'N', 'N', 1, a, 1, x, 1)
  call begin_test('n_one')
  call print_array('x', x, 1)
  call end_test()

  ! Test 9: non-unit stride incx=2, upper, no-trans, non-unit diag
  ! A same upper 3x3:  [2 3 4; 0 5 6; 0 0 7]
  ! x at stride 2: x(1)=1, x(3)=2, x(5)=3
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(4) = 3.0d0; a(7) = 4.0d0
  a(5) = 5.0d0; a(8) = 6.0d0
  a(9) = 7.0d0
  x(1) = 1.0d0; x(3) = 2.0d0; x(5) = 3.0d0
  call dtrmv('U', 'N', 'N', 3, a, 3, x, 2)
  call begin_test('stride')
  call print_array('x', x, 6)
  call end_test()

  ! Test 10: negative stride incx=-1, lower, no-trans, non-unit diag
  a = 0.0d0; x = 0.0d0
  a(1) = 2.0d0; a(2) = 3.0d0; a(3) = 4.0d0
  a(5) = 5.0d0; a(6) = 6.0d0
  a(9) = 7.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  call dtrmv('L', 'N', 'N', 3, a, 3, x, -1)
  call begin_test('neg_stride')
  call print_array('x', x, 3)
  call end_test()

  call zs_all()
  call zs9_all()
  call zs4_all()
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
    call dtrmv(uplo, trans, diag, 6, a, 6, x, incx)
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
    call dtrmv(uplo, 'N', diag, 9, a, 9, x, 1)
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
    call dtrmv(uplo, 'N', 'N', 4, a, 4, x, 1)
    call begin_test('zs_' // achar(iachar(uplo)+32) // '_n_n_sz4')
    call print_int('incx', 1)
    call print_bits('A', a, 16)
    call print_bits('x0', x0, 4)
    call print_bits('x', x, 4)
    call end_test()
  end subroutine

  ! REFERENCE ORDER (ticket 0133): every output is one left-to-right chain
  ! from the diagonal product outward, so the bits pin the order of
  ! summation. Mixed magnitudes (1e-4..1e4, random signs) and near-cancelling
  ! data (A near +-1, x mixing 1e8 and 1) make any other order show in the
  ! last bits. N = 11 and 13 reach two or three blocks of four, their 4x4
  ! corners, the rectangles and a remainder of 3 or 1. Entries the call must
  ! not read (the other triangle, and the diagonal when unit) are NaN.
  ! Inputs come from an LCG at run time so gfortran cannot fold them.
  subroutine ro_all()
    character :: uplos(2), transs(2), diags(2)
    integer :: iu, it, id
    integer(8) :: seed
    uplos = (/ 'U', 'L' /)
    transs = (/ 'N', 'T' /)
    diags = (/ 'N', 'U' /)
    seed = 4242_8
    do iu = 1, 2
      do it = 1, 2
        do id = 1, 2
          call ro_case(uplos(iu), transs(it), diags(id), 'mixed', 11, seed)
          call ro_case(uplos(iu), transs(it), diags(id), 'cancel', 13, seed)
        end do
      end do
    end do
  end subroutine

  double precision function ro_rnd(seed)
    integer(8), intent(inout) :: seed
    seed = mod(seed*16807_8, 2147483647_8)
    ro_rnd = dble(seed) / 2147483647d0
  end function

  double precision function ro_sgn(seed)
    integer(8), intent(inout) :: seed
    ro_sgn = 1d0
    if (ro_rnd(seed) < 0.5d0) ro_sgn = -1d0
  end function

  double precision function ro_a(kind, seed)
    character(*), intent(in) :: kind
    integer(8), intent(inout) :: seed
    double precision :: s
    s = ro_sgn(seed)
    if (kind == 'mixed') then
      ro_a = s * 10d0**(8d0*ro_rnd(seed) - 4d0)
    else
      ro_a = s * (1d0 + 1d-3*ro_rnd(seed))
    end if
  end function

  double precision function ro_x(kind, seed)
    character(*), intent(in) :: kind
    integer(8), intent(inout) :: seed
    double precision :: s, m
    s = ro_sgn(seed)
    if (kind == 'mixed') then
      ro_x = s * 10d0**(8d0*ro_rnd(seed) - 4d0)
    else
      m = 1d0
      if (ro_rnd(seed) < 0.5d0) m = 1d8
      ro_x = s * m * (1d0 + ro_rnd(seed))
    end if
  end function

  subroutine ro_case(uplo, trans, diag, kind, n, seed)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    character, intent(in) :: uplo, trans, diag
    character(*), intent(in) :: kind
    integer, intent(in) :: n
    integer(8), intent(inout) :: seed
    double precision :: a(n,n), x(n), x0(n), qnan
    integer :: i, j
    qnan = ieee_value(qnan, ieee_quiet_nan)
    do j = 1, n
      do i = 1, n
        if ((uplo == 'U' .and. i > j) .or. (uplo == 'L' .and. i < j) .or. &
            (i == j .and. diag == 'U')) then
          a(i,j) = qnan
        else
          a(i,j) = ro_a(kind, seed)
        end if
      end do
    end do
    do i = 1, n
      x(i) = ro_x(kind, seed)
    end do
    x0 = x
    call dtrmv(uplo, trans, diag, n, a, n, x, 1)
    call begin_test('refOrder_' // achar(iachar(uplo)+32) // '_' // achar(iachar(trans)+32) // &
      '_' // achar(iachar(diag)+32) // '_' // kind)
    call print_int('N', n)
    call print_bits('A', a, n*n)
    call print_bits('x0', x0, n)
    call print_bits('x', x, n)
    call end_test()
  end subroutine

end program
