program test_ztrmm
  use test_utils
  implicit none
  complex*16 :: a(4, 4), b(4, 4), alpha
  double precision :: b_r(32)
  ! Zero-skip cases (ticket 0156):
  complex*16 :: za(5, 5), zb(5, 5), zalpha
  complex*16 :: ga(17, 17), gb(289), gfull(17, 17)
  double precision :: pinf, dnan, nz
  character(1) :: sides(2), uplos(2), transs(3), diags(2)
  character(5) :: snames(2), unames(2)
  character(60) :: cname
  integer :: is, iu, it, id, kind, mm, nn, ldg, ig, jg
  equivalence (b, b_r)
  integer :: m, n, lda, ldb

  lda = 4
  ldb = 4

  ! Test 1: left side, upper, no transpose, non-unit diagonal, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('L', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_left_upper_notrans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 2: left side, lower, no transpose, non-unit diagonal, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('L', 'L', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_left_lower_notrans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 3: right side, upper, no transpose, non-unit diagonal, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('R', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_right_upper_notrans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 4: left side, upper, conj-transpose, non-unit, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('L', 'U', 'C', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_left_upper_conjtrans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 5: alpha=0 (should zero B)
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (0.0d0, 0.0d0)
  call ztrmm('L', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_alpha_zero')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 6: complex alpha
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (1.0d0, 0.0d0)
  a(1,2) = (0.0d0, 0.0d0)
  a(2,2) = (1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (2.0d0, 0.0d0)
  b(2,2) = (0.0d0, 2.0d0)
  alpha = (0.0d0, 1.0d0)
  call ztrmm('L', 'U', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_complex_alpha')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 7: M=0 quick return
  b = (0.0d0, 0.0d0)
  b(1,1) = (99.0d0, 99.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('L', 'U', 'N', 'N', 0, 2, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_m_zero')
  call print_cmatrix('b', b_r, ldb, 1, 1)
  call end_test()

  ! Test 8: unit diagonal, left, upper
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (99.0d0, 99.0d0)
  a(1,2) = (2.0d0, 1.0d0)
  a(2,2) = (99.0d0, 99.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('L', 'U', 'N', 'U', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_unit_diag')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 9: left, upper, transpose (not conjugate), non-unit, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('L', 'U', 'T', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_left_upper_trans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 10: right, lower, no transpose, non-unit, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('R', 'L', 'N', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_right_lower_notrans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 11: left, lower, transpose, non-unit, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('L', 'L', 'T', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_left_lower_trans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 12: left, lower, conjugate transpose, non-unit, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('L', 'L', 'C', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_left_lower_conjtrans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 13: right, upper, transpose, non-unit, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('R', 'U', 'T', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_right_upper_trans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 14: right, upper, conjugate transpose, non-unit, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(1,2) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('R', 'U', 'C', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_right_upper_conjtrans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 15: right, lower, transpose, non-unit, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('R', 'L', 'T', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_right_lower_trans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()

  ! Test 16: right, lower, conjugate transpose, non-unit, 2x2
  m = 2
  n = 2
  a = (0.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  a(1,1) = (2.0d0, 1.0d0)
  a(2,1) = (3.0d0, 1.0d0)
  a(2,2) = (4.0d0, 2.0d0)
  b(1,1) = (1.0d0, 0.0d0)
  b(2,1) = (0.0d0, 1.0d0)
  b(1,2) = (0.0d0, 1.0d0)
  b(2,2) = (1.0d0, 0.0d0)
  alpha = (1.0d0, 0.0d0)
  call ztrmm('R', 'L', 'C', 'N', m, n, alpha, a, lda, b, ldb)
  call begin_test('ztrmm_right_lower_conjtrans')
  call print_cmatrix('b', b_r, ldb, m, n)
  call end_test()


  ! Zero skips (ticket 0156). The reference skips an update whose multiplier
  ! is zero, (0,0): IF (B(K,J).NE.ZERO) on the left with no transpose,
  ! IF (A(K,J).NE.ZERO) on the right. Every combination of side, uplo, transa
  ! and diag on a 5x5 A and B (left: M=5, N=4; right: M=4, N=5), with values
  ! assigned at run time so nothing is constant-folded. Printed as IEEE bits.
  !   nonfinite: an Inf and a NaN part in both triangles of A, zero columns of B
  !   b_inf:     finite A with zeros in both triangles, an Inf in B (non-unit only)
  !   alpha_inf: finite A, alpha = (Inf, 0) (non-unit only)
  !   one_skip:  right side with a transpose, A without zeros, A(3,3) = (1,0),
  !              alpha = (1,0), an Inf in B: IF (TEMP.NE.ONE) skips a scaling
  pinf = huge(1.0d0)
  pinf = pinf * 2.0d0
  dnan = pinf - pinf
  nz = -0.0d0
  sides = (/ 'L', 'R' /)
  snames = (/ 'left ', 'right' /)
  uplos = (/ 'U', 'L' /)
  unames = (/ 'upper', 'lower' /)
  transs = (/ 'N', 'T', 'C' /)
  diags = (/ 'N', 'U' /)
  do kind = 1, 5
    do is = 1, 2
      do iu = 1, 2
        do it = 1, 3
          do id = 1, 2
            if (kind == 5 .and. (is == 1 .or. it == 1)) cycle
            if (kind > 1 .and. kind < 5 .and. id == 2) cycle
            if (kind == 2) cycle
            call setup_zero_skip(kind, za, zb, pinf, dnan, nz)
            if (is == 1) then
              mm = 5
              nn = 4
            else
              mm = 4
              nn = 5
            end if
            zalpha = (1.0d0, 0.0d0)
            if (id == 2 .and. kind /= 5) zalpha = (-2.0d0, 0.5d0)
            if (kind == 4) zalpha = dcmplx(pinf, 0.0d0)
            call ztrmm(sides(is), uplos(iu), transs(it), diags(id), mm, nn, zalpha, za, 5, zb, 5)
            select case (kind)
            case (1)
              cname = 'nonfinite_'
            case (2)
              cname = 'zero_diag_'
            case (3)
              cname = 'b_inf_'
            case (4)
              cname = 'alpha_inf_'
            case default
              cname = 'one_skip_'
            end select
            cname = trim(cname) // trim(snames(is)) // '_' // trim(unames(iu)) // '_' // &
              achar(iachar(transs(it)) + 32) // '_' // achar(iachar(diags(id)) + 32)
            call begin_test(trim(cname))
            call print_zbits('B', zb, 25)
            call end_test()
          end do
        end do
      end do
    end do
  end do

contains

  subroutine setup_zero_skip(kind, a, b, pinf, dnan, nz)
    integer, intent(in) :: kind
    complex*16, intent(out) :: a(5, 5), b(5, 5)
    double precision, intent(in) :: pinf, dnan, nz
    double precision :: br(5, 5)
    integer :: i, j
    a = (0.0d0, 0.0d0)
    a(1, 1) = (2.0d0, 1.0d0)
    a(2, 2) = (-1.0d0, 0.5d0)
    a(3, 3) = (4.0d0, -1.0d0)
    a(4, 4) = (0.5d0, 0.25d0)
    a(5, 5) = (-3.0d0, 0.0d0)
    call zsym(a, 1, 2, (0.0d0, 0.0d0))
    call zsym(a, 1, 3, (1.25d0, 0.625d0))
    call zsym(a, 1, 4, (1.5d0, 0.75d0))
    call zsym(a, 1, 5, (-2.0d0, -1.0d0))
    call zsym(a, 2, 3, (0.25d0, 0.125d0))
    call zsym(a, 2, 4, (0.0d0, 0.75d0))
    call zsym(a, 2, 5, (-0.75d0, -0.375d0))
    call zsym(a, 3, 4, (3.0d0, 1.5d0))
    call zsym(a, 3, 5, (-0.5d0, -0.25d0))
    call zsym(a, 4, 5, (0.0d0, 0.0d0))
    if (kind == 1) then
      call zsym(a, 1, 3, dcmplx(pinf, 1.0d0))
      call zsym(a, 2, 5, dcmplx(0.0d0, dnan))
    else if (kind == 2) then
      a(2, 2) = (0.0d0, 0.0d0)
      a(4, 4) = (0.0d0, 0.0d0)
    else if (kind == 5) then
      a(3, 3) = (1.0d0, 0.0d0)
      call zsym(a, 1, 2, (0.5d0, -0.25d0))
      call zsym(a, 2, 4, (-1.0d0, 0.5d0))
      call zsym(a, 4, 5, (0.75d0, 0.0d0))
    end if
    br(:, 1) = (/ 0.0d0, nz, 0.0d0, 0.0d0, nz /)
    br(:, 2) = (/ 1.0d0, nz, 0.0d0, 0.0d0, 0.0d0 /)
    br(:, 3) = (/ nz, 2.0d0, 0.0d0, 1.0d0, 0.0d0 /)
    br(:, 4) = (/ 3.0d0, -1.0d0, 0.5d0, 2.0d0, -4.0d0 /)
    br(:, 5) = (/ 0.0d0, 0.0d0, nz, 0.0d0, 1.0d0 /)
    do j = 1, 5
      do i = 1, 5
        if (br(i, j) /= 0.0d0) then
          b(i, j) = dcmplx(br(i, j), -0.25d0*br(i, j))
        else if (mod(i + j, 2) == 0) then
          b(i, j) = dcmplx(br(i, j), nz)
        else
          b(i, j) = dcmplx(br(i, j), 0.0d0)
        end if
      end do
    end do
    if (kind == 3 .or. kind == 5) b(3, 4) = dcmplx(pinf, 0.0d0)
  end subroutine

  subroutine zsym(a, i, j, v)
    complex*16, intent(inout) :: a(5, 5)
    integer, intent(in) :: i, j
    complex*16, intent(in) :: v
    a(i, j) = v
    a(j, i) = v
  end subroutine

  subroutine print_zbits(name, z, n)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    complex*16, intent(in) :: z(n)
    integer(8) :: bits
    integer :: k
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do k = 1, n
      if (k > 1) write(*, '(A)', advance='no') ','
      bits = transfer(dble(z(k)), bits)
      write(*, '(A,Z16.16,A)', advance='no') '"', bits, '",'
      bits = transfer(dimag(z(k)), bits)
      write(*, '(A,Z16.16,A)', advance='no') '"', bits, '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine
  subroutine print_cmatrix(name, arr, lda_val, m_val, n_val)
    character(*), intent(in) :: name
    integer, intent(in) :: lda_val, m_val, n_val
    double precision, intent(in) :: arr(2*lda_val, *)
    integer :: i, j
    logical :: first
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    first = .true.
    do j = 1, n_val
      do i = 1, m_val
        if (.not. first) write(*, '(A)', advance='no') ','
        first = .false.
        write(*, '(ES25.17E3)', advance='no') arr(2*(i-1)+1, j)
        write(*, '(A)', advance='no') ','
        write(*, '(ES25.17E3)', advance='no') arr(2*(i-1)+2, j)
      end do
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

end program
