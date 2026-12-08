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
  integer :: zmode

  lda = 4
  ldb = 4
  zmode = 0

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
  !   a_inf:     the b_inf A with one Inf, at (1,5) and (5,1): the far corner
  !              of the strict triangle, the last entry of its first row and
  !              of its last column, so a scan of A that stopped one short
  !              would send the call to the tiled path, whose 0*Inf the
  !              reference skips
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
  do kind = 1, 6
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
            case (6)
              cname = 'a_inf_'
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

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Every SIDE/UPLO/TRANSA/DIAG combination; sizes reach the
  ! 2x2 tile, the odd remainder row and edge column, and on the right a
  ! tile row longer than the packed strip of ALPHA*op(A) (256 terms) with
  ! more than one 64-column block. ALPHA is general and (1,0). Data mixes
  ! magnitudes 2^-12..2^12 with near-cancelling +-(1 + k*2^-30). Inputs are
  ! generated at run time from `seed` (printed as IEEE bits for the small
  ! cases) and the result is printed as IEEE bits (for the large cases only
  ! its first and last `nedge` columns).
  call run_case('refOrder_lunn_7x5', 'L', 'U', 'N', 'N', 7, 5, (0.7d0, 0.2d0), 101, 0)
  call run_case('refOrder_lunu_7x5', 'L', 'U', 'N', 'U', 7, 5, (-1.25d0, 0.5d0), 138, 0)
  call run_case('refOrder_lutn_7x5', 'L', 'U', 'T', 'N', 7, 5, (0.375d0, -1.0d0), 175, 0)
  call run_case('refOrder_lutu_7x5', 'L', 'U', 'T', 'U', 7, 5, (1.0d0, 0.0d0), 212, 0)
  call run_case('refOrder_lucn_7x5', 'L', 'U', 'C', 'N', 7, 5, (0.7d0, 0.2d0), 249, 0)
  call run_case('refOrder_lucu_7x5', 'L', 'U', 'C', 'U', 7, 5, (-1.25d0, 0.5d0), 286, 0)
  call run_case('refOrder_llnn_7x5', 'L', 'L', 'N', 'N', 7, 5, (0.375d0, -1.0d0), 323, 0)
  call run_case('refOrder_llnu_7x5', 'L', 'L', 'N', 'U', 7, 5, (1.0d0, 0.0d0), 360, 0)
  call run_case('refOrder_lltn_7x5', 'L', 'L', 'T', 'N', 7, 5, (0.7d0, 0.2d0), 397, 0)
  call run_case('refOrder_lltu_7x5', 'L', 'L', 'T', 'U', 7, 5, (-1.25d0, 0.5d0), 434, 0)
  call run_case('refOrder_llcn_7x5', 'L', 'L', 'C', 'N', 7, 5, (0.375d0, -1.0d0), 471, 0)
  call run_case('refOrder_llcu_7x5', 'L', 'L', 'C', 'U', 7, 5, (1.0d0, 0.0d0), 508, 0)
  call run_case('refOrder_runn_5x7', 'R', 'U', 'N', 'N', 5, 7, (0.7d0, 0.2d0), 545, 0)
  call run_case('refOrder_runu_5x7', 'R', 'U', 'N', 'U', 5, 7, (-1.25d0, 0.5d0), 582, 0)
  call run_case('refOrder_rutn_5x7', 'R', 'U', 'T', 'N', 5, 7, (0.375d0, -1.0d0), 619, 0)
  call run_case('refOrder_rutu_5x7', 'R', 'U', 'T', 'U', 5, 7, (1.0d0, 0.0d0), 656, 0)
  call run_case('refOrder_rucn_5x7', 'R', 'U', 'C', 'N', 5, 7, (0.7d0, 0.2d0), 693, 0)
  call run_case('refOrder_rucu_5x7', 'R', 'U', 'C', 'U', 5, 7, (-1.25d0, 0.5d0), 730, 0)
  call run_case('refOrder_rlnn_5x7', 'R', 'L', 'N', 'N', 5, 7, (0.375d0, -1.0d0), 767, 0)
  call run_case('refOrder_rlnu_5x7', 'R', 'L', 'N', 'U', 5, 7, (1.0d0, 0.0d0), 804, 0)
  call run_case('refOrder_rltn_5x7', 'R', 'L', 'T', 'N', 5, 7, (0.7d0, 0.2d0), 841, 0)
  call run_case('refOrder_rltu_5x7', 'R', 'L', 'T', 'U', 5, 7, (-1.25d0, 0.5d0), 878, 0)
  call run_case('refOrder_rlcn_5x7', 'R', 'L', 'C', 'N', 5, 7, (0.375d0, -1.0d0), 915, 0)
  call run_case('refOrder_rlcu_5x7', 'R', 'L', 'C', 'U', 5, 7, (1.0d0, 0.0d0), 952, 0)
  call run_case('refOrder_lunn_17x13', 'L', 'U', 'N', 'N', 17, 13, (0.7d0, 0.2d0), 989, 0)
  call run_case('refOrder_llnn_16x9', 'L', 'L', 'N', 'N', 16, 9, (-1.25d0, 0.5d0), 1026, 0)
  call run_case('refOrder_lucn_13x17', 'L', 'U', 'C', 'N', 13, 17, (0.375d0, -1.0d0), 1063, 0)
  call run_case('refOrder_lltu_17x6', 'L', 'L', 'T', 'U', 17, 6, (0.7d0, 0.2d0), 1100, 0)
  call run_case('refOrder_runn_13x17', 'R', 'U', 'N', 'N', 13, 17, (-1.25d0, 0.5d0), 1137, 0)
  call run_case('refOrder_rlnu_9x16', 'R', 'L', 'N', 'U', 9, 16, (0.375d0, -1.0d0), 1174, 0)
  call run_case('refOrder_rucn_17x13', 'R', 'U', 'C', 'N', 17, 13, (0.7d0, 0.2d0), 1211, 0)
  call run_case('refOrder_rltn_6x17', 'R', 'L', 'T', 'N', 6, 17, (-1.25d0, 0.5d0), 1248, 0)
  call run_case('refOrder_runn_66x301', 'R', 'U', 'N', 'N', 66, 301, (0.375d0, -1.0d0), 1285, 3)
  call run_case('refOrder_rlnn_66x300', 'R', 'L', 'N', 'N', 66, 300, (0.7d0, 0.2d0), 1322, 3)
  call run_case('refOrder_rlcn_66x300', 'R', 'L', 'C', 'N', 66, 300, (-1.25d0, 0.5d0), 1359, 3)
  call run_case('refOrder_rutu_67x259', 'R', 'U', 'T', 'U', 67, 259, (0.375d0, -1.0d0), 1396, 3)


  ! refOrder_*_zeros: zero-heavy integer data (see `zap`), so that many results
  ! are exactly zero and the reference's skips (a (0,0) B(K,J) on the left with
  ! no transpose, a (0,0) A(K,J) on the right, a scaling by TEMP = (1,0) on the
  ! right with a transpose) decide their signs, -0 included.
  zmode = 1
  call run_case('refOrder_LUNN_7x5_zeros', 'L', 'U', 'N', 'N', 7, 5, (1.0d0, 0.0d0), 1001, 0)
  call run_case('refOrder_LLNU_7x5_zeros', 'L', 'L', 'N', 'U', 7, 5, (-1.0d0, 0.0d0), 1002, 0)
  call run_case('refOrder_LUCN_6x6_zeros', 'L', 'U', 'C', 'N', 6, 6, (0.0d0, 1.0d0), 1003, 0)
  call run_case('refOrder_RUNN_5x7_zeros', 'R', 'U', 'N', 'N', 5, 7, (1.0d0, 0.0d0), 1004, 0)
  call run_case('refOrder_RLCN_5x7_zeros', 'R', 'L', 'C', 'N', 5, 7, (2.0d0, -1.0d0), 1005, 0)
  call run_case('refOrder_RUTU_6x6_zeros', 'R', 'U', 'T', 'U', 6, 6, (1.0d0, 0.0d0), 1006, 0)
  call run_case('refOrder_RLTN_5x7_zeros', 'R', 'L', 'T', 'N', 5, 7, (1.0d0, 0.0d0), 1007, 0)
  call run_case('refOrder_RUNN_6x7_zeros', 'R', 'U', 'N', 'N', 6, 7, (0.5d0, 1.5d0), 1011, 0)
  call run_case('refOrder_RLNN_7x6_zeros', 'R', 'L', 'N', 'N', 7, 6, (-1.5d0, 0.5d0), 1012, 0)
  call run_case('refOrder_RUCN_6x8_zeros', 'R', 'U', 'C', 'N', 6, 8, (2.0d0, 1.0d0), 1013, 0)
  call run_case('refOrder_LUNN_8x6_zeros', 'L', 'U', 'N', 'N', 8, 6, (0.5d0, -1.0d0), 1014, 0)
  call run_case('refOrder_LLNN_8x7_zeros', 'L', 'L', 'N', 'N', 8, 7, (-1.0d0, 0.0d0), 1015, 0)
  call run_case('refOrder_LUNN_6x6_zeros', 'L', 'U', 'N', 'N', 6, 6, (1.0d0, 0.0d0), 2001, 0)
  call run_case('refOrder_LLNN_6x6_zeros', 'L', 'L', 'N', 'N', 6, 6, (1.0d0, 0.0d0), 2001, 0)
  call run_case('refOrder_LLNN_6x6_zeros_b', 'L', 'L', 'N', 'N', 6, 6, (1.0d0, 0.0d0), 2002, 0)
  ! The same data with B scaled by 2^-1073 and a small ALPHA: some ALPHA*B(K,J)
  ! underflow to (0,0) for a nonzero B(K,J), which the reference does not skip.
  zmode = 2
  call run_case('refOrder_LLNN_7x5_tiny', 'L', 'L', 'N', 'N', 7, 5, (0.25d0, 0.125d0), 1008, 0)
  ! Only the second half of B's storage scaled: the first underflow comes in
  ! the middle of a column, after columns and rows already scaled.
  zmode = 3
  call run_case('refOrder_LUNN_7x6_tinyhalf', 'L', 'U', 'N', 'N', 7, 6, (0.25d0, 0.125d0), 1021, 0)
  call run_case('refOrder_LLNN_7x6_tinyhalf', 'L', 'L', 'N', 'N', 7, 6, (0.25d0, -0.125d0), 1022, 0)
  call run_case('refOrder_LUNU_6x5_tinyhalf', 'L', 'U', 'N', 'U', 6, 5, (-0.25d0, 0.125d0), 1023, 0)
  call run_case('refOrder_LLNU_6x5_tinyhalf', 'L', 'L', 'N', 'U', 6, 5, (0.125d0, 0.25d0), 1024, 0)
  zmode = 0

contains

  subroutine fill(arr, nn, seed)
    integer, intent(in) :: nn
    double precision, intent(out) :: arr(nn)
    integer, intent(inout) :: seed
    integer :: q, e
    double precision :: u
    do q = 1, nn
      seed = int(mod(int(seed, 8) * 16807_8, 2147483647_8))
      u = dble(seed) / 2147483647.0d0
      select case (mod(seed / 3, 4))
      case (0)
        e = mod(seed / 7, 25) - 12
        arr(q) = (u - 0.5d0) * 2.0d0**e
      case (1)
        arr(q) = 1.0d0 + dble(mod(seed, 97)) * 2.0d0**(-30)
      case (2)
        arr(q) = -(1.0d0 + dble(mod(seed, 89)) * 2.0d0**(-30))
      case default
        arr(q) = u - 0.5d0
      end select
    end do
  end subroutine

  ! Fills A (column-major, lda = K + 1, K = M on the left, N on the right;
  ! both triangles) and B (ldb = M + 1) from `seed` in that order, two
  ! doubles per complex element, runs ZTRMM and prints the M x N result (with
  ! nedge > 0, only columns 1..nedge and N-nedge+1..N). The inputs are
  ! printed too when A and B have at most 400 elements each.
  subroutine run_case(name, sd, ul, ta, dg, mm, nn, al, seed0, nedge)
    character(*), intent(in) :: name
    character, intent(in) :: sd, ul, ta, dg
    integer, intent(in) :: mm, nn, seed0, nedge
    complex*16, intent(in) :: al
    double precision, allocatable :: ar(:), br(:), out(:)
    complex*16, allocatable :: aa(:), bb(:)
    integer :: kk, la, lb, q, i, j, jj, nc, seed
    seed = seed0
    if (sd == 'L') then
      kk = mm
    else
      kk = nn
    end if
    la = kk + 1
    lb = mm + 1
    nc = nn
    if (nedge > 0) nc = 2 * nedge
    allocate(ar(2 * la * kk), br(2 * lb * nn), out(2 * mm * nc))
    allocate(aa(la * kk), bb(lb * nn))
    call fill(ar, 2 * la * kk, seed)
    call fill(br, 2 * lb * nn, seed)
    if (zmode >= 1) then
      call zap(ar, la * kk, seed0)
      call zap(br, lb * nn, seed0 + 1)
    end if
    if (zmode == 2) br = br * 2.0d0**(-1073)
    if (zmode == 3) br(lb * nn + 1:) = br(lb * nn + 1:) * 2.0d0**(-1073)
    do q = 1, la * kk
      aa(q) = dcmplx(ar(2 * q - 1), ar(2 * q))
    end do
    do q = 1, lb * nn
      bb(q) = dcmplx(br(2 * q - 1), br(2 * q))
    end do
    call begin_test(name)
    call print_char('side', sd)
    call print_char('uplo', ul)
    call print_char('transa', ta)
    call print_char('diag', dg)
    call print_int('M', mm)
    call print_int('N', nn)
    call print_int('lda', la)
    call print_int('ldb', lb)
    call print_int('seed', seed0)
    call print_int('nedge', nedge)
    call print_int('zeros', zmode)
    call print_bits('alpha', (/ dble(al), dimag(al) /), 2)
    if (la * kk <= 400 .and. lb * nn <= 400) then
      call print_bits('A', ar, 2 * la * kk)
      call print_bits('B0', br, 2 * lb * nn)
    end if
    call ztrmm(sd, ul, ta, dg, mm, nn, al, aa, la, bb, lb)
    do jj = 1, nc
      j = jj
      if (nedge > 0 .and. jj > nedge) j = nn - nc + jj
      do i = 1, mm
        q = i + (j - 1) * lb
        out(2 * (i + (jj - 1) * mm) - 1) = dble(bb(q))
        out(2 * (i + (jj - 1) * mm)) = dimag(bb(q))
      end do
    end do
    call print_bits('B', out, 2 * mm * nc)
    call end_test()
    deallocate(ar, br, out, aa, bb)
  end subroutine

  ! Zero-heavy integer data: complex element c (1-based) becomes (0,0) with
  ! signs from c, a small integer pair in [-2, 2], or keeps its fill value,
  ! chosen by mod(37*c + key, 11).
  subroutine zap(arr, nc, key)
    integer, intent(in) :: nc, key
    double precision, intent(inout) :: arr(2 * nc)
    integer :: c, h
    double precision :: nzero
    nzero = sign(0.0d0, -1.0d0)
    do c = 1, nc
      h = mod(37 * c + key, 11)
      if (h < 3) then
        arr(2 * c - 1) = 0.0d0
        arr(2 * c) = 0.0d0
        if (mod(c, 2) == 0) arr(2 * c - 1) = nzero
        if (mod(c, 3) == 0) arr(2 * c) = nzero
      else if (h < 8) then
        arr(2 * c - 1) = dble(mod(13 * c + key, 5) - 2)
        arr(2 * c) = dble(mod(7 * c + key, 5) - 2)
      end if
    end do
  end subroutine

  subroutine print_bits(name, arr, nn)
    character(*), intent(in) :: name
    integer, intent(in) :: nn
    double precision, intent(in) :: arr(nn)
    integer(8) :: bits
    integer :: q
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do q = 1, nn
      if (q > 1) write(*, '(A)', advance='no') ','
      bits = transfer(arr(q), bits)
      write(*, '(A,Z16.16,A)', advance='no') '"', bits, '"'
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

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
    else if (kind == 6) then
      call zsym(a, 1, 5, dcmplx(pinf, -1.0d0))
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
