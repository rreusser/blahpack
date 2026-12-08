program test_zhemm
  use test_utils
  implicit none
  complex*16 :: a(16), b(16), c(16)
  double precision :: a_r(32), b_r(32), c_r(32)
  equivalence (a, a_r)
  equivalence (b, b_r)
  equivalence (c, c_r)

  ! Test 1: SIDE='L', UPLO='U', basic 3x2
  ! A is 3x3 Hermitian (upper stored), B is 3x2, C is 3x2
  ! A = [2 1+i 3-2i; 1-i 4 2+i; 3+2i 2-i 5]
  ! Upper: A(1,1)=2, A(1,2)=1+i, A(1,3)=3-2i, A(2,2)=4, A(2,3)=2+i, A(3,3)=5
  ! (diagonal is real)
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 0.0d0)   ! A(1,1)
  a(4) = (1.0d0, 1.0d0)   ! A(1,2)
  a(5) = (4.0d0, 0.0d0)   ! A(2,2)
  a(7) = (3.0d0, -2.0d0)  ! A(1,3)
  a(8) = (2.0d0, 1.0d0)   ! A(2,3)
  a(9) = (5.0d0, 0.0d0)   ! A(3,3)

  b = (0.0d0, 0.0d0)
  b(1) = (1.0d0, 0.5d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 1.0d0)
  b(4) = (4.0d0, 2.0d0); b(5) = (5.0d0, 0.0d0);  b(6) = (6.0d0, -0.5d0)

  c = (0.0d0, 0.0d0)
  call zhemm('L', 'U', 3, 2, (1.0d0,0.0d0), a, 3, b, 3, (0.0d0,0.0d0), c, 3)
  call begin_test('left_upper_basic')
  call print_array('C', c_r, 12)
  call end_test()

  ! Test 2: SIDE='L', UPLO='L', same Hermitian matrix stored in lower triangle
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 0.0d0)   ! A(1,1)
  a(2) = (1.0d0, -1.0d0)  ! A(2,1) = conj(A(1,2))
  a(3) = (3.0d0, 2.0d0)   ! A(3,1) = conj(A(1,3))
  a(5) = (4.0d0, 0.0d0)   ! A(2,2)
  a(6) = (2.0d0, -1.0d0)  ! A(3,2) = conj(A(2,3))
  a(9) = (5.0d0, 0.0d0)   ! A(3,3)

  c = (0.0d0, 0.0d0)
  call zhemm('L', 'L', 3, 2, (1.0d0,0.0d0), a, 3, b, 3, (0.0d0,0.0d0), c, 3)
  call begin_test('left_lower_basic')
  call print_array('C', c_r, 12)
  call end_test()

  ! Test 3: SIDE='R', UPLO='U', M=2, N=3
  ! B is 2x3, A is 3x3 Hermitian (upper)
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 0.0d0); a(4) = (1.0d0, 1.0d0); a(5) = (4.0d0, 0.0d0)
  a(7) = (3.0d0, -2.0d0); a(8) = (2.0d0, 1.0d0); a(9) = (5.0d0, 0.0d0)

  b = (0.0d0, 0.0d0)
  b(1) = (1.0d0, 0.5d0); b(2) = (2.0d0, -1.0d0)
  b(3) = (3.0d0, 1.0d0); b(4) = (4.0d0, 2.0d0)
  b(5) = (5.0d0, 0.0d0); b(6) = (6.0d0, -0.5d0)

  c = (0.0d0, 0.0d0)
  call zhemm('R', 'U', 2, 3, (1.0d0,0.0d0), a, 3, b, 2, (0.0d0,0.0d0), c, 2)
  call begin_test('right_upper_basic')
  call print_array('C', c_r, 12)
  call end_test()

  ! Test 4: SIDE='R', UPLO='L'
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 0.0d0); a(2) = (1.0d0, -1.0d0); a(3) = (3.0d0, 2.0d0)
  a(5) = (4.0d0, 0.0d0); a(6) = (2.0d0, -1.0d0); a(9) = (5.0d0, 0.0d0)

  c = (0.0d0, 0.0d0)
  call zhemm('R', 'L', 2, 3, (1.0d0,0.0d0), a, 3, b, 2, (0.0d0,0.0d0), c, 2)
  call begin_test('right_lower_basic')
  call print_array('C', c_r, 12)
  call end_test()

  ! Test 5: complex alpha=(2,1), complex beta=(0.5,-0.5)
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 0.0d0); a(4) = (1.0d0, 1.0d0); a(5) = (4.0d0, 0.0d0)
  a(7) = (3.0d0, -2.0d0); a(8) = (2.0d0, 1.0d0); a(9) = (5.0d0, 0.0d0)

  b = (0.0d0, 0.0d0)
  b(1) = (1.0d0, 0.5d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 1.0d0)
  b(4) = (4.0d0, 2.0d0); b(5) = (5.0d0, 0.0d0);  b(6) = (6.0d0, -0.5d0)

  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 1.0d0); c(2) = (2.0d0, -1.0d0); c(3) = (0.5d0, 0.5d0)
  c(4) = (1.0d0, 0.0d0); c(5) = (0.0d0, 2.0d0);  c(6) = (3.0d0, -1.0d0)

  call zhemm('L', 'U', 3, 2, (2.0d0,1.0d0), a, 3, b, 3, (0.5d0,-0.5d0), c, 3)
  call begin_test('complex_alpha_beta')
  call print_array('C', c_r, 12)
  call end_test()

  ! Test 6: alpha=0, beta=(2,0) — just scale C
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 2.0d0); c(2) = (3.0d0, 4.0d0)
  c(3) = (5.0d0, 6.0d0); c(4) = (7.0d0, 8.0d0)

  call zhemm('L', 'U', 2, 2, (0.0d0,0.0d0), a, 3, b, 2, (2.0d0,0.0d0), c, 2)
  call begin_test('alpha_zero')
  call print_array('C', c_r, 8)
  call end_test()

  ! Test 7: M=0 quick return
  c(1) = (99.0d0, 0.0d0)
  call zhemm('L', 'U', 0, 2, (1.0d0,0.0d0), a, 1, b, 1, (0.0d0,0.0d0), c, 1)
  call begin_test('m_zero')
  call print_array('C', c_r, 2)
  call end_test()

  ! Test 8: N=0 quick return
  c(1) = (99.0d0, 0.0d0)
  call zhemm('L', 'U', 2, 0, (1.0d0,0.0d0), a, 2, b, 2, (0.0d0,0.0d0), c, 2)
  call begin_test('n_zero')
  call print_array('C', c_r, 2)
  call end_test()

  ! Test 9: 1x1 scalar case
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (3.0d0, 0.0d0)
  b(1) = (5.0d0, 2.0d0)
  call zhemm('L', 'U', 1, 1, (2.0d0,1.0d0), a, 1, b, 1, (0.0d0,0.0d0), c, 1)
  call begin_test('scalar')
  call print_array('C', c_r, 2)
  call end_test()

  ! Test 10: beta=0 overwrites C
  c = (0.0d0, 0.0d0)
  c(1) = (999.0d0, 999.0d0); c(2) = (999.0d0, 999.0d0)
  c(3) = (999.0d0, 999.0d0); c(4) = (999.0d0, 999.0d0)
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 0.0d0); a(3) = (0.0d0, 0.0d0)
  a(4) = (1.0d0, 0.0d0)
  b = (0.0d0, 0.0d0)
  b(1) = (2.0d0, 1.0d0); b(2) = (3.0d0, -1.0d0)
  b(3) = (4.0d0, 0.5d0); b(4) = (5.0d0, 2.0d0)
  call zhemm('L', 'L', 2, 2, (1.0d0,0.0d0), a, 2, b, 2, (0.0d0,0.0d0), c, 2)
  call begin_test('beta_zero')
  call print_array('C', c_r, 8)
  call end_test()

  ! Test 11: alpha=0, beta=0 — zero out C
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 88.0d0); c(2) = (77.0d0, 66.0d0)
  c(3) = (55.0d0, 44.0d0); c(4) = (33.0d0, 22.0d0)
  call zhemm('L', 'U', 2, 2, (0.0d0,0.0d0), a, 2, b, 2, (0.0d0,0.0d0), c, 2)
  call begin_test('alpha_zero_beta_zero')
  call print_array('C', c_r, 8)
  call end_test()

  ! Test 12: SIDE='L', UPLO='L', nonzero beta
  ! This covers left/lower with beta != 0 path (lines 239-243 in JS)
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 0.0d0)   ! A(1,1)
  a(2) = (1.0d0, -1.0d0)  ! A(2,1) = conj(A(1,2))
  a(3) = (3.0d0, 2.0d0)   ! A(3,1) = conj(A(1,3))
  a(5) = (4.0d0, 0.0d0)   ! A(2,2)
  a(6) = (2.0d0, -1.0d0)  ! A(3,2) = conj(A(2,3))
  a(9) = (5.0d0, 0.0d0)   ! A(3,3)

  b = (0.0d0, 0.0d0)
  b(1) = (1.0d0, 0.5d0); b(2) = (2.0d0, -1.0d0); b(3) = (3.0d0, 1.0d0)
  b(4) = (4.0d0, 2.0d0); b(5) = (5.0d0, 0.0d0);  b(6) = (6.0d0, -0.5d0)

  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 1.0d0); c(2) = (2.0d0, -1.0d0); c(3) = (0.5d0, 0.5d0)
  c(4) = (1.0d0, 0.0d0); c(5) = (0.0d0, 2.0d0);  c(6) = (3.0d0, -1.0d0)
  call zhemm('L', 'L', 3, 2, (1.0d0,0.0d0), a, 3, b, 3, (0.5d0,0.0d0), c, 3)
  call begin_test('left_lower_nonzero_beta')
  call print_array('C', c_r, 12)
  call end_test()

  ! Test 13: SIDE='R', UPLO='U', nonzero beta
  ! This covers right side with beta != 0 on the diagonal (lines 267-278 in JS)
  a = (0.0d0, 0.0d0)
  a(1) = (2.0d0, 0.0d0); a(4) = (1.0d0, 1.0d0); a(5) = (4.0d0, 0.0d0)
  a(7) = (3.0d0, -2.0d0); a(8) = (2.0d0, 1.0d0); a(9) = (5.0d0, 0.0d0)

  b = (0.0d0, 0.0d0)
  b(1) = (1.0d0, 0.5d0); b(2) = (2.0d0, -1.0d0)
  b(3) = (3.0d0, 1.0d0); b(4) = (4.0d0, 2.0d0)
  b(5) = (5.0d0, 0.0d0); b(6) = (6.0d0, -0.5d0)

  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 1.0d0); c(2) = (2.0d0, -1.0d0)
  c(3) = (0.5d0, 0.5d0); c(4) = (1.0d0, 0.0d0)
  c(5) = (0.0d0, 2.0d0); c(6) = (3.0d0, -1.0d0)
  call zhemm('R', 'U', 2, 3, (1.0d0,0.0d0), a, 3, b, 2, (0.5d0,0.5d0), c, 2)
  call begin_test('right_upper_nonzero_beta')
  call print_array('C', c_r, 12)
  call end_test()

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Every SIDE/UPLO pair; sizes reach the 2x2 complex tiles,
  ! the leftover row (M odd) and column (N odd), shapes with one row or
  ! column, the column panels of NC = 32 (N = 70), the one-pass left-side
  ! kernel (M <= 256) and the two-pass one (M > 256: K-panels of 256,
  ! ascending for UPLO = 'U' and descending for 'L'), and the right-side
  ! K-panels (N > 256). ALPHA and BETA are complex, real, imaginary, zero
  ! and one. A is stored full square with both triangles and the diagonal's
  ! imaginary parts set, so what is not referenced must be ignored. Data mixes
  ! magnitudes 2^-12..2^12, near-cancelling +-(1 + k*2^-30), and +0 and -0.
  ! Inputs are generated at run time from `seed` (printed as IEEE bits for
  ! the small cases) and the result is printed as IEEE bits.
  call run_case('refOrder_lu_7x6', 'L', 'U', 7, 6, 0.7d0, 0.2d0, 0.3d0, -0.4d0, 101)
  call run_case('refOrder_lu_9x9_beta1', 'L', 'U', 9, 9, 0.375d0, -1.0d0, 1.0d0, 0.0d0, 138)
  call run_case('refOrder_lu_3x5_beta0', 'L', 'U', 3, 5, 1.5d0, 0.0d0, 0.0d0, 0.0d0, 175)
  call run_case('refOrder_lu_1x3', 'L', 'U', 1, 3, 0.7d0, 0.2d0, 0.5d0, 0.5d0, 212)
  call run_case('refOrder_lu_6x70', 'L', 'U', 6, 70, 0.0d0, 1.0d0, 0.5d0, 0.25d0, 249)
  call run_case('refOrder_lu_300x6', 'L', 'U', 300, 6, -0.75d0, 0.5d0, 0.3d0, 0.1d0, 286)
  call run_case('refOrder_lu_261x5_beta0', 'L', 'U', 261, 5, 0.7d0, -0.3d0, 0.0d0, 0.0d0, 323)
  call run_case('refOrder_lu_520x4_beta1', 'L', 'U', 520, 4, 0.3d0, 0.6d0, 1.0d0, 0.0d0, 360)
  call run_case('refOrder_ll_7x6_beta0', 'L', 'L', 7, 6, -1.25d0, 0.5d0, 0.0d0, 0.0d0, 397)
  call run_case('refOrder_ll_6x5', 'L', 'L', 6, 5, 0.7d0, 0.2d0, -0.5d0, 0.3d0, 434)
  call run_case('refOrder_ll_5x3_beta1', 'L', 'L', 5, 3, 0.7d0, 0.0d0, 1.0d0, 0.0d0, 471)
  call run_case('refOrder_ll_2x1', 'L', 'L', 2, 1, 0.3d0, -0.7d0, 0.25d0, 1.0d0, 508)
  call run_case('refOrder_ll_9x70_beta0', 'L', 'L', 9, 70, 0.375d0, 0.125d0, 0.0d0, 0.0d0, 545)
  call run_case('refOrder_ll_300x5', 'L', 'L', 300, 5, 0.7d0, 0.2d0, -0.5d0, 0.5d0, 582)
  call run_case('refOrder_ll_257x6_beta0', 'L', 'L', 257, 6, 0.0d0, -1.0d0, 0.0d0, 0.0d0, 619)
  call run_case('refOrder_ll_520x4', 'L', 'L', 520, 4, 1.0d0, 0.0d0, 0.5d0, -0.25d0, 656)
  call run_case('refOrder_ru_6x7', 'R', 'U', 6, 7, 0.7d0, 0.2d0, 0.3d0, -0.4d0, 693)
  call run_case('refOrder_ru_9x9_beta1', 'R', 'U', 9, 9, 0.375d0, -1.0d0, 1.0d0, 0.0d0, 730)
  call run_case('refOrder_ru_5x3_beta0', 'R', 'U', 5, 3, 1.5d0, 0.5d0, 0.0d0, 0.0d0, 767)
  call run_case('refOrder_ru_3x1', 'R', 'U', 3, 1, 0.7d0, 0.2d0, 0.5d0, 0.5d0, 804)
  call run_case('refOrder_ru_70x6', 'R', 'U', 70, 6, 0.0d0, 1.0d0, 0.5d0, 0.25d0, 841)
  call run_case('refOrder_ru_6x300', 'R', 'U', 6, 300, -0.75d0, 0.5d0, 0.3d0, 0.1d0, 878)
  call run_case('refOrder_ru_5x257_beta0', 'R', 'U', 5, 257, 0.7d0, -0.3d0, 0.0d0, 0.0d0, 915)
  call run_case('refOrder_ru_4x520_beta1', 'R', 'U', 4, 520, 0.3d0, 0.6d0, 1.0d0, 0.0d0, 952)
  call run_case('refOrder_rl_6x7_beta0', 'R', 'L', 6, 7, -1.25d0, 0.5d0, 0.0d0, 0.0d0, 989)
  call run_case('refOrder_rl_5x6', 'R', 'L', 5, 6, 0.7d0, 0.2d0, -0.5d0, 0.3d0, 1026)
  call run_case('refOrder_rl_3x5_beta1', 'R', 'L', 3, 5, 0.7d0, 0.0d0, 1.0d0, 0.0d0, 1063)
  call run_case('refOrder_rl_1x2', 'R', 'L', 1, 2, 0.3d0, -0.7d0, 0.25d0, 1.0d0, 1100)
  call run_case('refOrder_rl_70x9_beta0', 'R', 'L', 70, 9, 0.375d0, 0.125d0, 0.0d0, 0.0d0, 1137)
  call run_case('refOrder_rl_5x300', 'R', 'L', 5, 300, 0.7d0, 0.2d0, -0.5d0, 0.5d0, 1174)
  call run_case('refOrder_rl_6x257_beta0', 'R', 'L', 6, 257, 0.0d0, -1.0d0, 0.0d0, 0.0d0, 1211)
  call run_case('refOrder_rl_4x520', 'R', 'L', 4, 520, 1.0d0, 0.0d0, 0.5d0, -0.25d0, 1248)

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
      select case (mod(seed / 3, 5))
      case (0)
        e = mod(seed / 7, 25) - 12
        arr(q) = (u - 0.5d0) * 2.0d0**e
      case (1)
        arr(q) = 1.0d0 + dble(mod(seed, 97)) * 2.0d0**(-30)
      case (2)
        arr(q) = -(1.0d0 + dble(mod(seed, 89)) * 2.0d0**(-30))
      case (3)
        arr(q) = u - 0.5d0
      case default
        if (mod(seed, 2) == 0) then
          arr(q) = 0.0d0
        else
          arr(q) = sign(0.0d0, -1.0d0)
        end if
      end select
    end do
  end subroutine

  ! Fills A (ka x ka, column-major, lda = ka + 1, both triangles), B
  ! (ldb = M + 1) and C (ldc = M + 1) from `seed` in that order, as
  ! interleaved real and imaginary parts, runs ZHEMM and prints the M x N
  ! result. The inputs are printed too when A and B have at most 400 doubles
  ! each.
  subroutine run_case(name, sd, ul, mm, nn, alr, ali, ber, bei, seed0)
    character(*), intent(in) :: name
    character, intent(in) :: sd, ul
    integer, intent(in) :: mm, nn, seed0
    double precision, intent(in) :: alr, ali, ber, bei
    double precision, allocatable :: da(:), db(:), dc(:), res(:)
    complex*16, allocatable :: za(:), zb(:), zc(:)
    integer :: ka, la, lb, lc, i, j, q, seed
    seed = seed0
    if (sd == 'L') then
      ka = mm
    else
      ka = nn
    end if
    la = ka + 1
    lb = mm + 1
    lc = mm + 1
    allocate(da(2 * la * ka), db(2 * lb * nn), dc(2 * lc * nn), res(2 * mm * nn))
    allocate(za(la * ka), zb(lb * nn), zc(lc * nn))
    call fill(da, 2 * la * ka, seed)
    call fill(db, 2 * lb * nn, seed)
    call fill(dc, 2 * lc * nn, seed)
    do q = 1, la * ka
      za(q) = dcmplx(da(2 * q - 1), da(2 * q))
    end do
    do q = 1, lb * nn
      zb(q) = dcmplx(db(2 * q - 1), db(2 * q))
    end do
    do q = 1, lc * nn
      zc(q) = dcmplx(dc(2 * q - 1), dc(2 * q))
    end do
    call begin_test(name)
    call print_char('side', sd)
    call print_char('uplo', ul)
    call print_int('M', mm)
    call print_int('N', nn)
    call print_int('lda', la)
    call print_int('ldb', lb)
    call print_int('ldc', lc)
    call print_int('seed', seed0)
    call print_bits('alpha', (/ alr, ali /), 2)
    call print_bits('beta', (/ ber, bei /), 2)
    if (2 * la * ka <= 400 .and. 2 * lb * nn <= 400) then
      call print_bits('A', da, 2 * la * ka)
      call print_bits('B', db, 2 * lb * nn)
      call print_bits('C0', dc, 2 * lc * nn)
    end if
    call zhemm(sd, ul, mm, nn, dcmplx(alr, ali), za, la, zb, lb, dcmplx(ber, bei), zc, lc)
    do j = 1, nn
      do i = 1, mm
        q = i + (j - 1) * mm
        res(2 * q - 1) = dble(zc(i + (j - 1) * lc))
        res(2 * q) = dimag(zc(i + (j - 1) * lc))
      end do
    end do
    call print_bits('C', res, 2 * mm * nn)
    call end_test()
    deallocate(da, db, dc, res, za, zb, zc)
  end subroutine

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

end program
