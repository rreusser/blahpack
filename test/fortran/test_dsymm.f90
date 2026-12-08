program test_dsymm
  use test_utils
  implicit none
  double precision :: a(16), b(16), c(16)

  ! Test 1: SIDE='L', UPLO='U', basic 3x2
  ! A is 3x3 symmetric (upper stored), B is 3x2, C is 3x2
  ! A = [2 1 3; 1 4 2; 3 2 5] (upper: A(1,1)=2, A(1,2)=1, A(1,3)=3, A(2,2)=4, A(2,3)=2, A(3,3)=5)
  ! B = [1 4; 2 5; 3 6]
  ! C = alpha*A*B + beta*C = 1.0*A*B + 0.0*C
  ! A*B col 1: [2*1+1*2+3*3, 1*1+4*2+2*3, 3*1+2*2+5*3] = [13, 15, 22]
  ! A*B col 2: [2*4+1*5+3*6, 1*4+4*5+2*6, 3*4+2*5+5*6] = [31, 36, 52]
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 2.0d0; a(2) = 1.0d0; a(3) = 3.0d0  ! col 1 (but only upper matters: a(1)=2)
  ! Wait, column-major: A(1,1)=a(1), A(2,1)=a(2), A(3,1)=a(3), A(1,2)=a(4), ...
  ! For upper: use A(i,j) where i<=j
  a = 0.0d0
  a(1) = 2.0d0  ! A(1,1)
  a(4) = 1.0d0  ! A(1,2)
  a(5) = 4.0d0  ! A(2,2)
  a(7) = 3.0d0  ! A(1,3)
  a(8) = 2.0d0  ! A(2,3)
  a(9) = 5.0d0  ! A(3,3)
  ! LDA=3

  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0  ! col 1
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0  ! col 2

  call dsymm('L', 'U', 3, 2, 1.0d0, a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('left_upper_basic')
  call print_matrix('C', c, 3, 3, 2)
  call end_test()

  ! Test 2: SIDE='L', UPLO='L', same matrix but lower stored
  a = 0.0d0
  a(1) = 2.0d0  ! A(1,1)
  a(2) = 1.0d0  ! A(2,1)
  a(3) = 3.0d0  ! A(3,1)
  a(5) = 4.0d0  ! A(2,2)
  a(6) = 2.0d0  ! A(3,2)
  a(9) = 5.0d0  ! A(3,3)

  c = 0.0d0
  call dsymm('L', 'L', 3, 2, 1.0d0, a, 3, b, 3, 0.0d0, c, 3)
  call begin_test('left_lower_basic')
  call print_matrix('C', c, 3, 3, 2)
  call end_test()

  ! Test 3: SIDE='R', UPLO='U', 2x3 * 3x3sym
  ! B is 2x3, A is 3x3 symmetric (upper stored)
  ! C = alpha*B*A + beta*C
  ! Reuse same A (upper stored) from test 1
  a = 0.0d0
  a(1) = 2.0d0; a(4) = 1.0d0; a(5) = 4.0d0
  a(7) = 3.0d0; a(8) = 2.0d0; a(9) = 5.0d0
  ! B is 2x3: B = [1 3 5; 2 4 6]
  b = 0.0d0
  b(1) = 1.0d0; b(2) = 2.0d0  ! col 1
  b(3) = 3.0d0; b(4) = 4.0d0  ! col 2
  b(5) = 5.0d0; b(6) = 6.0d0  ! col 3
  ! LDB=2

  c = 0.0d0
  call dsymm('R', 'U', 2, 3, 1.0d0, a, 3, b, 2, 0.0d0, c, 2)
  call begin_test('right_upper_basic')
  call print_matrix('C', c, 2, 2, 3)
  call end_test()

  ! Test 4: SIDE='R', UPLO='L'
  a = 0.0d0
  a(1) = 2.0d0; a(2) = 1.0d0; a(3) = 3.0d0
  a(5) = 4.0d0; a(6) = 2.0d0; a(9) = 5.0d0

  c = 0.0d0
  call dsymm('R', 'L', 2, 3, 1.0d0, a, 3, b, 2, 0.0d0, c, 2)
  call begin_test('right_lower_basic')
  call print_matrix('C', c, 2, 2, 3)
  call end_test()

  ! Test 5: alpha=2, beta=3
  a = 0.0d0
  a(1) = 2.0d0; a(4) = 1.0d0; a(5) = 4.0d0
  a(7) = 3.0d0; a(8) = 2.0d0; a(9) = 5.0d0

  b = 0.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0

  c = 0.0d0
  c(1) = 1.0d0; c(2) = 1.0d0; c(3) = 1.0d0
  c(4) = 1.0d0; c(5) = 1.0d0; c(6) = 1.0d0

  call dsymm('L', 'U', 3, 2, 2.0d0, a, 3, b, 3, 3.0d0, c, 3)
  call begin_test('alpha_beta_scaling')
  call print_matrix('C', c, 3, 3, 2)
  call end_test()

  ! Test 6: alpha=0, beta=2 — just scale C
  c = 0.0d0
  c(1) = 1.0d0; c(2) = 2.0d0; c(3) = 3.0d0; c(4) = 4.0d0
  call dsymm('L', 'U', 2, 2, 0.0d0, a, 3, b, 3, 2.0d0, c, 2)
  call begin_test('alpha_zero')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! Test 7: M=0 quick return
  c(1) = 99.0d0
  call dsymm('L', 'U', 0, 2, 1.0d0, a, 1, b, 1, 0.0d0, c, 1)
  call begin_test('m_zero')
  call print_scalar('C1', c(1))
  call end_test()

  ! Test 8: N=0 quick return
  c(1) = 99.0d0
  call dsymm('L', 'U', 2, 0, 1.0d0, a, 2, b, 2, 0.0d0, c, 2)
  call begin_test('n_zero')
  call print_scalar('C1', c(1))
  call end_test()

  ! Test 9: N=1, M=1 scalar-like
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 3.0d0
  b(1) = 5.0d0
  call dsymm('L', 'U', 1, 1, 2.0d0, a, 1, b, 1, 0.0d0, c, 1)
  call begin_test('scalar')
  call print_scalar('C1', c(1))
  call end_test()

  ! Test 10: beta=0 overwrites C
  c = 0.0d0
  c(1) = 999.0d0; c(2) = 999.0d0; c(3) = 999.0d0; c(4) = 999.0d0
  a = 0.0d0; a(1) = 1.0d0; a(2) = 0.0d0; a(3) = 0.0d0; a(4) = 1.0d0
  b = 0.0d0; b(1) = 2.0d0; b(2) = 3.0d0; b(3) = 4.0d0; b(4) = 5.0d0
  call dsymm('L', 'L', 2, 2, 1.0d0, a, 2, b, 2, 0.0d0, c, 2)
  call begin_test('beta_zero')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! Test 11: alpha=0, beta=0 — zero out C
  c = 0.0d0
  c(1) = 99.0d0; c(2) = 88.0d0; c(3) = 77.0d0; c(4) = 66.0d0
  call dsymm('L', 'U', 2, 2, 0.0d0, a, 2, b, 2, 0.0d0, c, 2)
  call begin_test('alpha_zero_beta_zero')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! Test 12: SIDE='L', UPLO='L', nonzero beta
  a = 0.0d0
  a(1) = 2.0d0; a(2) = 1.0d0; a(3) = 3.0d0
  a(5) = 4.0d0; a(6) = 2.0d0; a(9) = 5.0d0

  b = 0.0d0
  b(1) = 1.0d0; b(2) = 2.0d0; b(3) = 3.0d0
  b(4) = 4.0d0; b(5) = 5.0d0; b(6) = 6.0d0

  c = 0.0d0
  c(1) = 1.0d0; c(2) = 1.0d0; c(3) = 1.0d0
  c(4) = 1.0d0; c(5) = 1.0d0; c(6) = 1.0d0

  call dsymm('L', 'L', 3, 2, 2.0d0, a, 3, b, 3, 0.5d0, c, 3)
  call begin_test('left_lower_nonzero_beta')
  call print_matrix('C', c, 3, 3, 2)
  call end_test()

  ! Test 13: SIDE='R', UPLO='U', nonzero beta
  a = 0.0d0
  a(1) = 2.0d0; a(4) = 1.0d0; a(5) = 4.0d0
  a(7) = 3.0d0; a(8) = 2.0d0; a(9) = 5.0d0

  b = 0.0d0
  b(1) = 1.0d0; b(2) = 2.0d0
  b(3) = 3.0d0; b(4) = 4.0d0
  b(5) = 5.0d0; b(6) = 6.0d0

  c = 0.0d0
  c(1) = 1.0d0; c(2) = 2.0d0
  c(3) = 3.0d0; c(4) = 4.0d0
  c(5) = 5.0d0; c(6) = 6.0d0

  call dsymm('R', 'U', 2, 3, 1.0d0, a, 3, b, 2, 0.5d0, c, 2)
  call begin_test('right_upper_nonzero_beta')
  call print_matrix('C', c, 2, 2, 3)
  call end_test()

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Every SIDE/UPLO pair; sizes reach the 4x4 tiles, the
  ! leftover rows (M mod 4) and columns (N mod 4), the small-shape reference
  ! loops (fewer than 4 rows or columns), K-panel boundaries (the symmetric
  ! dimension above 256 and 512: ascending and descending over the panels; a
  ! leftover column at a panel start), the one-pass (M <= 128) and two-pass
  ! left-side kernels, the MC = 128 row block (leftover rows after a whole
  ! number of blocks) and the NC = 64 column block. BETA is general,
  ! zero and one. A is stored full square with both triangles set, so the
  ! triangle that is not referenced must be ignored. Data mixes magnitudes
  ! 2^-12..2^12 with near-cancelling +-(1 + k*2^-30). Inputs are generated at
  ! run time from `seed` (printed as IEEE bits for the small cases) and the
  ! result is printed as IEEE bits.
  call run_case('refOrder_lu_7x6', 'L', 'U', 7, 6, 0.7d0, 0.3d0, 138)
  call run_case('refOrder_ll_7x6_beta0', 'L', 'L', 7, 6, -1.25d0, 0.0d0, 175)
  call run_case('refOrder_lu_9x9_beta1', 'L', 'U', 9, 9, 0.375d0, 1.0d0, 212)
  call run_case('refOrder_ll_6x5', 'L', 'L', 6, 5, 0.7d0, -0.5d0, 249)
  call run_case('refOrder_lu_3x5', 'L', 'U', 3, 5, 1.5d0, 0.3d0, 286)
  call run_case('refOrder_ll_5x3', 'L', 'L', 5, 3, 0.7d0, 0.3d0, 323)
  call run_case('refOrder_lu_300x6', 'L', 'U', 300, 6, -0.75d0, 0.3d0, 360)
  call run_case('refOrder_ll_300x5_beta0', 'L', 'L', 300, 5, 0.7d0, 0.0d0, 397)
  call run_case('refOrder_lu_261x4_beta1', 'L', 'U', 261, 4, 0.3d0, 1.0d0, 434)
  call run_case('refOrder_ll_517x5', 'L', 'L', 517, 5, 0.7d0, -0.5d0, 471)
  call run_case('refOrder_lu_9x70', 'L', 'U', 9, 70, 0.375d0, -1.0d0, 508)
  call run_case('refOrder_ll_6x70_beta0', 'L', 'L', 6, 70, -1.25d0, 0.0d0, 545)
  call run_case('refOrder_ru_6x7', 'R', 'U', 6, 7, 0.7d0, 0.3d0, 582)
  call run_case('refOrder_rl_6x7_beta0', 'R', 'L', 6, 7, -1.25d0, 0.0d0, 619)
  call run_case('refOrder_ru_9x9_beta1', 'R', 'U', 9, 9, 0.375d0, 1.0d0, 656)
  call run_case('refOrder_rl_5x6', 'R', 'L', 5, 6, 0.7d0, -0.5d0, 693)
  call run_case('refOrder_ru_5x3', 'R', 'U', 5, 3, 1.5d0, 0.3d0, 730)
  call run_case('refOrder_rl_3x5', 'R', 'L', 3, 5, 0.7d0, 0.3d0, 767)
  call run_case('refOrder_ru_6x300', 'R', 'U', 6, 300, -0.75d0, 0.3d0, 804)
  call run_case('refOrder_rl_5x300_beta0', 'R', 'L', 5, 300, 0.7d0, 0.0d0, 841)
  call run_case('refOrder_ru_4x261_beta1', 'R', 'U', 4, 261, 0.3d0, 1.0d0, 878)
  call run_case('refOrder_rl_5x517', 'R', 'L', 5, 517, 0.7d0, -0.5d0, 915)
  call run_case('refOrder_ru_133x6', 'R', 'U', 133, 6, 0.375d0, -1.0d0, 952)
  call run_case('refOrder_rl_133x9_beta1', 'R', 'L', 133, 9, -1.25d0, 1.0d0, 989)
  call run_case('refOrder_ru_7x70', 'R', 'U', 7, 70, 0.7d0, 0.3d0, 1026)
  call run_case('refOrder_rl_6x70_beta0', 'R', 'L', 6, 70, -1.25d0, 0.0d0, 1063)
  call run_case('refOrder_lu_133x5_beta0', 'L', 'U', 133, 5, 0.7d0, 0.0d0, 1100)
  call run_case('refOrder_lu_2x6_beta0', 'L', 'U', 2, 6, -0.75d0, 0.0d0, 1137)
  call run_case('refOrder_ru_6x257', 'R', 'U', 6, 257, 0.7d0, 0.3d0, 1174)
  call run_case('refOrder_rl_5x257_beta0', 'R', 'L', 5, 257, -1.25d0, 0.0d0, 1211)
  call run_case('refOrder_ru_130x7', 'R', 'U', 130, 7, 0.375d0, -0.5d0, 1248)
  call run_case('refOrder_rl_6x2_beta0', 'R', 'L', 6, 2, 0.7d0, 0.0d0, 1285)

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

  ! Fills A (ka x ka, column-major, lda = ka + 1, both triangles), B
  ! (ldb = M + 1) and C (ldc = M + 1) from `seed` in that order, runs DSYMM
  ! and prints the M x N result. The inputs are printed too when A and B
  ! have at most 400 elements each.
  subroutine run_case(name, sd, ul, mm, nn, al, be, seed0)
    character(*), intent(in) :: name
    character, intent(in) :: sd, ul
    integer, intent(in) :: mm, nn, seed0
    double precision, intent(in) :: al, be
    double precision, allocatable :: aa(:), bb(:), cc(:), res(:)
    integer :: ka, la, lb, lc, i, j, seed
    seed = seed0
    if (sd == 'L') then
      ka = mm
    else
      ka = nn
    end if
    la = ka + 1
    lb = mm + 1
    lc = mm + 1
    allocate(aa(la * ka), bb(lb * nn), cc(lc * nn), res(mm * nn))
    call fill(aa, la * ka, seed)
    call fill(bb, lb * nn, seed)
    call fill(cc, lc * nn, seed)
    call begin_test(name)
    call print_char('side', sd)
    call print_char('uplo', ul)
    call print_int('M', mm)
    call print_int('N', nn)
    call print_int('lda', la)
    call print_int('ldb', lb)
    call print_int('ldc', lc)
    call print_int('seed', seed0)
    call print_bits('alpha', (/ al /), 1)
    call print_bits('beta', (/ be /), 1)
    if (la * ka <= 400 .and. lb * nn <= 400) then
      call print_bits('A', aa, la * ka)
      call print_bits('B', bb, lb * nn)
      call print_bits('C0', cc, lc * nn)
    end if
    call dsymm(sd, ul, mm, nn, al, aa, la, bb, lb, be, cc, lc)
    do j = 1, nn
      do i = 1, mm
        res(i + (j - 1) * mm) = cc(i + (j - 1) * lc)
      end do
    end do
    call print_bits('C', res, mm * nn)
    call end_test()
    deallocate(aa, bb, cc, res)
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
