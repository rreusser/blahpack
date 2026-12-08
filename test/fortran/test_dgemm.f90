program test_dgemm
  use test_utils
  implicit none
  double precision :: a(20), b(20), c(20)
  double precision :: pinf, qnan, nz, zero
  double precision :: alphas(4), betas(4), out(96)

  ! Test 1: basic N,N — C = 1.0*A*B + 0.0*C
  ! A = [1 3; 2 4] (2x2, col-major), B = [5 7; 6 8] (2x2)
  ! C = A*B = [1*5+3*6, 2*5+4*6; 1*7+3*8, 2*7+4*8] = [23, 34; 31, 46]
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 5.0d0; b(2) = 6.0d0; b(3) = 7.0d0; b(4) = 8.0d0
  call dgemm('N', 'N', 2, 2, 2, 1.0d0, a, 2, b, 2, 0.0d0, c, 2)
  call begin_test('basic_nn')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! Test 2: T,N — C = 1.0*A^T*B + 0.0*C
  ! A = [1 2; 3 4] stored as [1,3,2,4] col-major (2x2)
  ! A^T = [1 3; 2 4]
  ! B = [5 7; 6 8]
  ! C = A^T*B = [1*5+2*6, 3*5+4*6; 1*7+2*8, 3*7+4*8] = [17, 39; 23, 53]
  ! But A is (K x M) in T case, so nrowa=K=2
  ! transA='T', M=2, N=2, K=2: A is K x M = 2x2
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 5.0d0; b(2) = 6.0d0; b(3) = 7.0d0; b(4) = 8.0d0
  call dgemm('T', 'N', 2, 2, 2, 1.0d0, a, 2, b, 2, 0.0d0, c, 2)
  call begin_test('tn')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! Test 3: N,T — C = 1.0*A*B^T + 0.0*C
  ! A = [1 3; 2 4] (2x2, col-major)
  ! B stored as [5 6; 7 8] col-major (N x K = 2x2)
  ! B^T = [5 7; 6 8]... Wait, in N,T: B is transposed, so B is (N x K)
  ! transB='T': nrowb=N=2, so B is NxK=2x2
  ! B^T(l,j) = B(j,l)
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 5.0d0; b(2) = 7.0d0; b(3) = 6.0d0; b(4) = 8.0d0
  call dgemm('N', 'T', 2, 2, 2, 1.0d0, a, 2, b, 2, 0.0d0, c, 2)
  call begin_test('nt')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! Test 4: alpha=0, beta=2.0 — C = 0*A*B + 2*C
  c = 0.0d0
  c(1) = 1.0d0; c(2) = 2.0d0; c(3) = 3.0d0; c(4) = 4.0d0
  call dgemm('N', 'N', 2, 2, 2, 0.0d0, a, 2, b, 2, 2.0d0, c, 2)
  call begin_test('alpha_zero')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! Test 5: beta=0 — C = alpha*A*B + 0*C (C garbage should be overwritten)
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 5.0d0; b(2) = 6.0d0; b(3) = 7.0d0; b(4) = 8.0d0
  c(1) = 999.0d0; c(2) = 999.0d0; c(3) = 999.0d0; c(4) = 999.0d0
  call dgemm('N', 'N', 2, 2, 2, 1.0d0, a, 2, b, 2, 0.0d0, c, 2)
  call begin_test('beta_zero')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! Test 6: M=0 quick return
  c = 0.0d0
  c(1) = 99.0d0
  call dgemm('N', 'N', 0, 2, 2, 1.0d0, a, 1, b, 2, 0.0d0, c, 1)
  call begin_test('m_zero')
  call print_matrix('C', c, 1, 1, 1)
  call end_test()

  ! Test 7: alpha and beta scaling
  ! C = 2.0*A*B + 3.0*C
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 5.0d0; b(2) = 6.0d0; b(3) = 7.0d0; b(4) = 8.0d0
  c(1) = 1.0d0; c(2) = 1.0d0; c(3) = 1.0d0; c(4) = 1.0d0
  call dgemm('N', 'N', 2, 2, 2, 2.0d0, a, 2, b, 2, 3.0d0, c, 2)
  call begin_test('alpha_beta')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! Test 8: Non-square M=3, N=2, K=2
  ! A is 3x2, B is 2x2, C is 3x2
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0
  a(4) = 4.0d0; a(5) = 5.0d0; a(6) = 6.0d0
  b(1) = 1.0d0; b(2) = 0.0d0; b(3) = 0.0d0; b(4) = 1.0d0
  call dgemm('N', 'N', 3, 2, 2, 1.0d0, a, 3, b, 2, 0.0d0, c, 3)
  call begin_test('nonsquare')
  call print_matrix('C', c, 3, 3, 2)
  call end_test()

  ! Test 9: T,T — C = A^T * B^T
  a = 0.0d0; b = 0.0d0; c = 0.0d0
  a(1) = 1.0d0; a(2) = 2.0d0; a(3) = 3.0d0; a(4) = 4.0d0
  b(1) = 5.0d0; b(2) = 6.0d0; b(3) = 7.0d0; b(4) = 8.0d0
  call dgemm('T', 'T', 2, 2, 2, 1.0d0, a, 2, b, 2, 0.0d0, c, 2)
  call begin_test('tt')
  call print_matrix('C', c, 2, 2, 2)
  call end_test()

  ! K = 0 with alpha /= 0: the reference still runs its loops. Dot-form branches
  ! (TRANSA = 'T') store ALPHA*0 (+ BETA*C); axpy-form branches scale C by BETA.
  ! C holds -0, Inf and NaN; every alpha in {Inf, NaN, 2.5, -2.5} x beta in {0, 1, 0.5, -1}.
  zero = 0.0d0
  pinf = huge(1.0d0)
  pinf = pinf * 2.0d0
  qnan = pinf - pinf
  nz = -zero
  alphas(1) = pinf; alphas(2) = qnan; alphas(3) = 2.5d0; alphas(4) = -2.5d0
  betas(1) = zero; betas(2) = 1.0d0; betas(3) = 0.5d0; betas(4) = -1.0d0
  call kzero('N', 'N', 'k_zero_nn')
  call kzero('T', 'N', 'k_zero_tn')
  call kzero('N', 'T', 'k_zero_nt')
  call kzero('T', 'T', 'k_zero_tt')

  ! refOrder_*: the reference's order of operations, pinned bit for bit
  ! (ticket 0133). Every TRANSA/TRANSB pair; sizes reach the 4x4 tile, the
  ! edge rows (M mod 4) and edge columns (N mod 4), K-panel boundaries
  ! (K = 256 and 512 exactly, more than two panels), the MC = 128 row block
  ! and the NC = 64 column block; with op(A) = A, both the in-tile alpha*op(B) (fewer than
  ! 16 tile rows) and the packed one. BETA is general, zero and one. Data
  ! mixes magnitudes 2^-12..2^12 with near-cancelling +-(1 + k*2^-30).
  ! Inputs are generated at run time from `seed` (printed as IEEE bits for
  ! the small cases) and the result is printed as IEEE bits.
  call run_case('refOrder_nn_7x5x6', 'N', 'N', 7, 5, 6, 0.7d0, 0.3d0, 101)
  call run_case('refOrder_nn_9x9x9_beta0', 'N', 'N', 9, 9, 9, -1.25d0, 0.0d0, 138)
  call run_case('refOrder_nn_6x7x5_beta1', 'N', 'N', 6, 7, 5, 0.375d0, 1.0d0, 175)
  call run_case('refOrder_nt_7x6x9', 'N', 'T', 7, 6, 9, 0.7d0, -0.5d0, 212)
  call run_case('refOrder_tn_7x5x6', 'T', 'N', 7, 5, 6, 0.7d0, 0.3d0, 249)
  call run_case('refOrder_tn_6x6x5_beta0', 'T', 'N', 6, 6, 5, -0.75d0, 0.0d0, 286)
  call run_case('refOrder_tt_9x7x8', 'T', 'T', 9, 7, 8, -1.25d0, 2.0d0, 303)
  call run_case('refOrder_tt_5x9x7_beta1', 'T', 'T', 5, 9, 7, 1.5d0, 1.0d0, 323)
  call run_case('refOrder_nn_5x6x600', 'N', 'N', 5, 6, 600, 0.7d0, -0.5d0, 360)
  call run_case('refOrder_nt_6x5x513_beta0', 'N', 'T', 6, 5, 513, 0.3d0, 0.0d0, 397)
  call run_case('refOrder_tn_5x6x600', 'T', 'N', 5, 6, 600, 0.7d0, -0.5d0, 434)
  call run_case('refOrder_tt_6x5x513_beta1', 'T', 'T', 6, 5, 513, 1.5d0, 1.0d0, 471)
  call run_case('refOrder_tn_5x6x256_beta0', 'T', 'N', 5, 6, 256, -0.75d0, 0.0d0, 693)
  call run_case('refOrder_tt_6x5x512', 'T', 'T', 6, 5, 512, 0.7d0, -0.5d0, 730)
  call run_case('refOrder_nn_133x6x300', 'N', 'N', 133, 6, 300, -0.75d0, 0.3d0, 508)
  call run_case('refOrder_tn_133x5x300', 'T', 'N', 133, 5, 300, 0.7d0, 0.3d0, 545)
  call run_case('refOrder_nt_6x70x9', 'N', 'T', 6, 70, 9, 0.375d0, -1.0d0, 582)
  call run_case('refOrder_nt_20x9x260_beta1', 'N', 'T', 20, 9, 260, 0.7d0, 1.0d0, 656)
  call run_case('refOrder_tt_5x70x300_beta0', 'T', 'T', 5, 70, 300, -1.25d0, 0.0d0, 619)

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

  ! Fills A (column-major, lda = rows + 1), B (ldb = rows + 1) and C
  ! (ldc = M + 1) from `seed` in that order, runs DGEMM and prints the M x N
  ! result. The inputs are printed too when A and B have at most 400
  ! elements each.
  subroutine run_case(name, ta, tb, mm, nn, kk, al, be, seed0)
    character(*), intent(in) :: name
    character, intent(in) :: ta, tb
    integer, intent(in) :: mm, nn, kk, seed0
    double precision, intent(in) :: al, be
    double precision, allocatable :: aa(:), bb(:), cc(:), res(:)
    integer :: ra, ca, rb, cb, la, lb, lc, i, j, seed
    seed = seed0
    if (ta == 'N') then
      ra = mm
      ca = kk
    else
      ra = kk
      ca = mm
    end if
    if (tb == 'N') then
      rb = kk
      cb = nn
    else
      rb = nn
      cb = kk
    end if
    la = ra + 1
    lb = rb + 1
    lc = mm + 1
    allocate(aa(la * ca), bb(lb * cb), cc(lc * nn), res(mm * nn))
    call fill(aa, la * ca, seed)
    call fill(bb, lb * cb, seed)
    call fill(cc, lc * nn, seed)
    call begin_test(name)
    call print_char('transa', ta)
    call print_char('transb', tb)
    call print_int('M', mm)
    call print_int('N', nn)
    call print_int('K', kk)
    call print_int('lda', la)
    call print_int('ldb', lb)
    call print_int('ldc', lc)
    call print_int('seed', seed0)
    call print_bits('alpha', (/ al /), 1)
    call print_bits('beta', (/ be /), 1)
    if (la * ca <= 400 .and. lb * cb <= 400) then
      call print_bits('A', aa, la * ca)
      call print_bits('B', bb, lb * cb)
      call print_bits('C0', cc, lc * nn)
    end if
    call dgemm(ta, tb, mm, nn, kk, al, aa, la, bb, lb, be, cc, lc)
    do j = 1, nn
      do i = 1, mm
        res(i + (j - 1) * mm) = cc(i + (j - 1) * lc)
      end do
    end do
    call print_bits('C', res, mm * nn)
    call end_test()
    deallocate(aa, bb, cc, res)
  end subroutine

  subroutine kzero(ta, tb, name)
    character, intent(in) :: ta, tb
    character(*), intent(in) :: name
    integer :: ia, ib, k
    do ia = 1, 4
      do ib = 1, 4
        c(1) = nz; c(2) = pinf; c(3) = qnan; c(4) = 3.0d0; c(5) = nz; c(6) = -2.0d0
        call dgemm(ta, tb, 2, 3, 0, alphas(ia), a, 2, b, 3, betas(ib), c, 2)
        do k = 1, 6
          out(k + 6*((ib-1) + 4*(ia-1))) = c(k)
        end do
      end do
    end do
    call begin_test(name)
    call print_bits('c', out, 96)
    call end_test()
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
