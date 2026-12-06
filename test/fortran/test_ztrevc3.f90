program test_ztrevc3
  use test_utils
  implicit none
  integer, parameter :: NMAX = 4
  complex*16 :: T(NMAX, NMAX), VL(NMAX, NMAX), VR(NMAX, NMAX)
  complex*16 :: WORK(3*NMAX)
  double precision :: RWORK(NMAX)
  double precision :: T_r(2*NMAX*NMAX), VL_r(2*NMAX*NMAX), VR_r(2*NMAX*NMAX)
  logical :: SELECT(NMAX)
  integer :: INFO, M, N, LWORK
  ! Battery (ticket 0110): every SIDE x HOWMNY (HOWMNY = 'B' with the
  ! minimum LWORK and with a blocked one) over upper triangular T from
  ! families chosen to reach the SMIN perturbation and the ZLATRS scaling.
  integer, parameter :: NB8 = 17
  integer :: iseed, ic, fam, irep
  character, parameter :: sides(3) = (/ 'R', 'L', 'B' /)
  character, parameter :: hows(3) = (/ 'A', 'B', 'S' /)
  integer, parameter :: ns(5) = (/ 2, 3, 4, 5, 6 /)
  equivalence (T, T_r)
  equivalence (VL, VL_r)
  equivalence (VR, VR_r)

  ! Test 1: SIDE='R', HOWMNY='A' - right eigenvectors, all, 3x3
  N = 3
  LWORK = 3*N
  T = (0.0d0, 0.0d0)
  T(1,1) = (1.0d0, 1.0d0)
  T(1,2) = (0.5d0, 0.0d0)
  T(1,3) = (0.0d0, 0.3d0)
  T(2,2) = (2.0d0, -1.0d0)
  T(2,3) = (0.2d0, 0.1d0)
  T(3,3) = (3.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  M = 0
  call ztrevc3('R', 'A', SELECT, N, T, NMAX, VL, NMAX, VR, NMAX, N, M, &
               WORK, LWORK, RWORK, N, INFO)
  call begin_test('right_all_3x3')
  call print_int('M', M)
  call print_int('INFO', INFO)
  ! Print NxN submatrix of VR using print_matrix with double LDA=2*NMAX
  call print_matrix('VR', VR_r, 2*NMAX, 2*N, N)
  call end_test()

  ! Test 2: SIDE='L', HOWMNY='A' - left eigenvectors, all, 3x3
  T = (0.0d0, 0.0d0)
  T(1,1) = (1.0d0, 1.0d0)
  T(1,2) = (0.5d0, 0.0d0)
  T(1,3) = (0.0d0, 0.3d0)
  T(2,2) = (2.0d0, -1.0d0)
  T(2,3) = (0.2d0, 0.1d0)
  T(3,3) = (3.0d0, 0.0d0)
  VL = (0.0d0, 0.0d0)
  M = 0
  call ztrevc3('L', 'A', SELECT, N, T, NMAX, VL, NMAX, VR, NMAX, N, M, &
               WORK, LWORK, RWORK, N, INFO)
  call begin_test('left_all_3x3')
  call print_int('M', M)
  call print_int('INFO', INFO)
  call print_matrix('VL', VL_r, 2*NMAX, 2*N, N)
  call end_test()

  ! Test 3: SIDE='B', HOWMNY='A' - both eigenvectors, 3x3
  T = (0.0d0, 0.0d0)
  T(1,1) = (1.0d0, 1.0d0)
  T(1,2) = (0.5d0, 0.0d0)
  T(1,3) = (0.0d0, 0.3d0)
  T(2,2) = (2.0d0, -1.0d0)
  T(2,3) = (0.2d0, 0.1d0)
  T(3,3) = (3.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  VL = (0.0d0, 0.0d0)
  M = 0
  call ztrevc3('B', 'A', SELECT, N, T, NMAX, VL, NMAX, VR, NMAX, N, M, &
               WORK, LWORK, RWORK, N, INFO)
  call begin_test('both_all_3x3')
  call print_int('M', M)
  call print_int('INFO', INFO)
  call print_matrix('VR', VR_r, 2*NMAX, 2*N, N)
  call print_matrix('VL', VL_r, 2*NMAX, 2*N, N)
  call end_test()

  ! Test 4: Diagonal matrix
  N = 3
  T = (0.0d0, 0.0d0)
  T(1,1) = (2.0d0, 1.0d0)
  T(2,2) = (3.0d0, -2.0d0)
  T(3,3) = (1.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  M = 0
  call ztrevc3('R', 'A', SELECT, N, T, NMAX, VL, NMAX, VR, NMAX, N, M, &
               WORK, LWORK, RWORK, N, INFO)
  call begin_test('right_all_diag')
  call print_int('M', M)
  call print_int('INFO', INFO)
  call print_matrix('VR', VR_r, 2*NMAX, 2*N, N)
  call end_test()

  ! Test 5: 4x4 matrix
  N = 4
  LWORK = 3*N
  T = (0.0d0, 0.0d0)
  T(1,1) = (1.0d0, 0.0d0)
  T(1,2) = (0.5d0, 0.2d0)
  T(1,3) = (0.1d0, 0.0d0)
  T(1,4) = (0.0d0, 0.3d0)
  T(2,2) = (2.0d0, 1.0d0)
  T(2,3) = (0.3d0, -0.1d0)
  T(2,4) = (0.0d0, 0.0d0)
  T(3,3) = (3.0d0, -1.0d0)
  T(3,4) = (0.4d0, 0.2d0)
  T(4,4) = (4.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  M = 0
  call ztrevc3('R', 'A', SELECT, N, T, NMAX, VL, NMAX, VR, NMAX, N, M, &
               WORK, LWORK, RWORK, N, INFO)
  call begin_test('right_all_4x4')
  call print_int('M', M)
  call print_int('INFO', INFO)
  call print_matrix('VR', VR_r, 2*NMAX, 2*N, N)
  call end_test()

  ! Test 6: N=1
  N = 1
  LWORK = 3
  T = (0.0d0, 0.0d0)
  T(1,1) = (5.0d0, -3.0d0)
  VR = (0.0d0, 0.0d0)
  M = 0
  call ztrevc3('R', 'A', SELECT, N, T, NMAX, VL, NMAX, VR, NMAX, N, M, &
               WORK, LWORK, RWORK, N, INFO)
  call begin_test('right_all_n1')
  call print_int('M', M)
  call print_int('INFO', INFO)
  call print_matrix('VR', VR_r, 2*NMAX, 2*N, N)
  call end_test()

  ! Test 7: Backtransform right (HOWMNY='B') with identity
  N = 3
  LWORK = 3*N
  T = (0.0d0, 0.0d0)
  T(1,1) = (1.0d0, 1.0d0)
  T(1,2) = (0.5d0, 0.0d0)
  T(1,3) = (0.0d0, 0.3d0)
  T(2,2) = (2.0d0, -1.0d0)
  T(2,3) = (0.2d0, 0.1d0)
  T(3,3) = (3.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  VR(1,1) = (1.0d0, 0.0d0)
  VR(2,2) = (1.0d0, 0.0d0)
  VR(3,3) = (1.0d0, 0.0d0)
  M = 0
  call ztrevc3('R', 'B', SELECT, N, T, NMAX, VL, NMAX, VR, NMAX, N, M, &
               WORK, LWORK, RWORK, N, INFO)
  call begin_test('right_backtransform_3x3')
  call print_int('M', M)
  call print_int('INFO', INFO)
  call print_matrix('VR', VR_r, 2*NMAX, 2*N, N)
  call end_test()

  ! Test 8: Backtransform left (HOWMNY='B') with identity
  T = (0.0d0, 0.0d0)
  T(1,1) = (1.0d0, 1.0d0)
  T(1,2) = (0.5d0, 0.0d0)
  T(1,3) = (0.0d0, 0.3d0)
  T(2,2) = (2.0d0, -1.0d0)
  T(2,3) = (0.2d0, 0.1d0)
  T(3,3) = (3.0d0, 0.0d0)
  VL = (0.0d0, 0.0d0)
  VL(1,1) = (1.0d0, 0.0d0)
  VL(2,2) = (1.0d0, 0.0d0)
  VL(3,3) = (1.0d0, 0.0d0)
  M = 0
  call ztrevc3('L', 'B', SELECT, N, T, NMAX, VL, NMAX, VR, NMAX, N, M, &
               WORK, LWORK, RWORK, N, INFO)
  call begin_test('left_backtransform_3x3')
  call print_int('M', M)
  call print_int('INFO', INFO)
  call print_matrix('VL', VL_r, 2*NMAX, 2*N, N)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): upper triangular T from seven families (well
  ! conditioned; equal or nearly equal eigenvalues, which the SMIN floor
  ! perturbs; off-diagonals up to 1e300; every entry below SMLNUM;
  ! log-uniform magnitudes; large off-diagonals; nearly equal eigenvalues
  ! with large off-diagonals). Entries have a random phase. Each T runs with
  ! every SIDE x HOWMNY; HOWMNY = 'B' with a random Q, once with LWORK = 2*N
  ! (one vector at a time, ZGEMV) and once with LWORK = N + 2*N*8 (blocked,
  ! ZGEMM); 'S' with a random SELECT.
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 7
    do irep = 1, 3
      call run_family(fam, ns(mod(2 * fam + irep, 5) + 1))
    end do
  end do
  call run_family(1, 1)
  call run_family(2, 2)
  call run_family(4, 2)
  call run_family(5, 1)

  ! N beyond NB, so the blocked back-transformation flushes several blocks
  ! (N = 17 with NB = 8: blocks of 8, 8, 1; N = 10 with NB = 9: 9, 1). T and
  ! Q come from an exact formula (`formula` below) that the JS test rebuilds;
  ! the fixture omits them.
  do irep = 1, 3
    call run_formula(17, 8, sides(irep))
    call run_formula(10, 9, sides(irep))
  end do

  ! NB is capped at NBMAX = 128 (ticket 0110): N = 130 with room for NB =
  ! 129. With NB = 128 the right vectors KI = 130..3 form one block, whose
  ! ZGEMM spans every column of Q, and KI = 2, 1 the next, which spans two;
  ! with 129, KI = 2 would join the first. Q(1, 6) is NaN, so a vector whose
  ! product spans column 6 has a NaN in row 1 (0 * NaN): VR(:, 2) is finite
  ! only with the cap. Only VR(:, 1:4) is printed.
  call run_nbmax()

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutants from the code. T and Q as N*N column-major, interleaved
  ! real and imaginary parts; SELECT as 0/1. Here |T(k,k) - T(ki,ki)|_1 is
  ! exactly SMIN = ULP*|T(ki,ki)|_1 = 2**-51 with a nonzero imaginary part,
  ! so only the `< SMIN` test (not `<=`) leaves it unperturbed.
  call run_given('right-smin-tie', 'R', 'A', 2, &
    (/ 1.0000000000000002d0, 1.0000000000000002d0, 0.0d0, 0.0d0, &
      1.0d0, 0.5d0, 1.0d0, 1.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0, 0 /), 4)
  call run_given('left-smin-tie', 'L', 'A', 2, &
    (/ 1.0d0, 1.0d0, 0.0d0, 0.0d0, &
      1.0d0, 0.5d0, 1.0000000000000002d0, 1.0000000000000002d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0, 0 /), 4)

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  double precision function lrand(lo, hi)
    ! 10**U(lo, hi), clamped to the overflow threshold.
    double precision, intent(in) :: lo, hi
    double precision :: e
    e = lo + (hi - lo) * urand()
    lrand = min(10.0d0**e, huge(e))
  end function

  complex*16 function phased(r)
    ! R times a random unit complex number.
    double precision, intent(in) :: r
    double precision :: th
    th = 6.283185307179586d0 * urand()
    phased = dcmplx(r * cos(th), r * sin(th))
  end function

  complex*16 function diagv(f, w)
    ! A diagonal entry; W is the cluster centre.
    integer, intent(in) :: f
    complex*16, intent(in) :: w
    select case (f)
    case (2)
      diagv = w
      if (urand() < 0.5d0) diagv = w + phased(abs(w) * urand() * 4.0d-16)
    case (4)
      diagv = phased(lrand(-306.0d0, -296.0d0))
    case (5)
      diagv = phased(lrand(-300.0d0, 300.0d0))
    case (7)
      diagv = w + phased(urand() * 1.0d-10)
    case default
      diagv = phased(1.0d0 + urand())
    end select
  end function

  complex*16 function offv(f)
    ! A strictly upper entry.
    integer, intent(in) :: f
    select case (f)
    case (3)
      offv = phased(lrand(150.0d0, 300.0d0))
    case (4)
      offv = phased(lrand(-306.0d0, -290.0d0))
    case (5)
      offv = phased(lrand(-5.0d0, 295.0d0))
    case (6)
      offv = phased(lrand(40.0d0, 120.0d0))
    case (7)
      offv = phased(lrand(0.0d0, 30.0d0))
    case default
      offv = phased(urand())
    end select
  end function

  subroutine run_family(f, n)
    ! One T of family F and order N, with every SIDE x HOWMNY.
    integer, intent(in) :: f, n
    complex*16 :: t(NB8, NB8), q(NB8, NB8), w
    logical :: sel(NB8)
    integer :: i, j, is, ih
    character(len=64) :: nm
    w = phased(1.0d0 + urand())
    t = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, j - 1
        t(i, j) = offv(f)
      end do
      t(j, j) = diagv(f, w)
    end do
    do is = 1, 3
      do ih = 1, 3
        q = (0.0d0, 0.0d0)
        sel = .false.
        do j = 1, n
          do i = 1, n
            q(i, j) = dcmplx(2.0d0 * urand() - 1.0d0, 2.0d0 * urand() - 1.0d0)
          end do
          sel(j) = urand() < 0.5d0
        end do
        write(nm, '(A,I0,A,A,A)') '_f', f, '_', sides(is), hows(ih)
        if (ih == 2) then
          call finish(trim(nm) // 'min', sides(is), 'B', n, t, q, sel, 2 * n)
          call finish(trim(nm) // 'blk', sides(is), 'B', n, t, q, sel, n + 16 * n)
        else
          call finish(nm, sides(is), hows(ih), n, t, q, sel, 2 * n)
        end if
      end do
    end do
  end subroutine

  subroutine print_vals(name, arr, n)
    ! print_array, with an infinity written as 1e999 (JSON.parse reads it
    ! back as Infinity) and a NaN as the string "NaN".
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    integer :: i
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do i = 1, n
      if (i > 1) write(*, '(A)', advance='no') ','
      if (arr(i) /= arr(i)) then
        write(*, '(A)', advance='no') '"NaN"'
      else if (arr(i) > huge(arr(i))) then
        write(*, '(A)', advance='no') '1e999'
      else if (arr(i) < -huge(arr(i))) then
        write(*, '(A)', advance='no') '-1e999'
      else
        write(*, '(ES25.17E3)', advance='no') arr(i)
      end if
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

  subroutine flat(a, n, ncol, out)
    ! The first NCOL columns of the N-row complex matrix A, column-major, as
    ! interleaved real and imaginary parts.
    complex*16, intent(in) :: a(*)
    integer, intent(in) :: n, ncol
    double precision, intent(out) :: out(*)
    integer :: k
    do k = 1, n * ncol
      out(2 * k - 1) = dble(a(k))
      out(2 * k) = dimag(a(k))
    end do
  end subroutine

  subroutine formula(n, t, q)
    ! The exact-formula T (distinct eigenvalues j + i*(mod(3j, 5) - 2),
    ! dyadic off-diagonals) and Q (dyadic) of the large blocked cases.
    integer, intent(in) :: n
    complex*16, intent(out) :: t(NB8, NB8), q(NB8, NB8)
    integer :: i, j
    t = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        if (i < j) t(i, j) = dcmplx(dble(mod(3 * i + 5 * j, 11) - 5) / 8.0d0, &
          dble(mod(7 * i + 2 * j, 9) - 4) / 8.0d0)
        q(i, j) = dcmplx(dble(mod(5 * i + 3 * j, 13) - 6) / 16.0d0, &
          dble(mod(2 * i + 7 * j, 11) - 5) / 16.0d0)
      end do
      t(j, j) = dcmplx(dble(j), dble(mod(3 * j, 5) - 2))
    end do
  end subroutine

  subroutine run_formula(n, nb, cs)
    ! A large blocked case: HOWMNY = 'B', LWORK = N + 2*N*NB.
    integer, intent(in) :: n, nb
    character, intent(in) :: cs
    complex*16 :: t(NB8, NB8), q(NB8, NB8)
    logical :: sel(NB8)
    character(len=64) :: nm
    call formula(n, t, q)
    sel = .false.
    write(nm, '(A,I0,A,I0,A,A)') '_formula', n, 'nb', nb, '_', cs
    call finish(trim(nm) // 'B', cs, 'B', n, t, q, sel, n + 2 * n * nb)
  end subroutine

  subroutine run_nbmax()
    integer, parameter :: nn = 130
    complex*16, allocatable :: t(:, :), v(:, :), wk(:)
    double precision :: rw(nn), buf(8 * nn), nan
    logical :: sel(nn)
    integer :: i, j, m, inf, lw
    lw = nn + 2 * nn * 129
    allocate(t(nn, nn), v(nn, nn), wk(lw))
    t = (0.0d0, 0.0d0)
    do j = 1, nn
      do i = 1, nn
        if (i < j) t(i, j) = dcmplx(dble(mod(3 * i + 5 * j, 11) - 5) / 8.0d0, &
          dble(mod(7 * i + 2 * j, 9) - 4) / 8.0d0)
        v(i, j) = dcmplx(dble(mod(5 * i + 3 * j, 13) - 6) / 16.0d0, &
          dble(mod(2 * i + 7 * j, 11) - 5) / 16.0d0)
      end do
      t(j, j) = dcmplx(dble(j), dble(mod(3 * j, 5) - 2))
    end do
    nan = 0.0d0
    nan = nan / nan
    v(1, 6) = dcmplx(nan, 0.0d0)
    wk = (0.0d0, 0.0d0)
    m = -1
    inf = -1
    call ZTREVC3('R', 'B', sel, nn, t, nn, v, nn, v, nn, nn, m, wk, lw, rw, nn, inf)
    call flat(v, nn, 4, buf)
    call begin_test('nbmax_cap')
    call print_int('N', nn)
    call print_int('lwork', lw)
    call print_int('M', m)
    call print_int('info', inf)
    call print_vals('VR', buf, 2 * nn * 4)
    call end_test()
    deallocate(t, v, wk)
  end subroutine

  subroutine finish(tag, cs, ch, n, t, q, sel0, lw)
    ! Run ZTREVC3 (LDT = LDVL = LDVR = MM = N, LWORK = LW) and print inputs
    ! and outputs. VL and VR start as Q when HOWMNY = 'B' and as zero
    ! otherwise; only their first M columns are printed (all N when HOWMNY
    ! = 'B'). T and Q are left out of the large formula cases.
    character(*), intent(in) :: tag
    character, intent(in) :: cs, ch
    integer, intent(in) :: n, lw
    complex*16, intent(in) :: t(NB8, NB8), q(NB8, NB8)
    logical, intent(in) :: sel0(NB8)
    complex*16 :: tp(NB8 * NB8), vl(NB8 * NB8), vr(NB8 * NB8), qp(NB8 * NB8)
    complex*16 :: wk(NB8 + 2 * NB8 * 9)
    double precision :: rw(NB8), buf(2 * NB8 * NB8)
    logical :: sel(NB8)
    integer :: i, j, m, inf, isel0(NB8), ncol
    character(len=80) :: nm
    tp = (0.0d0, 0.0d0)
    vl = (0.0d0, 0.0d0)
    vr = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, n
        tp(i + (j - 1) * n) = t(i, j)
        qp(i + (j - 1) * n) = q(i, j)
        if (ch == 'B') then
          vl(i + (j - 1) * n) = q(i, j)
          vr(i + (j - 1) * n) = q(i, j)
        end if
      end do
    end do
    sel = sel0
    wk = (0.0d0, 0.0d0)
    rw = 0.0d0
    m = -1
    inf = -1
    call ZTREVC3(cs, ch, sel, n, tp, n, vl, n, vr, n, n, m, wk, lw, rw, n, inf)
    do i = 1, n
      isel0(i) = 0
      if (sel0(i)) isel0(i) = 1
    end do
    ncol = m
    if (ch == 'B') ncol = n
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('side', cs)
    call print_char('howmny', ch)
    call print_int('N', n)
    call print_int('lwork', lw)
    if (n <= 8) then
      call flat(tp, n, n, buf)
      call print_vals('T', buf, 2 * n * n)
      if (ch == 'B') then
        call flat(qp, n, n, buf)
        call print_vals('Q', buf, 2 * n * n)
      end if
    end if
    if (ch == 'S') call print_int_array('select', isel0, n)
    call print_int('M', m)
    call print_int('info', inf)
    if (cs /= 'L') then
      call flat(vr, n, ncol, buf)
      call print_vals('VR', buf, 2 * n * ncol)
    end if
    if (cs /= 'R') then
      call flat(vl, n, ncol, buf)
      call print_vals('VL', buf, 2 * n * ncol)
    end if
    call end_test()
  end subroutine

  subroutine run_given(tag, cs, ch, n, tv, qv, sv, lw)
    ! A case found by mutating base.js (ticket 0110): T and Q as N*N,
    ! column-major, interleaved real and imaginary parts; SV the SELECT as
    ! 0/1; LW the LWORK.
    character(*), intent(in) :: tag
    character, intent(in) :: cs, ch
    integer, intent(in) :: n, sv(*), lw
    double precision, intent(in) :: tv(*), qv(*)
    complex*16 :: t(NB8, NB8), q(NB8, NB8)
    logical :: sel(NB8)
    integer :: i, j, k
    t = (0.0d0, 0.0d0)
    q = (0.0d0, 0.0d0)
    sel = .false.
    do j = 1, n
      do i = 1, n
        k = i + (j - 1) * n
        t(i, j) = dcmplx(tv(2 * k - 1), tv(2 * k))
        q(i, j) = dcmplx(qv(2 * k - 1), qv(2 * k))
      end do
      sel(j) = sv(j) /= 0
    end do
    call finish('_' // tag // '_' // cs // ch, cs, ch, n, t, q, sel, lw)
  end subroutine

end program
