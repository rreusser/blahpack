program test_ztrevc
  use test_utils
  implicit none
  integer, parameter :: NMAX = 4
  complex*16 :: T(NMAX, NMAX), VL(NMAX, NMAX), VR(NMAX, NMAX)
  complex*16 :: WORK(2*NMAX)
  double precision :: RWORK(NMAX)
  logical :: SELECT(NMAX)
  integer :: info, n, m, mm, i, j
  ! Battery (ticket 0110): every SIDE x HOWMNY over upper triangular T from
  ! families chosen to reach the SMIN perturbation and the ZLATRS scaling.
  integer :: iseed, ic, fam, irep
  character, parameter :: sides(3) = (/ 'R', 'L', 'B' /)
  character, parameter :: hows(3) = (/ 'A', 'B', 'S' /)
  integer, parameter :: ns(5) = (/ 2, 3, 4, 5, 6 /)

  ! Packed arrays for output (no padding)
  complex*16 :: VR_packed(NMAX*NMAX), VL_packed(NMAX*NMAX)
  double precision :: VR_p(2*NMAX*NMAX), VL_p(2*NMAX*NMAX)
  equivalence (VR_packed, VR_p)
  equivalence (VL_packed, VL_p)

  ! ==== Test 1: Right eigenvectors, all, 3x3 upper triangular ====
  n = 3
  mm = n
  T = (0.0d0, 0.0d0)
  T(1,1) = (2.0d0, 1.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, -0.5d0)
  T(2,2) = (3.0d0, -1.0d0)
  T(2,3) = (1.0d0, 1.0d0)
  T(3,3) = (4.0d0, 0.5d0)
  VR = (0.0d0, 0.0d0)
  call ztrevc('R', 'A', SELECT, n, T, NMAX, VL, NMAX, VR, NMAX, &
              mm, m, WORK, RWORK, info)
  ! Pack VR: copy n x m from VR(NMAX,NMAX) to VR_packed
  do j = 1, m
    do i = 1, n
      VR_packed((j-1)*n + i) = VR(i, j)
    end do
  end do
  call begin_test('right_all_3x3')
  call print_array('VR', VR_p, 2*n*m)
  call print_int('m', m)
  call print_int('info', info)
  call end_test()

  ! ==== Test 2: Left eigenvectors, all, 3x3 ====
  T = (0.0d0, 0.0d0)
  T(1,1) = (2.0d0, 1.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, -0.5d0)
  T(2,2) = (3.0d0, -1.0d0)
  T(2,3) = (1.0d0, 1.0d0)
  T(3,3) = (4.0d0, 0.5d0)
  VL = (0.0d0, 0.0d0)
  mm = n
  call ztrevc('L', 'A', SELECT, n, T, NMAX, VL, NMAX, VR, NMAX, &
              mm, m, WORK, RWORK, info)
  do j = 1, m
    do i = 1, n
      VL_packed((j-1)*n + i) = VL(i, j)
    end do
  end do
  call begin_test('left_all_3x3')
  call print_array('VL', VL_p, 2*n*m)
  call print_int('m', m)
  call print_int('info', info)
  call end_test()

  ! ==== Test 3: Both eigenvectors, all, 3x3 ====
  T = (0.0d0, 0.0d0)
  T(1,1) = (2.0d0, 1.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, -0.5d0)
  T(2,2) = (3.0d0, -1.0d0)
  T(2,3) = (1.0d0, 1.0d0)
  T(3,3) = (4.0d0, 0.5d0)
  VL = (0.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  mm = n
  call ztrevc('B', 'A', SELECT, n, T, NMAX, VL, NMAX, VR, NMAX, &
              mm, m, WORK, RWORK, info)
  do j = 1, m
    do i = 1, n
      VR_packed((j-1)*n + i) = VR(i, j)
      VL_packed((j-1)*n + i) = VL(i, j)
    end do
  end do
  call begin_test('both_all_3x3')
  call print_array('VR', VR_p, 2*n*m)
  call print_array('VL', VL_p, 2*n*m)
  call print_int('m', m)
  call print_int('info', info)
  call end_test()

  ! ==== Test 4: Right eigenvectors, selected, 3x3 ====
  T = (0.0d0, 0.0d0)
  T(1,1) = (2.0d0, 1.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, -0.5d0)
  T(2,2) = (3.0d0, -1.0d0)
  T(2,3) = (1.0d0, 1.0d0)
  T(3,3) = (4.0d0, 0.5d0)
  VR = (0.0d0, 0.0d0)
  SELECT = .FALSE.
  SELECT(1) = .TRUE.
  SELECT(3) = .TRUE.
  mm = 2
  call ztrevc('R', 'S', SELECT, n, T, NMAX, VL, NMAX, VR, NMAX, &
              mm, m, WORK, RWORK, info)
  do j = 1, m
    do i = 1, n
      VR_packed((j-1)*n + i) = VR(i, j)
    end do
  end do
  call begin_test('right_selected_3x3')
  call print_array('VR', VR_p, 2*n*m)
  call print_int('m', m)
  call print_int('info', info)
  call end_test()

  ! ==== Test 5: Backtransform right eigenvectors, 3x3 ====
  T = (0.0d0, 0.0d0)
  T(1,1) = (2.0d0, 1.0d0)
  T(1,2) = (1.0d0, 0.5d0)
  T(1,3) = (0.5d0, -0.5d0)
  T(2,2) = (3.0d0, -1.0d0)
  T(2,3) = (1.0d0, 1.0d0)
  T(3,3) = (4.0d0, 0.5d0)
  VR = (0.0d0, 0.0d0)
  VR(1,1) = (1.0d0, 0.0d0)
  VR(2,2) = (1.0d0, 0.0d0)
  VR(3,3) = (1.0d0, 0.0d0)
  mm = n
  call ztrevc('R', 'B', SELECT, n, T, NMAX, VL, NMAX, VR, NMAX, &
              mm, m, WORK, RWORK, info)
  do j = 1, n
    do i = 1, n
      VR_packed((j-1)*n + i) = VR(i, j)
    end do
  end do
  call begin_test('right_backtransform_3x3')
  call print_array('VR', VR_p, 2*n*n)
  call print_int('m', m)
  call print_int('info', info)
  call end_test()

  ! ==== Test 6: 1x1 matrix ====
  n = 1
  mm = 1
  T = (0.0d0, 0.0d0)
  T(1,1) = (5.0d0, 2.0d0)
  VR = (0.0d0, 0.0d0)
  VL = (0.0d0, 0.0d0)
  call ztrevc('B', 'A', SELECT, n, T, NMAX, VL, NMAX, VR, NMAX, &
              mm, m, WORK, RWORK, info)
  VR_packed(1) = VR(1,1)
  VL_packed(1) = VL(1,1)
  call begin_test('both_all_1x1')
  call print_array('VR', VR_p, 2)
  call print_array('VL', VL_p, 2)
  call print_int('m', m)
  call print_int('info', info)
  call end_test()

  ! ==== Test 7: 4x4 upper triangular ====
  n = 4
  mm = 4
  T = (0.0d0, 0.0d0)
  T(1,1) = (1.0d0, 0.5d0)
  T(1,2) = (2.0d0, -1.0d0)
  T(1,3) = (0.5d0, 0.5d0)
  T(1,4) = (1.0d0, 0.0d0)
  T(2,2) = (3.0d0, 1.0d0)
  T(2,3) = (1.0d0, -0.5d0)
  T(2,4) = (0.5d0, 1.0d0)
  T(3,3) = (2.0d0, -1.0d0)
  T(3,4) = (1.5d0, 0.0d0)
  T(4,4) = (4.0d0, 0.0d0)
  VR = (0.0d0, 0.0d0)
  VL = (0.0d0, 0.0d0)
  call ztrevc('B', 'A', SELECT, n, T, NMAX, VL, NMAX, VR, NMAX, &
              mm, m, WORK, RWORK, info)
  ! n=NMAX=4, so no packing needed
  do j = 1, m
    do i = 1, n
      VR_packed((j-1)*n + i) = VR(i, j)
      VL_packed((j-1)*n + i) = VL(i, j)
    end do
  end do
  call begin_test('both_all_4x4')
  call print_array('VR', VR_p, 2*n*n)
  call print_array('VL', VL_p, 2*n*n)
  call print_int('m', m)
  call print_int('info', info)
  call end_test()

  ! ==== Test 8: Left eigenvectors, selected, 4x4 ====
  T = (0.0d0, 0.0d0)
  T(1,1) = (1.0d0, 0.5d0)
  T(1,2) = (2.0d0, -1.0d0)
  T(1,3) = (0.5d0, 0.5d0)
  T(1,4) = (1.0d0, 0.0d0)
  T(2,2) = (3.0d0, 1.0d0)
  T(2,3) = (1.0d0, -0.5d0)
  T(2,4) = (0.5d0, 1.0d0)
  T(3,3) = (2.0d0, -1.0d0)
  T(3,4) = (1.5d0, 0.0d0)
  T(4,4) = (4.0d0, 0.0d0)
  VL = (0.0d0, 0.0d0)
  SELECT = .FALSE.
  SELECT(2) = .TRUE.
  SELECT(4) = .TRUE.
  mm = 2
  call ztrevc('L', 'S', SELECT, n, T, NMAX, VL, NMAX, VR, NMAX, &
              mm, m, WORK, RWORK, info)
  do j = 1, m
    do i = 1, n
      VL_packed((j-1)*n + i) = VL(i, j)
    end do
  end do
  call begin_test('left_selected_4x4')
  call print_array('VL', VL_p, 2*n*m)
  call print_int('m', m)
  call print_int('info', info)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): upper triangular T from seven families (well
  ! conditioned; equal or nearly equal eigenvalues, which the SMIN floor
  ! perturbs; off-diagonals up to 1e300; every entry below SMLNUM;
  ! log-uniform magnitudes; large off-diagonals; nearly equal eigenvalues
  ! with large off-diagonals). Entries have a random phase. Each T runs with
  ! every SIDE x HOWMNY; HOWMNY = 'B' with a random Q, 'S' with a random
  ! SELECT.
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

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutants from the code. T and Q as N*N column-major, interleaved
  ! real and imaginary parts; SELECT as 0/1. Here |T(k,k) - T(ki,ki)|_1 is
  ! exactly SMIN = ULP*|T(ki,ki)|_1 = 2**-51 with a nonzero imaginary part,
  ! so only the `< SMIN` test (not `<=`) leaves it unperturbed.
  call run_given('right-smin-tie', 'R', 'A', 2, &
    (/ 1.0000000000000002d0, 1.0000000000000002d0, 0.0d0, 0.0d0, &
      1.0d0, 0.5d0, 1.0d0, 1.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0, 0 /))
  call run_given('left-smin-tie', 'L', 'A', 2, &
    (/ 1.0d0, 1.0d0, 0.0d0, 0.0d0, &
      1.0d0, 0.5d0, 1.0000000000000002d0, 1.0000000000000002d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0, 0 /))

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
    complex*16 :: t(8, 8), q(8, 8), w
    logical :: sel(8)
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
        call finish(nm, sides(is), hows(ih), n, t, q, sel)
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

  subroutine finish(tag, cs, ch, n, t, q, sel0)
    ! Run ZTREVC (LDT = LDVL = LDVR = MM = N) and print inputs and outputs.
    ! VL and VR start as Q when HOWMNY = 'B' and as zero otherwise; only
    ! their first M columns are printed (all N when HOWMNY = 'B').
    character(*), intent(in) :: tag
    character, intent(in) :: cs, ch
    integer, intent(in) :: n
    complex*16, intent(in) :: t(8, 8), q(8, 8)
    logical, intent(in) :: sel0(8)
    complex*16 :: tp(64), vl(64), vr(64), qp(64), wk(16)
    double precision :: rw(8), buf(128)
    logical :: sel(8)
    integer :: i, j, m, inf, isel0(8), ncol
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
    call ZTREVC(cs, ch, sel, n, tp, n, vl, n, vr, n, n, m, wk, rw, inf)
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
    call flat(tp, n, n, buf)
    call print_vals('T', buf, 2 * n * n)
    if (ch == 'B') then
      call flat(qp, n, n, buf)
      call print_vals('Q', buf, 2 * n * n)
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

  subroutine run_given(tag, cs, ch, n, tv, qv, sv)
    ! A case found by mutating base.js (ticket 0110): T and Q as N*N,
    ! column-major, interleaved real and imaginary parts; SV the SELECT as
    ! 0/1.
    character(*), intent(in) :: tag
    character, intent(in) :: cs, ch
    integer, intent(in) :: n, sv(*)
    double precision, intent(in) :: tv(*), qv(*)
    complex*16 :: t(8, 8), q(8, 8)
    logical :: sel(8)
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
    call finish('_' // tag // '_' // cs // ch, cs, ch, n, t, q, sel)
  end subroutine

end program test_ztrevc
