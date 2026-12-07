program test_ztrsyl
  use test_utils
  implicit none
  ! Signed-zero case (ticket 0152).
  double precision :: nz
  character(len=16) :: sznm

  ! Use N=M for each test to avoid LDA padding issues
  complex*16 :: A2(2,2), B2(2,2), C2(2,2)
  complex*16 :: A3(3,3), B3(3,3), C3(3,3)
  complex*16 :: A1(1,1), B1(1,1), C1(1,1)
  double precision :: C2_r(8), C3_r(18), C1_r(2)
  equivalence (C2, C2_r)
  equivalence (C3, C3_r)
  equivalence (C1, C1_r)
  double precision :: SCALE
  integer :: INFO
  ! Battery (ticket 0110): every TRANA x TRANB x ISGN over input families
  ! chosen to reach the SMIN perturbation and the scaling of the solve.
  integer :: iseed, ic, fam, ita, itb, isg, irep
  character :: cta, ctb

  ! ============================================================
  ! Test 1: NN basic 2x2
  ! ============================================================
  A2 = (0.0d0, 0.0d0); B2 = (0.0d0, 0.0d0); C2 = (0.0d0, 0.0d0)
  A2(1,1) = (1.0d0, 0.5d0); A2(1,2) = (0.3d0, 0.1d0)
  A2(2,2) = (3.0d0, -0.5d0)
  B2(1,1) = (2.0d0, 0.3d0); B2(1,2) = (0.4d0, -0.2d0)
  B2(2,2) = (4.0d0, 0.7d0)
  C2(1,1) = (5.0d0, 1.0d0); C2(1,2) = (6.0d0, -1.0d0)
  C2(2,1) = (7.0d0, 2.0d0); C2(2,2) = (8.0d0, -2.0d0)
  call ZTRSYL('N', 'N', 1, 2, 2, A2, 2, B2, 2, C2, 2, SCALE, INFO)
  call begin_test('NN basic 2x2')
  call print_array('C', C2_r, 8)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 2: NN isgn=-1
  ! ============================================================
  A2 = (0.0d0, 0.0d0); B2 = (0.0d0, 0.0d0); C2 = (0.0d0, 0.0d0)
  A2(1,1) = (1.0d0, 0.5d0); A2(1,2) = (0.3d0, 0.1d0)
  A2(2,2) = (3.0d0, -0.5d0)
  B2(1,1) = (2.0d0, 0.3d0); B2(1,2) = (0.4d0, -0.2d0)
  B2(2,2) = (4.0d0, 0.7d0)
  C2(1,1) = (5.0d0, 1.0d0); C2(1,2) = (6.0d0, -1.0d0)
  C2(2,1) = (7.0d0, 2.0d0); C2(2,2) = (8.0d0, -2.0d0)
  call ZTRSYL('N', 'N', -1, 2, 2, A2, 2, B2, 2, C2, 2, SCALE, INFO)
  call begin_test('NN isgn=-1')
  call print_array('C', C2_r, 8)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 3: CN basic
  ! ============================================================
  A2 = (0.0d0, 0.0d0); B2 = (0.0d0, 0.0d0); C2 = (0.0d0, 0.0d0)
  A2(1,1) = (1.0d0, 0.5d0); A2(1,2) = (0.3d0, 0.1d0)
  A2(2,2) = (3.0d0, -0.5d0)
  B2(1,1) = (2.0d0, 0.3d0); B2(1,2) = (0.4d0, -0.2d0)
  B2(2,2) = (4.0d0, 0.7d0)
  C2(1,1) = (5.0d0, 1.0d0); C2(1,2) = (6.0d0, -1.0d0)
  C2(2,1) = (7.0d0, 2.0d0); C2(2,2) = (8.0d0, -2.0d0)
  call ZTRSYL('C', 'N', 1, 2, 2, A2, 2, B2, 2, C2, 2, SCALE, INFO)
  call begin_test('CN basic')
  call print_array('C', C2_r, 8)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 4: NC basic
  ! ============================================================
  A2 = (0.0d0, 0.0d0); B2 = (0.0d0, 0.0d0); C2 = (0.0d0, 0.0d0)
  A2(1,1) = (1.0d0, 0.5d0); A2(1,2) = (0.3d0, 0.1d0)
  A2(2,2) = (3.0d0, -0.5d0)
  B2(1,1) = (2.0d0, 0.3d0); B2(1,2) = (0.4d0, -0.2d0)
  B2(2,2) = (4.0d0, 0.7d0)
  C2(1,1) = (5.0d0, 1.0d0); C2(1,2) = (6.0d0, -1.0d0)
  C2(2,1) = (7.0d0, 2.0d0); C2(2,2) = (8.0d0, -2.0d0)
  call ZTRSYL('N', 'C', 1, 2, 2, A2, 2, B2, 2, C2, 2, SCALE, INFO)
  call begin_test('NC basic')
  call print_array('C', C2_r, 8)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 5: CC basic
  ! ============================================================
  A2 = (0.0d0, 0.0d0); B2 = (0.0d0, 0.0d0); C2 = (0.0d0, 0.0d0)
  A2(1,1) = (1.0d0, 0.5d0); A2(1,2) = (0.3d0, 0.1d0)
  A2(2,2) = (3.0d0, -0.5d0)
  B2(1,1) = (2.0d0, 0.3d0); B2(1,2) = (0.4d0, -0.2d0)
  B2(2,2) = (4.0d0, 0.7d0)
  C2(1,1) = (5.0d0, 1.0d0); C2(1,2) = (6.0d0, -1.0d0)
  C2(2,1) = (7.0d0, 2.0d0); C2(2,2) = (8.0d0, -2.0d0)
  call ZTRSYL('C', 'C', 1, 2, 2, A2, 2, B2, 2, C2, 2, SCALE, INFO)
  call begin_test('CC basic')
  call print_array('C', C2_r, 8)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 6: M=0 quick return
  ! ============================================================
  A2 = (0.0d0, 0.0d0); B2 = (0.0d0, 0.0d0); C2 = (0.0d0, 0.0d0)
  call ZTRSYL('N', 'N', 1, 0, 2, A2, 2, B2, 2, C2, 2, SCALE, INFO)
  call begin_test('M=0')
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 7: N=0 quick return
  ! ============================================================
  A2 = (0.0d0, 0.0d0); B2 = (0.0d0, 0.0d0); C2 = (0.0d0, 0.0d0)
  call ZTRSYL('N', 'N', 1, 2, 0, A2, 2, B2, 2, C2, 2, SCALE, INFO)
  call begin_test('N=0')
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 8: M=1 N=1
  ! ============================================================
  A1 = (0.0d0, 0.0d0); B1 = (0.0d0, 0.0d0); C1 = (0.0d0, 0.0d0)
  A1(1,1) = (2.0d0, 1.0d0)
  B1(1,1) = (3.0d0, -1.0d0)
  C1(1,1) = (10.0d0, 5.0d0)
  call ZTRSYL('N', 'N', 1, 1, 1, A1, 1, B1, 1, C1, 1, SCALE, INFO)
  call begin_test('M=1 N=1')
  call print_array('C', C1_r, 2)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 9: NN 3x3
  ! ============================================================
  A3 = (0.0d0, 0.0d0); B3 = (0.0d0, 0.0d0); C3 = (0.0d0, 0.0d0)
  A3(1,1) = (1.0d0, 0.5d0); A3(1,2) = (0.3d0, 0.1d0); A3(1,3) = (0.1d0, -0.05d0)
  A3(2,2) = (2.0d0, -0.3d0); A3(2,3) = (0.2d0, 0.15d0)
  A3(3,3) = (3.0d0, 0.8d0)
  B3(1,1) = (4.0d0, -0.2d0); B3(1,2) = (0.5d0, 0.3d0); B3(1,3) = (0.2d0, -0.1d0)
  B3(2,2) = (5.0d0, 0.4d0); B3(2,3) = (0.3d0, 0.2d0)
  B3(3,3) = (6.0d0, -0.6d0)
  C3(1,1) = (1.0d0, 2.0d0); C3(1,2) = (3.0d0, -1.0d0); C3(1,3) = (5.0d0, 0.5d0)
  C3(2,1) = (2.0d0, 4.0d0); C3(2,2) = (4.0d0, -2.0d0); C3(2,3) = (6.0d0, 1.0d0)
  C3(3,1) = (3.0d0, 6.0d0); C3(3,2) = (5.0d0, -3.0d0); C3(3,3) = (7.0d0, 1.5d0)
  call ZTRSYL('N', 'N', 1, 3, 3, A3, 3, B3, 3, C3, 3, SCALE, INFO)
  call begin_test('NN 3x3')
  call print_array('C', C3_r, 18)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 10: CN 3x3
  ! ============================================================
  A3 = (0.0d0, 0.0d0); B3 = (0.0d0, 0.0d0); C3 = (0.0d0, 0.0d0)
  A3(1,1) = (1.0d0, 0.5d0); A3(1,2) = (0.3d0, 0.1d0); A3(1,3) = (0.1d0, -0.05d0)
  A3(2,2) = (2.0d0, -0.3d0); A3(2,3) = (0.2d0, 0.15d0)
  A3(3,3) = (3.0d0, 0.8d0)
  B3(1,1) = (4.0d0, -0.2d0); B3(1,2) = (0.5d0, 0.3d0); B3(1,3) = (0.2d0, -0.1d0)
  B3(2,2) = (5.0d0, 0.4d0); B3(2,3) = (0.3d0, 0.2d0)
  B3(3,3) = (6.0d0, -0.6d0)
  C3(1,1) = (1.0d0, 2.0d0); C3(1,2) = (3.0d0, -1.0d0); C3(1,3) = (5.0d0, 0.5d0)
  C3(2,1) = (2.0d0, 4.0d0); C3(2,2) = (4.0d0, -2.0d0); C3(2,3) = (6.0d0, 1.0d0)
  C3(3,1) = (3.0d0, 6.0d0); C3(3,2) = (5.0d0, -3.0d0); C3(3,3) = (7.0d0, 1.5d0)
  call ZTRSYL('C', 'N', 1, 3, 3, A3, 3, B3, 3, C3, 3, SCALE, INFO)
  call begin_test('CN 3x3')
  call print_array('C', C3_r, 18)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 11: CC isgn=-1 3x3
  ! ============================================================
  A3 = (0.0d0, 0.0d0); B3 = (0.0d0, 0.0d0); C3 = (0.0d0, 0.0d0)
  A3(1,1) = (1.0d0, 0.5d0); A3(1,2) = (0.3d0, 0.1d0); A3(1,3) = (0.1d0, -0.05d0)
  A3(2,2) = (2.0d0, -0.3d0); A3(2,3) = (0.2d0, 0.15d0)
  A3(3,3) = (3.0d0, 0.8d0)
  B3(1,1) = (4.0d0, -0.2d0); B3(1,2) = (0.5d0, 0.3d0); B3(1,3) = (0.2d0, -0.1d0)
  B3(2,2) = (5.0d0, 0.4d0); B3(2,3) = (0.3d0, 0.2d0)
  B3(3,3) = (6.0d0, -0.6d0)
  C3(1,1) = (1.0d0, 2.0d0); C3(1,2) = (3.0d0, -1.0d0); C3(1,3) = (5.0d0, 0.5d0)
  C3(2,1) = (2.0d0, 4.0d0); C3(2,2) = (4.0d0, -2.0d0); C3(2,3) = (6.0d0, 1.0d0)
  C3(3,1) = (3.0d0, 6.0d0); C3(3,2) = (5.0d0, -3.0d0); C3(3,3) = (7.0d0, 1.5d0)
  call ZTRSYL('C', 'C', -1, 3, 3, A3, 3, B3, 3, C3, 3, SCALE, INFO)
  call begin_test('CC isgn=-1 3x3')
  call print_array('C', C3_r, 18)
  call print_scalar('scale', SCALE)
  call print_int('info', INFO)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): A (M x M) and B (N x N) upper triangular, M, N in
  ! 1..6, entries with a random phase. Families: 1 well conditioned; 2 B's
  ! diagonal made from A's so that A11 = op(A)(k,k) + ISGN*op(B)(l,l) is
  ! zero (SMIN perturbation, INFO = 1), exactly (odd REP) or to a relative
  ! 1e-14 (even REP); 3 small diagonals and a right-hand side near 1e298
  ! (every solve rescales, SCALE < 1); 4 every entry of A and B near 1e-298
  ! (SMIN = SMLNUM); 5 log-uniform magnitudes over 1e-60..1e60; 6 large
  ! off-diagonals (growth); 7 small diagonals and a log-uniform right-hand
  ! side over the whole range; 8 smaller diagonals and a right-hand side
  ! near 1e300..1e307. Inputs are printed with the outputs (A, B, C packed
  ! column-major, LDA = M, LDB = N, LDC = M, interleaved real and imaginary
  ! parts).
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 8
    do ita = 1, 2
      do itb = 1, 2
        do isg = 1, 2
          cta = 'N'; if (ita == 2) cta = 'C'
          ctb = 'N'; if (itb == 2) ctb = 'C'
          do irep = 1, 2
            call run_case(fam, irep, cta, ctb, 3 - 2 * isg)
          end do
        end do
      end do
    end do
  end do

  ! Cases found by mutating base.js (ticket 0110): M = N = 1 (every TRANA x
  ! TRANB), at the thresholds of the solve: da11-le-smin: A + B = 2^-52 =
  ! SMIN exactly (EPS * max|A|), perturbed (INFO = 1) only by `DA11 <=
  ! SMIN`; da11-lt-one: DA11 = 1 with C = 1e300 above BIGNUM = 2^970, not
  ! rescaled only because `DA11 < ONE` fails; db-gt-bignum: DA11 = 0.5 and C
  ! = 2^969 = BIGNUM * DA11 exactly, not rescaled only because `DB >
  ! BIGNUM*DA11` is strict.
  do ita = 1, 2
    do itb = 1, 2
      cta = 'N'; if (ita == 2) cta = 'C'
      ctb = 'N'; if (itb == 2) ctb = 'C'
      call run_given('da11-le-smin', cta, ctb, 1, 1, 1, &
        (/ 1.0d0, 0.0d0 /), (/ -0.99999999999999978d0, 0.0d0 /), (/ 0.75d0, 0.25d0 /))
      call run_given('da11-lt-one', cta, ctb, 1, 1, 1, &
        (/ 1.0d0, 0.0d0 /), (/ 0.0d0, 0.0d0 /), (/ 1.0d+300, 0.0d0 /))
      call run_given('db-gt-bignum', cta, ctb, 1, 1, 1, &
        (/ 0.5d0, 0.0d0 /), (/ 0.0d0, 0.0d0 /), (/ 4.9896007738368d+291, 0.0d0 /))
      call run_given('da11-zero', cta, ctb, 1, 1, 1, &
        (/ 1.0d0, 0.0d0 /), (/ -1.0d0, 0.0d0 /), (/ 2.0d0, 0.5d0 /))
    end do
  end do
  ! da11-zero (above): A11 = 0 exactly with |C| > 1, so the perturbed DA11 =
  ! SMIN (not 0) is what keeps `DB > BIGNUM*DA11` from rescaling.
  ! smin-from-b-nn: SMIN = EPS * max|B| comes from B(N,N), the only entry of
  ! B's last row and the largest of its last column.
  call run_given('smin-from-b-nn', 'N', 'N', 1, 1, 2, &
    (/ 1.0d0, 0.0d0 /), &
    (/ -1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.5d0, 0.25d0, 1000.0d0, 0.0d0 /), &
    (/ 0.75d0, 0.25d0, -0.5d0, 1.0d0 /))


  ! Signed zeros (ticket 0152): gfortran forms SGN*SUMR, SGN*B(L,L) and
  ! VEC*DCMPLX(SCALOC) as complex products with ( SGN, +0 ) and
  ! ( SCALOC, +0 ). Printed as IEEE bit patterns.
  nz = -0.0d0
  call begin_test('signed_zeros')
  do ita = 1, 2
    cta = 'N'
    if (ita == 2) cta = 'C'
    do itb = 1, 2
      ctb = 'N'
      if (itb == 2) ctb = 'C'
      do isg = 1, 2
        A2(1,1) = dcmplx(2.0d0, nz)
        A2(2,1) = dcmplx(0.0d0, 0.0d0)
        A2(1,2) = dcmplx(1.0d0, 0.0d0)
        A2(2,2) = dcmplx(3.0d0, 0.0d0)
        B2(1,1) = dcmplx(1.0d0, 0.0d0)
        B2(2,1) = dcmplx(0.0d0, 0.0d0)
        B2(1,2) = dcmplx(0.5d0, nz)
        B2(2,2) = dcmplx(4.0d0, nz)
        C2(1,1) = dcmplx(1.0d0, nz)
        C2(2,1) = dcmplx(2.0d0, 0.0d0)
        C2(1,2) = dcmplx(nz, nz)
        C2(2,2) = dcmplx(3.0d0, nz)
        if (isg == 1) then
          call ztrsyl(cta, ctb, 1, 2, 2, A2, 2, B2, 2, C2, 2, SCALE, INFO)
          sznm = 'C_' // cta // ctb // '_p'
        else
          call ztrsyl(cta, ctb, -1, 2, 2, A2, 2, B2, 2, C2, 2, SCALE, INFO)
          sznm = 'C_' // cta // ctb // '_m'
        end if
        call print_bits(trim(sznm), C2_r, 8)
      end do
    end do
  end do
  call end_test()

contains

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

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  double precision function lrand(lo, hi)
    ! 10**U(lo, hi).
    double precision, intent(in) :: lo, hi
    lrand = 10.0d0**(lo + (hi - lo) * urand())
  end function

  complex*16 function phased(r)
    ! R times a random unit complex number.
    double precision, intent(in) :: r
    double precision :: th
    th = 6.283185307179586d0 * urand()
    phased = dcmplx(r * cos(th), r * sin(th))
  end function

  complex*16 function dval(f)
    ! A diagonal entry.
    integer, intent(in) :: f
    select case (f)
    case (3)
      dval = phased(lrand(-3.0d0, 0.0d0))
    case (4)
      dval = phased(lrand(-300.0d0, -295.0d0))
    case (5)
      dval = phased(lrand(-60.0d0, 60.0d0))
    case (7)
      dval = phased(lrand(-5.0d0, 0.0d0))
    case (8)
      dval = phased(lrand(-6.0d0, -2.0d0))
    case default
      dval = phased(1.0d0 + urand())
    end select
  end function

  complex*16 function oval(f)
    ! An entry above the diagonal.
    integer, intent(in) :: f
    select case (f)
    case (4)
      oval = phased(lrand(-300.0d0, -295.0d0))
    case (5)
      oval = phased(lrand(-60.0d0, 60.0d0))
    case (6)
      oval = phased(lrand(3.0d0, 8.0d0))
    case default
      oval = phased(urand())
    end select
  end function

  complex*16 function cval(f)
    ! A right-hand-side entry.
    integer, intent(in) :: f
    select case (f)
    case (3)
      cval = phased(lrand(295.0d0, 298.0d0))
    case (5)
      cval = phased(lrand(-60.0d0, 60.0d0))
    case (7)
      cval = phased(lrand(-300.0d0, 300.0d0))
    case (8)
      cval = phased(lrand(300.0d0, 307.0d0))
    case default
      cval = phased(urand())
    end select
  end function

  subroutine gen_tri(f, n, t)
    integer, intent(in) :: f, n
    complex*16, intent(out) :: t(6, 6)
    integer :: i, j
    t = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, j - 1
        t(i, j) = oval(f)
      end do
      t(j, j) = dval(f)
    end do
  end subroutine

  subroutine run_case(f, rep, cta, ctb, isgn)
    integer, intent(in) :: f, rep, isgn
    character, intent(in) :: cta, ctb
    complex*16 :: a(6, 6), b(6, 6), c(6, 6), d
    double precision :: pert
    integer :: m, n, i, j
    character(len=64) :: nm
    m = 1 + int(urand() * 6.0d0)
    n = 1 + int(urand() * 6.0d0)
    call gen_tri(f, m, a)
    call gen_tri(f, n, b)
    if (f == 2) then
      ! op(B)(j,j) = -ISGN * op(A)(i,i) for i cycling over A's diagonal, so
      ! that every A11 of a matching pair vanishes (or nearly).
      pert = 0.0d0
      if (mod(rep, 2) == 0) pert = 1.0d-14 * urand()
      do j = 1, n
        i = 1 + mod(j - 1, m)
        d = a(i, i)
        if (cta == 'C') d = dconjg(d)
        d = -isgn * d * (1.0d0 + pert)
        if (ctb == 'C') d = dconjg(d)
        b(j, j) = d
      end do
    end if
    c = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, m
        c(i, j) = cval(f)
      end do
    end do
    write(nm, '(A,I0,A,I0,A,A,A,I0)') '_f', f, 'r', rep, '_', cta, ctb, isgn
    call finish(nm, cta, ctb, isgn, m, n, a, b, c)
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

  subroutine flat(a, k, out)
    ! K packed complex entries as interleaved real and imaginary parts.
    complex*16, intent(in) :: a(*)
    integer, intent(in) :: k
    double precision, intent(out) :: out(*)
    integer :: i
    do i = 1, k
      out(2 * i - 1) = dble(a(i))
      out(2 * i) = dimag(a(i))
    end do
  end subroutine

  subroutine finish(tag, cta, ctb, isgn, m, n, a, b, c0)
    ! Pack A, B and C (leading dimensions M, N, M), solve, print.
    character(*), intent(in) :: tag
    integer, intent(in) :: isgn, m, n
    character, intent(in) :: cta, ctb
    complex*16, intent(in) :: a(6, 6), b(6, 6), c0(6, 6)
    complex*16 :: ap(36), bp(36), cp0(36), cp(36)
    double precision :: sc, buf(72)
    integer :: i, j, inf
    character(len=80) :: nm
    do j = 1, m
      do i = 1, m
        ap(i + (j - 1) * m) = a(i, j)
      end do
    end do
    do j = 1, n
      do i = 1, n
        bp(i + (j - 1) * n) = b(i, j)
      end do
      do i = 1, m
        cp0(i + (j - 1) * m) = c0(i, j)
      end do
    end do
    cp = cp0
    sc = -1.0d0
    call ZTRSYL(cta, ctb, isgn, m, n, ap, m, bp, n, cp, m, sc, inf)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('trana', cta)
    call print_char('tranb', ctb)
    call print_int('isgn', isgn)
    call print_int('M', m)
    call print_int('N', n)
    call flat(ap, m * m, buf)
    call print_vals('A', buf, 2 * m * m)
    call flat(bp, n * n, buf)
    call print_vals('B', buf, 2 * n * n)
    call flat(cp0, m * n, buf)
    call print_vals('C0', buf, 2 * m * n)
    call flat(cp, m * n, buf)
    call print_vals('C', buf, 2 * m * n)
    call print_scalar('scale', sc)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cta, ctb, isgn, m, n, av, bv, cv)
    ! A case found by mutating base.js (ticket 0110): A, B and C column-major
    ! (M*M, N*N, M*N), interleaved real and imaginary parts.
    character(*), intent(in) :: tag
    integer, intent(in) :: isgn, m, n
    character, intent(in) :: cta, ctb
    double precision, intent(in) :: av(*), bv(*), cv(*)
    complex*16 :: a(6, 6), b(6, 6), c(6, 6)
    integer :: i, j, k
    a = (0.0d0, 0.0d0)
    b = (0.0d0, 0.0d0)
    c = (0.0d0, 0.0d0)
    do j = 1, m
      do i = 1, m
        k = i + (j - 1) * m
        a(i, j) = dcmplx(av(2 * k - 1), av(2 * k))
      end do
    end do
    do j = 1, n
      do i = 1, n
        k = i + (j - 1) * n
        b(i, j) = dcmplx(bv(2 * k - 1), bv(2 * k))
      end do
      do i = 1, m
        k = i + (j - 1) * m
        c(i, j) = dcmplx(cv(2 * k - 1), cv(2 * k))
      end do
    end do
    call finish('_' // tag // '_' // cta // ctb, cta, ctb, isgn, m, n, a, b, c)
  end subroutine

end program
