program test_dlatps
  use test_utils
  implicit none
  double precision :: ap(100), x(10), cnorm(10), scale
  integer :: info, n
  ! Battery (ticket 0110): every UPLO x TRANS x DIAG x NORMIN over input
  ! families chosen to reach each scaling branch of the careful solve.
  integer :: iseed, fam, ic, iu, it, idg, inm, ik, irep
  character :: cu, ct, cdg, cnm
  integer, parameter :: ns(4) = (/ 1, 2, 4, 7 /)

  ! Test 1: Upper triangular, no transpose, non-unit diagonal, 3x3
  ! A = [[2, 1, 1], [0, 3, 2], [0, 0, 4]] packed upper col-major: [2, 1, 3, 1, 2, 4]
  ! b = [1, 2, 3]
  n = 3
  ap = 0.0d0
  ap(1) = 2.0d0; ap(2) = 1.0d0; ap(3) = 3.0d0
  ap(4) = 1.0d0; ap(5) = 2.0d0; ap(6) = 4.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatps('U', 'N', 'N', 'N', n, ap, x, scale, cnorm, info)
  call begin_test('upper_N_nonunit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_array('cnorm', cnorm, n)
  call print_int('info', info)
  call end_test()

  ! Test 2: Lower triangular, no transpose, non-unit diagonal, 3x3
  ! A = [[2, 0, 0], [1, 3, 0], [1, 2, 4]] packed lower col-major: [2, 1, 1, 3, 2, 4]
  ! b = [1, 2, 3]
  ap = 0.0d0
  ap(1) = 2.0d0; ap(2) = 1.0d0; ap(3) = 1.0d0
  ap(4) = 3.0d0; ap(5) = 2.0d0
  ap(6) = 4.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatps('L', 'N', 'N', 'N', n, ap, x, scale, cnorm, info)
  call begin_test('lower_N_nonunit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_array('cnorm', cnorm, n)
  call print_int('info', info)
  call end_test()

  ! Test 3: Upper triangular, transpose, non-unit diagonal, 3x3
  ap = 0.0d0
  ap(1) = 2.0d0; ap(2) = 1.0d0; ap(3) = 3.0d0
  ap(4) = 1.0d0; ap(5) = 2.0d0; ap(6) = 4.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatps('U', 'T', 'N', 'N', n, ap, x, scale, cnorm, info)
  call begin_test('upper_T_nonunit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 4: Lower triangular, transpose, non-unit diagonal, 3x3
  ap = 0.0d0
  ap(1) = 2.0d0; ap(2) = 1.0d0; ap(3) = 1.0d0
  ap(4) = 3.0d0; ap(5) = 2.0d0
  ap(6) = 4.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatps('L', 'T', 'N', 'N', n, ap, x, scale, cnorm, info)
  call begin_test('lower_T_nonunit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 5: Upper triangular, unit diagonal
  ap = 0.0d0
  ap(1) = 99.0d0; ap(2) = 1.0d0; ap(3) = 99.0d0
  ap(4) = 1.0d0; ap(5) = 2.0d0; ap(6) = 99.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatps('U', 'N', 'U', 'N', n, ap, x, scale, cnorm, info)
  call begin_test('upper_N_unit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 6: N=0
  x(1) = 99.0d0
  scale = 0.0d0
  call dlatps('U', 'N', 'N', 'N', 0, ap, x, scale, cnorm, info)
  call begin_test('n_zero')
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 7: N=1
  ap(1) = 5.0d0
  x(1) = 10.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatps('U', 'N', 'N', 'N', 1, ap, x, scale, cnorm, info)
  call begin_test('n_one')
  call print_array('x', x, 1)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 8: 4x4 upper, non-transpose, with normin='Y' (pre-computed norms)
  ! A = [[3, 1, 2, 1], [0, 4, 1, 2], [0, 0, 2, 1], [0, 0, 0, 5]]
  ! packed upper col-major: [3, 1, 4, 2, 1, 2, 1, 2, 1, 5]
  n = 4
  ap = 0.0d0
  ap(1) = 3.0d0; ap(2) = 1.0d0; ap(3) = 4.0d0
  ap(4) = 2.0d0; ap(5) = 1.0d0; ap(6) = 2.0d0
  ap(7) = 1.0d0; ap(8) = 2.0d0; ap(9) = 1.0d0; ap(10) = 5.0d0
  x(1) = 1.0d0; x(2) = 1.0d0; x(3) = 1.0d0; x(4) = 1.0d0
  ! Pre-compute norms manually (1-norm of off-diagonal part of each column)
  cnorm(1) = 0.0d0
  cnorm(2) = 1.0d0
  cnorm(3) = 3.0d0
  cnorm(4) = 4.0d0
  scale = 0.0d0
  call dlatps('U', 'N', 'N', 'Y', n, ap, x, scale, cnorm, info)
  call begin_test('upper_N_normin_Y')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 9: Lower triangular, transpose, unit diagonal
  n = 3
  ap = 0.0d0
  ap(1) = 99.0d0; ap(2) = 1.0d0; ap(3) = 2.0d0
  ap(4) = 99.0d0; ap(5) = 3.0d0
  ap(6) = 99.0d0
  x(1) = 6.0d0; x(2) = 5.0d0; x(3) = 4.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatps('L', 'T', 'U', 'N', n, ap, x, scale, cnorm, info)
  call begin_test('lower_T_unit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 10: Identity matrix (upper, packed: [1, 0, 1, 0, 0, 1])
  n = 3
  ap = 0.0d0
  ap(1) = 1.0d0
  ap(2) = 0.0d0; ap(3) = 1.0d0
  ap(4) = 0.0d0; ap(5) = 0.0d0; ap(6) = 1.0d0
  x(1) = 7.0d0; x(2) = 8.0d0; x(3) = 9.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatps('U', 'N', 'N', 'N', n, ap, x, scale, cnorm, info)
  call begin_test('identity')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs (AP packed,
  ! column-major). Families (entry/xentry): 1 well conditioned; 2 one
  ! diagonal below SMLNUM; 3 one small diagonal and a huge right-hand side;
  ! 4 one column norm above BIGNUM; 5 one column norm and its diagonal above
  ! BIGNUM; 6 one zero diagonal; 7 log-uniform over the whole range; 8 large
  ! off-diagonals (growth); 9 one column of off-diagonals near BIGNUM / N;
  ! 10 log-uniform over half the range. The special column is the first,
  ! middle or last (REP = 1, 2, 3).
  ! ========================================================================
  iseed = 20261205
  ic = 0
  do fam = 1, 10
    do iu = 1, 2
      do it = 1, 2
        do idg = 1, 2
          do inm = 1, 2
            cu = 'U'; if (iu == 2) cu = 'L'
            ct = 'N'; if (it == 2) ct = 'T'
            cdg = 'N'; if (idg == 2) cdg = 'U'
            cnm = 'N'; if (inm == 2) cnm = 'Y'
            if (fam == 1) then
              do ik = 1, 4
                call run_case(fam, 1, cu, ct, cdg, cnm, ns(ik))
              end do
            else if (fam == 7) then
              do irep = 1, 2
                call run_case(fam, irep, cu, ct, cdg, cnm, 6)
              end do
            else if (fam == 8) then
              do irep = 1, 3
                call run_case(fam, irep, cu, ct, cdg, cnm, 3 + irep)
              end do
            else
              do irep = 1, 3
                call run_case(fam, irep, cu, ct, cdg, cnm, 5)
              end do
            end if
          end do
        end do
      end do
    end do
  end do

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant from the code. Tags give a base.js line and operator; the
  ! comment above each lists every base.js line whose mutants it kills.
  ! kills mutants at base.js lines 260, 261, 277
  call run_given('277-plus-one-dropped', 'L', 'N', 'U', 'N', 3, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0, 0.0d0 /), &
    (/ 0.0d0, 1.0d0, 1d+300 /))
  ! kills mutants at base.js lines 150, 151, 152, 153, 160
  call run_given('160-boundary', 'L', 'N', 'N', 'Y', 2, &
    (/ -1.0020841800044864d-292, 0.0d0, 1.0d0 /), &
    (/ 0.0d0, 0.0d0 /))
  ! kills mutants at base.js lines 330, 331
  call run_given('330-delete-stmt', 'U', 'N', 'N', 'N', 2, &
    (/ 1.0d0, 1.0d0, 1.0d0 /), &
    (/ -1d+292, 1.0d0 /))
  ! kills mutants at base.js lines 329, 344
  call run_given('344-plus-one-dropped', 'L', 'N', 'N', 'N', 3, &
    (/ 0.0d0, 1.0d0, 1d+300, -1.0020841800044864d-292, 1.0d0, 1.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0 /))
  ! kills mutants at base.js lines 259, 277
  call run_given('277-plus-one-dropped', 'L', 'N', 'U', 'Y', 3, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0, 0.0d0 /), &
    (/ 0.0d0, -6d+307, 0.0d0 /))
  ! kills mutants at base.js lines 288, 324
  call run_given('288-boundary', 'U', 'N', 'N', 'Y', 2, &
    (/ 1.0d0, 2.0d0, 1.0020841800044864d-292 /), &
    (/ 0.0d0, 2.0d0 /))
  ! kills mutants at base.js lines 254, 277
  call run_given('277-minus-one-dropped', 'L', 'N', 'U', 'Y', 3, &
    (/ 0.0d0, 0.0d0, 0.0d0, 0.0d0, 4.9896007738368d+291, 0.0d0 /), &
    (/ 0.0d0, 2.0d0, 0.0d0 /))
  ! kills mutants at base.js lines 358
  call run_given('358-boundary', 'U', 'T', 'N', 'N', 1, &
    (/ 1.0d0 /), &
    (/ 4d+307 /))
  ! kills mutants at base.js lines 316
  call run_given('316-delete-stmt', 'U', 'N', 'N', 'N', 2, &
    (/ 1.0d0, 4d+167, 0.0d0 /), &
    (/ 0.0d0, -1d+272 /))
  ! kills mutants at base.js lines 318
  call run_given('318-delete-stmt', 'U', 'N', 'N', 'N', 2, &
    (/ 1.0d0, 1.0d0, 0.0d0 /), &
    (/ 0.0d0, -4d+303 /))
  ! kills mutants at base.js lines 435
  call run_given('435-delete-stmt', 'U', 'T', 'N', 'N', 2, &
    (/ 0.0d0, 2.0d0, 1.0d0 /), &
    (/ 0.0d0, -6d+304 /))
  ! kills mutants at base.js lines 229
  call run_given('229-boundary', 'U', 'N', 'N', 'N', 1, &
    (/ 0.0d0 /), &
    (/ -9.9792015476736d+291 /))
  ! kills mutants at base.js lines 294
  call run_given('294-delete-stmt', 'L', 'N', 'N', 'Y', 2, &
    (/ 0.5d0, 1.0d0, 1.0d0 /), &
    (/ -1d+300, 0.0d0 /))
  ! kills mutants at base.js lines 307
  call run_given('307-delete-stmt', 'U', 'N', 'N', 'N', 2, &
    (/ 1.0d0, 0.5d0, 1d-300 /), &
    (/ -2d+298, 1.0d0 /))
  ! kills mutants at base.js lines 329, 337
  call run_given('337-count-short', 'U', 'N', 'N', 'Y', 3, &
    (/ 1.0d0, 1.0d0, 1.0d0, 0.0d0, 0.0d0, 1.0d0 /), &
    (/ 0.0d0, 1d+300, 0.0d0 /))
  ! kills mutants at base.js lines 259, 268
  call run_given('268-count-short', 'U', 'N', 'U', 'Y', 3, &
    (/ 0.0d0, 1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0 /), &
    (/ 0.0d0, -1d+292, 0.0d0 /))
  ! kills mutants at base.js lines 290
  call run_given('290-boundary', 'U', 'N', 'N', 'N', 1, &
    (/ 0.5d0 /), &
    (/ -4.9896007738368d+291 /))
  ! kills mutants at base.js lines 344
  call run_given('344-minus-one-dropped', 'L', 'N', 'N', 'N', 3, &
    (/ 0.0d0, 2d+291, 0.0d0, -0.8d0, 2.0d0, 1.0d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0 /))
  ! kills mutants at base.js lines 300
  call run_given('300-boundary', 'U', 'N', 'N', 'Y', 2, &
    (/ 1.0d0, 2.0d0, -1.0020841800044864d-292 /), &
    (/ 0.0d0, 1.0d0 /))
  ! kills mutants at base.js lines 413
  call run_given('413-boundary', 'L', 'T', 'N', 'Y', 1, &
    (/ -2.004168360008973d-292 /), &
    (/ 2.0d0 /))
  ! kills mutants at base.js lines 426
  call run_given('426-delete-stmt', 'L', 'T', 'N', 'N', 2, &
    (/ 1.0d0, 2.0d0, -1.0020841800044864d-292 /), &
    (/ 1d+300, 2d+291 /))
  ! kills mutants at base.js lines 163
  call run_given('163-delete-stmt', 'U', 'N', 'N', 'Y', 2, &
    (/ 1.0d0, 0.0d0, -4d-300 /), &
    (/ 0.0d0, 0.0d0 /))

  ! kills mutant at base.js line 366 (`tjj > 1.0` -> `>=`, transpose): with
  ! A(j,j) = -1 the mutant divides first and gives +0 where the code gives -0
  call run_given('366-boundary', 'U', 'T', 'N', 'N', 2, &
    (/ 1.0d0, 4.149515568880993d+180, -1.0d0 /), &
    (/ 1.0d0, 4.149515568880993d+180 /))
  ! NORMIN = 'Y' with a CNORM that understates column 3 (0, while
  ! |A(2,3)| = 2**500) and states 2**480 for column 2: GROW = 1/(1+2**480) >
  ! SMLNUM takes the unscaled solve, which the careful solve would rescale.
  call run_given('177-delete-grow', 'U', 'N', 'U', 'Y', 3, &
    (/ 1.0d0, 1.0d0, 1.0d0, 0.0d0, 2.0d0**500, 1.0d0 /), &
    (/ 0.0d0, 0.0d0, 1.0d0 /), (/ 0.0d0, 2.0d0**480, 0.0d0 /))

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  double precision function sgnrand(lo, hi)
    ! Random sign times 10**U(lo, hi).
    double precision, intent(in) :: lo, hi
    double precision :: e
    e = lo + (hi - lo) * urand()
    sgnrand = 10.0d0**e
    if (urand() < 0.5d0) sgnrand = -sgnrand
  end function

  double precision function moder(isdiag)
    logical, intent(in) :: isdiag
    if (isdiag) then
      moder = sign(1.0d0 + urand(), urand() - 0.5d0)
    else
      moder = 2.0d0 * urand() - 1.0d0
    end if
  end function

  double precision function entry(f, isdiag, sp)
    ! sp: this entry is in the family's special column.
    integer, intent(in) :: f
    logical, intent(in) :: isdiag, sp
    entry = moder(isdiag)
    select case (f)
    case (2)
      if (isdiag .and. sp) entry = sign(1.0d-300 * (1.0d0 + urand()), urand() - 0.5d0)
    case (3)
      if (isdiag .and. sp) entry = sign(1.0d-200 * (1.0d0 + urand()), urand() - 0.5d0)
    case (4)
      if (.not. isdiag .and. sp) entry = sgnrand(299.0d0, 300.0d0)
    case (5)
      if (sp) entry = sgnrand(299.0d0, 300.0d0)
    case (6)
      if (isdiag .and. sp) entry = 0.0d0
    case (7)
      if (isdiag) then
        entry = sgnrand(-300.0d0, 300.0d0)
      else
        entry = sgnrand(-5.0d0, 295.0d0)
      end if
    case (8)
      if (.not. isdiag) entry = sgnrand(40.0d0, 120.0d0)
    case (9)
      if (.not. isdiag .and. sp) entry = sgnrand(290.0d0, 291.3d0)
    case (10)
      if (isdiag) then
        entry = sgnrand(-150.0d0, 150.0d0)
      else
        entry = sgnrand(-5.0d0, 150.0d0)
      end if
    end select
  end function

  double precision function xentry(f)
    integer, intent(in) :: f
    select case (f)
    case (3)
      xentry = sgnrand(149.0d0, 151.0d0)
    case (5, 9)
      xentry = sgnrand(-1.0d0, 300.0d0)
    case (7)
      xentry = sgnrand(-5.0d0, 300.0d0)
    case (10)
      xentry = sgnrand(-5.0d0, 150.0d0)
    case default
      xentry = 2.0d0 * urand() - 1.0d0
    end select
  end function

  subroutine run_case(f, rep, cu, ct, cdg, cnm, n)
    ! Fills the packed triangle column by column.
    integer, intent(in) :: f, rep, n
    character, intent(in) :: cu, ct, cdg, cnm
    double precision :: app(45), x0(9)
    integer :: i, j, k, jsp
    character(len=64) :: nm
    jsp = 1
    if (rep == 2) jsp = (n + 1) / 2
    if (rep == 3) jsp = n
    app = 0.0d0
    k = 0
    do j = 1, n
      if (cu == 'U') then
        do i = 1, j
          k = k + 1
          app(k) = entry(f, i == j, j == jsp)
        end do
      else
        do i = j, n
          k = k + 1
          app(k) = entry(f, i == j, j == jsp)
        end do
      end if
    end do
    do i = 1, n
      x0(i) = xentry(f)
    end do
    write(nm, '(A,I0,A,I0,A,A,A,A,A)') '_f', f, 'r', rep, '_', cu, ct, cdg, cnm
    call finish(nm, cu, ct, cdg, cnm, n, app, x0)
  end subroutine

  subroutine finish(tag, cu, ct, cdg, cnm, n, app, x0, cnv)
    ! Column norms (NORMIN = 'Y', or CNV when given) or a stale CNORM
    ! (NORMIN = 'N'), solve, print.
    character(*), intent(in) :: tag
    integer, intent(in) :: n
    character, intent(in) :: cu, ct, cdg, cnm
    double precision, intent(in) :: app(45), x0(9)
    double precision, intent(in), optional :: cnv(*)
    double precision :: apw(45), xb(9), cn0(9), cn(9), sc
    double precision :: dasum
    external :: dasum
    integer :: j, inf, ip
    character(len=80) :: nm
    cn0 = 3.0d0
    if (present(cnv)) then
      cn0(1:n) = cnv(1:n)
    else if (cnm == 'Y') then
      ip = 1
      do j = 1, n
        if (cu == 'U') then
          cn0(j) = dasum(j - 1, app(ip), 1)
          ip = ip + j
        else
          cn0(j) = 0.0d0
          if (j < n) cn0(j) = dasum(n - j, app(ip + 1), 1)
          ip = ip + n - j + 1
        end if
      end do
    else
      cn0 = 3.0d0
    end if
    apw = app
    xb = x0
    cn = cn0
    sc = -1.0d0
    call dlatps(cu, ct, cdg, cnm, n, apw, xb, sc, cn, inf)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_char('trans', ct)
    call print_char('diag', cdg)
    call print_char('normin', cnm)
    call print_int('N', n)
    call print_array('AP', app, n * (n + 1) / 2)
    call print_array('x0', x0, n)
    call print_array('cnorm0', cn0, n)
    call print_array('x', xb, n)
    call print_scalar('scale', sc)
    call print_array('cnorm', cn, n)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, ct, cdg, cnm, n, apv, xv, cnv)
    ! A case found by mutating base.js (ticket 0110): AP packed, column-major;
    ! CNV, when given, is the input CNORM.
    character(*), intent(in) :: tag
    integer, intent(in) :: n
    character, intent(in) :: cu, ct, cdg, cnm
    double precision, intent(in) :: apv(*), xv(*)
    double precision, intent(in), optional :: cnv(*)
    double precision :: app(45), x0(9)
    integer :: k
    app = 0.0d0
    x0 = 0.0d0
    do k = 1, n * (n + 1) / 2
      app(k) = apv(k)
    end do
    x0(1:n) = xv(1:n)
    call finish('_' // tag // '_' // cu // ct // cdg // cnm, cu, ct, cdg, cnm, n, app, x0, cnv)
  end subroutine

end program
