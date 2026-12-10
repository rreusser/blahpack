! ILAENV override (tests below): the reference ILAENV's values for every
! routine this program reaches, except that, while OV_ON is set, ISPEC
! 12..16 for NAME = 'DLAQR0' return OV(ISPEC) when it is >= 0. This makes
! paths reachable at N = 100 that IPARMQ's parameters reach only past
! N = 3000 (NS > NMIN: the shifts come from a recursive DLAQR4 call).
module dlaqr0_ilaenv_override
  implicit none
  logical :: ov_on = .false.
  integer :: ov(12:16) = -1
end module

program test_dlaqr0
  use test_utils
  use dlaqr0_ilaenv_override
  implicit none

  integer, parameter :: MAXN = 100
  double precision :: H(MAXN, MAXN), Z(MAXN, MAXN)
  double precision :: WR(MAXN), WI(MAXN), WORK(100000)
  integer :: N, ILO, IHI, INFO, LDH, LDZ, LWORK, i, j
  logical :: WANTT, WANTZ

  LDH = MAXN
  LDZ = MAXN
  LWORK = 100000

  ! ==== Test 1: N=0, trivial case ====
  call begin_test('n_eq_0')
  N = 0
  ILO = 1
  IHI = 0
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 0, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call end_test()

  ! ==== Test 2: N=1, single element ====
  call begin_test('n_eq_1')
  N = 1
  ILO = 1
  IHI = 1
  H = 0.0d0
  Z = 0.0d0
  H(1,1) = 3.5d0
  Z(1,1) = 1.0d0
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 1, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_scalar('wr1', WR(1))
  call print_scalar('wi1', WI(1))
  call print_scalar('h11', H(1,1))
  call end_test()

  ! ==== Test 3: N=2, 2x2 Hessenberg ====
  call begin_test('n_eq_2')
  N = 2
  ILO = 1
  IHI = 2
  H = 0.0d0
  Z = 0.0d0
  H(1,1) = 1.0d0
  H(1,2) = 2.0d0
  H(2,1) = 3.0d0
  H(2,2) = 4.0d0
  Z(1,1) = 1.0d0
  Z(2,2) = 1.0d0
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 2, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, 2)
  call print_array('wi', WI, 2)
  call print_array('H', H, 2*2)
  call print_array('Z', Z, 2*2)
  call end_test()

  ! ==== Test 4: 6x6 upper Hessenberg (small, uses DLAHQR) ====
  call begin_test('hess_6x6')
  N = 6
  ILO = 1
  IHI = 6
  H = 0.0d0
  Z = 0.0d0
  ! Build a well-conditioned upper Hessenberg matrix
  do i = 1, N
    do j = 1, N
      if (j >= i-1) then
        H(i,j) = 1.0d0 / dble(i + j)
      end if
    end do
    Z(i,i) = 1.0d0
  end do
  ! Make subdiagonal entries more significant
  do i = 2, N
    H(i,i-1) = 0.5d0
  end do
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 6, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  ! Print upper triangle of Schur form
  call print_array('H', H, N*N)
  call print_array('Z', Z, N*N)
  call end_test()

  ! ==== Test 5: 6x6 eigenvalues only (WANTT=false, WANTZ=false) ====
  call begin_test('hess_6x6_eigonly')
  N = 6
  ILO = 1
  IHI = 6
  H = 0.0d0
  Z = 0.0d0
  do i = 1, N
    do j = 1, N
      if (j >= i-1) then
        H(i,j) = 1.0d0 / dble(i + j)
      end if
    end do
  end do
  do i = 2, N
    H(i,i-1) = 0.5d0
  end do
  call DLAQR0(.FALSE., .FALSE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 1, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  call end_test()

  ! ==== Test 6: ILO=IHI (single active element) ====
  call begin_test('ilo_eq_ihi')
  N = 4
  ILO = 2
  IHI = 2
  H = 0.0d0
  Z = 0.0d0
  ! Set up a matrix that is already triangular except at (2,2)
  H(1,1) = 1.0d0
  H(2,2) = 2.0d0
  H(3,3) = 3.0d0
  H(4,4) = 4.0d0
  H(1,2) = 0.5d0
  H(2,3) = 0.5d0
  H(3,4) = 0.5d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 4, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  call end_test()

  ! ==== Test 7: 15x15 matrix (boundary: uses DLAHQR path) ====
  call begin_test('hess_15x15')
  N = 15
  ILO = 1
  IHI = 15
  H = 0.0d0
  Z = 0.0d0
  ! Build a diagonally dominant upper Hessenberg matrix
  do i = 1, N
    H(i,i) = dble(i) * 2.0d0
    if (i < N) then
      H(i,i+1) = 1.0d0
    end if
    if (i > 1) then
      H(i,i-1) = 0.3d0
    end if
    do j = i+2, N
      H(i,j) = 0.1d0 / dble(j - i)
    end do
    Z(i,i) = 1.0d0
  end do
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 15, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  call end_test()

  ! ==== Test 8: 16x16 matrix (above NTINY, exercises multishift path) ====
  call begin_test('hess_16x16')
  N = 16
  ILO = 1
  IHI = 16
  H = 0.0d0
  Z = 0.0d0
  ! Build a well-conditioned upper Hessenberg with known structure
  do i = 1, N
    H(i,i) = dble(i) * 3.0d0
    if (i < N) then
      H(i,i+1) = 2.0d0
    end if
    if (i > 1) then
      H(i,i-1) = 1.0d0
    end if
    do j = i+2, N
      H(i,j) = 0.05d0 / dble(j - i)
    end do
    Z(i,i) = 1.0d0
  end do
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 16, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  call end_test()

  ! ==== Test 9: 20x20 matrix (larger multishift test) ====
  call begin_test('hess_20x20')
  N = 20
  ILO = 1
  IHI = 20
  H = 0.0d0
  Z = 0.0d0
  do i = 1, N
    H(i,i) = dble(i) * 2.5d0 + 0.1d0 * dble(mod(i*7, 11))
    if (i < N) then
      H(i,i+1) = 1.5d0
    end if
    if (i > 1) then
      H(i,i-1) = 0.8d0
    end if
    do j = i+2, N
      H(i,j) = 0.02d0 / dble(j - i)
    end do
    Z(i,i) = 1.0d0
  end do
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 20, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  call end_test()

  ! ==== Test 10: Partial active block (ILO=3, IHI=8, N=10) ====
  call begin_test('partial_block')
  N = 10
  ILO = 3
  IHI = 8
  H = 0.0d0
  Z = 0.0d0
  ! Already-converged rows 1-2 and 9-10
  H(1,1) = 10.0d0
  H(2,2) = 20.0d0
  H(9,9) = 90.0d0
  H(10,10) = 100.0d0
  H(1,2) = 1.0d0
  H(9,10) = 1.0d0
  ! Active block rows 3-8: upper Hessenberg
  do i = 3, 8
    H(i,i) = dble(i) * 5.0d0
    if (i < 8) then
      H(i,i+1) = 2.0d0
    end if
    if (i > 3) then
      H(i,i-1) = 1.0d0
    end if
  end do
  ! Fill some upper triangle in active block
  H(3,5) = 0.3d0
  H(4,6) = 0.2d0
  H(5,7) = 0.1d0
  ! Connect active block to already-converged
  H(2,3) = 0.5d0
  H(8,9) = 0.5d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 10, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  call end_test()

  ! ==== Test 11: 80x80 (exercises dlaqr3/dlaqr5 path, above NMIN=75) ====
  call begin_test('hess_80x80')
  N = 80
  ILO = 1
  IHI = 80
  H = 0.0d0
  Z = 0.0d0
  do i = 1, N
    H(i,i) = dble(i) * 1.0d0 + 5.0d0 * dble(mod(i*3, 7))
    if (i < N) then
      H(i+1,i) = 0.5d0
    end if
    do j = i+1, min(i+3, N)
      H(i,j) = 0.15d0 / dble(j - i)
    end do
    Z(i,i) = 1.0d0
  end do
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, N, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  call end_test()

  ! ==== Test 12: 80x80 eigenvalues only (WANTT=F, WANTZ=F) ====
  call begin_test('hess_80x80_eigonly')
  N = 80
  ILO = 1
  IHI = 80
  H = 0.0d0
  Z = 0.0d0
  do i = 1, N
    H(i,i) = dble(i) * 1.0d0 + 5.0d0 * dble(mod(i*3, 7))
    if (i < N) then
      H(i+1,i) = 0.5d0
    end if
    do j = i+1, min(i+3, N)
      H(i,j) = 0.15d0 / dble(j - i)
    end do
  end do
  call DLAQR0(.FALSE., .FALSE., N, ILO, IHI, H, LDH, WR, WI, &
              1, 1, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  call end_test()

  ! ==== Test 13: 40x40 with complex eigenvalues ====
  call begin_test('hess_40x40_complex')
  N = 40
  ILO = 1
  IHI = 40
  H = 0.0d0
  Z = 0.0d0
  ! Build matrix with some close eigenvalues that create complex pairs
  do i = 1, N
    H(i,i) = dble(mod(i, 5)) * 3.0d0 + 1.0d0
    if (i < N) then
      H(i+1,i) = 2.0d0
    end if
    do j = i+1, min(i+4, N)
      H(i,j) = 0.5d0 / dble(J - I)
    end do
    Z(i,i) = 1.0d0
  end do
  call DLAQR0(.TRUE., .TRUE., N, ILO, IHI, H, LDH, WR, WI, &
              1, N, Z, LDZ, WORK, LWORK, INFO)
  call print_int('info', INFO)
  call print_array('wr', WR, N)
  call print_array('wi', WI, N)
  call end_test()

  ! ==== Equal subdiagonals: the AED window-size tie |H(KWTOP,KWTOP-1)| =
  ! |H(KWTOP-1,KWTOP-2)| keeps NW (no extra row) ====
  H = 0.0d0
  do i = 1, 20
    do j = i, 20
      H(i,j) = 1.0d0 / dble(i + j)
    end do
    if (i < 20) H(i+1,i) = 1.0d0
  end do
  call run_case('equal_subdiag_20', 20, 1, 20, 100000)

  ! ==== LWORK = 3 (NWMAX = 1, NSMAX = 2) with a 2x2 active block of complex
  ! eigenvalues: AED never deflates, shifts come from DLAHQR on the copied
  ! trailing 2x2, and every KEXSH-th iteration the exceptional shifts take
  ! the KS = KTOP branch; ends at ITMAX with INFO = KBOT ====
  call fill_triu(16)
  H(15,15) = 1.0d0
  H(15,16) = 2.0d0
  H(16,15) = -3.0d0
  H(16,16) = 4.0d0
  call run_case('complex2x2_lwork3', 16, 15, 16, 3)

  ! ==== LWORK = 3, 2x2 block [0 1; 1 0]: the two real shifts +1, -1 are
  ! equally far from H(KBOT,KBOT) = 0 (tie keeps WR(KBOT-1)) ====
  call fill_triu(16)
  H(15,15) = 0.0d0
  H(15,16) = 1.0d0
  H(16,15) = 1.0d0
  H(16,16) = 0.0d0
  call run_case('tie2x2_lwork3', 16, 15, 16, 3)

  ! ==== LWORK = 3, 2x2 block [10 1; 1 11] at ILO = 14, IHI = 15 < N: the
  ! shift WR(KBOT) is the nearer one to H(KBOT,KBOT) ====
  call fill_triu(16)
  H(14,14) = 10.0d0
  H(14,15) = 1.0d0
  H(15,14) = 1.0d0
  H(15,15) = 11.0d0
  call run_case('real2x2_ihi15_lwork3', 16, 14, 15, 3)

  ! ==== N = 100 with ILAENV overrides for DLAQR0: NMIN = 15, NWR = 4,
  ! NSR = 16. The small AED window returns at most NS/2 shifts, so the
  ! remaining ones come from the trailing NS x NS submatrix, which is
  ! larger than NMIN: a recursive DLAQR4 call ====
  H = 0.0d0
  do i = 1, 100
    do j = max(1, i-1), 100
      H(i,j) = dble(mod(i*7 + j*13, 17)) / 8.0d0 - 1.0d0
    end do
    if (i > 1) H(i,i-1) = 0.5d0 + dble(mod(i*5, 11)) / 16.0d0
  end do
  ov_on = .true.
  ov(12) = 15
  ov(13) = 4
  ov(15) = 16
  call run_case('ilaenv_ns16_n100', 100, 1, 100, 100000)
  ov_on = .false.
  ov = -1

contains

  subroutine fill_triu(nn)
    integer, intent(in) :: nn
    integer :: ii, jj
    H = 0.0d0
    do ii = 1, nn
      do jj = ii, nn
        H(ii,jj) = 1.0d0 / dble(ii + jj)
      end do
    end do
  end subroutine

  ! Runs DLAQR0 (WANTT, WANTZ, Z = I, ILOZ = 1, IHIZ = NN) on H(1:NN,1:NN)
  ! and prints INFO, WR, WI and the packed NN x NN H and Z.
  subroutine run_case(cname, nn, lo, hi, lw)
    character(len=*), intent(in) :: cname
    integer, intent(in) :: nn, lo, hi, lw
    double precision :: packed(MAXN*MAXN)
    integer :: ii, jj
    Z = 0.0d0
    do ii = 1, nn
      Z(ii,ii) = 1.0d0
    end do
    WR = 0.0d0
    WI = 0.0d0
    call DLAQR0(.TRUE., .TRUE., nn, lo, hi, H, LDH, WR, WI, &
                1, nn, Z, LDZ, WORK, lw, INFO)
    call begin_test(cname)
    call print_int('info', INFO)
    call print_array('wr', WR, nn)
    call print_array('wi', WI, nn)
    do jj = 1, nn
      do ii = 1, nn
        packed(ii + (jj-1)*nn) = H(ii,jj)
      end do
    end do
    call print_array('H', packed, nn*nn)
    do jj = 1, nn
      do ii = 1, nn
        packed(ii + (jj-1)*nn) = Z(ii,jj)
      end do
    end do
    call print_array('Z', packed, nn*nn)
    call end_test()
  end subroutine

end program

! ILAENV for this program (see dlaqr0_ilaenv_override above): the reference
! values for the routines DLAQR0 reaches (DGEHRD and DORMQR block sizes from
! DLAQR3; ISPEC 12..17 from IPARMQ, as the reference ILAENV does).
integer function ilaenv(ispec, name, opts, n1, n2, n3, n4)
  use dlaqr0_ilaenv_override
  implicit none
  integer, intent(in) :: ispec, n1, n2, n3, n4
  character(len=*), intent(in) :: name, opts
  integer, external :: iparmq
  if (ispec >= 12 .and. ispec <= 17) then
    if (ov_on .and. name == 'DLAQR0' .and. ispec <= 16) then
      if (ov(ispec) >= 0) then
        ilaenv = ov(ispec)
        return
      end if
    end if
    ilaenv = iparmq(ispec, name, opts, n1, n2, n3, n4)
  else if (ispec == 1 .and. (name == 'DGEHRD' .or. name == 'DORMQR')) then
    ilaenv = 32
  else if (ispec == 2 .and. (name == 'DGEHRD' .or. name == 'DORMQR')) then
    ilaenv = 2
  else if (ispec == 3 .and. name == 'DGEHRD') then
    ilaenv = 128
  else
    write(0, *) 'ILAENV: unexpected ISPEC/NAME', ispec, ' ', name
    stop 1
  end if
end function
