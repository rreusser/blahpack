program test_dlaqr4
  use test_utils
  implicit none

  ! Max sizes
  integer, parameter :: MAXN = 100
  double precision :: H(MAXN, MAXN), Z(MAXN, MAXN)
  double precision :: WR(MAXN), WI(MAXN)
  double precision :: WORK(100000)
  integer :: INFO, N, I, J, LWORK

  LWORK = 100000

  ! ============================================================
  ! Test 1: 6x6 Hessenberg (small path via dlahqr), WANTT=T, WANTZ=T
  ! ============================================================
  N = 6
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  ! Upper Hessenberg with subdiagonal
  H(1,1) = 4.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.2d0; H(1,5) = 0.1d0; H(1,6) = 0.05d0
  H(2,1) = 1.0d0; H(2,2) = 3.0d0; H(2,3) = 1.0d0; H(2,4) = 0.3d0; H(2,5) = 0.2d0; H(2,6) = 0.1d0
  H(3,3) = 2.0d0; H(3,4) = 1.0d0; H(3,5) = 0.4d0; H(3,6) = 0.2d0
  H(3,2) = 0.8d0
  H(4,4) = 1.0d0; H(4,5) = 0.5d0; H(4,6) = 0.3d0
  H(4,3) = 0.6d0
  H(5,5) = -1.0d0; H(5,6) = 1.0d0
  H(5,4) = 0.4d0
  H(6,6) = -2.0d0
  H(6,5) = 0.3d0
  ! Initialize Z = I
  do I = 1, N
    Z(I, I) = 1.0d0
  end do
  call DLAQR4(.TRUE., .TRUE., N, 1, N, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('6x6 wantt wantz')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 2: 6x6 WANTT=T, WANTZ=F (eigenvalues only, no Schur vectors)
  ! ============================================================
  N = 6
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  H(1,1) = 4.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.2d0; H(1,5) = 0.1d0; H(1,6) = 0.05d0
  H(2,1) = 1.0d0; H(2,2) = 3.0d0; H(2,3) = 1.0d0; H(2,4) = 0.3d0; H(2,5) = 0.2d0; H(2,6) = 0.1d0
  H(3,3) = 2.0d0; H(3,4) = 1.0d0; H(3,5) = 0.4d0; H(3,6) = 0.2d0
  H(3,2) = 0.8d0
  H(4,4) = 1.0d0; H(4,5) = 0.5d0; H(4,6) = 0.3d0
  H(4,3) = 0.6d0
  H(5,5) = -1.0d0; H(5,6) = 1.0d0
  H(5,4) = 0.4d0
  H(6,6) = -2.0d0
  H(6,5) = 0.3d0
  call DLAQR4(.TRUE., .FALSE., N, 1, N, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('6x6 wantt no wantz')
  call print_matrix('H', H, MAXN, N, N)
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 3: 6x6 WANTT=F, WANTZ=F (eigenvalues only)
  ! ============================================================
  N = 6
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  H(1,1) = 4.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.2d0; H(1,5) = 0.1d0; H(1,6) = 0.05d0
  H(2,1) = 1.0d0; H(2,2) = 3.0d0; H(2,3) = 1.0d0; H(2,4) = 0.3d0; H(2,5) = 0.2d0; H(2,6) = 0.1d0
  H(3,3) = 2.0d0; H(3,4) = 1.0d0; H(3,5) = 0.4d0; H(3,6) = 0.2d0
  H(3,2) = 0.8d0
  H(4,4) = 1.0d0; H(4,5) = 0.5d0; H(4,6) = 0.3d0
  H(4,3) = 0.6d0
  H(5,5) = -1.0d0; H(5,6) = 1.0d0
  H(5,4) = 0.4d0
  H(6,6) = -2.0d0
  H(6,5) = 0.3d0
  call DLAQR4(.FALSE., .FALSE., N, 1, N, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('6x6 no wantt no wantz')
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 4: 15x15 Hessenberg (multishift path), WANTT=T, WANTZ=T
  ! ============================================================
  N = 15
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  ! Build a diagonally dominant Hessenberg matrix with known structure
  do I = 1, N
    H(I, I) = dble(N + 1 - I) * 1.0d0
    if (I < N) then
      H(I+1, I) = 1.0d0  ! subdiagonal
    end if
    do J = I+1, N
      H(I, J) = 0.5d0 / dble(J - I)
    end do
  end do
  ! Initialize Z = I
  do I = 1, N
    Z(I, I) = 1.0d0
  end do
  call DLAQR4(.TRUE., .TRUE., N, 1, N, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('15x15 wantt wantz')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 5: N=0 quick return
  ! ============================================================
  call DLAQR4(.TRUE., .TRUE., 0, 1, 0, H, MAXN, WR, WI, 1, 0, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('N=0')
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 6: N=1 trivial
  ! ============================================================
  N = 1
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  H(1,1) = 7.0d0
  Z(1,1) = 1.0d0
  call DLAQR4(.TRUE., .TRUE., N, 1, N, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('N=1')
  call print_scalar('WR1', WR(1))
  call print_scalar('WI1', WI(1))
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 7: Partial range ILO=2, IHI=5 on 6x6
  ! ============================================================
  N = 6
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  ! Build a Hessenberg matrix that is already reduced outside [2,5]
  H(1,1) = 10.0d0
  H(1,2) = 0.5d0; H(1,3) = 0.3d0; H(1,4) = 0.2d0; H(1,5) = 0.1d0; H(1,6) = 0.05d0
  ! H(2,1) = 0 (already reduced)
  H(2,2) = 4.0d0; H(2,3) = 1.0d0; H(2,4) = 0.3d0; H(2,5) = 0.2d0; H(2,6) = 0.1d0
  H(3,2) = 0.8d0; H(3,3) = 3.0d0; H(3,4) = 0.5d0; H(3,5) = 0.3d0; H(3,6) = 0.15d0
  H(4,3) = 0.6d0; H(4,4) = 2.0d0; H(4,5) = 0.4d0; H(4,6) = 0.2d0
  H(5,4) = 0.4d0; H(5,5) = 1.0d0; H(5,6) = 0.3d0
  ! H(6,5) = 0 (already reduced)
  H(6,6) = -5.0d0
  do I = 1, N
    Z(I, I) = 1.0d0
  end do
  call DLAQR4(.TRUE., .TRUE., N, 2, 5, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('6x6 partial ilo=2 ihi=5')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 8: 20x20 diagonally dominant (exercises multishift path, N > NTINY=15)
  ! ============================================================
  N = 20
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  do I = 1, N
    H(I, I) = dble(N + 1 - I) * 2.0d0
    if (I < N) then
      H(I+1, I) = 1.0d0
    end if
    do J = I+1, N
      H(I, J) = 0.3d0 / dble(J - I)
    end do
  end do
  do I = 1, N
    Z(I, I) = 1.0d0
  end do
  call DLAQR4(.TRUE., .TRUE., N, 1, N, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('20x20 wantt wantz')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 9: 40x40 diagonally dominant (larger multishift)
  ! ============================================================
  N = 40
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  do I = 1, N
    H(I, I) = dble(I) * 1.5d0 + 0.1d0 * dble(mod(I*7, 13))
    if (I < N) then
      H(I+1, I) = 0.8d0
    end if
    do J = I+1, min(I+5, N)
      H(I, J) = 0.2d0 / dble(J - I)
    end do
  end do
  do I = 1, N
    Z(I, I) = 1.0d0
  end do
  call DLAQR4(.TRUE., .TRUE., N, 1, N, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('40x40 wantt wantz')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 10: 80x80 (well above NTINY, exercises full multishift + AED)
  ! ============================================================
  N = 80
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  do I = 1, N
    H(I, I) = dble(I) * 1.0d0 + 5.0d0 * dble(mod(I*3, 7))
    if (I < N) then
      H(I+1, I) = 0.5d0
    end if
    do J = I+1, min(I+3, N)
      H(I, J) = 0.15d0 / dble(J - I)
    end do
  end do
  do I = 1, N
    Z(I, I) = 1.0d0
  end do
  call DLAQR4(.TRUE., .TRUE., N, 1, N, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('80x80 wantt wantz')
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 11: 20x20 WANTT=F, WANTZ=F (eigenvalues only, multishift)
  ! ============================================================
  N = 20
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  do I = 1, N
    H(I, I) = dble(N + 1 - I) * 2.0d0
    if (I < N) then
      H(I+1, I) = 1.0d0
    end if
    do J = I+1, N
      H(I, J) = 0.3d0 / dble(J - I)
    end do
  end do
  call DLAQR4(.FALSE., .FALSE., N, 1, N, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('20x20 no wantt no wantz')
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

  ! ============================================================
  ! Test 12: 30x30 partial range (ILO=5, IHI=25)
  ! ============================================================
  N = 30
  H = 0.0d0; Z = 0.0d0; WR = 0.0d0; WI = 0.0d0
  ! Already converged outside [5,25]
  do I = 1, 4
    H(I, I) = dble(100 + I)
  end do
  do I = 26, 30
    H(I, I) = dble(-100 - I)
  end do
  ! Active block 5..25: upper Hessenberg
  do I = 5, 25
    H(I, I) = dble(I) * 1.5d0
    if (I < 25) then
      H(I+1, I) = 0.7d0
    end if
    do J = I+1, min(I+4, 25)
      H(I, J) = 0.25d0 / dble(J - I)
    end do
  end do
  ! Off-diagonal connections
  H(4, 5) = 0.3d0
  H(25, 26) = 0.3d0
  do I = 1, N
    Z(I, I) = 1.0d0
  end do
  call DLAQR4(.TRUE., .TRUE., N, 5, 25, H, MAXN, WR, WI, 1, N, Z, MAXN, WORK, LWORK, INFO)
  call begin_test('30x30 partial ilo=5 ihi=25')
  call print_array('WR', WR, N)
  call print_array('WI', WI, N)
  call print_int('info', INFO)
  call end_test()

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

  ! Runs DLAQR4 (WANTT, WANTZ, Z = I, ILOZ = 1, IHIZ = NN) on H(1:NN,1:NN)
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
    call DLAQR4(.TRUE., .TRUE., nn, lo, hi, H, MAXN, WR, WI, &
                1, nn, Z, MAXN, WORK, lw, INFO)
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
