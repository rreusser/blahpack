program test_dlaqr5
  use test_utils
  implicit none

  integer, parameter :: MAXN = 10
  double precision :: H(MAXN,MAXN), Z(MAXN,MAXN)
  double precision :: SR(MAXN), SI(MAXN)
  double precision :: V(3,MAXN), U(MAXN,MAXN)
  double precision :: WV(MAXN,MAXN), WH(MAXN,MAXN)
  integer :: N, KTOP, KBOT, NSHFTS, NH, NV
  integer :: i, j, icase, ip
  character(len=32) :: tname
  logical :: wt, wz
  integer :: kacc
  ! Mutant-gate cases: NSHFTS up to 8 needs KDU = 16 and LDWH >= 16
  integer, parameter :: MAXW = 16
  double precision :: H2(MAXN,MAXN), Z2(MAXN,MAXN)
  double precision :: V2(3,MAXW), U2(MAXW,MAXW)
  double precision :: WV2(MAXN,MAXW), WH2(MAXW,MAXN)
  double precision :: tiny_sub
  integer :: ILOZ, IHIZ
  ! Vigilant-deflation cases: H(2,2), H(2,3), H(3,3), and H(3,2) / 2^-52
  double precision, parameter :: va(4) = [1.0d0, 0.0d0, 0.0d0, 1.0d0]
  double precision, parameter :: vb(4) = [0.5d0, 0.5d0, 1.0d0, 2.0d0]
  double precision, parameter :: vd(4) = [2.0d0, 0.5d0, 0.5d0, 0.5d0]
  double precision, parameter :: vh(4) = [3.0d0, 0.5d0, 0.5d0, 0.25d0]

  ! ============================================================
  ! Test 1: 6x6 Hessenberg, 2 shifts (NS=2), WANTT=true, WANTZ=true, KACC22=0
  ! ============================================================
  N = 6
  KTOP = 1
  KBOT = 6
  NSHFTS = 2

  ! Initialize H as upper Hessenberg
  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 4.0d0;  H(1,2) = 3.0d0;  H(1,3) = 2.0d0;  H(1,4) = 1.0d0;  H(1,5) = 0.5d0;  H(1,6) = 0.25d0
  H(2,1) = 1.0d0;  H(2,2) = 3.0d0;  H(2,3) = 2.5d0;  H(2,4) = 1.5d0;  H(2,5) = 0.8d0;  H(2,6) = 0.4d0
                    H(3,2) = 1.5d0;  H(3,3) = 2.0d0;  H(3,4) = 1.0d0;  H(3,5) = 0.7d0;  H(3,6) = 0.3d0
                                     H(4,3) = 0.8d0;  H(4,4) = 1.5d0;  H(4,5) = 0.6d0;  H(4,6) = 0.2d0
                                                       H(5,4) = 0.5d0;  H(5,5) = 1.0d0;  H(5,6) = 0.5d0
                                                                         H(6,5) = 0.3d0;  H(6,6) = 0.5d0

  SR(1) = 2.0d0;  SI(1) = 0.5d0
  SR(2) = 2.0d0;  SI(2) = -0.5d0

  ! Initialize Z as identity
  do j = 1, N
    do i = 1, N
      Z(i,j) = 0.0d0
    end do
    Z(j,j) = 1.0d0
  end do

  NH = N
  NV = N

  call DLAQR5(.TRUE., .TRUE., 0, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('6x6_2shifts_wantt_wantz')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, NSHFTS)
  call print_array('SI', SI, NSHFTS)
  call end_test()

  ! ============================================================
  ! Test 2: 8x8 Hessenberg, 4 shifts (NS=4), WANTT=true, WANTZ=true, KACC22=1
  ! ============================================================
  N = 8
  KTOP = 1
  KBOT = 8
  NSHFTS = 4

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 10.0d0; H(1,2) = 2.0d0;  H(1,3) = 1.0d0;  H(1,4) = 0.5d0
  H(1,5) = 0.3d0;  H(1,6) = 0.2d0;  H(1,7) = 0.1d0;  H(1,8) = 0.05d0
  H(2,1) = 3.0d0;  H(2,2) = 9.0d0;  H(2,3) = 2.0d0;  H(2,4) = 1.0d0
  H(2,5) = 0.4d0;  H(2,6) = 0.3d0;  H(2,7) = 0.2d0;  H(2,8) = 0.1d0
                    H(3,2) = 2.5d0;  H(3,3) = 8.0d0;  H(3,4) = 1.5d0
  H(3,5) = 0.5d0;  H(3,6) = 0.4d0;  H(3,7) = 0.3d0;  H(3,8) = 0.15d0
                                      H(4,3) = 2.0d0;  H(4,4) = 7.0d0
  H(4,5) = 1.0d0;  H(4,6) = 0.5d0;  H(4,7) = 0.4d0;  H(4,8) = 0.2d0
                                                         H(5,4) = 1.5d0
  H(5,5) = 6.0d0;  H(5,6) = 1.0d0;  H(5,7) = 0.5d0;  H(5,8) = 0.3d0
                                                         H(6,5) = 1.0d0
  H(6,6) = 5.0d0;  H(6,7) = 0.8d0;  H(6,8) = 0.4d0
                                                         H(7,6) = 0.8d0
  H(7,7) = 4.0d0;  H(7,8) = 0.6d0
                                                         H(8,7) = 0.5d0
  H(8,8) = 3.0d0

  SR(1) = 5.0d0;  SI(1) = 1.0d0
  SR(2) = 5.0d0;  SI(2) = -1.0d0
  SR(3) = 3.0d0;  SI(3) = 0.5d0
  SR(4) = 3.0d0;  SI(4) = -0.5d0

  do j = 1, N
    do i = 1, N
      Z(i,j) = 0.0d0
    end do
    Z(j,j) = 1.0d0
  end do

  NH = N
  NV = N

  call DLAQR5(.TRUE., .TRUE., 1, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('8x8_4shifts_kacc22_1')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, NSHFTS)
  call print_array('SI', SI, NSHFTS)
  call end_test()

  ! ============================================================
  ! Test 3: WANTT=false, WANTZ=false (minimal computation)
  ! ============================================================
  N = 6
  KTOP = 1
  KBOT = 6
  NSHFTS = 2

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 4.0d0;  H(1,2) = 3.0d0;  H(1,3) = 2.0d0;  H(1,4) = 1.0d0;  H(1,5) = 0.5d0;  H(1,6) = 0.25d0
  H(2,1) = 1.0d0;  H(2,2) = 3.0d0;  H(2,3) = 2.5d0;  H(2,4) = 1.5d0;  H(2,5) = 0.8d0;  H(2,6) = 0.4d0
                    H(3,2) = 1.5d0;  H(3,3) = 2.0d0;  H(3,4) = 1.0d0;  H(3,5) = 0.7d0;  H(3,6) = 0.3d0
                                     H(4,3) = 0.8d0;  H(4,4) = 1.5d0;  H(4,5) = 0.6d0;  H(4,6) = 0.2d0
                                                       H(5,4) = 0.5d0;  H(5,5) = 1.0d0;  H(5,6) = 0.5d0
                                                                         H(6,5) = 0.3d0;  H(6,6) = 0.5d0

  SR(1) = 2.0d0;  SI(1) = 0.5d0
  SR(2) = 2.0d0;  SI(2) = -0.5d0

  NH = N
  NV = N

  call DLAQR5(.FALSE., .FALSE., 0, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('6x6_no_wantt_no_wantz')
  call print_matrix('H', H, MAXN, N, N)
  call end_test()

  ! ============================================================
  ! Test 4: Edge case NSHFTS=0 (should be a no-op)
  ! ============================================================
  N = 4
  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 4.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.25d0
  H(2,1) = 2.0d0; H(2,2) = 3.0d0; H(2,3) = 1.0d0; H(2,4) = 0.5d0
                   H(3,2) = 1.5d0; H(3,3) = 2.0d0; H(3,4) = 0.8d0
                                    H(4,3) = 1.0d0; H(4,4) = 1.0d0

  NSHFTS = 0
  call DLAQR5(.TRUE., .TRUE., 0, N, 1, N, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('nshfts_0_noop')
  call print_matrix('H', H, MAXN, N, N)
  call end_test()

  ! ============================================================
  ! Test 5: Edge case KTOP >= KBOT (should be a no-op)
  ! ============================================================
  N = 4
  KTOP = 3
  KBOT = 3
  NSHFTS = 2

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 4.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.25d0
  H(2,1) = 2.0d0; H(2,2) = 3.0d0; H(2,3) = 1.0d0; H(2,4) = 0.5d0
                   H(3,2) = 1.5d0; H(3,3) = 2.0d0; H(3,4) = 0.8d0
                                    H(4,3) = 1.0d0; H(4,4) = 1.0d0

  SR(1) = 2.0d0;  SI(1) = 0.0d0
  SR(2) = 1.0d0;  SI(2) = 0.0d0

  call DLAQR5(.TRUE., .TRUE., 0, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('ktop_eq_kbot_noop')
  call print_matrix('H', H, MAXN, N, N)
  call end_test()

  ! ============================================================
  ! Test 6: 6x6, 4 shifts, KACC22=2, WANTT=true, WANTZ=true
  ! ============================================================
  N = 6
  KTOP = 1
  KBOT = 6
  NSHFTS = 4

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 6.0d0;  H(1,2) = 2.0d0;  H(1,3) = 1.5d0;  H(1,4) = 1.0d0;  H(1,5) = 0.5d0;  H(1,6) = 0.3d0
  H(2,1) = 2.0d0;  H(2,2) = 5.0d0;  H(2,3) = 2.0d0;  H(2,4) = 1.5d0;  H(2,5) = 0.8d0;  H(2,6) = 0.4d0
                    H(3,2) = 1.8d0;  H(3,3) = 4.0d0;  H(3,4) = 1.0d0;  H(3,5) = 0.6d0;  H(3,6) = 0.35d0
                                     H(4,3) = 1.2d0;  H(4,4) = 3.0d0;  H(4,5) = 0.9d0;  H(4,6) = 0.5d0
                                                       H(5,4) = 0.7d0;  H(5,5) = 2.0d0;  H(5,6) = 0.6d0
                                                                         H(6,5) = 0.4d0;  H(6,6) = 1.0d0

  SR(1) = 4.0d0;  SI(1) = 1.0d0
  SR(2) = 4.0d0;  SI(2) = -1.0d0
  SR(3) = 2.0d0;  SI(3) = 0.0d0
  SR(4) = 1.0d0;  SI(4) = 0.0d0

  do j = 1, N
    do i = 1, N
      Z(i,j) = 0.0d0
    end do
    Z(j,j) = 1.0d0
  end do

  NH = N
  NV = N

  call DLAQR5(.TRUE., .TRUE., 2, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('6x6_4shifts_kacc22_2')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, NSHFTS)
  call print_array('SI', SI, NSHFTS)
  call end_test()

  ! ============================================================
  ! Test 7: Partial sweep (KTOP=2, KBOT=5 on 6x6)
  ! ============================================================
  N = 6
  KTOP = 2
  KBOT = 5
  NSHFTS = 2

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 5.0d0;  H(1,2) = 1.0d0;  H(1,3) = 0.5d0;  H(1,4) = 0.3d0;  H(1,5) = 0.2d0;  H(1,6) = 0.1d0
  H(2,1) = 0.0d0;  H(2,2) = 4.0d0;  H(2,3) = 2.0d0;  H(2,4) = 1.0d0;  H(2,5) = 0.5d0;  H(2,6) = 0.3d0
                    H(3,2) = 1.5d0;  H(3,3) = 3.0d0;  H(3,4) = 1.5d0;  H(3,5) = 0.7d0;  H(3,6) = 0.4d0
                                     H(4,3) = 1.0d0;  H(4,4) = 2.0d0;  H(4,5) = 1.0d0;  H(4,6) = 0.5d0
                                                       H(5,4) = 0.8d0;  H(5,5) = 1.5d0;  H(5,6) = 0.6d0
                                                                         H(6,5) = 0.0d0;  H(6,6) = 1.0d0

  SR(1) = 3.0d0;  SI(1) = 0.0d0
  SR(2) = 2.0d0;  SI(2) = 0.0d0

  do j = 1, N
    do i = 1, N
      Z(i,j) = 0.0d0
    end do
    Z(j,j) = 1.0d0
  end do

  NH = N
  NV = N

  call DLAQR5(.TRUE., .TRUE., 0, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('6x6_partial_sweep')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call end_test()

  ! ============================================================
  ! Test 8: 8x8, 4 shifts, KACC22=0, WANTT=true, WANTZ=true
  ! ============================================================
  N = 8
  KTOP = 1
  KBOT = 8
  NSHFTS = 4

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 10.0d0; H(1,2) = 2.0d0;  H(1,3) = 1.0d0;  H(1,4) = 0.5d0
  H(1,5) = 0.3d0;  H(1,6) = 0.2d0;  H(1,7) = 0.1d0;  H(1,8) = 0.05d0
  H(2,1) = 3.0d0;  H(2,2) = 9.0d0;  H(2,3) = 2.0d0;  H(2,4) = 1.0d0
  H(2,5) = 0.4d0;  H(2,6) = 0.3d0;  H(2,7) = 0.2d0;  H(2,8) = 0.1d0
                    H(3,2) = 2.5d0;  H(3,3) = 8.0d0;  H(3,4) = 1.5d0
  H(3,5) = 0.5d0;  H(3,6) = 0.4d0;  H(3,7) = 0.3d0;  H(3,8) = 0.15d0
                                      H(4,3) = 2.0d0;  H(4,4) = 7.0d0
  H(4,5) = 1.0d0;  H(4,6) = 0.5d0;  H(4,7) = 0.4d0;  H(4,8) = 0.2d0
                                                         H(5,4) = 1.5d0
  H(5,5) = 6.0d0;  H(5,6) = 1.0d0;  H(5,7) = 0.5d0;  H(5,8) = 0.3d0
                                                         H(6,5) = 1.0d0
  H(6,6) = 5.0d0;  H(6,7) = 0.8d0;  H(6,8) = 0.4d0
                                                         H(7,6) = 0.8d0
  H(7,7) = 4.0d0;  H(7,8) = 0.6d0
                                                         H(8,7) = 0.5d0
  H(8,8) = 3.0d0

  SR(1) = 5.0d0;  SI(1) = 1.0d0
  SR(2) = 5.0d0;  SI(2) = -1.0d0
  SR(3) = 3.0d0;  SI(3) = 0.5d0
  SR(4) = 3.0d0;  SI(4) = -0.5d0

  do j = 1, N
    do i = 1, N
      Z(i,j) = 0.0d0
    end do
    Z(j,j) = 1.0d0
  end do

  NH = N
  NV = N

  call DLAQR5(.TRUE., .TRUE., 0, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('8x8_4shifts_kacc22_0')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call end_test()

  ! ============================================================
  ! Test 9: 4x4, 2 shifts, KACC22=1 (minimal accum test)
  ! ============================================================
  N = 4
  KTOP = 1
  KBOT = 4
  NSHFTS = 2

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 4.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.25d0
  H(2,1) = 2.0d0; H(2,2) = 3.0d0; H(2,3) = 1.0d0; H(2,4) = 0.5d0
                   H(3,2) = 1.5d0; H(3,3) = 2.0d0; H(3,4) = 0.8d0
                                    H(4,3) = 1.0d0; H(4,4) = 1.0d0

  SR(1) = 2.5d0;  SI(1) = 0.5d0
  SR(2) = 2.5d0;  SI(2) = -0.5d0

  do j = 1, N
    do i = 1, N
      Z(i,j) = 0.0d0
    end do
    Z(j,j) = 1.0d0
  end do

  NH = N
  NV = N

  call DLAQR5(.TRUE., .TRUE., 1, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('4x4_2shifts_kacc22_1')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call end_test()

  ! ============================================================
  ! Test 10: 6x6, 4 shifts with BMP22 trigger
  ! With NBMPS=2, BMP22 triggers when mbot < nbmps and
  ! krcol+2*(m22-1) == kbot-2. This happens when kbot-ktop is right.
  ! ============================================================
  N = 6
  KTOP = 1
  KBOT = 6
  NSHFTS = 4

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 5.0d0;  H(1,2) = 2.0d0;  H(1,3) = 1.0d0;  H(1,4) = 0.5d0;  H(1,5) = 0.3d0;  H(1,6) = 0.2d0
  H(2,1) = 1.5d0;  H(2,2) = 4.0d0;  H(2,3) = 1.5d0;  H(2,4) = 0.8d0;  H(2,5) = 0.4d0;  H(2,6) = 0.3d0
                    H(3,2) = 1.0d0;  H(3,3) = 3.0d0;  H(3,4) = 1.0d0;  H(3,5) = 0.5d0;  H(3,6) = 0.2d0
                                     H(4,3) = 0.8d0;  H(4,4) = 2.0d0;  H(4,5) = 0.6d0;  H(4,6) = 0.3d0
                                                       H(5,4) = 0.4d0;  H(5,5) = 1.5d0;  H(5,6) = 0.5d0
                                                                         H(6,5) = 0.3d0;  H(6,6) = 0.8d0

  SR(1) = 3.5d0;  SI(1) = 0.5d0
  SR(2) = 3.5d0;  SI(2) = -0.5d0
  SR(3) = 1.5d0;  SI(3) = 0.0d0
  SR(4) = 1.0d0;  SI(4) = 0.0d0

  do j = 1, N
    do i = 1, N
      Z(i,j) = 0.0d0
    end do
    Z(j,j) = 1.0d0
  end do

  NH = N
  NV = N

  call DLAQR5(.TRUE., .TRUE., 0, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('6x6_4shifts_bmp22')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call end_test()

  ! ============================================================
  ! Test 11: Unpaired shifts trigger shuffle
  ! SI(1) != -SI(2) to trigger shift shuffle
  ! ============================================================
  N = 6
  KTOP = 1
  KBOT = 6
  NSHFTS = 4

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 5.0d0;  H(1,2) = 2.0d0;  H(1,3) = 1.0d0;  H(1,4) = 0.5d0;  H(1,5) = 0.3d0;  H(1,6) = 0.2d0
  H(2,1) = 1.5d0;  H(2,2) = 4.0d0;  H(2,3) = 1.5d0;  H(2,4) = 0.8d0;  H(2,5) = 0.4d0;  H(2,6) = 0.3d0
                    H(3,2) = 1.0d0;  H(3,3) = 3.0d0;  H(3,4) = 1.0d0;  H(3,5) = 0.5d0;  H(3,6) = 0.2d0
                                     H(4,3) = 0.8d0;  H(4,4) = 2.0d0;  H(4,5) = 0.6d0;  H(4,6) = 0.3d0
                                                       H(5,4) = 0.4d0;  H(5,5) = 1.5d0;  H(5,6) = 0.5d0
                                                                         H(6,5) = 0.3d0;  H(6,6) = 0.8d0

  ! Shifts NOT properly paired: SI(1) != -SI(2) triggers shuffle
  SR(1) = 1.0d0;  SI(1) = 0.0d0
  SR(2) = 3.5d0;  SI(2) = 0.5d0
  SR(3) = 3.5d0;  SI(3) = -0.5d0
  SR(4) = 1.5d0;  SI(4) = 0.0d0

  do j = 1, N
    do i = 1, N
      Z(i,j) = 0.0d0
    end do
    Z(j,j) = 1.0d0
  end do

  NH = N
  NV = N

  call DLAQR5(.TRUE., .TRUE., 0, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('6x6_shuffle_shifts')
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, NSHFTS)
  call print_array('SI', SI, NSHFTS)
  call end_test()

  ! ============================================================
  ! Test 12: Odd number of shifts (5 -> reduced to 4)
  ! ============================================================
  N = 8
  KTOP = 1
  KBOT = 8
  NSHFTS = 5

  do j = 1, N
    do i = 1, N
      H(i,j) = 0.0d0
    end do
  end do
  H(1,1) = 10.0d0; H(1,2) = 2.0d0;  H(1,3) = 1.0d0;  H(1,4) = 0.5d0
  H(1,5) = 0.3d0;  H(1,6) = 0.2d0;  H(1,7) = 0.1d0;  H(1,8) = 0.05d0
  H(2,1) = 3.0d0;  H(2,2) = 9.0d0;  H(2,3) = 2.0d0;  H(2,4) = 1.0d0
  H(2,5) = 0.4d0;  H(2,6) = 0.3d0;  H(2,7) = 0.2d0;  H(2,8) = 0.1d0
                    H(3,2) = 2.5d0;  H(3,3) = 8.0d0;  H(3,4) = 1.5d0
  H(3,5) = 0.5d0;  H(3,6) = 0.4d0;  H(3,7) = 0.3d0;  H(3,8) = 0.15d0
                                      H(4,3) = 2.0d0;  H(4,4) = 7.0d0
  H(4,5) = 1.0d0;  H(4,6) = 0.5d0;  H(4,7) = 0.4d0;  H(4,8) = 0.2d0
                                                         H(5,4) = 1.5d0
  H(5,5) = 6.0d0;  H(5,6) = 1.0d0;  H(5,7) = 0.5d0;  H(5,8) = 0.3d0
                                                         H(6,5) = 1.0d0
  H(6,6) = 5.0d0;  H(6,7) = 0.8d0;  H(6,8) = 0.4d0
                                                         H(7,6) = 0.8d0
  H(7,7) = 4.0d0;  H(7,8) = 0.6d0
                                                         H(8,7) = 0.5d0
  H(8,8) = 3.0d0

  SR(1) = 5.0d0;  SI(1) = 1.0d0
  SR(2) = 5.0d0;  SI(2) = -1.0d0
  SR(3) = 3.0d0;  SI(3) = 0.5d0
  SR(4) = 3.0d0;  SI(4) = -0.5d0
  SR(5) = 2.0d0;  SI(5) = 0.0d0

  do j = 1, N
    do i = 1, N
      Z(i,j) = 0.0d0
    end do
    Z(j,j) = 1.0d0
  end do

  NH = N
  NV = N

  call DLAQR5(.TRUE., .TRUE., 0, N, KTOP, KBOT, NSHFTS, &
              SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
              NV, WV, MAXN, NH, WH, MAXN)

  call begin_test('8x8_5shifts_odd')
  call print_matrix('H', H, MAXN, N, N)
  call end_test()

  ! ============================================================
  ! Vigilant deflation (Ahues & Tisseur) tests. H(2,1) = 0 makes the
  ! initial reflector trivial (tau = 0), and the zero subdiagonals keep
  ! the bulge from being reintroduced, so the sweep leaves H unchanged
  ! except for the deflation decision on H(3,2). With N = 4 the decision
  ! is made at the 2-by-2 reflection at the bottom (K = KBOT-2); with
  ! N = 5 it is made in the chain of 3-by-3 reflections (K = 2).
  ! Entries are powers of two so the tests can hit their boundaries.
  ! ============================================================
  do icase = 1, 8
    if (icase <= 4) then
      N = 4
    else
      N = 5
    end if
    ip = mod(icase - 1, 4) + 1
    KTOP = 1
    KBOT = N
    NSHFTS = 2
    do j = 1, N
      do i = 1, N
        H(i,j) = 0.0d0
        Z(i,j) = 0.0d0
      end do
      Z(j,j) = 1.0d0
      do i = 1, j
        H(i,j) = 1.0d0 + 0.25d0 * dble(mod((i-1) + 2*(j-1), 5))
      end do
    end do
    H(2,2) = va(ip)
    H(2,3) = vb(ip)
    H(3,3) = vd(ip)
    H(3,2) = vh(ip) * 2.0d0**(-52)
    SR(1) = 1.5d0;  SI(1) = 0.5d0
    SR(2) = 1.5d0;  SI(2) = -0.5d0
    NH = N
    NV = N
    call DLAQR5(.TRUE., .TRUE., 0, N, KTOP, KBOT, NSHFTS, &
                SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
                NV, WV, MAXN, NH, WH, MAXN)
    if (N == 4) then
      write(tname, '(A,I0)') 'vigilant_bmp22_', ip
    else
      write(tname, '(A,I0)') 'vigilant_chain_', ip
    end if
    call begin_test(trim(tname))
    call print_matrix('H', H, MAXN, N, N)
    call print_matrix('Z', Z, MAXN, N, N)
    call end_test()
  end do

  ! ============================================================
  ! Shift-sensitive cases (ticket 0164). The initial reflector of a
  ! bulge comes from a pair of shifts, SR(2M-1:2M), SI(2M-1:2M).
  ! Distinct real shifts (and complex pairs) make the result depend
  ! on reading each shift of the pair.
  !   tt_*:       KBOT = KTOP+1, so the only reflector is the 2-by-2
  !               one at the bottom generated from the shifts
  !               (K = KTOP-1 in the BMP22 branch).
  !   collapse_*: H(2,1) = 0, so the first bulge is trivial and then
  !               collapses (H(4,1) = H(4,2) = 0, H(4,3) /= 0); it is
  !               reintroduced from the shifts with zero fill.
  ! H(i,j) = 0.5 + MOD(3i+7j, 11)/8 on and above the subdiagonal.
  ! ============================================================
  do icase = 1, 9
    SI(1:4) = 0.0d0
    wt = .TRUE.
    wz = .TRUE.
    kacc = 0
    select case (icase)
    case (1)
      tname = 'tt_real_ns2'
      N = 4; KTOP = 2; KBOT = 3; NSHFTS = 2
      SR(1) = 1.25d0; SR(2) = -0.75d0
    case (2)
      tname = 'tt_cplx_ns2'
      N = 4; KTOP = 2; KBOT = 3; NSHFTS = 2
      SR(1) = 1.25d0; SR(2) = 1.25d0; SI(1) = 0.5d0; SI(2) = -0.5d0
    case (3)
      tname = 'tt_real_ns4_kacc22_2'
      N = 4; KTOP = 2; KBOT = 3; NSHFTS = 4; kacc = 2
      SR(1) = 2.0d0; SR(2) = -1.0d0; SR(3) = 1.25d0; SR(4) = -0.75d0
    case (4)
      tname = 'tt_real_ns4_kacc22_1_nott'
      N = 4; KTOP = 2; KBOT = 3; NSHFTS = 4; kacc = 1
      wt = .FALSE.; wz = .FALSE.
      SR(1) = 2.0d0; SR(2) = -1.0d0; SR(3) = 1.25d0; SR(4) = -0.75d0
    case (5)
      tname = 'tt_real_ns2_ktop1'
      N = 3; KTOP = 1; KBOT = 2; NSHFTS = 2
      SR(1) = 1.25d0; SR(2) = -0.75d0
    case (6)
      tname = 'collapse_real_ns2'
      N = 6; KTOP = 1; KBOT = 6; NSHFTS = 2
      SR(1) = 1.25d0; SR(2) = -0.5d0
    case (7)
      tname = 'collapse_cplx_ns2'
      N = 6; KTOP = 1; KBOT = 6; NSHFTS = 2
      SR(1) = 1.0d0; SR(2) = 1.0d0; SI(1) = 0.5d0; SI(2) = -0.5d0
    case (8)
      tname = 'collapse_real_ns4_kacc22_1'
      N = 6; KTOP = 1; KBOT = 6; NSHFTS = 4; kacc = 1
      SR(1) = 2.0d0; SR(2) = -1.0d0; SR(3) = 1.25d0; SR(4) = -0.5d0
    case (9)
      tname = 'collapse_real_ns4_kacc22_2'
      N = 6; KTOP = 1; KBOT = 6; NSHFTS = 4; kacc = 2
      SR(1) = 2.0d0; SR(2) = -1.0d0; SR(3) = 1.25d0; SR(4) = -0.5d0
    end select
    do j = 1, N
      do i = 1, N
        H(i,j) = 0.0d0
        Z(i,j) = 0.0d0
      end do
      Z(j,j) = 1.0d0
      do i = 1, min(j+1, N)
        H(i,j) = 0.5d0 + 0.125d0 * dble(mod(3*i + 7*j, 11))
      end do
    end do
    if (KTOP > 1) H(KTOP,KTOP-1) = 0.0d0
    if (icase >= 6) H(2,1) = 0.0d0
    NH = N
    NV = N
    call DLAQR5(wt, wz, kacc, N, KTOP, KBOT, NSHFTS, &
                SR, SI, H, MAXN, 1, N, Z, MAXN, V, 3, U, MAXN, &
                NV, WV, MAXN, NH, WH, MAXN)
    call begin_test(trim(tname))
    call print_matrix('H', H, MAXN, N, N)
    call print_matrix('Z', Z, MAXN, N, N)
    call end_test()
  end do

  ! ============================================================
  ! Mutant-gate cases (ticket 0164). zerodiag_*: zero-diagonal
  ! weighted permutation-like Hessenberg matrices (entries 0, +-1, 2,
  ! tiny), mostly with zero shifts, so the reflectors are exact and
  ! TST1 = |H(K,K)|+|H(K+1,K+1)| is zero in the convergence tests:
  ! each neighbour that augments TST1 decides a deflation. Also the
  ! trash clear H(KTOP+2,KTOP) and partial ILOZ:IHIZ, small NH/NV.
  ! collapse_underflow: H(4,3) is the smallest subnormal, so the
  ! bulge collapses (destructive underflow) and the old reflector is
  ! kept (non-negligible fill). collapse_window: H(2,1) = 2^-19 and
  ! H(2,2) = 64 put the fill of the reintroduced bulge between
  ! ULP*(|H11|+|H12|+|H33|) and ULP*(|H11|+|H22|+|H33|).
  ! Inputs are printed (H0, Z0, SR0, SI0) along with the outputs.
  ! ============================================================
  tiny_sub = transfer(1_8, 0.0d0)
  do icase = 1, 8
    H2 = 0.0d0
    Z2 = 0.0d0
    SR(1:8) = 0.0d0
    SI(1:8) = 0.0d0
    select case (icase)
    case (1)
      write(tname, '(A,I0)') 'zerodiag_', 1
      N = 7; KTOP = 1; KBOT = 7; NSHFTS = 4; kacc = 2
      wt = .FALSE.; wz = .TRUE.
      ILOZ = 1; IHIZ = 7; NH = 2; NV = 7
      H2(2,1) = 1.1102230246251565d-16
      H2(1,2) = -1.0d0
      H2(3,2) = -1.0d0
      H2(2,3) = -1.0d0
      H2(4,3) = 1.0d0
      H2(5,4) = 1.1102230246251565d-16
      H2(1,5) = 1.1102230246251565d-16
      H2(2,5) = 1.1102230246251565d-16
      H2(6,5) = 1.1102230246251565d-16
      H2(2,6) = 1.0d0
      H2(3,6) = 1.0d0
      H2(7,6) = 1.1102230246251565d-16
      H2(1,7) = -1.0d0
      H2(2,7) = -1.0d0
      H2(5,7) = 1.0d0
      do i = 1, N
        Z2(i,i) = 1.0d0
      end do
    case (2)
      write(tname, '(A,I0)') 'zerodiag_', 2
      N = 4; KTOP = 1; KBOT = 4; NSHFTS = 4; kacc = 1
      wt = .FALSE.; wz = .TRUE.
      ILOZ = 1; IHIZ = 3; NH = 4; NV = 4
      H2(3,1) = -0.35565533342568917d0
      H2(4,1) = 0.1324004263767975d0
      H2(1,2) = 8.470329472543003d-22
      H2(3,2) = 1.0d0
      H2(1,3) = 8.470329472543003d-22
      H2(4,3) = -1.0d0
      H2(1,4) = -1.0d0
      H2(2,4) = 8.470329472543003d-22
      Z2(1,1) = 0.6535015158138711d0
      Z2(2,1) = 0.399976283730928d0
      Z2(3,1) = 0.40140066570667576d0
      Z2(4,1) = 0.3409885321003332d0
      Z2(1,2) = -0.005740989700770471d0
      Z2(2,2) = 0.5111860991507704d0
      Z2(3,2) = -0.4952315730020551d0
      Z2(4,2) = -0.35704744553987283d0
      Z2(1,3) = 0.10358281135725922d0
      Z2(2,3) = -0.08368951854467838d0
      Z2(3,3) = 1.4302618195909362d0
      Z2(4,3) = 0.4104018648669132d0
      Z2(1,4) = -0.37585718178928695d0
      Z2(2,4) = -0.0316543325463563d0
      Z2(3,4) = -0.014367106610148728d0
      Z2(4,4) = 0.5320392032303098d0
    case (3)
      write(tname, '(A,I0)') 'zerodiag_', 3
      N = 4; KTOP = 1; KBOT = 4; NSHFTS = 4; kacc = 0
      wt = .TRUE.; wz = .TRUE.
      ILOZ = 1; IHIZ = 4; NH = 4; NV = 2
      H2(2,1) = 1.0d0
      H2(3,1) = -0.26234162867178284d0
      H2(1,2) = 1.1102230246251565d-16
      H2(3,2) = 1.1102230246251565d-16
      H2(1,4) = 1.0d0
      H2(2,4) = 1.0d0
      do i = 1, N
        Z2(i,i) = 1.0d0
      end do
      SR(1) = 0.610336518665001d0
      SI(1) = 1.0d0
      SR(2) = 0.610336518665001d0
      SI(2) = -1.0d0
      SI(3) = 1.0d0
      SI(4) = -1.0d0
    case (4)
      write(tname, '(A,I0)') 'zerodiag_', 4
      N = 6; KTOP = 1; KBOT = 6; NSHFTS = 4; kacc = 2
      wt = .TRUE.; wz = .TRUE.
      ILOZ = 1; IHIZ = 5; NH = 6; NV = 6
      H2(2,1) = 1.0d-20
      H2(3,1) = -0.02337595053174346d0
      H2(5,1) = 0.16322211207040682d0
      H2(3,2) = 1.0d-20
      H2(4,2) = 0.06625983890437515d0
      H2(5,2) = 0.49321325355824697d0
      H2(4,3) = 1.0d-20
      H2(5,3) = -0.10914299153217255d0
      H2(6,3) = 0.29034467078295756d0
      H2(3,4) = 1.0d-20
      H2(5,4) = 1.0d0
      H2(6,5) = 1.0d-20
      H2(1,6) = 1.0d0
      H2(3,6) = -1.0d0
      H2(4,6) = 1.0d0
      H2(5,6) = 1.0d-20
      H2(6,6) = 1.0d0
      do i = 1, N
        Z2(i,i) = 1.0d0
      end do
      SI(1) = 0.6206918114892634d0
      SI(2) = -0.6206918114892634d0
      SI(3) = 0.5d0
      SI(4) = -0.5d0
    case (5)
      write(tname, '(A,I0)') 'zerodiag_', 5
      N = 5; KTOP = 1; KBOT = 5; NSHFTS = 4; kacc = 0
      wt = .TRUE.; wz = .TRUE.
      ILOZ = 2; IHIZ = 4; NH = 5; NV = 5
      H2(2,1) = 2.0d0
      H2(3,2) = 1.0d0
      H2(1,3) = -1.0d0
      H2(4,3) = 1.1102230246251565d-16
      H2(1,4) = 1.1102230246251565d-16
      H2(3,4) = 1.1102230246251565d-16
      H2(5,4) = 1.1102230246251565d-16
      do i = 1, N
        Z2(i,i) = 1.0d0
      end do
    case (6)
      write(tname, '(A,I0)') 'zerodiag_', 6
      N = 6; KTOP = 1; KBOT = 6; NSHFTS = 8; kacc = 2
      wt = .FALSE.; wz = .TRUE.
      ILOZ = 2; IHIZ = 6; NH = 2; NV = 6
      H2(2,1) = 1.0d0
      H2(3,2) = 1.0d0
      H2(4,3) = -1.0d0
      H2(2,4) = -1.0d0
      H2(5,4) = 2.0d0
      H2(3,5) = 1.0d-20
      H2(6,5) = 1.0d-20
      H2(3,6) = 1.0d0
      do i = 1, N
        Z2(i,i) = 1.0d0
      end do
    case (7)
      tname = 'collapse_underflow'
      N = 6; KTOP = 1; KBOT = 6; NSHFTS = 2; kacc = 0
      wt = .TRUE.; wz = .TRUE.
      ILOZ = 1; IHIZ = 6; NH = 6; NV = 6
      do j = 1, N
        do i = 1, min(j+1, N)
          H2(i,j) = 1.0d0 + 0.25d0 * dble(mod(3*(i-1) + 7*(j-1), 5))
        end do
        Z2(j,j) = 1.0d0
      end do
      H2(4,3) = tiny_sub
      SR(1) = 0.5d0; SI(1) = 0.25d0
      SR(2) = 0.5d0; SI(2) = -0.25d0
    case (8)
      tname = 'collapse_window'
      N = 6; KTOP = 1; KBOT = 6; NSHFTS = 2; kacc = 0
      wt = .TRUE.; wz = .TRUE.
      ILOZ = 1; IHIZ = 6; NH = 6; NV = 6
      do j = 1, N
        do i = 1, min(j+1, N)
          H2(i,j) = 1.0d0 + 0.25d0 * dble(mod(3*(i-1) + 7*(j-1), 5))
        end do
        Z2(j,j) = 1.0d0
      end do
      H2(4,3) = tiny_sub
      H2(2,1) = 2.0d0**(-19)
      H2(2,2) = 64.0d0
      SR(1) = 0.5d0; SI(1) = 0.25d0
      SR(2) = 0.5d0; SI(2) = -0.25d0
    end select
    call begin_test(trim(tname))
    call print_int('N', N)
    call print_int('ktop', KTOP)
    call print_int('kbot', KBOT)
    call print_int('nshfts', NSHFTS)
    call print_int('kacc22', kacc)
    call print_int('wantt', merge(1, 0, wt))
    call print_int('wantz', merge(1, 0, wz))
    call print_int('iloz', ILOZ)
    call print_int('ihiz', IHIZ)
    call print_int('nh', NH)
    call print_int('nv', NV)
    call print_matrix('H0', H2, MAXN, N, N)
    call print_matrix('Z0', Z2, MAXN, N, N)
    call print_array('SR0', SR, NSHFTS)
    call print_array('SI0', SI, NSHFTS)
    call DLAQR5(wt, wz, kacc, N, KTOP, KBOT, NSHFTS, &
                SR, SI, H2, MAXN, ILOZ, IHIZ, Z2, MAXN, V2, 3, U2, MAXW, &
                NV, WV2, MAXN, NH, WH2, MAXW)
    call print_matrix('H', H2, MAXN, N, N)
    call print_matrix('Z', Z2, MAXN, N, N)
    call print_array('SR', SR, NSHFTS)
    call print_array('SI', SI, NSHFTS)
    call end_test()
  end do


end program
