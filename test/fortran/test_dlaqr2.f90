program test_dlaqr2
  use test_utils
  implicit none

  integer, parameter :: MAXN = 30
  double precision :: H(MAXN, MAXN), Z(MAXN, MAXN), SR(MAXN), SI(MAXN)
  double precision :: V(MAXN, MAXN), T(MAXN, MAXN), WV(MAXN, MAXN)
  double precision :: WORK(2000)
  integer :: N, KTOP, KBOT, NW, NS, ND, ILOZ, IHIZ, NH, NV, LWORK
  logical :: WANTT, WANTZ
  integer :: i, j, icase
  character(len=32) :: tname
  double precision :: H0(MAXN, MAXN), SPK, SUBS
  integer(8) :: seed
  integer :: iwt, iwz, jw, kwtop
  integer, parameter :: KEEP(22) = (/ 1, 2, 3, 4, 7, 8, 10, 11, 13, 22, 28, 63, &
    64, 279, 416, 585, 2177, 2629, 3565, 4335, 4729, 5969 /)

  ! ---- Test 1: 6x6 upper Hessenberg, NW=3, expect deflation ----
  ! Zero every array first, so nothing printed comes from uninitialized
  ! memory (ticket 0121).
  H = 0.0d0
  Z = 0.0d0
  SR = 0.0d0
  SI = 0.0d0
  V = 0.0d0
  T = 0.0d0
  WV = 0.0d0
  WORK = 0.0d0

  N = 6
  KTOP = 1
  KBOT = 6
  NW = 3
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 6
  NH = 6
  NV = 6
  LWORK = 2000

  ! Build an upper Hessenberg matrix with known eigenvalues
  H = 0.0d0
  H(1,1) = 4.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.1d0; H(1,5) = 0.2d0; H(1,6) = 0.3d0
  H(2,1) = 1.0d0; H(2,2) = 3.0d0; H(2,3) = 0.8d0; H(2,4) = 0.2d0; H(2,5) = 0.1d0; H(2,6) = 0.4d0
  H(3,2) = 0.5d0; H(3,3) = 2.0d0; H(3,4) = 0.7d0; H(3,5) = 0.3d0; H(3,6) = 0.2d0
  H(4,3) = 0.3d0; H(4,4) = 1.5d0; H(4,5) = 0.9d0; H(4,6) = 0.1d0
  H(5,4) = 0.2d0; H(5,5) = 1.0d0; H(5,6) = 0.6d0
  H(6,5) = 0.1d0; H(6,6) = 0.5d0

  ! Initialize Z = I
  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('6x6 hessenberg NW=3')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 2: 4x4 upper Hessenberg, NW=2 ----
  SR = 0.0d0; SI = 0.0d0
  N = 4
  KTOP = 1
  KBOT = 4
  NW = 2
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 4
  NH = 4
  NV = 4
  LWORK = 2000

  H = 0.0d0
  H(1,1) = 5.0d0; H(1,2) = 2.0d0; H(1,3) = 0.3d0; H(1,4) = 0.1d0
  H(2,1) = 1.0d0; H(2,2) = 4.0d0; H(2,3) = 1.5d0; H(2,4) = 0.2d0
  H(3,2) = 0.8d0; H(3,3) = 3.0d0; H(3,4) = 1.0d0
  H(4,3) = 0.5d0; H(4,4) = 2.0d0

  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('4x4 hessenberg NW=2')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 3: NW=1 (1-by-1 deflation window) ----
  SR = 0.0d0; SI = 0.0d0
  N = 4
  KTOP = 1
  KBOT = 4
  NW = 1
  WANTT = .true.
  WANTZ = .false.
  ILOZ = 1
  IHIZ = 4
  NH = 4
  NV = 4
  LWORK = 2000

  H = 0.0d0
  H(1,1) = 5.0d0; H(1,2) = 2.0d0; H(1,3) = 0.3d0; H(1,4) = 0.1d0
  H(2,1) = 1.0d0; H(2,2) = 4.0d0; H(2,3) = 1.5d0; H(2,4) = 0.2d0
  H(3,2) = 0.8d0; H(3,3) = 3.0d0; H(3,4) = 1.0d0
  H(4,3) = 0.5d0; H(4,4) = 2.0d0

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('4x4 NW=1 no wantz')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 4: Edge case ktop > kbot ----
  N = 4
  KTOP = 3
  KBOT = 2
  NW = 2

  call DLAQR2(.true., .false., N, KTOP, KBOT, NW, H, MAXN, 1, N, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('edge case ktop > kbot')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call end_test()

  ! ---- Test 5: 8x8 Hessenberg NW=4, partial window ----
  SR = 0.0d0; SI = 0.0d0
  N = 8
  KTOP = 2
  KBOT = 7
  NW = 4
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 8
  NH = 8
  NV = 8
  LWORK = 2000

  H = 0.0d0
  ! Build a diagonally dominant Hessenberg
  do i = 1, N
    H(i,i) = dble(N + 1 - i) * 1.5d0
    if (i < N) H(i, i+1) = 0.5d0
    if (i < N) H(i+1, i) = 0.3d0
    if (i + 2 <= N) H(i, i+2) = 0.1d0
  end do

  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('8x8 hessenberg NW=4 partial')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 6: 6x6 with deflation (tiny subdiag) ----
  SR = 0.0d0; SI = 0.0d0
  N = 6
  KTOP = 1
  KBOT = 6
  NW = 3
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 6
  NH = 6
  NV = 6
  LWORK = 2000

  ! Build Hessenberg with a tiny subdiagonal entry near bottom
  H = 0.0d0
  H(1,1) = 10.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.1d0; H(1,5) = 0.2d0; H(1,6) = 0.3d0
  H(2,1) = 2.0d0;  H(2,2) = 8.0d0;  H(2,3) = 0.8d0; H(2,4) = 0.2d0; H(2,5) = 0.1d0; H(2,6) = 0.4d0
  H(3,2) = 1.5d0;  H(3,3) = 6.0d0;  H(3,4) = 0.7d0; H(3,5) = 0.3d0; H(3,6) = 0.2d0
  H(4,3) = 1.0d0;  H(4,4) = 4.0d0;  H(4,5) = 0.9d0; H(4,6) = 0.1d0
  H(5,4) = 1.0d-14; H(5,5) = 3.0d0; H(5,6) = 0.6d0
  H(6,5) = 1.0d-15; H(6,6) = 1.0d0

  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('6x6 with deflation')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 7: 6x6 with NW=6 (full window) ----
  SR = 0.0d0; SI = 0.0d0
  N = 6
  KTOP = 1
  KBOT = 6
  NW = 6
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 6
  NH = 6
  NV = 6
  LWORK = 2000

  H = 0.0d0
  H(1,1) = 10.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.1d0; H(1,5) = 0.2d0; H(1,6) = 0.3d0
  H(2,1) = 2.0d0;  H(2,2) = 8.0d0;  H(2,3) = 0.8d0; H(2,4) = 0.2d0; H(2,5) = 0.1d0; H(2,6) = 0.4d0
  H(3,2) = 1.5d0;  H(3,3) = 6.0d0;  H(3,4) = 0.7d0; H(3,5) = 0.3d0; H(3,6) = 0.2d0
  H(4,3) = 1.0d0;  H(4,4) = 4.0d0;  H(4,5) = 0.9d0; H(4,6) = 0.1d0
  H(5,4) = 1.0d-14; H(5,5) = 3.0d0; H(5,6) = 0.6d0
  H(6,5) = 1.0d-15; H(6,6) = 1.0d0

  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('6x6 full window')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 8: 10x10 NW=5, WANTT=T, WANTZ=T ----
  SR = 0.0d0; SI = 0.0d0
  N = 10
  KTOP = 1
  KBOT = 10
  NW = 5
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 10
  NH = 10
  NV = 10
  LWORK = 2000

  H = 0.0d0
  do i = 1, N
    H(i,i) = dble(N + 1 - i) * 2.0d0
    if (i < N) then
      H(i+1, i) = 0.8d0
      H(i, i+1) = 0.6d0
    end if
    if (i + 2 <= N) H(i, i+2) = 0.15d0
  end do

  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('10x10 NW=5')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 9: 10x10 NW=8 (large window, partial deflation likely) ----
  SR = 0.0d0; SI = 0.0d0
  N = 10
  KTOP = 1
  KBOT = 10
  NW = 8
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 10
  NH = 10
  NV = 10
  LWORK = 2000

  H = 0.0d0
  ! Matrix with closer eigenvalues - harder to deflate
  do i = 1, N
    H(i,i) = dble(i) * 0.5d0 + 2.0d0
    if (i < N) then
      H(i+1, i) = 1.5d0
      H(i, i+1) = 0.8d0
    end if
    if (i + 2 <= N) H(i, i+2) = 0.3d0
  end do

  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('10x10 NW=8 large window')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 10: 6x6 WANTT=F, no Z update ----
  SR = 0.0d0; SI = 0.0d0
  N = 6
  KTOP = 1
  KBOT = 6
  NW = 4
  WANTT = .false.
  WANTZ = .false.
  ILOZ = 1
  IHIZ = 6
  NH = 6
  NV = 6
  LWORK = 2000

  H = 0.0d0
  H(1,1) = 4.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.1d0; H(1,5) = 0.2d0; H(1,6) = 0.3d0
  H(2,1) = 1.0d0; H(2,2) = 3.0d0; H(2,3) = 0.8d0; H(2,4) = 0.2d0; H(2,5) = 0.1d0; H(2,6) = 0.4d0
  H(3,2) = 0.5d0; H(3,3) = 2.0d0; H(3,4) = 0.7d0; H(3,5) = 0.3d0; H(3,6) = 0.2d0
  H(4,3) = 0.3d0; H(4,4) = 1.5d0; H(4,5) = 0.9d0; H(4,6) = 0.1d0
  H(5,4) = 0.2d0; H(5,5) = 1.0d0; H(5,6) = 0.6d0
  H(6,5) = 0.1d0; H(6,6) = 0.5d0

  Z = 0.0d0

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('6x6 NW=4 no wantt no wantz')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 11: 8x8 with nearly deflated entries in window ----
  SR = 0.0d0; SI = 0.0d0
  N = 8
  KTOP = 1
  KBOT = 8
  NW = 6
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 8
  NH = 8
  NV = 8
  LWORK = 2000

  ! Hessenberg with very small subdiag entries near bottom (triggers deflation)
  H = 0.0d0
  do i = 1, N
    H(i,i) = dble(i) * 3.0d0
    if (i < N) then
      H(i, i+1) = 1.0d0
    end if
    if (i > 1 .and. i <= 5) then
      H(i, i-1) = 0.8d0
    end if
  end do
  ! Tiny subdiag entries near bottom to force deflation
  H(6, 5) = 1.0d-15
  H(7, 6) = 1.0d-14
  H(8, 7) = 1.0d-13

  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('8x8 NW=6 nearly deflated')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Test 12: NW=2 with complex eigenvalue pair ----
  SR = 0.0d0; SI = 0.0d0
  N = 6
  KTOP = 1
  KBOT = 6
  NW = 2
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 6
  NH = 6
  NV = 6
  LWORK = 2000

  ! Matrix where the bottom 2x2 block has complex eigenvalues
  H = 0.0d0
  H(1,1) = 10.0d0; H(1,2) = 1.0d0; H(1,3) = 0.5d0; H(1,4) = 0.2d0; H(1,5) = 0.1d0; H(1,6) = 0.05d0
  H(2,1) = 0.5d0;  H(2,2) = 8.0d0;  H(2,3) = 1.0d0; H(2,4) = 0.3d0; H(2,5) = 0.2d0; H(2,6) = 0.1d0
  H(3,2) = 0.3d0;  H(3,3) = 6.0d0;  H(3,4) = 0.8d0; H(3,5) = 0.3d0; H(3,6) = 0.15d0
  H(4,3) = 0.2d0;  H(4,4) = 4.0d0;  H(4,5) = 1.0d0; H(4,6) = 0.2d0
  ! Create a 2x2 block at bottom with complex eigenvalues: trace=2, det=5
  H(5,4) = 0.1d0;  H(5,5) = 1.0d0;  H(5,6) = 4.0d0
  H(6,5) = -1.0d0; H(6,6) = 1.0d0

  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('6x6 NW=2 complex pair')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()


  ! ---- Test: a deflated eigenvalue whose Schur vector is not decoupled ----
  ! The window H(3:5,3:5) has one eigenvalue near 1E10 and two O(1) ones, with
  ! eigenvectors that mix all three rows. With the spike S = H(3,2) = 1E-8 only
  ! the huge eigenvalue deflates (|S*V(1,k)| <= ULP*|T(k,k)|), so the
  ! reflection of the spike (DLARF1F on all JW rows of V) changes V(JW,1:NS).
  SR = 0.0d0; SI = 0.0d0
  N = 5
  KTOP = 1
  KBOT = 5
  NW = 3
  WANTT = .true.
  WANTZ = .true.
  ILOZ = 1
  IHIZ = 5
  NH = 5
  NV = 5
  LWORK = 2000

  H = 0.0d0
  H(1,1) = 1.0d0; H(1,2) = 2.0d0; H(1,3) = 3.0d0; H(1,4) = 4.0d0; H(1,5) = 5.0d0
  H(2,1) = 0.5d0; H(2,2) = 1.5d0; H(2,3) = 4.0d0; H(2,4) = 5.0d0; H(2,5) = 6.0d0
  H(3,2) = 1.0d-8; H(3,3) = 3333333335.0d0; H(3,4) = 4714045207.0d0; H(3,5) = 0.5d0
  H(4,3) = 4714045207.0d0; H(4,4) = 6666666667.0d0; H(4,5) = 0.7d0
  H(5,4) = 1.0d0; H(5,5) = 3.0d0

  Z = 0.0d0
  do i = 1, N
    Z(i,i) = 1.0d0
  end do

  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)

  call begin_test('5x5 NW=3 huge deflated eigenvalue, mixed Schur vectors')
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Deflation tests at their boundaries (|spike| = ULP*FOO exactly) ----
  ! N = 4, KTOP = 1, KBOT = 4. Case 1: NW = 1, |H(4,3)| = ULP*|H(4,4)|.
  ! Case 2: NW = 2, the window H(3:4,3:4) is upper triangular, so its
  ! Schur vectors are the identity and the last test is
  ! |H(3,2)| = ULP*|H(3,3)|. Case 3: NW = 2, the window is a standardized
  ! 2-by-2 block (equal diagonal, off-diagonals of opposite sign), so its
  ! Schur vectors are the identity and |H(3,2)| = ULP*FOO with
  ! FOO = |T(2,2)| + SQRT(|T(2,1)|)*SQRT(|T(1,2)|) = 4.
  do icase = 1, 3
    SR = 0.0d0; SI = 0.0d0
    N = 4
    KTOP = 1
    KBOT = 4
    WANTT = .true.
    WANTZ = .true.
    ILOZ = 1
    IHIZ = 4
    NH = 4
    NV = 4
    LWORK = 2000
    H = 0.0d0
    H(1,1) = 5.0d0; H(1,2) = 2.0d0; H(1,3) = 0.5d0; H(1,4) = 0.25d0
    H(2,1) = 1.0d0; H(2,2) = 4.0d0; H(2,3) = 1.5d0; H(2,4) = 0.75d0
    if (icase == 1) then
      NW = 1
      H(3,2) = 0.5d0; H(3,3) = 3.0d0; H(3,4) = 1.0d0
      H(4,3) = 2.0d0**(-52); H(4,4) = 1.0d0
    else if (icase == 2) then
      NW = 2
      H(3,2) = 2.0d0**(-52); H(3,3) = 1.0d0; H(3,4) = 1.0d0
      H(4,3) = 0.0d0; H(4,4) = 2.0d0
    else
      NW = 2
      H(3,2) = 2.0d0**(-50); H(3,3) = 2.0d0; H(3,4) = -4.0d0
      H(4,3) = 1.0d0; H(4,4) = 2.0d0
    end if
    Z = 0.0d0
    do i = 1, N
      Z(i,i) = 1.0d0
    end do
    call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
                Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)
    write(tname, '(A,I0)') 'deflation_boundary_', icase
    call begin_test(trim(tname))
    call print_int('ns', NS)
    call print_int('nd', ND)
    call print_matrix('H', H, MAXN, N, N)
    call print_matrix('Z', Z, MAXN, N, N)
    call print_array('SR', SR, N)
    call print_array('SI', SI, N)
    call end_test()
  end do

  ! ---- Sorting past a purely imaginary pair whose standardized diagonal is
  ! exactly zero: H(2:12,2:12) is skew-symmetric tridiagonal (eigenvalues
  ! +-i*w and 0), row 1 random, spike H(2,1) = -1.48E-14. Some eigenvalues
  ! deflate; among the rest a 2-by-2 block with T(k,k) = 0 exactly and
  ! T(k+1,k) /= 0 is compared in the bubble sort (EVK = SQRT|T(k+1,k)| *
  ! SQRT|T(k,k+1)|). Same conventions as the battery below.
  N = 12
  H0 = 0.0d0
  H0(1,1) = -0.24621486663818359d0
  H0(2,1) = -1.4805316925048829d-14
  H0(1,2) = -0.88086605072021484d0
  H0(3,2) = 0.66395090222358699d0
  H0(1,3) = 0.22731119394302368d0
  H0(2,3) = -0.66395090222358699d0
  H0(4,3) = 0.97794039249420162d0
  H0(1,4) = -0.12471032142639160d0
  H0(3,4) = -0.97794039249420162d0
  H0(5,4) = 0.22378714084625245d0
  H0(1,5) = -0.90286183357238770d0
  H0(4,5) = -0.22378714084625245d0
  H0(6,5) = -0.70130522251129146d0
  H0(1,6) = 0.52422887086868286d0
  H0(5,6) = 0.70130522251129146d0
  H0(7,6) = -0.98715288639068599d0
  H0(1,7) = 0.87273931503295898d0
  H0(6,7) = 0.98715288639068599d0
  H0(8,7) = -0.88445837497711177d0
  H0(1,8) = -0.95026063919067383d0
  H0(7,8) = 0.88445837497711177d0
  H0(9,8) = 1.0981167078018188d0
  H0(1,9) = -0.070341534912586212d0
  H0(8,9) = -1.0981167078018188d0
  H0(10,9) = 0.42335493564605714d0
  H0(1,10) = -0.13272714614868164d0
  H0(9,10) = -0.42335493564605714d0
  H0(11,10) = -0.27758045196533204d0
  H0(1,11) = 0.79959821701049805d0
  H0(10,11) = 0.27758045196533204d0
  H0(12,11) = 0.75489003658294673d0
  H0(1,12) = 0.34591436386108398d0
  H0(11,12) = -0.75489003658294673d0
  KTOP = 1; KBOT = 12; NW = 11; WANTT = .true.; WANTZ = .true.
  ILOZ = 1; IHIZ = 12; NH = 12; NV = 12; iwt = 1; iwz = 1
  H = H0
  do j = 1, N
    do i = 1, N
      Z(i, j) = 1.0d0 / dble(i + j)
    end do
  end do
  SR = 0.0d0; SI = 0.0d0
  T = 7.0d0; V = 7.0d0; WV = 7.0d0; WORK = 0.0d0
  LWORK = 2000
  call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
              Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)
  call begin_test('battery_skew_pair')
  call print_int('N', N)
  call print_int('ktop', KTOP)
  call print_int('kbot', KBOT)
  call print_int('nw', NW)
  call print_int('wantt', iwt)
  call print_int('wantz', iwz)
  call print_int('iloz', ILOZ)
  call print_int('ihiz', IHIZ)
  call print_int('nh', NH)
  call print_int('nv', NV)
  call print_matrix('H0', H0, MAXN, N, N)
  call print_int('ns', NS)
  call print_int('nd', ND)
  call print_matrix('H', H, MAXN, N, N)
  call print_matrix('Z', Z, MAXN, N, N)
  call print_array('SR', SR, N)
  call print_array('SI', SI, N)
  call end_test()

  ! ---- Battery: random windows driving every path of DLAQR2 ----
  ! Deterministic LCG. Each case picks N, KTOP, KBOT, NW, WANTT, WANTZ,
  ! ILOZ, IHIZ, NH, NV; a random Hessenberg H whose subdiagonal inside the
  ! window is scaled by SUBS (graded Schur vectors give partial deflation),
  ! and a spike H(KWTOP,KWTOP-1) scaled by SPK (0 down to exactly zero).
  ! Z(i,j) = 1/(i+j); T, V and WV start as 7.0 everywhere (workspace
  ! contents are arbitrary on entry). The input H0 is printed. Only the
  ! cases in KEEP are run and printed (chosen from the first 6000 to cover
  ! sorting over 2-by-2 blocks, boundary deflation of complex pairs, the
  ! NH/NV slab chunks and every WANTT/WANTZ and deflation combination).
  ! 585, 2177 and 4335 have small graded window subdiagonals: there the JS
  ! dnrm2's reordered sum (one ulp, ticket 0133) grows to 1e-7 in H and Z
  ! through DGEHRD (ticket 0169); the JS tests them bit for bit in the exact
  ! mode (battery_dnrm2.json).
  seed = 20261209_8
  do icase = 1, KEEP(size(KEEP))
    N = 3 + int(lcg01() * 9.0d0)
    KTOP = 1 + int(lcg01() * dble(N / 3))
    KBOT = N - int(lcg01() * dble(N / 3))
    NW = 2 + int(lcg01() * dble(KBOT - KTOP + 1))
    if (lcg01() < 0.1d0) NW = 1
    iwt = int(lcg01() * 2.0d0)
    iwz = int(lcg01() * 2.0d0)
    WANTT = (iwt == 1)
    WANTZ = (iwz == 1)
    ILOZ = 1 + int(lcg01() * dble(KTOP))
    IHIZ = KBOT + int(lcg01() * dble(N - KBOT + 1))
    NH = 1 + int(lcg01() * dble(N))
    NV = 1 + int(lcg01() * dble(N))
    select case (int(lcg01() * 4.0d0))
    case (0)
      SUBS = 1.0d0
    case (1)
      SUBS = 1.0d-2
    case (2)
      SUBS = 1.0d-4
    case default
      SUBS = 1.0d-1
    end select
    select case (int(lcg01() * 8.0d0))
    case (0)
      SPK = 1.0d0
    case (1)
      SPK = 1.0d-3
    case (2)
      SPK = 1.0d-6
    case (3)
      SPK = 1.0d-8
    case (4)
      SPK = 1.0d-10
    case (5)
      SPK = 1.0d-13
    case (6)
      SPK = 1.0d-17
    case default
      SPK = 0.0d0
    end select
    jw = min(NW, KBOT - KTOP + 1)
    kwtop = KBOT - jw + 1
    H0 = 0.0d0
    do j = 1, N
      do i = 1, min(j + 1, N)
        H0(i, j) = 2.0d0 * lcg01() - 1.0d0
      end do
    end do
    do j = 1, N - 1
      if (j + 1 > kwtop .and. j + 1 <= KBOT) H0(j + 1, j) = SUBS * H0(j + 1, j)
    end do
    if (kwtop > 1) H0(kwtop, kwtop - 1) = SPK * H0(kwtop, kwtop - 1)
    if (KTOP > 1) H0(KTOP, KTOP - 1) = 0.0d0
    if (.not. any(KEEP == icase)) cycle
    H = H0
    do j = 1, N
      do i = 1, N
        Z(i, j) = 1.0d0 / dble(i + j)
      end do
    end do
    SR = 0.0d0; SI = 0.0d0
    T = 7.0d0; V = 7.0d0; WV = 7.0d0; WORK = 0.0d0
    LWORK = 2000
    call DLAQR2(WANTT, WANTZ, N, KTOP, KBOT, NW, H, MAXN, ILOZ, IHIZ, &
                Z, MAXN, NS, ND, SR, SI, V, MAXN, NH, T, MAXN, NV, WV, MAXN, WORK, LWORK)
    write(tname, '(A,I0)') 'battery_', icase
    call begin_test(trim(tname))
    call print_int('N', N)
    call print_int('ktop', KTOP)
    call print_int('kbot', KBOT)
    call print_int('nw', NW)
    call print_int('wantt', iwt)
    call print_int('wantz', iwz)
    call print_int('iloz', ILOZ)
    call print_int('ihiz', IHIZ)
    call print_int('nh', NH)
    call print_int('nv', NV)
    call print_matrix('H0', H0, MAXN, N, N)
    call print_int('ns', NS)
    call print_int('nd', ND)
    call print_matrix('H', H, MAXN, N, N)
    call print_matrix('Z', Z, MAXN, N, N)
    call print_array('SR', SR, N)
    call print_array('SI', SI, N)
    call end_test()
  end do

contains

  double precision function lcg01()
    seed = mod(seed * 1103515245_8 + 12345_8, 2147483648_8)
    lcg01 = dble(seed) / 2147483648.0d0
  end function lcg01

end program
