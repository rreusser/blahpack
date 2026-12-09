program test_zlaqr2
  use test_utils
  implicit none

  integer, parameter :: NMAX = 10
  integer, parameter :: NWMAX = 5
  complex*16 :: H(NMAX, NMAX), Z(NMAX, NMAX)
  complex*16 :: SH(NMAX), V(NWMAX, NWMAX), T(NWMAX, NWMAX)
  complex*16 :: WV(NMAX, NWMAX), WORK(NMAX*NMAX)
  double precision :: SH_r(2*NMAX), V_r(2*NWMAX*NWMAX), T_r(2*NWMAX*NWMAX)
  equivalence (SH, SH_r)
  equivalence (V, V_r)
  equivalence (T, T_r)
  complex*16 :: Hpk(NMAX*NMAX), Zpk(NMAX*NMAX)
  double precision :: Hpk_r(2*NMAX*NMAX), Zpk_r(2*NMAX*NMAX)
  equivalence (Hpk, Hpk_r)
  equivalence (Zpk, Zpk_r)
  integer :: n, ktop, kbot, nw, ns, nd
  integer :: iloz, ihiz, ldh, ldz, ldv, ldt, ldwv, nh, nv, lwork
  integer :: i, j, icase
  character(len=32) :: tname

  ldh = NMAX
  ldz = NMAX
  ldv = NWMAX
  ldt = NWMAX
  ldwv = NMAX

  ! ==================================================================
  ! Test 1: 8x8 with NW=3 deflation window, WANTT=true, WANTZ=true
  ! ==================================================================
  n = 8
  ktop = 1
  kbot = 8
  nw = 3
  iloz = 1
  ihiz = 8
  nh = nw
  nv = n
  lwork = n * n

  H = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  SH = (0.0d0, 0.0d0)
  V = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  WV = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0)

  ! Diagonally dominant upper Hessenberg 8x8
  H(1,1) = (8.0d0, 0.5d0)
  H(1,2) = (1.0d0, -0.5d0)
  H(1,3) = (0.5d0, 0.0d0)
  H(1,4) = (0.25d0, 0.1d0)
  H(2,1) = (1.0d0, 0.0d0)
  H(2,2) = (7.0d0, -0.5d0)
  H(2,3) = (1.0d0, 0.5d0)
  H(2,4) = (0.5d0, 0.0d0)
  H(2,5) = (0.25d0, 0.0d0)
  H(3,2) = (0.8d0, 0.1d0)
  H(3,3) = (6.0d0, 1.0d0)
  H(3,4) = (1.0d0, -0.3d0)
  H(3,5) = (0.5d0, 0.0d0)
  H(3,6) = (0.2d0, 0.0d0)
  H(4,3) = (0.7d0, -0.2d0)
  H(4,4) = (5.0d0, -1.0d0)
  H(4,5) = (1.0d0, 0.5d0)
  H(4,6) = (0.4d0, 0.0d0)
  H(4,7) = (0.1d0, 0.0d0)
  H(5,4) = (0.6d0, 0.1d0)
  H(5,5) = (4.0d0, 0.0d0)
  H(5,6) = (1.0d0, -0.5d0)
  H(5,7) = (0.3d0, 0.0d0)
  H(5,8) = (0.1d0, 0.0d0)
  H(6,5) = (0.5d0, -0.1d0)
  H(6,6) = (3.0d0, 0.5d0)
  H(6,7) = (1.0d0, 0.5d0)
  H(6,8) = (0.2d0, 0.0d0)
  H(7,6) = (0.4d0, 0.05d0)
  H(7,7) = (2.0d0, -0.5d0)
  H(7,8) = (1.0d0, -0.5d0)
  H(8,7) = (0.3d0, -0.1d0)
  H(8,8) = (1.0d0, 1.0d0)

  do i = 1, n
    Z(i,i) = (1.0d0, 0.0d0)
  end do

  call ZLAQR2(.TRUE., .TRUE., n, ktop, kbot, nw, H, ldh, iloz, ihiz, &
               Z, ldz, ns, nd, SH, V, ldv, nh, T, ldt, nv, WV, ldwv, &
               WORK, lwork)

  call begin_test('8x8_nw3')
  call print_int('n', n)
  call print_int('ns', ns)
  call print_int('nd', nd)
  do j = 1, n
    do i = 1, n
      Hpk((j-1)*n + i) = H(i,j)
      Zpk((j-1)*n + i) = Z(i,j)
    end do
  end do
  call print_array('H', Hpk_r, 2*n*n)
  call print_array('Z', Zpk_r, 2*n*n)
  call print_array('SH', SH_r, 2*n)
  call end_test()

  ! ==================================================================
  ! Test 2: 8x8 with NW=4 deflation window
  ! ==================================================================
  n = 8
  ktop = 1
  kbot = 8
  nw = 4
  iloz = 1
  ihiz = 8
  nh = nw
  nv = n
  lwork = n * n

  H = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  SH = (0.0d0, 0.0d0)
  V = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  WV = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0)

  ! Same matrix but with larger deflation window
  H(1,1) = (8.0d0, 0.5d0)
  H(1,2) = (1.0d0, -0.5d0)
  H(1,3) = (0.5d0, 0.0d0)
  H(1,4) = (0.25d0, 0.1d0)
  H(2,1) = (1.0d0, 0.0d0)
  H(2,2) = (7.0d0, -0.5d0)
  H(2,3) = (1.0d0, 0.5d0)
  H(2,4) = (0.5d0, 0.0d0)
  H(2,5) = (0.25d0, 0.0d0)
  H(3,2) = (0.8d0, 0.1d0)
  H(3,3) = (6.0d0, 1.0d0)
  H(3,4) = (1.0d0, -0.3d0)
  H(3,5) = (0.5d0, 0.0d0)
  H(3,6) = (0.2d0, 0.0d0)
  H(4,3) = (0.7d0, -0.2d0)
  H(4,4) = (5.0d0, -1.0d0)
  H(4,5) = (1.0d0, 0.5d0)
  H(4,6) = (0.4d0, 0.0d0)
  H(4,7) = (0.1d0, 0.0d0)
  H(5,4) = (0.6d0, 0.1d0)
  H(5,5) = (4.0d0, 0.0d0)
  H(5,6) = (1.0d0, -0.5d0)
  H(5,7) = (0.3d0, 0.0d0)
  H(5,8) = (0.1d0, 0.0d0)
  H(6,5) = (0.5d0, -0.1d0)
  H(6,6) = (3.0d0, 0.5d0)
  H(6,7) = (1.0d0, 0.5d0)
  H(6,8) = (0.2d0, 0.0d0)
  H(7,6) = (0.4d0, 0.05d0)
  H(7,7) = (2.0d0, -0.5d0)
  H(7,8) = (1.0d0, -0.5d0)
  H(8,7) = (0.3d0, -0.1d0)
  H(8,8) = (1.0d0, 1.0d0)

  do i = 1, n
    Z(i,i) = (1.0d0, 0.0d0)
  end do

  call ZLAQR2(.TRUE., .TRUE., n, ktop, kbot, nw, H, ldh, iloz, ihiz, &
               Z, ldz, ns, nd, SH, V, ldv, nh, T, ldt, nv, WV, ldwv, &
               WORK, lwork)

  call begin_test('8x8_nw4')
  call print_int('n', n)
  call print_int('ns', ns)
  call print_int('nd', nd)
  do j = 1, n
    do i = 1, n
      Hpk((j-1)*n + i) = H(i,j)
      Zpk((j-1)*n + i) = Z(i,j)
    end do
  end do
  call print_array('H', Hpk_r, 2*n*n)
  call print_array('Z', Zpk_r, 2*n*n)
  call print_array('SH', SH_r, 2*n)
  call end_test()

  ! ==================================================================
  ! Test 3: No deflation (WANTT=false, WANTZ=false)
  ! ==================================================================
  n = 8
  ktop = 1
  kbot = 8
  nw = 3
  iloz = 1
  ihiz = 8
  nh = nw
  nv = n
  lwork = n * n

  H = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  SH = (0.0d0, 0.0d0)
  V = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  WV = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0)

  H(1,1) = (8.0d0, 0.5d0)
  H(1,2) = (1.0d0, -0.5d0)
  H(1,3) = (0.5d0, 0.0d0)
  H(1,4) = (0.25d0, 0.1d0)
  H(2,1) = (1.0d0, 0.0d0)
  H(2,2) = (7.0d0, -0.5d0)
  H(2,3) = (1.0d0, 0.5d0)
  H(2,4) = (0.5d0, 0.0d0)
  H(2,5) = (0.25d0, 0.0d0)
  H(3,2) = (0.8d0, 0.1d0)
  H(3,3) = (6.0d0, 1.0d0)
  H(3,4) = (1.0d0, -0.3d0)
  H(3,5) = (0.5d0, 0.0d0)
  H(3,6) = (0.2d0, 0.0d0)
  H(4,3) = (0.7d0, -0.2d0)
  H(4,4) = (5.0d0, -1.0d0)
  H(4,5) = (1.0d0, 0.5d0)
  H(4,6) = (0.4d0, 0.0d0)
  H(4,7) = (0.1d0, 0.0d0)
  H(5,4) = (0.6d0, 0.1d0)
  H(5,5) = (4.0d0, 0.0d0)
  H(5,6) = (1.0d0, -0.5d0)
  H(5,7) = (0.3d0, 0.0d0)
  H(5,8) = (0.1d0, 0.0d0)
  H(6,5) = (0.5d0, -0.1d0)
  H(6,6) = (3.0d0, 0.5d0)
  H(6,7) = (1.0d0, 0.5d0)
  H(6,8) = (0.2d0, 0.0d0)
  H(7,6) = (0.4d0, 0.05d0)
  H(7,7) = (2.0d0, -0.5d0)
  H(7,8) = (1.0d0, -0.5d0)
  H(8,7) = (0.3d0, -0.1d0)
  H(8,8) = (1.0d0, 1.0d0)

  call ZLAQR2(.FALSE., .FALSE., n, ktop, kbot, nw, H, ldh, iloz, ihiz, &
               Z, ldz, ns, nd, SH, V, ldv, nh, T, ldt, nv, WV, ldwv, &
               WORK, lwork)

  call begin_test('8x8_nw3_no_schur')
  call print_int('n', n)
  call print_int('ns', ns)
  call print_int('nd', nd)
  call print_array('SH', SH_r, 2*n)
  call end_test()

  ! ==================================================================
  ! Test: 5x5, NW=3, a huge deflated eigenvalue whose Schur vector mixes
  ! all rows. The window H(3:5,3:5) has one eigenvalue near 1E10 and two
  ! O(1) ones; with the spike S = H(3,2) = 1E-8 only the huge one deflates,
  ! so the spike reflection changes every row of V and T(1:NS,1:JW).
  ! ==================================================================
  n = 5
  ktop = 1
  kbot = 5
  nw = 3
  iloz = 1
  ihiz = 5
  nh = nw
  nv = n
  lwork = n * n

  H = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  SH = (0.0d0, 0.0d0)
  V = (0.0d0, 0.0d0)
  T = (0.0d0, 0.0d0)
  WV = (0.0d0, 0.0d0)
  WORK = (0.0d0, 0.0d0)

  H(1,1) = (1.0d0, 0.0d0)
  H(1,2) = (2.0d0, 1.0d0)
  H(1,3) = (3.0d0, 0.0d0)
  H(1,4) = (4.0d0, 0.0d0)
  H(1,5) = (5.0d0, 0.0d0)
  H(2,1) = (0.5d0, 0.0d0)
  H(2,2) = (1.5d0, 0.0d0)
  H(2,3) = (4.0d0, 0.0d0)
  H(2,4) = (5.0d0, 0.0d0)
  H(2,5) = (6.0d0, 0.0d0)
  H(3,2) = (1.0d-8, 0.0d0)
  H(3,3) = (3333333335.0d0, 0.0d0)
  H(3,4) = (4714045207.0d0, 0.0d0)
  H(3,5) = (0.5d0, 0.25d0)
  H(4,3) = (4714045207.0d0, 0.0d0)
  H(4,4) = (6666666667.0d0, 0.0d0)
  H(4,5) = (0.7d0, 0.0d0)
  H(5,4) = (1.0d0, 0.0d0)
  H(5,5) = (3.0d0, 1.0d0)

  do i = 1, n
    Z(i,i) = (1.0d0, 0.0d0)
  end do

  call ZLAQR2(.TRUE., .TRUE., n, ktop, kbot, nw, H, ldh, iloz, ihiz, &
               Z, ldz, ns, nd, SH, V, ldv, nh, T, ldt, nv, WV, ldwv, &
               WORK, lwork)

  call begin_test('5x5_nw3_huge_deflated_mixed')
  call print_int('n', n)
  call print_int('ns', ns)
  call print_int('nd', nd)
  do j = 1, n
    do i = 1, n
      Hpk((j-1)*n + i) = H(i,j)
      Zpk((j-1)*n + i) = Z(i,j)
    end do
  end do
  call print_array('H', Hpk_r, 2*n*n)
  call print_array('Z', Zpk_r, 2*n*n)
  call print_array('SH', SH_r, 2*n)
  call end_test()

  ! ==================================================================
  ! Deflation tests at their boundaries (spike = ULP*FOO exactly):
  ! N = 4, KTOP = 1, KBOT = 4. Case 1: NW = 1, CABS1(H(4,3)) =
  ! ULP*CABS1(H(4,4)). Case 2: NW = 2, the window H(3:4,3:4) is upper
  ! triangular (identity Schur vectors) and CABS1(H(3,2)) =
  ! ULP*CABS1(H(3,3)). The reference deflates both.
  ! ==================================================================
  do icase = 1, 2
    n = 4
    ktop = 1
    kbot = 4
    nw = icase
    iloz = 1
    ihiz = 4
    nh = nw
    nv = n
    lwork = n * n
    H = (0.0d0, 0.0d0)
    Z = (0.0d0, 0.0d0)
    SH = (0.0d0, 0.0d0)
    V = (0.0d0, 0.0d0)
    T = (0.0d0, 0.0d0)
    WV = (0.0d0, 0.0d0)
    WORK = (0.0d0, 0.0d0)
    H(1,1) = (5.0d0, 0.0d0)
    H(1,2) = (2.0d0, 1.0d0)
    H(1,3) = (0.5d0, 0.0d0)
    H(1,4) = (0.25d0, 0.0d0)
    H(2,1) = (1.0d0, 0.0d0)
    H(2,2) = (4.0d0, 0.0d0)
    H(2,3) = (1.5d0, 0.0d0)
    H(2,4) = (0.75d0, -0.25d0)
    H(3,4) = (1.0d0, 0.0d0)
    if (icase == 1) then
      H(3,2) = (0.5d0, 0.0d0)
      H(3,3) = (3.0d0, 0.0d0)
      H(4,3) = dcmplx(2.0d0**(-52), 0.0d0)
      H(4,4) = (1.0d0, 0.0d0)
    else
      H(3,2) = dcmplx(2.0d0**(-53), 2.0d0**(-53))
      H(3,3) = (0.5d0, 0.5d0)
      H(4,3) = (0.0d0, 0.0d0)
      H(4,4) = (2.0d0, 1.0d0)
    end if
    do i = 1, n
      Z(i,i) = (1.0d0, 0.0d0)
    end do
    call ZLAQR2(.TRUE., .TRUE., n, ktop, kbot, nw, H, ldh, iloz, ihiz, &
                 Z, ldz, ns, nd, SH, V, ldv, nh, T, ldt, nv, WV, ldwv, &
                 WORK, lwork)
    write(tname, '(A,I0)') 'deflation_boundary_', icase
    call begin_test(trim(tname))
    call print_int('n', n)
    call print_int('ns', ns)
    call print_int('nd', nd)
    do j = 1, n
      do i = 1, n
        Hpk((j-1)*n + i) = H(i,j)
        Zpk((j-1)*n + i) = Z(i,j)
      end do
    end do
    call print_array('H', Hpk_r, 2*n*n)
    call print_array('Z', Zpk_r, 2*n*n)
    call print_array('SH', SH_r, 2*n)
    call end_test()
  end do

end program
