program test_zlaqr5
  use test_utils
  implicit none

  integer, parameter :: NMAX = 10
  integer, parameter :: NSMAX = 6
  complex*16 :: H(NMAX, NMAX), Z(NMAX, NMAX), S(NSMAX)
  complex*16 :: V(3, NSMAX/2), U(2*NSMAX+1, 2*NSMAX+1)
  complex*16 :: WV(NMAX, 2*NSMAX+1), WH(2*NSMAX+1, NMAX)
  double precision :: S_r(2*NSMAX)
  equivalence (S, S_r)
  ! Packed output arrays (n*n) for printing without LDH padding
  complex*16 :: Hpk(NMAX*NMAX), Zpk(NMAX*NMAX)
  double precision :: Hpk_r(2*NMAX*NMAX), Zpk_r(2*NMAX*NMAX)
  equivalence (Hpk, Hpk_r)
  equivalence (Zpk, Zpk_r)
  integer :: n, ktop, kbot, nshfts, kacc22
  integer :: iloz, ihiz, ldh, ldz, ldv, ldu, ldwv, ldwh, nh, nv
  integer :: i, j, icase, ip
  character(len=32) :: tname
  logical :: wt, wz
  double precision :: tiny_sub, negz

  ldh = NMAX
  ldz = NMAX
  ldv = 3
  ldu = 2*NSMAX+1
  ldwv = NMAX
  ldwh = 2*NSMAX+1

  ! ==================================================================
  ! Test 1: 6x6 with 2 shifts, WANTT=true, WANTZ=true
  ! ==================================================================
  n = 6
  ktop = 1
  kbot = 6
  nshfts = 2
  kacc22 = 0
  iloz = 1
  ihiz = 6
  nh = n
  nv = n

  H = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  S = (0.0d0, 0.0d0)
  V = (0.0d0, 0.0d0)
  U = (0.0d0, 0.0d0)
  WV = (0.0d0, 0.0d0)
  WH = (0.0d0, 0.0d0)

  ! Upper Hessenberg matrix
  H(1,1) = (5.0d0, 1.0d0)
  H(1,2) = (2.0d0, -0.5d0)
  H(1,3) = (1.0d0, 0.0d0)
  H(1,4) = (0.5d0, 0.2d0)
  H(1,5) = (0.25d0, 0.0d0)
  H(1,6) = (0.1d0, -0.1d0)
  H(2,1) = (1.0d0, 0.0d0)
  H(2,2) = (4.0d0, -1.0d0)
  H(2,3) = (1.5d0, 0.5d0)
  H(2,4) = (0.5d0, 0.0d0)
  H(2,5) = (0.3d0, 0.1d0)
  H(2,6) = (0.15d0, 0.0d0)
  H(3,2) = (0.8d0, 0.2d0)
  H(3,3) = (3.0d0, 0.5d0)
  H(3,4) = (1.0d0, -0.5d0)
  H(3,5) = (0.5d0, 0.0d0)
  H(3,6) = (0.25d0, 0.1d0)
  H(4,3) = (0.6d0, -0.1d0)
  H(4,4) = (2.5d0, -0.5d0)
  H(4,5) = (1.0d0, 0.5d0)
  H(4,6) = (0.5d0, 0.0d0)
  H(5,4) = (0.4d0, 0.15d0)
  H(5,5) = (2.0d0, 0.0d0)
  H(5,6) = (1.0d0, -0.5d0)
  H(6,5) = (0.3d0, -0.1d0)
  H(6,6) = (1.5d0, 1.0d0)

  ! Initialize Z to identity
  do i = 1, n
    Z(i,i) = (1.0d0, 0.0d0)
  end do

  ! Shifts
  S(1) = (3.0d0, 1.0d0)
  S(2) = (2.0d0, -0.5d0)

  call ZLAQR5(.TRUE., .TRUE., kacc22, n, ktop, kbot, nshfts, S, &
               H, ldh, iloz, ihiz, Z, ldz, V, ldv, U, ldu, nv, &
               WV, ldwv, nh, WH, ldwh)

  ! Pack n*n result from LDH-strided storage into contiguous array
  do j = 1, n
    do i = 1, n
      Hpk((j-1)*n + i) = H(i,j)
      Zpk((j-1)*n + i) = Z(i,j)
    end do
  end do
  call begin_test('6x6_2shifts')
  call print_int('n', n)
  call print_array('H', Hpk_r, 2*n*n)
  call print_array('Z', Zpk_r, 2*n*n)
  call print_array('S', S_r, 2*nshfts)
  call end_test()

  ! ==================================================================
  ! Test 2: 8x8 with 4 shifts
  ! ==================================================================
  n = 8
  ktop = 1
  kbot = 8
  nshfts = 4
  kacc22 = 0
  iloz = 1
  ihiz = 8
  nh = n
  nv = n

  H = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  S = (0.0d0, 0.0d0)
  V = (0.0d0, 0.0d0)
  U = (0.0d0, 0.0d0)
  WV = (0.0d0, 0.0d0)
  WH = (0.0d0, 0.0d0)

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

  ! 4 shifts
  S(1) = (4.5d0, 0.5d0)
  S(2) = (3.5d0, -0.5d0)
  S(3) = (2.5d0, 1.0d0)
  S(4) = (1.5d0, -1.0d0)

  call ZLAQR5(.TRUE., .TRUE., kacc22, n, ktop, kbot, nshfts, S, &
               H, ldh, iloz, ihiz, Z, ldz, V, ldv, U, ldu, nv, &
               WV, ldwv, nh, WH, ldwh)

  do j = 1, n
    do i = 1, n
      Hpk((j-1)*n + i) = H(i,j)
      Zpk((j-1)*n + i) = Z(i,j)
    end do
  end do
  call begin_test('8x8_4shifts')
  call print_int('n', n)
  call print_array('H', Hpk_r, 2*n*n)
  call print_array('Z', Zpk_r, 2*n*n)
  call end_test()

  ! ==================================================================
  ! Test 3: 6x6, partial sweep (ktop=2, kbot=5)
  ! ==================================================================
  n = 6
  ktop = 2
  kbot = 5
  nshfts = 2
  kacc22 = 0
  iloz = 1
  ihiz = 6
  nh = n
  nv = n

  H = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  S = (0.0d0, 0.0d0)
  V = (0.0d0, 0.0d0)
  U = (0.0d0, 0.0d0)
  WV = (0.0d0, 0.0d0)
  WH = (0.0d0, 0.0d0)

  ! Already-converged eigenvalue at (1,1) and (6,6)
  H(1,1) = (10.0d0, 0.0d0)
  H(1,2) = (1.0d0, 0.5d0)
  H(1,3) = (0.5d0, 0.0d0)
  ! Active Hessenberg block rows 2-5
  H(2,2) = (5.0d0, 1.0d0)
  H(2,3) = (2.0d0, -0.5d0)
  H(2,4) = (1.0d0, 0.0d0)
  H(2,5) = (0.5d0, 0.2d0)
  H(3,2) = (1.0d0, 0.0d0)
  H(3,3) = (4.0d0, -1.0d0)
  H(3,4) = (1.5d0, 0.5d0)
  H(3,5) = (0.5d0, 0.0d0)
  H(4,3) = (0.8d0, 0.2d0)
  H(4,4) = (3.0d0, 0.5d0)
  H(4,5) = (1.0d0, -0.5d0)
  H(5,4) = (0.6d0, -0.1d0)
  H(5,5) = (2.0d0, 0.0d0)
  H(5,6) = (0.5d0, 0.5d0)
  H(6,6) = (-1.0d0, 2.0d0)

  do i = 1, n
    Z(i,i) = (1.0d0, 0.0d0)
  end do

  S(1) = (3.0d0, 0.5d0)
  S(2) = (2.5d0, -0.5d0)

  call ZLAQR5(.TRUE., .TRUE., kacc22, n, ktop, kbot, nshfts, S, &
               H, ldh, iloz, ihiz, Z, ldz, V, ldv, U, ldu, nv, &
               WV, ldwv, nh, WH, ldwh)

  do j = 1, n
    do i = 1, n
      Hpk((j-1)*n + i) = H(i,j)
      Zpk((j-1)*n + i) = Z(i,j)
    end do
  end do
  call begin_test('6x6_partial_sweep')
  call print_int('n', n)
  call print_array('H', Hpk_r, 2*n*n)
  call print_array('Z', Zpk_r, 2*n*n)
  call end_test()

  ! ==================================================================
  ! Test 4: 10x10 with 6 shifts, KACC22=0
  ! ==================================================================
  n = 10
  ktop = 1
  kbot = 10
  nshfts = 6
  kacc22 = 0
  iloz = 1
  ihiz = 10
  nh = n
  nv = n

  H = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  S = (0.0d0, 0.0d0)
  V = (0.0d0, 0.0d0)
  U = (0.0d0, 0.0d0)
  WV = (0.0d0, 0.0d0)
  WH = (0.0d0, 0.0d0)

  ! Diagonally dominant upper Hessenberg 10x10
  do i = 1, n
    H(i,i) = dcmplx(dble(n-i+1)*3.0d0, dble(i)*0.1d0)
    if (i < n) then
      H(i+1,i) = dcmplx(0.5d0, 0.1d0 * (-1)**i)
    end if
    do j = i+1, min(i+2, n)
      H(i,j) = dcmplx(0.3d0/dble(j-i), 0.05d0 * (-1)**j)
    end do
  end do

  do i = 1, n
    Z(i,i) = (1.0d0, 0.0d0)
  end do

  ! 6 shifts
  S(1) = (5.0d0, 0.3d0)
  S(2) = (4.0d0, -0.2d0)
  S(3) = (3.0d0, 0.5d0)
  S(4) = (2.0d0, -0.4d0)
  S(5) = (1.5d0, 0.1d0)
  S(6) = (1.0d0, -0.3d0)

  call ZLAQR5(.TRUE., .TRUE., kacc22, n, ktop, kbot, nshfts, S, &
               H, ldh, iloz, ihiz, Z, ldz, V, ldv, U, ldu, nv, &
               WV, ldwv, nh, WH, ldwh)

  do j = 1, n
    do i = 1, n
      Hpk((j-1)*n + i) = H(i,j)
      Zpk((j-1)*n + i) = Z(i,j)
    end do
  end do
  call begin_test('10x10_6shifts')
  call print_int('n', n)
  call print_array('H', Hpk_r, 2*n*n)
  call print_array('Z', Zpk_r, 2*n*n)
  call end_test()

  ! ==================================================================
  ! Test 5: 8x8 with no Z (wantz=false)
  ! ==================================================================
  n = 8
  ktop = 1
  kbot = 8
  nshfts = 4
  kacc22 = 0
  iloz = 1
  ihiz = 8
  nh = n
  nv = n

  H = (0.0d0, 0.0d0)
  Z = (0.0d0, 0.0d0)
  S = (0.0d0, 0.0d0)
  V = (0.0d0, 0.0d0)
  U = (0.0d0, 0.0d0)
  WV = (0.0d0, 0.0d0)
  WH = (0.0d0, 0.0d0)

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

  S(1) = (4.5d0, 0.5d0)
  S(2) = (3.5d0, -0.5d0)
  S(3) = (2.5d0, 1.0d0)
  S(4) = (1.5d0, -1.0d0)

  call ZLAQR5(.TRUE., .FALSE., kacc22, n, ktop, kbot, nshfts, S, &
               H, ldh, iloz, ihiz, Z, ldz, V, ldv, U, ldu, nv, &
               WV, ldwv, nh, WH, ldwh)

  do j = 1, n
    do i = 1, n
      Hpk((j-1)*n + i) = H(i,j)
    end do
  end do
  call begin_test('8x8_4shifts_no_z')
  call print_int('n', n)
  call print_array('H', Hpk_r, 2*n*n)
  call end_test()

  ! ==================================================================
  ! Vigilant deflation (Ahues & Tisseur) tests. H(2,1) = 0 and the zero
  ! subdiagonals keep every reflector trivial (apart from a phase on
  ! row/column 1), so the sweep leaves H(3,2) in place until its
  ! deflation decision: at the 2-by-2 reflection at the bottom for N = 4,
  ! in the chain of 3-by-3 reflections (K = 2) for N = 5. Case 1 has
  ! CABS1(H(3,2)) = ULP*TST1 and H21*(H12/SCL) = ULP*TST2 exactly; in
  ! case 2 H(3,3) is smaller than H(3,2) and H(2,3), H(3,2) <= ULP.
  ! ==================================================================
  do icase = 1, 4
    if (icase <= 2) then
      n = 4
    else
      n = 5
    end if
    ip = mod(icase - 1, 2) + 1
    ktop = 1
    kbot = n
    nshfts = 2
    kacc22 = 0
    iloz = 1
    ihiz = n
    nh = n
    nv = n
    H = (0.0d0, 0.0d0)
    Z = (0.0d0, 0.0d0)
    S = (0.0d0, 0.0d0)
    V = (0.0d0, 0.0d0)
    U = (0.0d0, 0.0d0)
    WV = (0.0d0, 0.0d0)
    WH = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, j
        H(i,j) = dcmplx(1.0d0 + 0.25d0 * dble(mod((i-1) + 2*(j-1), 5)), &
                        0.25d0 * dble(mod(2*(i-1) + (j-1), 3)))
      end do
      Z(j,j) = (1.0d0, 0.0d0)
    end do
    if (ip == 1) then
      H(2,2) = (1.0d0, 0.0d0)
      H(2,3) = (0.5d0, 0.0d0)
      H(3,3) = (0.5d0, 0.5d0)
      H(3,2) = dcmplx(2.0d0 * 2.0d0**(-52), 0.0d0)
    else
      H(2,2) = (1.0d0, 0.0d0)
      H(2,3) = dcmplx(2.0d0**(-53), 0.0d0)
      H(3,3) = dcmplx(2.0d0**(-60), 0.0d0)
      H(3,2) = dcmplx(2.0d0**(-53), 0.0d0)
    end if
    S(1) = (1.5d0, 0.5d0)
    S(2) = (1.5d0, -0.5d0)
    call ZLAQR5(.TRUE., .TRUE., kacc22, n, ktop, kbot, nshfts, S, &
                 H, ldh, iloz, ihiz, Z, ldz, V, ldv, U, ldu, nv, &
                 WV, ldwv, nh, WH, ldwh)
    do j = 1, n
      do i = 1, n
        Hpk((j-1)*n + i) = H(i,j)
        Zpk((j-1)*n + i) = Z(i,j)
      end do
    end do
    if (n == 4) then
      write(tname, '(A,I0)') 'vigilant_bmp22_', ip
    else
      write(tname, '(A,I0)') 'vigilant_chain_', ip
    end if
    call begin_test(trim(tname))
    call print_int('n', n)
    call print_array('H', Hpk_r, 2*n*n)
    call print_array('Z', Zpk_r, 2*n*n)
    call end_test()
  end do

  ! ============================================================
  ! Mutant-gate cases (ticket 0164); inputs are printed (H0, Z0, S0)
  ! along with the outputs. Entries are 0, +-1, 2, dyadic or tiny
  ! (1e-300, 2^-60, the smallest subnormal), mostly with zero shifts.
  ! gate_cover_*: the trash clear H(KTOP+2,KTOP), the bottom 2-by-2
  ! deflation test and the replaced (recomputed) bulge.
  ! collapse_keep / collapse_replace: a collapsed bulge whose fresh
  ! reflector is rejected / accepted; either way H(K+3,K) ends +0.
  ! bmp22_negzero: H(3,2) = (2^-51, -0) deflates at the bottom 2-by-2
  ! reflection and is set to (+0, +0).
  ! ============================================================
  tiny_sub = transfer(1_8, 0.0d0)
  negz = sign(0.0d0, -1.0d0)
  do icase = 1, 7
    H = (0.0d0, 0.0d0)
    Z = (0.0d0, 0.0d0)
    S = (0.0d0, 0.0d0)
    V = (0.0d0, 0.0d0)
    U = (0.0d0, 0.0d0)
    WV = (0.0d0, 0.0d0)
    WH = (0.0d0, 0.0d0)
    select case (icase)
    case (1)
      tname = 'gate_cover_1'
      n = 4; ktop = 1; kbot = 4; nshfts = 4; kacc22 = 1
      wt = .TRUE.; wz = .TRUE.
      iloz = 2; ihiz = 4; nh = 1; nv = 4
      H(2,1) = dcmplx(2.5d-1, 0.0d0)
      H(3,1) = dcmplx(6.25d-1, 1.25d-1)
      H(1,2) = dcmplx(5d-1, 1d0)
      H(3,2) = dcmplx(-1d-300, 0.0d0)
      H(1,3) = dcmplx(5d-1, -2d0)
      H(4,3) = dcmplx(0.0d0, -tiny_sub)
      H(2,4) = dcmplx(0.0d0, -8.75d-1)
      H(3,4) = dcmplx(-1.1102230246251565d-16, -5d-1)
      Z(1,1) = dcmplx(1d0, 0.0d0)
      Z(2,2) = dcmplx(1d0, 0.0d0)
      Z(3,3) = dcmplx(1d0, 0.0d0)
      Z(4,4) = dcmplx(1d0, 0.0d0)
      S(1) = dcmplx(0.0d0, 5d-1)
      S(2) = dcmplx(0.0d0, -1.25d-1)
      S(3) = dcmplx(0.0d0, 5d-1)
    case (2)
      tname = 'gate_cover_2'
      n = 5; ktop = 1; kbot = 5; nshfts = 2; kacc22 = 0
      wt = .FALSE.; wz = .TRUE.
      iloz = 1; ihiz = 5; nh = 5; nv = 2
      H(3,2) = dcmplx(-1d0, 2d0)
      H(3,3) = dcmplx(1d0, 0.0d0)
      H(4,3) = dcmplx(-8.673617379884035d-19, 0.0d0)
      H(1,4) = dcmplx(-2d0, 5d-1)
      H(2,4) = dcmplx(0.0d0, -1d-300)
      H(5,4) = dcmplx(-tiny_sub, 0.0d0)
      H(1,5) = dcmplx(tiny_sub, 0.0d0)
      H(3,5) = dcmplx(1.1102230246251565d-16, 2d0)
      H(4,5) = dcmplx(2d0, 0.0d0)
      H(5,5) = dcmplx(-7.5d-1, 0.0d0)
      Z(1,1) = dcmplx(1d0, 0.0d0)
      Z(2,2) = dcmplx(1d0, 0.0d0)
      Z(3,3) = dcmplx(1d0, 0.0d0)
      Z(4,4) = dcmplx(1d0, 0.0d0)
      Z(5,5) = dcmplx(1d0, 0.0d0)
      S(1) = dcmplx(-2d0, 0.0d0)
    case (3)
      tname = 'collapse_keep'
      n = 4; ktop = 1; kbot = 4; nshfts = 2; kacc22 = 0
      wt = .TRUE.; wz = .TRUE.
      iloz = 1; ihiz = 4; nh = 1; nv = 2
      H(2,1) = dcmplx(1.25d-1, 5d-1)
      H(1,2) = dcmplx(2d0, -5d-1)
      H(3,2) = dcmplx(-tiny_sub, 0.0d0)
      H(2,3) = dcmplx(-1d-20, 0.0d0)
      H(4,3) = dcmplx(-2d0, 0.0d0)
      H(1,4) = dcmplx(-6.25d-1, 0.0d0)
      H(2,4) = dcmplx(3.75d-1, 0.0d0)
      H(3,4) = dcmplx(-2d0, 0.0d0)
      Z(1,1) = dcmplx(1d0, 0.0d0)
      Z(2,2) = dcmplx(1d0, 0.0d0)
      Z(3,3) = dcmplx(1d0, 0.0d0)
      Z(4,4) = dcmplx(1d0, 0.0d0)
    case (4)
      tname = 'collapse_replace'
      n = 4; ktop = 1; kbot = 4; nshfts = 2; kacc22 = 0
      wt = .FALSE.; wz = .TRUE.
      iloz = 1; ihiz = 3; nh = 1; nv = 2
      H(3,1) = dcmplx(5d-1, -1d0)
      H(1,3) = dcmplx(-8.673617379884035d-19, 0.0d0)
      H(4,3) = dcmplx(5d-1, 0.0d0)
      Z(1,1) = dcmplx(1d0, 0.0d0)
      Z(2,2) = dcmplx(1d0, 0.0d0)
      Z(3,3) = dcmplx(1d0, 0.0d0)
      Z(4,4) = dcmplx(1d0, 0.0d0)
      S(1) = dcmplx(8.75d-1, -3.75d-1)
    case (5)
      tname = 'bmp22_negzero'
      n = 4; ktop = 1; kbot = 4; nshfts = 2; kacc22 = 0
      wt = .TRUE.; wz = .TRUE.
      iloz = 1; ihiz = 4; nh = 4; nv = 4
      H(1,1) = dcmplx(1d0, 0.0d0)
      H(1,2) = dcmplx(1.5d0, 2.5d-1)
      H(2,2) = dcmplx(1d0, 0.0d0)
      H(3,2) = dcmplx(4.440892098500626d-16, negz)
      H(1,3) = dcmplx(2d0, 5d-1)
      H(2,3) = dcmplx(5d-1, 0.0d0)
      H(3,3) = dcmplx(5d-1, 5d-1)
      H(1,4) = dcmplx(1.25d0, 0.0d0)
      H(2,4) = dcmplx(1.5d0, 5d-1)
      H(3,4) = dcmplx(1.75d0, 2.5d-1)
      H(4,4) = dcmplx(2d0, 0.0d0)
      Z(1,1) = dcmplx(1d0, 0.0d0)
      Z(2,2) = dcmplx(1d0, 0.0d0)
      Z(3,3) = dcmplx(1d0, 0.0d0)
      Z(4,4) = dcmplx(1d0, 0.0d0)
      S(1) = dcmplx(1.5d0, 5d-1)
      S(2) = dcmplx(1.5d0, -5d-1)
    case (6)
      ! bump_2x2_top: a 2-by-2 active block (KBOT = KTOP+1) with 4 shifts:
      ! the bulge is introduced as the bottom 2-by-2 reflection (BMP22 at
      ! K = KTOP-1) from ZLAQR1 on shifts S(2*M22-1), S(2*M22).
      tname = 'bump_2x2_top'
      n = 4; ktop = 2; kbot = 3; nshfts = 4; kacc22 = 0
      wt = .TRUE.; wz = .TRUE.
      iloz = 1; ihiz = 4; nh = 4; nv = 4
      H(1,1) = dcmplx(1d0, 5d-1); H(1,2) = dcmplx(5d-1, -2.5d-1)
      H(1,3) = dcmplx(2.5d-1, 0.0d0); H(1,4) = dcmplx(-5d-1, 1.25d-1)
      H(2,1) = dcmplx(7.5d-1, 0.0d0); H(2,2) = dcmplx(2d0, 2.5d-1)
      H(2,3) = dcmplx(1d0, -5d-1); H(2,4) = dcmplx(3.75d-1, 2.5d-1)
      H(3,2) = dcmplx(5d-1, 2.5d-1); H(3,3) = dcmplx(-1d0, 7.5d-1)
      H(3,4) = dcmplx(6.25d-1, -1.25d-1)
      H(4,3) = dcmplx(2.5d-1, -5d-1); H(4,4) = dcmplx(1.5d0, 0.0d0)
      do i = 1, n
        Z(i,i) = dcmplx(1d0, 0.0d0)
      end do
      S(1) = dcmplx(7.5d-1, -2.5d-1)
      S(2) = dcmplx(-5d-1, 3.75d-1)
      S(3) = dcmplx(1.25d0, 5d-1)
      S(4) = dcmplx(1.25d-1, -6.25d-1)
    case (7)
      ! collapse_two_bulges: 4 shifts (two bulges) on a 7-by-7 block with
      ! zero subdiagonals H(2,1) and H(6,5): a collapsed bulge is replaced
      ! by a fresh one from ZLAQR1 on its own shift pair S(2*M-1), S(2*M),
      ! after the other bulge's shifts were used.
      tname = 'collapse_two_bulges'
      n = 7; ktop = 1; kbot = 7; nshfts = 4; kacc22 = 0
      wt = .TRUE.; wz = .TRUE.
      iloz = 1; ihiz = 7; nh = 7; nv = 7
      H(1,1) = dcmplx(0.875d0, 0.5d0); H(1,2) = dcmplx(0.375d0, 0.625d0)
      H(2,2) = dcmplx(0.0d0, 0.375d0); H(3,2) = dcmplx(-1.0d0, -0.375d0)
      H(1,3) = dcmplx(0.0d0, 1.0d0); H(2,3) = dcmplx(0.75d0, 0.625d0)
      H(3,3) = dcmplx(-0.625d0, 0.375d0); H(4,3) = dcmplx(-0.125d0, 0.0d0)
      H(1,4) = dcmplx(1.0d0, 0.875d0); H(2,4) = dcmplx(0.875d0, -1.0d0)
      H(3,4) = dcmplx(0.875d0, -0.75d0); H(4,4) = dcmplx(0.375d0, 0.625d0)
      H(5,4) = dcmplx(0.75d0, 0.25d0); H(1,5) = dcmplx(-0.25d0, -0.375d0)
      H(2,5) = dcmplx(0.875d0, 0.25d0); H(3,5) = dcmplx(0.375d0, 0.5d0)
      H(4,5) = dcmplx(-0.625d0, -0.25d0); H(5,5) = dcmplx(0.375d0, 0.875d0)
      H(1,6) = dcmplx(-0.125d0, 0.75d0); H(2,6) = dcmplx(0.75d0, 0.5d0)
      H(3,6) = dcmplx(0.0d0, -0.625d0); H(4,6) = dcmplx(1.0d0, 0.25d0)
      H(5,6) = dcmplx(-0.125d0, 0.0d0); H(6,6) = dcmplx(-0.75d0, 0.375d0)
      H(7,6) = dcmplx(0.875d0, 0.875d0); H(1,7) = dcmplx(-0.5d0, 0.5d0)
      H(2,7) = dcmplx(0.5d0, -0.875d0); H(3,7) = dcmplx(-0.5d0, 0.125d0)
      H(4,7) = dcmplx(0.25d0, -0.125d0); H(5,7) = dcmplx(-0.875d0, 0.0d0)
      H(6,7) = dcmplx(-0.125d0, -0.25d0); H(7,7) = dcmplx(-0.625d0, 0.0d0)
      do i = 1, n
        Z(i,i) = dcmplx(1d0, 0.0d0)
      end do
      S(1) = dcmplx(0.75d0, -0.75d0)
      S(2) = dcmplx(0.25d0, 0.875d0)
      S(3) = dcmplx(0.5d0, 0.5d0)
      S(4) = dcmplx(-0.375d0, -0.375d0)
    end select
    do j = 1, n
      do i = 1, n
        Hpk((j-1)*n + i) = H(i,j)
        Zpk((j-1)*n + i) = Z(i,j)
      end do
    end do
    call begin_test(trim(tname))
    call print_int('n', n)
    call print_int('ktop', ktop)
    call print_int('kbot', kbot)
    call print_int('nshfts', nshfts)
    call print_int('kacc22', kacc22)
    call print_int('wantt', merge(1, 0, wt))
    call print_int('wantz', merge(1, 0, wz))
    call print_int('iloz', iloz)
    call print_int('ihiz', ihiz)
    call print_int('nh', nh)
    call print_int('nv', nv)
    call print_array('H0', Hpk_r, 2*n*n)
    call print_array('Z0', Zpk_r, 2*n*n)
    call print_array('S0', S_r, 2*nshfts)
    call ZLAQR5(wt, wz, kacc22, n, ktop, kbot, nshfts, S, &
                 H, ldh, iloz, ihiz, Z, ldz, V, ldv, U, ldu, nv, &
                 WV, ldwv, nh, WH, ldwh)
    do j = 1, n
      do i = 1, n
        Hpk((j-1)*n + i) = H(i,j)
        Zpk((j-1)*n + i) = Z(i,j)
      end do
    end do
    call print_array('H', Hpk_r, 2*n*n)
    call print_array('Z', Zpk_r, 2*n*n)
    call print_array('S', S_r, 2*nshfts)
    call end_test()
  end do

end program
