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

end program
