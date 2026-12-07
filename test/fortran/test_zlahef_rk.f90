program test_zlahef_rk
  use test_utils
  implicit none
  ! Ticket 0147 case
  complex*16 :: AZ(3, 3), WZ(3, 2), EZ(3)
  double precision :: AZ_r(18), EZ_r(6)
  equivalence (AZ, AZ_r)
  equivalence (EZ, EZ_r)
  integer :: IPZ(3), infoz, kbz

  complex*16 :: A6(6, 6), W6(6, 3), e6(6)
  double precision :: A6_r(72), e6_r(12)
  equivalence (A6, A6_r)
  equivalence (e6, e6_r)
  complex*16 :: A4(4, 4), W4(4, 4), e4(4)
  double precision :: A4_r(32), e4_r(8)
  equivalence (A4, A4_r)
  equivalence (e4, e4_r)
  integer :: IPIV(6), INFO, kb

  ! Test 1: Lower, 6x6 Hermitian, NB=3 (partial panel)
  A6 = (0.0d0, 0.0d0)
  A6(1,1) = (0.01d0, 0.0d0)
  A6(2,1) = (5.0d0, -1.0d0)
  A6(2,2) = (0.02d0, 0.0d0)
  A6(3,1) = (1.0d0, 1.0d0)
  A6(3,2) = (2.0d0, -1.0d0)
  A6(3,3) = (8.0d0, 0.0d0)
  A6(4,1) = (0.5d0, -0.5d0)
  A6(4,2) = (1.0d0, 1.0d0)
  A6(4,3) = (3.0d0, 0.0d0)
  A6(4,4) = (7.0d0, 0.0d0)
  A6(5,1) = (2.0d0, 0.0d0)
  A6(5,2) = (1.5d0, -0.5d0)
  A6(5,3) = (0.0d0, 2.0d0)
  A6(5,4) = (1.0d0, 0.5d0)
  A6(5,5) = (6.0d0, 0.0d0)
  A6(6,1) = (1.0d0, -1.0d0)
  A6(6,2) = (0.0d0, -3.0d0)
  A6(6,3) = (1.0d0, 0.0d0)
  A6(6,4) = (2.0d0, -2.0d0)
  A6(6,5) = (0.5d0, 1.0d0)
  A6(6,6) = (5.0d0, 0.0d0)
  e6 = (0.0d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_RK('L', 6, 3, kb, A6, 6, e6, IPIV, W6, 6, INFO)
  call begin_test('lower_6x6_nb3')
  call print_int('n', 6)
  call print_int('nb', 3)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A6_r, 72)
  call print_array('e', e6_r, 12)
  call print_int_array('ipiv', IPIV, 6)
  call end_test()

  ! Test 2: Upper, 6x6 Hermitian, NB=3
  A6 = (0.0d0, 0.0d0)
  A6(1,1) = (0.01d0, 0.0d0)
  A6(1,2) = (5.0d0, 1.0d0)
  A6(2,2) = (0.02d0, 0.0d0)
  A6(1,3) = (1.0d0, -1.0d0)
  A6(2,3) = (2.0d0, 1.0d0)
  A6(3,3) = (8.0d0, 0.0d0)
  A6(1,4) = (0.5d0, 0.5d0)
  A6(2,4) = (1.0d0, -1.0d0)
  A6(3,4) = (3.0d0, 0.0d0)
  A6(4,4) = (7.0d0, 0.0d0)
  A6(1,5) = (2.0d0, 0.0d0)
  A6(2,5) = (1.5d0, 0.5d0)
  A6(3,5) = (0.0d0, -2.0d0)
  A6(4,5) = (1.0d0, -0.5d0)
  A6(5,5) = (6.0d0, 0.0d0)
  A6(1,6) = (1.0d0, 1.0d0)
  A6(2,6) = (0.0d0, 3.0d0)
  A6(3,6) = (1.0d0, 0.0d0)
  A6(4,6) = (2.0d0, 2.0d0)
  A6(5,6) = (0.5d0, -1.0d0)
  A6(6,6) = (5.0d0, 0.0d0)
  e6 = (0.0d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_RK('U', 6, 3, kb, A6, 6, e6, IPIV, W6, 6, INFO)
  call begin_test('upper_6x6_nb3')
  call print_int('n', 6)
  call print_int('nb', 3)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A6_r, 72)
  call print_array('e', e6_r, 12)
  call print_int_array('ipiv', IPIV, 6)
  call end_test()

  ! Test 3: Lower, 4x4 Hermitian, NB=8 (full factorization)
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.0d0)
  A4(2,1) = (1.0d0, 0.5d0)
  A4(2,2) = (3.0d0, 0.0d0)
  A4(3,1) = (2.0d0, -1.0d0)
  A4(3,2) = (0.5d0, -0.2d0)
  A4(3,3) = (5.0d0, 0.0d0)
  A4(4,1) = (0.5d0, 0.1d0)
  A4(4,2) = (1.0d0, 0.3d0)
  A4(4,3) = (0.2d0, -0.4d0)
  A4(4,4) = (6.0d0, 0.0d0)
  e4 = (0.0d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_RK('L', 4, 8, kb, A4, 4, e4, IPIV, W4, 4, INFO)
  call begin_test('lower_4x4_full_nb8')
  call print_int('n', 4)
  call print_int('nb', 8)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A4_r, 32)
  call print_array('e', e4_r, 8)
  call print_int_array('ipiv', IPIV, 4)
  call end_test()

  ! Test 4: Upper, 4x4 Hermitian, NB=8 (full factorization)
  A4 = (0.0d0, 0.0d0)
  A4(1,1) = (4.0d0, 0.0d0)
  A4(1,2) = (1.0d0, -0.5d0)
  A4(2,2) = (3.0d0, 0.0d0)
  A4(1,3) = (2.0d0, 1.0d0)
  A4(2,3) = (0.5d0, 0.2d0)
  A4(3,3) = (5.0d0, 0.0d0)
  A4(1,4) = (0.5d0, -0.1d0)
  A4(2,4) = (1.0d0, -0.3d0)
  A4(3,4) = (0.2d0, 0.4d0)
  A4(4,4) = (6.0d0, 0.0d0)
  e4 = (0.0d0, 0.0d0)
  IPIV = 0
  call ZLAHEF_RK('U', 4, 8, kb, A4, 4, e4, IPIV, W4, 4, INFO)
  call begin_test('upper_4x4_full_nb8')
  call print_int('n', 4)
  call print_int('nb', 8)
  call print_int('kb', kb)
  call print_int('info', INFO)
  call print_array('A', A4_r, 32)
  call print_array('e', e4_r, 8)
  call print_int_array('ipiv', IPIV, 4)
  call end_test()


  ! Ticket 0147: the trailing update passes -CONE = (-1, -0); the zero update
  ! of A(3,3), whose real part is -0, leaves +0 there, where ALPHA = (-1, +0)
  ! would keep -0.
  AZ = (0.0d0, 0.0d0)
  AZ(2,2) = (-0.25d0, 0.0d0)
  AZ(3,2) = (0.1875d0, 0.25d0)
  AZ(3,3) = dcmplx(-0.0d0, 1.0d0)
  WZ = (0.0d0, 0.0d0)
  EZ = (0.0d0, 0.0d0)
  IPZ = 0
  call begin_test('negcone_lower_3x3_nb2')
  call print_array('A0', AZ_r, 18)
  call zlahef_rk('L', 3, 2, kbz, AZ, 3, EZ, IPZ, WZ, 3, infoz)
  call print_array('A', AZ_r, 18)
  call print_array('e', EZ_r, 6)
  call print_int_array('ipiv', IPZ, 3)
  call print_int('info', infoz)
  call print_int('kb', kbz)
  call end_test()

  ! Ticket 0143: the small-diagonal LCG matrix of test_zlahef.f90 scaled by
  ! 2**(-550) (about 2.7e-166) and 2**550 (about 3.7e165). Its 2x2 pivots
  ! divide by D21, whose squared modulus underflows to 0 (tiny) or overflows
  ! (huge); gfortran's complex division does neither.
  call lcg_scaled_case('lower_12_nb12_tiny', 'L', 12, 12, 2.0d0**(-550))
  call lcg_scaled_case('upper_12_nb12_tiny', 'U', 12, 12, 2.0d0**(-550))
  call lcg_scaled_case('lower_12_nb12_huge', 'L', 12, 12, 2.0d0**550)
  call lcg_scaled_case('upper_12_nb12_huge', 'U', 12, 12, 2.0d0**550)

contains

  ! The LCG matrix of test_zlahef.f90's lcg_case with a 1e-3 diagonal, every
  ! entry times s.
  subroutine lcg_scaled_case(name, uplo, n, nb, s)
    character(len=*), intent(in) :: name
    character, intent(in) :: uplo
    integer, intent(in) :: n, nb
    double precision, intent(in) :: s
    complex*16, allocatable :: C(:,:), WW(:,:), EE(:)
    double precision, allocatable :: C_r(:), EE_r(:)
    integer, allocatable :: IP(:)
    integer :: ii, jj, kb2, info2
    double precision :: xx, rr, mm
    allocate(C(n,n), WW(n,nb), C_r(2*n*n), IP(n), EE(n), EE_r(2*n))
    xx = 1.0d0
    C = (0.0d0, 0.0d0)
    do jj = 1, n
      do ii = 1, jj
        xx = mod(xx*16807.0d0, 2147483647.0d0)
        rr = xx/2147483647.0d0 - 0.5d0
        xx = mod(xx*16807.0d0, 2147483647.0d0)
        mm = xx/2147483647.0d0 - 0.5d0
        if (ii == jj) then
          C(ii,jj) = dcmplx(rr*1.0d-3*s, 0.0d0)
        else
          C(ii,jj) = dcmplx(rr*s, mm*s)
          C(jj,ii) = dcmplx(rr*s, -mm*s)
        end if
      end do
    end do
    IP = 0
    WW = (0.0d0, 0.0d0)
    EE = (0.0d0, 0.0d0)
    call ZLAHEF_RK(uplo, n, nb, kb2, C, n, EE, IP, WW, n, info2)
    do ii = 1, n
      EE_r(2*ii-1) = dble(EE(ii))
      EE_r(2*ii) = dimag(EE(ii))
    end do
    do jj = 1, n
      do ii = 1, n
        C_r(2*((jj-1)*n+ii)-1) = dble(C(ii,jj))
        C_r(2*((jj-1)*n+ii)) = dimag(C(ii,jj))
      end do
    end do
    call begin_test(name)
    call print_int('n', n)
    call print_int('nb', nb)
    call print_int('kb', kb2)
    call print_int('info', info2)
    call print_array('A', C_r, 2*n*n)
    call print_array('e', EE_r, 2*n)
    call print_int_array('ipiv', IP, n)
    call end_test()
    deallocate(C, WW, C_r, IP, EE, EE_r)
  end subroutine

end program
