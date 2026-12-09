program test_zhptrf
  use test_utils
  implicit none
  ! Signed-zero cases (ticket 0152)
  double precision :: nz
  complex*16 :: sza4(4,4), sze4(4), szw4(4,4), szap4(10)
  complex*16 :: sza2(2,2), sze2(2), szw2(2,2), szap2(3)
  double precision :: sza4_r(32), sze4_r(8), szap4_r(20)
  double precision :: sza2_r(8), sze2_r(4), szap2_r(6)
  equivalence (sza4, sza4_r)
  equivalence (sze4, sze4_r)
  equivalence (szap4, szap4_r)
  equivalence (sza2, sza2_r)
  equivalence (sze2, sze2_r)
  equivalence (szap2, szap2_r)
  integer :: szip4(4), szip2(2), szinfo, szkb, szi, szj, szp

  integer, parameter :: NMAX = 10
  complex*16 :: ap(NMAX*(NMAX+1)/2)
  double precision :: ap_r(2*NMAX*(NMAX+1)/2)
  equivalence (ap, ap_r)
  integer :: ipiv(NMAX), info, nap

  ! Test 1: 3x3 upper Hermitian positive definite
  ! A = [ 4       1+2i    3-i  ]
  !     [ 1-2i    5       2+i  ]
  !     [ 3+i     2-i     7    ]
  ! Upper packed (column-major): A(1,1), A(1,2), A(2,2), A(1,3), A(2,3), A(3,3)
  nap = 6
  ap(1) = (4.0d0, 0.0d0)   ! A(1,1)
  ap(2) = (1.0d0, 2.0d0)   ! A(1,2)
  ap(3) = (5.0d0, 0.0d0)   ! A(2,2)
  ap(4) = (3.0d0, -1.0d0)  ! A(1,3)
  ap(5) = (2.0d0, 1.0d0)   ! A(2,3)
  ap(6) = (7.0d0, 0.0d0)   ! A(3,3)
  ipiv = 0
  call zhptrf('U', 3, ap, ipiv, info)
  call begin_test('3x3_upper_hpd')
  call print_array('ap', ap_r, 2*nap)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 2: 3x3 lower Hermitian positive definite
  ! Same matrix, lower packed: A(1,1), A(2,1), A(3,1), A(2,2), A(3,2), A(3,3)
  nap = 6
  ap(1) = (4.0d0, 0.0d0)   ! A(1,1)
  ap(2) = (1.0d0, -2.0d0)  ! A(2,1) = conj(A(1,2))
  ap(3) = (3.0d0, 1.0d0)   ! A(3,1) = conj(A(1,3))
  ap(4) = (5.0d0, 0.0d0)   ! A(2,2)
  ap(5) = (2.0d0, -1.0d0)  ! A(3,2) = conj(A(2,3))
  ap(6) = (7.0d0, 0.0d0)   ! A(3,3)
  ipiv = 0
  call zhptrf('L', 3, ap, ipiv, info)
  call begin_test('3x3_lower_hpd')
  call print_array('ap', ap_r, 2*nap)
  call print_int_array('ipiv', ipiv, 3)
  call print_int('info', info)
  call end_test()

  ! Test 3: 4x4 upper Hermitian indefinite (forces 2x2 pivots)
  ! A = [ 0       1+i     2-i     3+0.5i ]
  !     [ 1-i     0       4+2i    5-i    ]
  !     [ 2+i     4-2i    0       6+i    ]
  !     [ 3-0.5i  5+i     6-i     0      ]
  ! Upper packed: A(1,1), A(1,2), A(2,2), A(1,3), A(2,3), A(3,3), A(1,4), A(2,4), A(3,4), A(4,4)
  nap = 10
  ap(1)  = (0.0d0, 0.0d0)    ! A(1,1)
  ap(2)  = (1.0d0, 1.0d0)    ! A(1,2)
  ap(3)  = (0.0d0, 0.0d0)    ! A(2,2)
  ap(4)  = (2.0d0, -1.0d0)   ! A(1,3)
  ap(5)  = (4.0d0, 2.0d0)    ! A(2,3)
  ap(6)  = (0.0d0, 0.0d0)    ! A(3,3)
  ap(7)  = (3.0d0, 0.5d0)    ! A(1,4)
  ap(8)  = (5.0d0, -1.0d0)   ! A(2,4)
  ap(9)  = (6.0d0, 1.0d0)    ! A(3,4)
  ap(10) = (0.0d0, 0.0d0)    ! A(4,4)
  ipiv = 0
  call zhptrf('U', 4, ap, ipiv, info)
  call begin_test('4x4_indef_upper')
  call print_array('ap', ap_r, 2*nap)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 4: 4x4 lower Hermitian indefinite
  ! Same matrix, lower packed: A(1,1), A(2,1), A(3,1), A(4,1), A(2,2), A(3,2), A(4,2), A(3,3), A(4,3), A(4,4)
  nap = 10
  ap(1)  = (0.0d0, 0.0d0)    ! A(1,1)
  ap(2)  = (1.0d0, -1.0d0)   ! A(2,1) = conj(A(1,2))
  ap(3)  = (2.0d0, 1.0d0)    ! A(3,1) = conj(A(1,3))
  ap(4)  = (3.0d0, -0.5d0)   ! A(4,1) = conj(A(1,4))
  ap(5)  = (0.0d0, 0.0d0)    ! A(2,2)
  ap(6)  = (4.0d0, -2.0d0)   ! A(3,2) = conj(A(2,3))
  ap(7)  = (5.0d0, 1.0d0)    ! A(4,2) = conj(A(2,4))
  ap(8)  = (0.0d0, 0.0d0)    ! A(3,3)
  ap(9)  = (6.0d0, -1.0d0)   ! A(4,3) = conj(A(3,4))
  ap(10) = (0.0d0, 0.0d0)    ! A(4,4)
  ipiv = 0
  call zhptrf('L', 4, ap, ipiv, info)
  call begin_test('4x4_indef_lower')
  call print_array('ap', ap_r, 2*nap)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 5: N=0 quick return
  call zhptrf('U', 0, ap, ipiv, info)
  call begin_test('n_zero')
  call print_int('info', info)
  call end_test()

  ! Test 6: N=1
  ap(1) = (5.0d0, 0.0d0)
  ipiv = 0
  call zhptrf('L', 1, ap, ipiv, info)
  call begin_test('n_one')
  call print_array('ap', ap_r, 2)
  call print_int_array('ipiv', ipiv, 1)
  call print_int('info', info)
  call end_test()

  ! Test 7: singular matrix (INFO>0)
  ap(1) = (0.0d0, 0.0d0)
  ap(2) = (0.0d0, 0.0d0)
  ap(3) = (0.0d0, 0.0d0)
  ipiv = 0
  call zhptrf('L', 2, ap, ipiv, info)
  call begin_test('singular')
  call print_array('ap', ap_r, 6)
  call print_int_array('ipiv', ipiv, 2)
  call print_int('info', info)
  call end_test()

  ! Test 8: 4x4 Hermitian tridiagonal, lower
  ! A = [ 2       -1+i    0       0     ]
  !     [-1-i      3      -1+2i   0     ]
  !     [ 0       -1-2i    4      -1+i  ]
  !     [ 0        0      -1-i    3     ]
  ! Lower packed: A(1,1), A(2,1), A(3,1), A(4,1), A(2,2), A(3,2), A(4,2), A(3,3), A(4,3), A(4,4)
  nap = 10
  ap(1)  = (2.0d0, 0.0d0)     ! A(1,1)
  ap(2)  = (-1.0d0, -1.0d0)   ! A(2,1) = conj(A(1,2))
  ap(3)  = (0.0d0, 0.0d0)     ! A(3,1)
  ap(4)  = (0.0d0, 0.0d0)     ! A(4,1)
  ap(5)  = (3.0d0, 0.0d0)     ! A(2,2)
  ap(6)  = (-1.0d0, -2.0d0)   ! A(3,2) = conj(A(2,3))
  ap(7)  = (0.0d0, 0.0d0)     ! A(4,2)
  ap(8)  = (4.0d0, 0.0d0)     ! A(3,3)
  ap(9)  = (-1.0d0, -1.0d0)   ! A(4,3) = conj(A(3,4))
  ap(10) = (3.0d0, 0.0d0)     ! A(4,4)
  ipiv = 0
  call zhptrf('L', 4, ap, ipiv, info)
  call begin_test('4x4_tridiag_lower')
  call print_array('ap', ap_r, 2*nap)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 9: 4x4 Hermitian tridiagonal, upper
  ! Upper packed: A(1,1), A(1,2), A(2,2), A(1,3), A(2,3), A(3,3), A(1,4), A(2,4), A(3,4), A(4,4)
  nap = 10
  ap(1)  = (2.0d0, 0.0d0)      ! A(1,1)
  ap(2)  = (-1.0d0, 1.0d0)     ! A(1,2)
  ap(3)  = (3.0d0, 0.0d0)      ! A(2,2)
  ap(4)  = (0.0d0, 0.0d0)      ! A(1,3)
  ap(5)  = (-1.0d0, 2.0d0)     ! A(2,3)
  ap(6)  = (4.0d0, 0.0d0)      ! A(3,3)
  ap(7)  = (0.0d0, 0.0d0)      ! A(1,4)
  ap(8)  = (0.0d0, 0.0d0)      ! A(2,4)
  ap(9)  = (-1.0d0, 1.0d0)     ! A(3,4)
  ap(10) = (3.0d0, 0.0d0)      ! A(4,4)
  ipiv = 0
  call zhptrf('U', 4, ap, ipiv, info)
  call begin_test('4x4_tridiag_upper')
  call print_array('ap', ap_r, 2*nap)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Test 10: N=1 singular
  ap(1) = (0.0d0, 0.0d0)
  ipiv = 0
  call zhptrf('U', 1, ap, ipiv, info)
  call begin_test('n_one_singular')
  call print_array('ap', ap_r, 2)
  call print_int_array('ipiv', ipiv, 1)
  call print_int('info', info)
  call end_test()


  ! Pivot decided by the off-column part of ROWMAX: at the first step the
  ! largest entry of row IMAX lies outside the column being eliminated
  ! (A(2,3) for UPLO='U', A(3,2) for UPLO='L'), so ROWMAX = CABS1 = 11
  ! selects a 2x2 pivot, where the in-column part alone (ROWMAX = 1.5) would
  ! select a 1x1 pivot. UPLO='L' is the same matrix with rows and columns
  ! reversed.
  ap = (0.0d0, 0.0d0)
  ap(1) = (2.0d0, 0.0d0); ap(2) = (0.5d0, 0.1d0); ap(3) = (3.0d0, 0.0d0)
  ap(4) = (0.2d0, 0.1d0); ap(5) = (10.0d0, 1.0d0); ap(6) = (1.0d0, 0.0d0)
  ap(7) = (0.3d0, 0.0d0); ap(8) = (0.4d0, 0.1d0); ap(9) = (1.0d0, 0.5d0)
  ap(10) = (0.01d0, 0.0d0)
  ipiv = 0
  call zhptrf('U', 4, ap, ipiv, info)
  call begin_test('4x4_offcol_rowmax_upper')
  call print_array('ap', ap_r, 20)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ap = (0.0d0, 0.0d0)
  ap(1) = (0.01d0, 0.0d0); ap(2) = (1.0d0, 0.5d0); ap(3) = (0.4d0, 0.1d0)
  ap(4) = (0.3d0, 0.0d0); ap(5) = (1.0d0, 0.0d0); ap(6) = (10.0d0, 1.0d0)
  ap(7) = (0.2d0, 0.1d0); ap(8) = (3.0d0, 0.0d0); ap(9) = (0.5d0, 0.1d0)
  ap(10) = (2.0d0, 0.0d0)
  ipiv = 0
  call zhptrf('L', 4, ap, ipiv, info)
  call begin_test('4x4_offcol_rowmax_lower')
  call print_array('ap', ap_r, 20)
  call print_int_array('ipiv', ipiv, 4)
  call print_int('info', info)
  call end_test()

  ! Signed zeros at the mixed real/complex sites (ticket 0152): gfortran
  ! evaluates a DOUBLE PRECISION times or into a COMPLEX*16 value as the
  ! complex operation with ( r, +0 ). Inputs are set at run time and the
  ! outputs printed as IEEE bit patterns.
  nz = -0.0d0
  ! upper
  sza4 = (0.0d0, 0.0d0)
  sza4(1,1) = dcmplx(-0.3d0, 0.0d0)
  sza4(1,2) = dcmplx(-3.0d0, nz)
  sza4(1,3) = dcmplx(1.5d0, 0.0d0)
  sza4(1,4) = dcmplx(-2.0d0, 0.0d0)
  sza4(2,2) = dcmplx(2.0d0, 0.0d0)
  sza4(2,3) = dcmplx(-0.5d0, nz)
  sza4(2,4) = dcmplx(-1.0d0, nz)
  sza4(3,3) = dcmplx(-0.05d0, 0.0d0)
  sza4(3,4) = dcmplx(4.0d0, nz)
  sza4(4,4) = dcmplx(-0.1d0, 0.0d0)
  do szj = 1, 4
    do szi = szj + 1, 4
      sza4(szi,szj) = dconjg(sza4(szj,szi))
    end do
  end do
  sze4 = (0.0d0, 0.0d0); szw4 = (0.0d0, 0.0d0); szip4 = 0; szkb = 0
  szp = 0
  do szj = 1, 4
    do szi = 1, szj
      szp = szp + 1
      szap4(szp) = sza4(szi,szj)
    end do
  end do
  call zhptrf('U', 4, szap4, szip4, szinfo)
  call begin_test('zhptrf_signed_zeros_upper')
  call print_bits('ap', szap4_r, 20)
  call print_int_array('ipiv', szip4, 4)
  call print_int('info', szinfo)
  call end_test()
  ! lower
  sza4 = (0.0d0, 0.0d0)
  sza4(1,1) = dcmplx(-0.1d0, 0.0d0)
  sza4(1,2) = dcmplx(4.0d0, nz)
  sza4(1,3) = dcmplx(-1.0d0, nz)
  sza4(1,4) = dcmplx(-2.0d0, 0.0d0)
  sza4(2,2) = dcmplx(-0.05d0, 0.0d0)
  sza4(2,3) = dcmplx(-0.5d0, nz)
  sza4(2,4) = dcmplx(1.5d0, 0.0d0)
  sza4(3,3) = dcmplx(2.0d0, 0.0d0)
  sza4(3,4) = dcmplx(-3.0d0, nz)
  sza4(4,4) = dcmplx(-0.3d0, 0.0d0)
  do szj = 1, 4
    do szi = szj + 1, 4
      sza4(szi,szj) = dconjg(sza4(szj,szi))
    end do
  end do
  sze4 = (0.0d0, 0.0d0); szw4 = (0.0d0, 0.0d0); szip4 = 0; szkb = 0
  szp = 0
  do szj = 1, 4
    do szi = szj, 4
      szp = szp + 1
      szap4(szp) = sza4(szi,szj)
    end do
  end do
  call zhptrf('L', 4, szap4, szip4, szinfo)
  call begin_test('zhptrf_signed_zeros_lower')
  call print_bits('ap', szap4_r, 20)
  call print_int_array('ipiv', szip4, 4)
  call print_int('info', szinfo)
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

end program
