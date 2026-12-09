program test_zsyr2k
  use test_utils
  implicit none
  complex*16 :: a(16), b(16), c(16)
  double precision :: a_r(32), b_r(32), c_r(32)
  double precision :: pinf, qnan, nz, zero
  complex*16 :: zal, zbe
  equivalence (a, a_r)
  equivalence (b, b_r)
  equivalence (c, c_r)

  ! Test 1: UPLO='U', TRANS='N', N=3, K=2
  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 0.5d0); a(2) = (2.0d0, -1.0d0); a(3) = (3.0d0, 1.0d0)
  a(4) = (4.0d0, 2.0d0); a(5) = (5.0d0, 0.0d0);  a(6) = (6.0d0, -0.5d0)

  b = (0.0d0, 0.0d0)
  b(1) = (0.5d0, 1.0d0); b(2) = (1.5d0, -0.5d0); b(3) = (2.5d0, 0.0d0)
  b(4) = (3.0d0, 1.5d0); b(5) = (4.0d0, -1.0d0); b(6) = (5.0d0, 0.5d0)

  c = (0.0d0, 0.0d0)
  call zsyr2k('U', 'N', 3, 2, (1.0d0,0.0d0), a, 3, b, 3, &
              (0.0d0,0.0d0), c, 3)
  call begin_test('upper_no_trans')
  call print_array('C', c_r, 18)
  call end_test()

  ! Test 2: UPLO='L', TRANS='N', N=3, K=2
  c = (0.0d0, 0.0d0)
  call zsyr2k('L', 'N', 3, 2, (1.0d0,0.0d0), a, 3, b, 3, &
              (0.0d0,0.0d0), c, 3)
  call begin_test('lower_no_trans')
  call print_array('C', c_r, 18)
  call end_test()

  ! Test 3: UPLO='U', TRANS='T', N=2, K=3
  ! A is 3x2 (column-major), B is 3x2, C is 2x2
  c = (0.0d0, 0.0d0)
  call zsyr2k('U', 'T', 2, 3, (1.0d0,0.0d0), a, 3, b, 3, &
              (0.0d0,0.0d0), c, 2)
  call begin_test('upper_trans')
  call print_array('C', c_r, 8)
  call end_test()

  ! Test 4: UPLO='L', TRANS='T', N=2, K=3
  c = (0.0d0, 0.0d0)
  call zsyr2k('L', 'T', 2, 3, (1.0d0,0.0d0), a, 3, b, 3, &
              (0.0d0,0.0d0), c, 2)
  call begin_test('lower_trans')
  call print_array('C', c_r, 8)
  call end_test()

  ! Test 5: complex alpha=(2,1), complex beta=(0.5,-0.5)
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 1.0d0); c(4) = (2.0d0, -1.0d0)
  c(5) = (0.5d0, 0.5d0); c(8) = (1.0d0, 0.0d0)
  c(9) = (3.0d0, -1.0d0)
  call zsyr2k('U', 'N', 3, 2, (2.0d0,1.0d0), a, 3, b, 3, &
              (0.5d0,-0.5d0), c, 3)
  call begin_test('complex_alpha_beta')
  call print_array('C', c_r, 18)
  call end_test()

  ! Test 6: alpha=0, beta=(2,0) -- just scale C
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 2.0d0); c(2) = (3.0d0, 4.0d0)
  c(3) = (5.0d0, 6.0d0); c(4) = (7.0d0, 8.0d0)
  call zsyr2k('U', 'N', 2, 2, (0.0d0,0.0d0), a, 2, b, 2, &
              (2.0d0,0.0d0), c, 2)
  call begin_test('alpha_zero')
  call print_array('C', c_r, 8)
  call end_test()

  ! Test 7: N=0 quick return
  c(1) = (99.0d0, 0.0d0)
  call zsyr2k('U', 'N', 0, 2, (1.0d0,0.0d0), a, 1, b, 1, &
              (0.0d0,0.0d0), c, 1)
  call begin_test('n_zero')
  call print_array('C', c_r, 2)
  call end_test()

  ! Test 8: alpha=0, beta=0 -- zero out C
  c = (0.0d0, 0.0d0)
  c(1) = (99.0d0, 88.0d0); c(2) = (77.0d0, 66.0d0)
  c(3) = (55.0d0, 44.0d0); c(4) = (33.0d0, 22.0d0)
  call zsyr2k('L', 'N', 2, 2, (0.0d0,0.0d0), a, 2, b, 2, &
              (0.0d0,0.0d0), c, 2)
  call begin_test('alpha_zero_beta_zero')
  call print_array('C', c_r, 8)
  call end_test()

  ! Test 9: alpha=0, beta=1 -- quick return (no-op)
  c = (0.0d0, 0.0d0)
  c(1) = (42.0d0, 13.0d0); c(2) = (7.0d0, 8.0d0)
  c(3) = (9.0d0, 10.0d0);  c(4) = (11.0d0, 12.0d0)
  call zsyr2k('L', 'N', 2, 2, (0.0d0,0.0d0), a, 2, b, 2, &
              (1.0d0,0.0d0), c, 2)
  call begin_test('alpha_zero_beta_one')
  call print_array('C', c_r, 8)
  call end_test()

  ! Test 10: Lower with nonzero beta
  c = (0.0d0, 0.0d0)
  c(1) = (1.0d0, 1.0d0); c(2) = (2.0d0, -1.0d0); c(3) = (0.5d0, 0.5d0)
  c(5) = (0.0d0, 2.0d0); c(6) = (3.0d0, -1.0d0)
  c(9) = (1.0d0, 0.0d0)
  call zsyr2k('L', 'N', 3, 2, (1.0d0,0.0d0), a, 3, b, 3, &
              (0.5d0,0.0d0), c, 3)
  call begin_test('lower_nonzero_beta')
  call print_array('C', c_r, 18)
  call end_test()

  ! Test 11: 1x1 case
  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0)
  a(1) = (3.0d0, 2.0d0)
  b(1) = (1.0d0, -1.0d0)
  call zsyr2k('U', 'N', 1, 1, (2.0d0,1.0d0), a, 1, b, 1, &
              (0.0d0,0.0d0), c, 1)
  call begin_test('scalar')
  call print_array('C', c_r, 2)
  call end_test()

  ! Zero-skip cases (ticket 0156): the reference skips the update of column J
  ! when A(J,L) = 0 and B(J,L) = 0 (both parts zero), so an Inf/NaN in A(I,L) or B(I,L)
  ! does not reach C(I,J). Special values are made at run time.
  zero = 0.0d0
  pinf = huge(1.0d0)
  pinf = pinf * 2.0d0
  qnan = pinf - pinf
  nz = -zero

  ! Upper, N: Inf in A(1,1); column 2 is skipped for L=1 (A(2,1) = 0 and B(2,1) = 0); A(2,2) = (0,1) is not zero
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = pinf; a_r(2) = 0.0d0
  a_r(3) = 0.0d0; a_r(4) = 0.0d0
  a_r(5) = 1.0d0; a_r(6) = 2.0d0
  a_r(7) = 1.0d0; a_r(8) = 1.0d0
  a_r(9) = 0.0d0; a_r(10) = 1.0d0
  a_r(11) = 2.0d0; a_r(12) = 0.0d0
  b_r(1) = 1.0d0; b_r(2) = 0.0d0
  b_r(3) = 0.0d0; b_r(4) = 0.0d0
  b_r(5) = 0.0d0; b_r(6) = 1.0d0
  b_r(7) = 1.0d0; b_r(8) = -1.0d0
  b_r(9) = 0.0d0; b_r(10) = 0.0d0
  b_r(11) = 1.0d0; b_r(12) = 1.0d0
  c_r(1) = 0.5d0; c_r(2) = -0.25d0
  c_r(3) = 1.0d0; c_r(4) = -0.5d0
  c_r(5) = 1.5d0; c_r(6) = -0.75d0
  c_r(7) = 2.0d0; c_r(8) = -1.0d0
  c_r(9) = 2.5d0; c_r(10) = -1.25d0
  c_r(11) = 3.0d0; c_r(12) = -1.5d0
  c_r(13) = 3.5d0; c_r(14) = -1.75d0
  c_r(15) = 4.0d0; c_r(16) = -2.0d0
  c_r(17) = 4.5d0; c_r(18) = -2.25d0
  zal = dcmplx(1.0d0, 0.5d0)
  zbe = dcmplx(1.0d0, 0.0d0)
  call zsyr2k('U', 'N', 3, 2, zal, a, 3, b, 3, zbe, c, 3)
  call begin_test('skip_upper_inf')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Lower, N: NaN in A(3,2); column 1 is skipped for L=2 (A(1,2) = 0 and B(1,2) = 0)
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 1.0d0; a_r(2) = 0.0d0
  a_r(3) = 1.0d0; a_r(4) = -1.0d0
  a_r(5) = 2.0d0; a_r(6) = 1.0d0
  a_r(7) = 0.0d0; a_r(8) = 0.0d0
  a_r(9) = 0.5d0; a_r(10) = 0.0d0
  a_r(11) = 1.0d0; a_r(12) = qnan
  b_r(1) = 0.0d0; b_r(2) = 1.0d0
  b_r(3) = 1.0d0; b_r(4) = 0.0d0
  b_r(5) = 1.0d0; b_r(6) = 1.0d0
  b_r(7) = 0.0d0; b_r(8) = 0.0d0
  b_r(9) = 2.0d0; b_r(10) = 0.0d0
  b_r(11) = 0.0d0; b_r(12) = 0.0d0
  c_r(1) = 0.25d0; c_r(2) = 0.5d0
  c_r(3) = 0.5d0; c_r(4) = 1.0d0
  c_r(5) = 0.75d0; c_r(6) = 1.5d0
  c_r(7) = 1.0d0; c_r(8) = 2.0d0
  c_r(9) = 1.25d0; c_r(10) = 2.5d0
  c_r(11) = 1.5d0; c_r(12) = 3.0d0
  c_r(13) = 1.75d0; c_r(14) = 3.5d0
  c_r(15) = 2.0d0; c_r(16) = 4.0d0
  c_r(17) = 2.25d0; c_r(18) = 4.5d0
  zal = dcmplx(0.5d0, -1.0d0)
  zbe = dcmplx(0.5d0, 0.5d0)
  call zsyr2k('L', 'N', 3, 2, zal, a, 3, b, 3, zbe, c, 3)
  call begin_test('skip_lower_nan')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Lower, N: Inf in B(3,1); column 1 is skipped for L=1 (A(1,1) = B(1,1) = 0); A(2,1) = 0 but B(2,1) = (0,1) is not
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 0.0d0; a_r(2) = 0.0d0
  a_r(3) = 1.0d0; a_r(4) = 0.0d0
  a_r(5) = 0.0d0; a_r(6) = 0.0d0
  a_r(7) = 1.0d0; a_r(8) = 1.0d0
  a_r(9) = 2.0d0; a_r(10) = 0.0d0
  a_r(11) = 0.0d0; a_r(12) = 1.0d0
  b_r(1) = 0.0d0; b_r(2) = 0.0d0
  b_r(3) = 0.0d0; b_r(4) = 1.0d0
  b_r(5) = pinf; b_r(6) = 0.0d0
  b_r(7) = 1.0d0; b_r(8) = 0.0d0
  b_r(9) = 0.0d0; b_r(10) = 0.0d0
  b_r(11) = 1.0d0; b_r(12) = 0.0d0
  c_r(1) = 0.5d0; c_r(2) = 0.25d0
  c_r(3) = 1.0d0; c_r(4) = 0.5d0
  c_r(5) = 1.5d0; c_r(6) = 0.75d0
  c_r(7) = 2.0d0; c_r(8) = 1.0d0
  c_r(9) = 2.5d0; c_r(10) = 1.25d0
  c_r(11) = 3.0d0; c_r(12) = 1.5d0
  c_r(13) = 3.5d0; c_r(14) = 1.75d0
  c_r(15) = 4.0d0; c_r(16) = 2.0d0
  c_r(17) = 4.5d0; c_r(18) = 2.25d0
  zal = dcmplx(1.0d0, 0.0d0)
  zbe = dcmplx(1.0d0, 0.0d0)
  call zsyr2k('L', 'N', 3, 2, zal, a, 3, b, 3, zbe, c, 3)
  call begin_test('skip_lower_inf_b')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Signed zeros, upper, N: row 2 of A and B is zero, so column 2 of C keeps its -0 parts
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 1.0d0; a_r(2) = 0.0d0
  a_r(3) = nz; a_r(4) = 0.0d0
  a_r(5) = 2.0d0; a_r(6) = -1.0d0
  a_r(7) = 0.0d0; a_r(8) = 1.0d0
  a_r(9) = 0.0d0; a_r(10) = nz
  a_r(11) = 1.0d0; a_r(12) = 0.0d0
  b_r(1) = 1.0d0; b_r(2) = 1.0d0
  b_r(3) = 0.0d0; b_r(4) = nz
  b_r(5) = 1.0d0; b_r(6) = 0.0d0
  b_r(7) = 2.0d0; b_r(8) = 0.0d0
  b_r(9) = nz; b_r(10) = nz
  b_r(11) = 0.0d0; b_r(12) = -1.0d0
  c_r(1) = nz; c_r(2) = nz
  c_r(3) = nz; c_r(4) = nz
  c_r(5) = nz; c_r(6) = nz
  c_r(7) = nz; c_r(8) = nz
  c_r(9) = nz; c_r(10) = nz
  c_r(11) = nz; c_r(12) = nz
  c_r(13) = nz; c_r(14) = nz
  c_r(15) = nz; c_r(16) = nz
  c_r(17) = nz; c_r(18) = nz
  zal = dcmplx(1.0d0, 0.0d0)
  zbe = dcmplx(1.0d0, 0.0d0)
  call zsyr2k('U', 'N', 3, 2, zal, a, 3, b, 3, zbe, c, 3)
  call begin_test('skip_signed_zero_upper')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Signed zeros, lower, N: row 1 of A and B is zero, so column 1 of C keeps its -0 parts
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 0.0d0; a_r(2) = nz
  a_r(3) = 1.0d0; a_r(4) = 0.0d0
  a_r(5) = 2.0d0; a_r(6) = 1.0d0
  a_r(7) = nz; a_r(8) = 0.0d0
  a_r(9) = 1.0d0; a_r(10) = -1.0d0
  a_r(11) = 0.0d0; a_r(12) = 1.0d0
  b_r(1) = nz; b_r(2) = 0.0d0
  b_r(3) = 0.0d0; b_r(4) = 1.0d0
  b_r(5) = 1.0d0; b_r(6) = 0.0d0
  b_r(7) = 0.0d0; b_r(8) = 0.0d0
  b_r(9) = 1.0d0; b_r(10) = 0.0d0
  b_r(11) = 2.0d0; b_r(12) = 2.0d0
  c_r(1) = nz; c_r(2) = nz
  c_r(3) = nz; c_r(4) = nz
  c_r(5) = nz; c_r(6) = nz
  c_r(7) = nz; c_r(8) = nz
  c_r(9) = nz; c_r(10) = nz
  c_r(11) = nz; c_r(12) = nz
  c_r(13) = nz; c_r(14) = nz
  c_r(15) = nz; c_r(16) = nz
  c_r(17) = nz; c_r(18) = nz
  zal = dcmplx(1.0d0, 0.0d0)
  zbe = dcmplx(1.0d0, 0.0d0)
  call zsyr2k('L', 'N', 3, 2, zal, a, 3, b, 3, zbe, c, 3)
  call begin_test('skip_signed_zero_lower')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Infinite alpha, upper, N: no TEMP is formed for a zero A(J,L) and B(J,L)
  a = (0.0d0, 0.0d0); c = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  a_r(1) = 1.0d0; a_r(2) = 0.0d0
  a_r(3) = 0.0d0; a_r(4) = 0.0d0
  a_r(5) = 2.0d0; a_r(6) = 0.0d0
  b_r(1) = 1.0d0; b_r(2) = 0.0d0
  b_r(3) = 0.0d0; b_r(4) = 0.0d0
  b_r(5) = 1.0d0; b_r(6) = 0.0d0
  c_r(1) = 0.5d0; c_r(2) = 0.5d0
  c_r(3) = 1.0d0; c_r(4) = 1.0d0
  c_r(5) = 1.5d0; c_r(6) = 1.5d0
  c_r(7) = 2.0d0; c_r(8) = 2.0d0
  c_r(9) = 2.5d0; c_r(10) = 2.5d0
  c_r(11) = 3.0d0; c_r(12) = 3.0d0
  c_r(13) = 3.5d0; c_r(14) = 3.5d0
  c_r(15) = 4.0d0; c_r(16) = 4.0d0
  c_r(17) = 4.5d0; c_r(18) = 4.5d0
  zal = dcmplx(pinf, 0.0d0)
  zbe = dcmplx(1.0d0, 0.0d0)
  call zsyr2k('U', 'N', 3, 1, zal, a, 3, b, 3, zbe, c, 3)
  call begin_test('skip_alpha_inf')
  call print_bits('C', c_r, 18)
  call end_test()

  ! Non-dyadic inputs, so the order of the update's additions shows in the last bits (ticket 0161)
  call fill_roundoff()
  call zsyr2k('U', 'N', 4, 3, zal, a, 4, b, 4, zbe, c, 4)
  call begin_test('roundoff_upper_no_trans')
  call print_bits('C', c_r, 32)
  call end_test()

  call fill_roundoff()
  call zsyr2k('L', 'N', 4, 3, zal, a, 4, b, 4, zbe, c, 4)
  call begin_test('roundoff_lower_no_trans')
  call print_bits('C', c_r, 32)
  call end_test()

  call fill_roundoff()
  call zsyr2k('U', 'T', 4, 3, zal, a, 3, b, 3, zbe, c, 4)
  call begin_test('roundoff_upper_trans')
  call print_bits('C', c_r, 32)
  call end_test()

  call fill_roundoff()
  zbe = (0.0d0, 0.0d0)
  call zsyr2k('L', 'T', 4, 3, zal, a, 3, b, 3, zbe, c, 4)
  call begin_test('roundoff_lower_trans_beta_zero')
  call print_bits('C', c_r, 32)
  call end_test()

contains

  subroutine fill_roundoff()
    integer :: k
    do k = 1, 12
      a(k) = dcmplx(dble(k)/7.0d0 - 0.3d0, 0.45d0 - dble(k)/11.0d0)
      b(k) = dcmplx(dble(13-k)/9.0d0 - 0.6d0, dble(k)/13.0d0 + 0.1d0)
    end do
    do k = 1, 16
      c(k) = dcmplx(dble(k)/3.0d0 - 2.0d0, 1.0d0 - dble(k)/17.0d0)
    end do
    zal = dcmplx(0.7d0, -0.3d0)
    zbe = dcmplx(1.1d0, 0.2d0)
  end subroutine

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
