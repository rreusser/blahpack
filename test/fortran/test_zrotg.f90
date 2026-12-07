program test_zrotg
  use test_utils
  implicit none
  complex*16 :: a, b, s
  double precision :: a_r(2), s_r(2), c, nz, pinf
  equivalence (a, a_r)
  equivalence (s, s_r)

  ! Every branch, with signed zeros in the inputs. gfortran divides a complex
  ! value by a real one as the complex division by ( d, +0 ) and multiplies as
  ! the complex product with ( r, +0 ) (ticket 0152), so zero parts carry signs
  ! the componentwise form does not give: printed as IEEE bit patterns. nz is
  ! assigned at run time so gfortran cannot fold the signed zero away.
  nz = -0.0d0

  a = dcmplx(1.0d0, nz)
  b = dcmplx(nz, nz)
  call zrotg(a, b, c, s)
  call begin_test('g_zero')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(nz, nz)
  b = dcmplx(2.0d0, 0.0d0)
  call zrotg(a, b, c, s)
  call begin_test('f_zero_g_real')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(0.0d0, 0.0d0)
  b = dcmplx(-2.0d0, nz)
  call zrotg(a, b, c, s)
  call begin_test('f_zero_g_real_neg')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(nz, 0.0d0)
  b = dcmplx(0.0d0, 3.0d0)
  call zrotg(a, b, c, s)
  call begin_test('f_zero_g_imag')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(0.0d0, nz)
  b = dcmplx(nz, -3.0d0)
  call zrotg(a, b, c, s)
  call begin_test('f_zero_g_imag_neg')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(0.0d0, 0.0d0)
  b = dcmplx(3.0d0, -4.0d0)
  call zrotg(a, b, c, s)
  call begin_test('f_zero_general')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(0.0d0, 0.0d0)
  b = dcmplx(1.0d200, -1.0d200)
  call zrotg(a, b, c, s)
  call begin_test('f_zero_scaled')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(0.0d0, 0.0d0)
  b = dcmplx(1.0d-160, -3.0d-160)
  call zrotg(a, b, c, s)
  call begin_test('f_zero_scaled_tiny')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(nz, 3.0d0)
  b = dcmplx(4.0d0, nz)
  call zrotg(a, b, c, s)
  call begin_test('unscaled_1')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(3.0d0, nz)
  b = dcmplx(4.0d0, 0.0d0)
  call zrotg(a, b, c, s)
  call begin_test('unscaled_2')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(-3.0d0, nz)
  b = dcmplx(nz, 4.0d0)
  call zrotg(a, b, c, s)
  call begin_test('unscaled_3')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(nz, -3.0d0)
  b = dcmplx(-4.0d0, nz)
  call zrotg(a, b, c, s)
  call begin_test('unscaled_4')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.5d0, -2.5d0)
  b = dcmplx(-0.7d0, 0.3d0)
  call zrotg(a, b, c, s)
  call begin_test('unscaled_general_1')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(3.0d0, 4.0d0)
  b = dcmplx(5.0d0, 12.0d0)
  call zrotg(a, b, c, s)
  call begin_test('unscaled_general_2')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d-150, nz)
  b = dcmplx(1.0d0, nz)
  call zrotg(a, b, c, s)
  call begin_test('unscaled_small_f2')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(2.0d-154, nz)
  b = dcmplx(1.0d100, nz)
  call zrotg(a, b, c, s)
  call begin_test('unscaled_f2_lt_h2_safmin')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d0, nz)
  b = dcmplx(1.0d150, nz)
  call zrotg(a, b, c, s)
  call begin_test('unscaled_h2_large')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d200, nz)
  b = dcmplx(nz, 1.0d200)
  call zrotg(a, b, c, s)
  call begin_test('scaled_same')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d-200, nz)
  b = dcmplx(1.0d200, nz)
  call zrotg(a, b, c, s)
  call begin_test('scaled_separate')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d-200, 1.0d-200)
  b = dcmplx(-1.0d200, 0.0d0)
  call zrotg(a, b, c, s)
  call begin_test('scaled_separate_2')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d-160, nz)
  b = dcmplx(nz, 2.0d-160)
  call zrotg(a, b, c, s)
  call begin_test('scaled_tiny_both')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(2.2250738585072014d-318, nz)
  b = dcmplx(1.0d0, nz)
  call zrotg(a, b, c, s)
  call begin_test('scaled_cc_fallback')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d-200, 1.0d-200)
  b = dcmplx(2.0d0, 3.0d0)
  call zrotg(a, b, c, s)
  call begin_test('scaled_general')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d200, nz)
  b = dcmplx(1.0d-200, nz)
  call zrotg(a, b, c, s)
  call begin_test('scaled_big_f')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d110, -2.0d110)
  b = dcmplx(3.0d200, 1.0d200)
  call zrotg(a, b, c, s)
  call begin_test('scaled_small_f2')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.0d110, nz)
  b = dcmplx(nz, 1.0d200)
  call zrotg(a, b, c, s)
  call begin_test('scaled_small_f2_2')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.6d46, nz)
  b = dcmplx(1.0d200, 1.0d200)
  call zrotg(a, b, c, s)
  call begin_test('scaled_f2_lt_h2_safmin')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  a = dcmplx(1.5d46, -1.0d46)
  b = dcmplx(-1.0d200, 1.0d200)
  call zrotg(a, b, c, s)
  call begin_test('scaled_f2_lt_h2_safmin_2')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
  call end_test()

  ! An infinite g reaches the scaled c < safmin branch (r = fs*( h2/d ) with
  ! h2 = d = Inf): the only input that does. pinf is formed at run time.
  pinf = huge(1.0d0)
  pinf = pinf * 2.0d0
  a = dcmplx(1.0d0, nz)
  b = dcmplx(pinf, 0.0d0)
  call zrotg(a, b, c, s)
  call begin_test('scaled_g_inf')
  call print_bits('r', a_r, 2)
  call print_bits('c', [c], 1)
  call print_bits('s', s_r, 2)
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
