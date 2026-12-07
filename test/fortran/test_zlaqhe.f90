program test_zlaqhe
  use test_utils
  implicit none
  ! Signed-zero case (ticket 0152)
  complex*16 :: sz_a(30), sz_z(6)
  double precision :: sz_ar(60), sz_s(3), sz_c(3), sz_nz
  equivalence (sz_a, sz_ar)
  character :: sz_eq
  integer :: sz_k
  integer, parameter :: MAXN = 10
  complex*16 :: a(MAXN*MAXN)
  double precision :: a_r(2*MAXN*MAXN)
  equivalence (a, a_r)
  double precision :: s(MAXN)
  double precision :: scond, amax
  character :: equed
  integer :: n

  ! Test 1: upper triangle, equilibration needed (scond < 0.1)
  ! A = [[4, 1+i, 0], [1-i, 9, 1], [0, 1, 16]]
  n = 3
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (9.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (16.0d0, 0.0d0)
  s(1) = 0.5d0; s(2) = 1.0d0/3.0d0; s(3) = 0.25d0
  scond = 0.05d0
  amax = 16.0d0
  call zlaqhe('U', n, a, n, s, scond, amax, equed)
  call begin_test('upper_equil')
  call print_array('a', a_r, 2*n*n)
  call print_char('equed', equed)
  call end_test()

  ! Test 2: lower triangle, equilibration needed
  n = 3
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (9.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (16.0d0, 0.0d0)
  s(1) = 0.5d0; s(2) = 1.0d0/3.0d0; s(3) = 0.25d0
  scond = 0.05d0
  amax = 16.0d0
  call zlaqhe('L', n, a, n, s, scond, amax, equed)
  call begin_test('lower_equil')
  call print_array('a', a_r, 2*n*n)
  call print_char('equed', equed)
  call end_test()

  ! Test 3: no equilibration needed (scond >= 0.1, amax in range)
  n = 3
  a = (0.0d0, 0.0d0)
  a(1) = (4.0d0, 0.0d0);  a(4) = (1.0d0, 1.0d0);  a(7) = (0.0d0, 0.0d0)
  a(2) = (1.0d0, -1.0d0); a(5) = (9.0d0, 0.0d0);  a(8) = (1.0d0, 0.0d0)
  a(3) = (0.0d0, 0.0d0);  a(6) = (1.0d0, 0.0d0);  a(9) = (16.0d0, 0.0d0)
  s(1) = 1.0d0; s(2) = 1.0d0; s(3) = 1.0d0
  scond = 1.0d0
  amax = 16.0d0
  call zlaqhe('U', n, a, n, s, scond, amax, equed)
  call begin_test('no_equil')
  call print_array('a', a_r, 2*n*n)
  call print_char('equed', equed)
  call end_test()

  ! Test 4: n=0
  call zlaqhe('U', 0, a, 1, s, 1.0d0, 1.0d0, equed)
  call begin_test('n_zero')
  call print_char('equed', equed)
  call end_test()

  ! Test 5: n=1 upper, equilibration needed
  n = 1
  a(1) = (4.0d0, 0.0d0)
  s(1) = 0.5d0
  scond = 0.01d0
  amax = 4.0d0
  call zlaqhe('U', n, a, n, s, scond, amax, equed)
  call begin_test('n_one')
  call print_array('a', a_r, 2)
  call print_char('equed', equed)
  call end_test()

  ! Signed zeros (ticket 0152): gfortran forms S(I)*A(I,J) with a real S(I)
  ! as the complex product ( S(I), +0 )*A(I,J). Inputs are set at run time
  ! and outputs printed as IEEE bit patterns.
  sz_nz = -0.0d0
  sz_z(1) = dcmplx(1.0d0, sz_nz)
  sz_z(2) = dcmplx(sz_nz, sz_nz)
  sz_z(3) = dcmplx(sz_nz, 1.0d0)
  sz_z(4) = dcmplx(-1.0d0, sz_nz)
  sz_z(5) = dcmplx(2.0d0, -3.0d0)
  sz_z(6) = dcmplx(sz_nz, -2.0d0)
  sz_s(1) = 0.5d0; sz_s(2) = 4.0d0; sz_s(3) = 2.0d0
  sz_c(1) = 2.0d0; sz_c(2) = 0.25d0; sz_c(3) = 3.0d0
  call begin_test('signed_zeros')
  do sz_k = 1, 9
    sz_a(sz_k) = sz_z(mod(sz_k - 1, 6) + 1)
  end do
  call zlaqhe('U', 3, sz_a, 3, sz_s, 0.01d0, 5.0d0, sz_eq)
  call print_bits('a_upper', sz_ar, 18)
  do sz_k = 1, 9
    sz_a(sz_k) = sz_z(mod(sz_k - 1, 6) + 1)
  end do
  call zlaqhe('L', 3, sz_a, 3, sz_s, 0.01d0, 5.0d0, sz_eq)
  call print_bits('a_lower', sz_ar, 18)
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
