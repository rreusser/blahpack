program test_zlasr
  use test_utils
  implicit none
  integer, parameter :: m = 3, n = 4, lda = 3
  complex*16 :: a(lda, n), a0(lda, n)
  double precision :: a_r(2*lda*n)
  equivalence (a, a_r)
  double precision :: c(n), s(n), nz
  character :: sides(2), pivots(3), directs(2)
  integer :: i, j, k, l
  character(len=16) :: tname

  ! Every SIDE x PIVOT x DIRECT on a real-valued matrix stored as complex,
  ! with signed zeros: gfortran forms CTEMP*A( J, I ) as the complex product
  ! ( CTEMP, +0 )*A( J, I ) (ticket 0152). Printed as IEEE bit patterns.
  sides = (/ 'L', 'R' /)
  pivots = (/ 'V', 'T', 'B' /)
  directs = (/ 'F', 'B' /)
  nz = -0.0d0
  do j = 1, n
    do i = 1, m
      a0(i, j) = dcmplx(dble(mod(i + 2*j, 5) - 2), nz)
    end do
  end do
  a0(2, 2) = dcmplx(nz, 0.0d0)
  a0(1, 3) = dcmplx(0.0d0, 1.0d0)
  c = (/ -0.6d0, 0.0d0, 1.0d0, 0.8d0 /)
  s = (/ 0.8d0, -1.0d0, 0.0d0, nz /)
  do k = 1, 2
    do l = 1, 3
      do i = 1, 2
        a = a0
        call zlasr(sides(k), pivots(l), directs(i), m, n, c, s, a, lda)
        tname = 'zlasr_' // sides(k) // pivots(l) // directs(i)
        call begin_test(trim(tname))
        call print_bits('a', a_r, 2*lda*n)
        call end_test()
      end do
    end do
  end do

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
