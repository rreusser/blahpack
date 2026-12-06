program test_zgbsvx
  use test_utils
  implicit none
  ! Ticket 0146: complex modulus. A = [ p 0 ; z0 0 ] (N = 2, KL = 1, KU = 0)
  ! with p = a(1+i), a = 2.21d57, so IZAMAX pivots on p (|re|+|im| larger)
  ! while |z0| > |p|. U is singular at column 2 (INFO = 2), and
  ! RWORK(1) = ANORM / ZLANTB('M', U) = |z0| / |p|, with |z0| from the
  ! reference's ABS (libm hypot): 0x4BE02EEB2FBD5E1C.
  complex*16 :: ab(2, 2), afb(3, 2), b(2, 1), x(2, 1), work(4)
  double precision :: r(2), c(2), ferr(1), berr(1), rwork(4), rcond
  integer :: ipiv(2), info
  character :: equed
  external :: zgbsvx

  ab = (0.0d0, 0.0d0)
  ab(1, 1) = dcmplx( 2.21d57, 2.21d57 )
  ab(2, 1) = dcmplx( 2.6925073999222928d+57, 1.6816266569090004d+57 )
  b = (1.0d0, 0.0d0)
  equed = 'N'
  call zgbsvx( 'N', 'N', 2, 1, 0, 1, ab, 2, afb, 3, ipiv, equed, r, c, &
               b, 2, x, 2, rcond, ferr, berr, work, rwork, info )
  call begin_test( 'modulus_singular_rpvgrw' )
  call print_int( 'info', info )
  call print_scalar( 'rpvgrw', rwork(1) )
  call print_scalar( 'rcond', rcond )
  call end_test()
end program
