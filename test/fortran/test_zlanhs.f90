program test_zlanhs
  use test_utils
  implicit none

  double precision :: zlanhs, result, work(10)
  complex*16 :: a(25)

  a = (0.0d0, 0.0d0)
  a(1) = (1.0d0, 1.0d0); a(2) = (4.0d0, 2.0d0); a(3) = (0.0d0, 0.0d0)
  a(4) = (2.0d0, 0.0d0); a(5) = (5.0d0, 1.0d0); a(6) = (7.0d0, 3.0d0)
  a(7) = (3.0d0, 0.0d0); a(8) = (6.0d0, 0.0d0); a(9) = (8.0d0, 2.0d0)

  result = zlanhs('M', 3, a, 3, work)
  call begin_test('max_norm')
  call print_scalar('result', result)
  call end_test()

  result = zlanhs('1', 3, a, 3, work)
  call begin_test('one_norm')
  call print_scalar('result', result)
  call end_test()

  result = zlanhs('I', 3, a, 3, work)
  call begin_test('inf_norm')
  call print_scalar('result', result)
  call end_test()

  result = zlanhs('F', 3, a, 3, work)
  call begin_test('frob_norm')
  call print_scalar('result', result)
  call end_test()

  result = zlanhs('M', 0, a, 3, work)
  call begin_test('n_zero')
  call print_scalar('result', result)
  call end_test()

  call modulus_cases()

contains

  subroutine modulus_cases()
    ! Ticket 0146: complex modulus. Every stored entry is z0 = dcmplx( 2.6925073999222928d+57, 1.6816266569090004d+57 );
    ! |z0| by the runtime ABS (libm hypot) is 0x4BE02EEB2FBD5E1C, one ulp below
    ! the scaled formula mx*sqrt(1+(mn/mx)**2).
    complex*16, parameter :: z0 = dcmplx( 2.6925073999222928d+57, 1.6816266569090004d+57 )
    complex*16 :: am(3, 3)
    double precision :: wk(4), r
    double precision :: zlanhs
    external :: zlanhs
    character :: nm(3) = (/ 'M', '1', 'I' /)
    integer :: in
    am = z0
    do in = 1, 3
      r = zlanhs( nm(in), 3, am, 3, wk )
      call begin_test( 'modulus_' // nm(in) )
      call print_scalar( 'result', r )
      call end_test()
    end do
  end subroutine modulus_cases

end program
