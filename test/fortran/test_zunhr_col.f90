program test_zunhr_col
  use test_utils
  implicit none
  integer, parameter :: lwmax = 1024
  complex*16 :: a(400), tau(20), t(400), d(40), work(lwmax)
  double precision :: a_r(800), t_r(800), d_r(80)
  equivalence (a, a_r)
  equivalence (t, t_r)
  equivalence (d, d_r)
  integer :: info, m, n, nb, lda, ldt

  ! ---------- Test 1: M=5, N=3, NB=2 ----------
  m = 5; n = 3; nb = 2; lda = m; ldt = nb
  t = (0.0d0, 0.0d0); d = (0.0d0, 0.0d0)
  call make_q( m, n, a, lda, tau, work, lwmax )
  call begin_test('5x3_nb2')
  call print_array('q_in', a_r, 2*m*n)
  call zunhr_col( m, n, nb, a, lda, t, ldt, d, info )
  call print_array('a', a_r, 2*m*n)
  call print_array('t', t_r, 2*ldt*n)
  call print_array('d', d_r, 2*n)
  call print_int('info', info)
  call end_test()

  ! ---------- Test 2: M=6, N=3, NB=5 (NB > N; LDT = MIN(NB,N)) ----------
  ! LAPACK 3.12.1 bounds the zeroing loop by MIN(NB,N); 3.12.0 ran it to NB,
  ! writing past row LDT of T into the next column's upper triangle.
  m = 6; n = 3; nb = 5; lda = m; ldt = min( nb, n )
  t = (0.0d0, 0.0d0); d = (0.0d0, 0.0d0)
  call make_q( m, n, a, lda, tau, work, lwmax )
  call begin_test('6x3_nb5')
  call print_array('q_in', a_r, 2*m*n)
  call zunhr_col( m, n, nb, a, lda, t, ldt, d, info )
  call print_array('a', a_r, 2*m*n)
  call print_array('t', t_r, 2*ldt*n)
  call print_array('d', d_r, 2*n)
  call print_int('info', info)
  call end_test()

  ! ---------- Test 3: M=2, N=2, NB=2, Q = [[c, i s], [i s, c]], c = -0.6, s = -0.8 ----------
  ! D(2) = +1, so ZSCAL( 1, -CONE, T( 1, 2 ), 1 ) scales the purely imaginary
  ! U(1,2) = (0, -0.8): the real part of the result is -0 with -CONE = (-1, -0)
  ! and +0 with (-1, +0) (ticket 0147).
  m = 2; n = 2; nb = 2; lda = m; ldt = nb
  t = (0.0d0, 0.0d0); d = (0.0d0, 0.0d0)
  a(1) = (-0.6d0, 0.0d0); a(2) = (0.0d0, -0.8d0)
  a(3) = (0.0d0, -0.8d0); a(4) = (-0.6d0, 0.0d0)
  call begin_test('2x2_negcone')
  call print_array('q_in', a_r, 2*m*n)
  call zunhr_col( m, n, nb, a, lda, t, ldt, d, info )
  call print_array('a', a_r, 2*m*n)
  call print_array('t', t_r, 2*ldt*n)
  call print_array('d', d_r, 2*n)
  call print_int('info', info)
  call end_test()

contains

  subroutine make_q( mm, nn, aa, ld, tt, ww, lw )
    integer, intent(in)  :: mm, nn, ld, lw
    complex*16, intent(out)   :: aa(ld*nn), tt(nn), ww(lw)
    integer :: ii, jj, iinfo
    ! Build a deterministic tall-skinny complex matrix, then overwrite it
    ! with its orthonormal Q factor via ZGEQRF + ZUNGQR.
    do jj = 1, nn
      do ii = 1, mm
        aa((jj-1)*ld + ii) = dcmplx( sin( real(ii + 3*jj, 8) ) + 0.5d0 * cos( real(2*ii - jj, 8) ), &
                                     0.25d0 * cos( real(ii*jj, 8) ) )
      end do
    end do
    call zgeqrf( mm, nn, aa, ld, tt, ww, lw, iinfo )
    call zungqr( mm, nn, nn, aa, ld, tt, ww, lw, iinfo )
  end subroutine make_q

end program
