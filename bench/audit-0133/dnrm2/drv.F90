program drv
  implicit none
  integer :: nc, c, n, incx, lx
  double precision, allocatable :: x(:)
  complex*16, allocatable :: z(:)
  double precision :: r
  double precision, external :: DNRM2, DZNRM2
  open(10, file='in.bin', access='stream', form='unformatted', status='old')
  open(11, file='out.bin', access='stream', form='unformatted', status='replace')
  read(10) nc
  do c = 1, nc
    read(10) n, incx, lx
#ifdef CPLX
    allocate(z(max(lx,1)))
    if (lx > 0) read(10) z(1:lx)
    r = DZNRM2(n, z, incx)
    deallocate(z)
#else
    allocate(x(max(lx,1)))
    if (lx > 0) read(10) x(1:lx)
    r = DNRM2(n, x, incx)
    deallocate(x)
#endif
    write(11) r
  end do
  close(11)
end program
