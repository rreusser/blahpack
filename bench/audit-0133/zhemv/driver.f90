program drv
  implicit none
  integer :: nc, k, hdr(5), n, lda, incx, incy, nx, ny, na
  double precision :: ab(4)
  complex*16, allocatable :: a(:), x(:), y(:)
  character(len=512) :: fin, fout
  character :: ul
  external zhemv
  call get_command_argument(1, fin)
  call get_command_argument(2, fout)
  open(10, file=fin, access='stream', form='unformatted', status='old')
  open(11, file=fout, access='stream', form='unformatted', status='replace')
  read(10) nc
  do k = 1, nc
    read(10) hdr
    read(10) ab
    n = hdr(2); lda = hdr(3); incx = hdr(4); incy = hdr(5)
    if (hdr(1) == 0) then
      ul = 'U'
    else
      ul = 'L'
    end if
    na = max(1, lda*n); nx = max(1, 1+(n-1)*abs(incx)); ny = max(1, 1+(n-1)*abs(incy))
    allocate(a(na), x(nx), y(ny))
    read(10) a
    read(10) x
    read(10) y
    call zhemv(ul, n, dcmplx(ab(1),ab(2)), a, lda, x, incx, dcmplx(ab(3),ab(4)), y, incy)
    write(11) y
    deallocate(a, x, y)
  end do
end program
