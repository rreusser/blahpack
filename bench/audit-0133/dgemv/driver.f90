program drv
  implicit none
  integer :: nc, k, hdr(6), m, n, lda, incx, incy, lenx, leny, nx, ny, na
  double precision :: ab(2)
  double precision, allocatable :: a(:), x(:), y(:)
  character(len=512) :: fin, fout
  character :: tr
  external dgemv
  call get_command_argument(1, fin)
  call get_command_argument(2, fout)
  open(10, file=fin, access='stream', form='unformatted', status='old')
  open(11, file=fout, access='stream', form='unformatted', status='replace')
  read(10) nc
  do k = 1, nc
    read(10) hdr
    read(10) ab
    m = hdr(2); n = hdr(3); lda = hdr(4); incx = hdr(5); incy = hdr(6)
    if (hdr(1) == 0) then
      tr = 'N'; lenx = n; leny = m
    else
      tr = 'T'; lenx = m; leny = n
    end if
    na = max(1, lda*n); nx = max(1, 1+(lenx-1)*abs(incx)); ny = max(1, 1+(leny-1)*abs(incy))
    allocate(a(na), x(nx), y(ny))
    read(10) a
    read(10) x
    read(10) y
    call dgemv(tr, m, n, ab(1), a, lda, x, incx, ab(2), y, incy)
    write(11) y
    deallocate(a, x, y)
  end do
end program
