program drv
  implicit none
  integer :: nc, k, hdr(6), m, n, lda, incx, incy, lenx, leny, nx, ny, na
  double precision :: ab(4)
  complex*16, allocatable :: a(:), x(:), y(:)
  character(len=512) :: fin, fout
  character :: tr
  external zgemv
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
      if (hdr(1) == 1) then
        tr = 'T'
      else
        tr = 'C'
      end if
      lenx = m; leny = n
    end if
    na = max(1, lda*n); nx = max(1, 1+(lenx-1)*abs(incx)); ny = max(1, 1+(leny-1)*abs(incy))
    allocate(a(na), x(nx), y(ny))
    read(10) a
    read(10) x
    read(10) y
    call zgemv(tr, m, n, dcmplx(ab(1),ab(2)), a, lda, x, incx, dcmplx(ab(3),ab(4)), y, incy)
    write(11) y
    deallocate(a, x, y)
  end do
end program
