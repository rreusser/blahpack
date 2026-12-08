program drv
  implicit none
  integer :: nc, c, iu, it, id, n, lda, incx, la, lx
  double precision, allocatable :: a(:), x(:)
  character :: uplo, trans, diag
  open(10, file=INFILE, access='stream', form='unformatted', status='old')
  open(11, file=OUTFILE, access='stream', form='unformatted', status='replace')
  read(10) nc
  do c = 1, nc
    read(10) iu, it, id, n, lda, incx, la, lx
    allocate(a(max(la,1)), x(max(lx,1)))
    if (la > 0) read(10) a(1:la)
    if (lx > 0) read(10) x(1:lx)
    uplo = 'L'; if (iu == 1) uplo = 'U'
    trans = 'N'; if (it == 1) trans = 'T'
    diag = 'U'; if (id == 1) diag = 'N'
    call ROUTINE(uplo, trans, diag, n, a, lda, x, incx)
    if (lx > 0) write(11) x(1:lx)
    deallocate(a, x)
  end do
  close(11)
end program
