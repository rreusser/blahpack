program drv
  implicit none
  integer :: ncase, ic, ta, tb, m, n, k, lda, ldb, ldc, na, nb, nc
  double precision :: alpha, beta
  double precision, allocatable :: a(:), b(:), c(:)
  character(len=1) :: tr(0:2) = (/ 'N', 'T', 'C' /)
  character(len=256) :: fin, fout
  call get_command_argument(1, fin)
  call get_command_argument(2, fout)
  open(10, file=fin, access='stream', form='unformatted', status='old')
  open(11, file=fout, access='stream', form='unformatted', status='replace')
  read(10) ncase
  do ic = 1, ncase
    read(10) ta, tb, m, n, k, lda, ldb, ldc, na, nb, nc
    read(10) alpha, beta
    allocate(a(na), b(nb), c(nc))
    read(10) a, b, c
    call dgemm(tr(ta), tr(tb), m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
    write(11) c
    deallocate(a, b, c)
  end do
  close(10); close(11)
end program
