program drv
  implicit none
  integer :: hdr(8), u, v, ios, k, n, lda, ldb, m
  double precision :: alpha
  double precision, allocatable :: a(:), b(:)
  character :: side, uplo, transa, diag
  character(len=512) :: fin, fout
  call get_command_argument(1, fin)
  call get_command_argument(2, fout)
  open(newunit=u, file=trim(fin), access='stream', form='unformatted', status='old')
  open(newunit=v, file=trim(fout), access='stream', form='unformatted', status='replace')
  do
    read(u, iostat=ios) hdr
    if (ios /= 0) exit
    if (hdr(1) < 0) exit
    side = merge('L','R',hdr(1)==0); uplo = merge('U','L',hdr(2)==0)
    transa = 'N'; if (hdr(3)==1) transa='T'; if (hdr(3)==2) transa='C'
    diag = merge('N','U',hdr(4)==0)
    m = hdr(5); n = hdr(6); lda = hdr(7); ldb = hdr(8)
    k = merge(m, n, hdr(1)==0)
    read(u) alpha
    allocate(a(lda*max(k,1)), b(ldb*max(n,1)))
    read(u) a(1:lda*k)
    read(u) b(1:ldb*n)
    call ROUTINE(side, uplo, transa, diag, m, n, alpha, a, lda, b, ldb)
    write(v) b(1:ldb*n)
    deallocate(a, b)
  end do
  close(u); close(v)
end program
