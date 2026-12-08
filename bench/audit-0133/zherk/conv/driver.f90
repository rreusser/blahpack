program drv
  implicit none
  integer :: kid, iu, it, n, k, nra, ka, ios, lda
  character :: uplo, trans
  double precision :: alpha, beta, alr, ali
  double precision, allocatable :: A(:), B(:), C(:)
  complex*16, allocatable :: ZA(:), ZB(:), ZC(:)
  complex*16 :: zalpha
  character(len=512) :: fin, fout
  call get_command_argument(1, fin)
  call get_command_argument(2, fout)
  open(10, file=trim(fin), access='stream', form='unformatted', status='old')
  open(11, file=trim(fout), access='stream', form='unformatted', status='replace')
  do
    read(10, iostat=ios) kid, iu, it, n, k
    if (ios /= 0) exit
    uplo = 'U'
    if (iu == 1) uplo = 'L'
    if (it == 0) then
      trans = 'N'; nra = n; ka = k
    else
      if (kid >= 2) then
        trans = 'C'
      else
        trans = 'T'
      end if
      nra = k; ka = n
    end if
    lda = max(1, nra)
    if (kid <= 1) then
      read(10) alpha, beta
      allocate(A(lda*max(1,ka)), B(lda*max(1,ka)), C(max(1,n*n)))
      A = 0d0; B = 0d0; C = 0d0
      if (nra*ka > 0) read(10) A(1:nra*ka)
      if (kid == 1 .and. nra*ka > 0) read(10) B(1:nra*ka)
      if (n > 0) read(10) C(1:n*n)
      if (kid == 0) then
        call dsyrk(uplo, trans, n, k, alpha, A, lda, beta, C, max(1,n))
      else
        call dsyr2k(uplo, trans, n, k, alpha, A, lda, B, lda, beta, C, max(1,n))
      end if
      if (n > 0) write(11) C(1:n*n)
      deallocate(A, B, C)
    else
      if (kid == 2) then
        read(10) alpha, beta
      else
        read(10) alr, ali, beta
        zalpha = dcmplx(alr, ali)
      end if
      allocate(ZA(lda*max(1,ka)), ZB(lda*max(1,ka)), ZC(max(1,n*n)))
      ZA = 0; ZB = 0; ZC = 0
      if (nra*ka > 0) read(10) ZA(1:nra*ka)
      if (kid == 3 .and. nra*ka > 0) read(10) ZB(1:nra*ka)
      if (n > 0) read(10) ZC(1:n*n)
      if (kid == 2) then
        call zherk(uplo, trans, n, k, alpha, ZA, lda, beta, ZC, max(1,n))
      else
        call zher2k(uplo, trans, n, k, zalpha, ZA, lda, ZB, lda, beta, ZC, max(1,n))
      end if
      if (n > 0) write(11) ZC(1:n*n)
      deallocate(ZA, ZB, ZC)
    end if
  end do
  close(10); close(11)
end program
