program test_zgemmtr
  use test_utils
  implicit none
  integer, parameter :: LD = 6
  complex*16 :: a(LD,LD), b(LD,LD), c(LD,LD), alpha, beta, betas(3)
  character :: uplos(2), trs(3)
  character(len=32) :: tname
  integer :: iu, ia, ib, ibeta

  uplos = (/ 'U', 'L' /)
  trs = (/ 'N', 'T', 'C' /)
  betas(1) = (0.0d0, 0.0d0)
  betas(2) = (1.0d0, 0.0d0)
  betas(3) = (0.3d0, -0.7d0)
  alpha = (0.5d0, -1.5d0)

  ! Every uplo x transa x transb x beta in {0, 1, other}; N=3, K=2 (K != N)
  do iu = 1, 2
    do ia = 1, 3
      do ib = 1, 3
        do ibeta = 1, 3
          call fill()
          write(tname, '(A,A,A,A,A,I1)') uplos(iu), '_', trs(ia), trs(ib), '_beta', ibeta
          call run(uplos(iu), trs(ia), trs(ib), 3, 2, alpha, betas(ibeta), trim(tname))
        end do
      end do
    end do
  end do

  ! K > N, complex beta, a few combinations
  call fill()
  call run('U', 'C', 'T', 2, 4, alpha, betas(3), 'U_CT_k_gt_n')
  call fill()
  call run('L', 'N', 'C', 2, 4, alpha, betas(3), 'L_NC_k_gt_n')

  ! alpha = 0
  call fill()
  call run('U', 'N', 'N', 3, 2, (0.0d0, 0.0d0), betas(1), 'U_alpha0_beta0')
  call fill()
  call run('L', 'N', 'N', 3, 2, (0.0d0, 0.0d0), betas(1), 'L_alpha0_beta0')
  call fill()
  call run('U', 'T', 'C', 3, 2, (0.0d0, 0.0d0), betas(3), 'U_alpha0_betaz')
  call fill()
  call run('L', 'C', 'N', 3, 2, (0.0d0, 0.0d0), betas(3), 'L_alpha0_betaz')
  call fill()
  call run('L', 'N', 'N', 3, 2, (0.0d0, 0.0d0), betas(2), 'L_alpha0_beta1')

  ! K = 0
  call fill()
  call run('U', 'N', 'N', 3, 0, alpha, betas(3), 'U_NN_k0')
  call fill()
  call run('L', 'C', 'T', 3, 0, alpha, betas(3), 'L_CT_k0')
  call fill()
  call run('U', 'T', 'N', 3, 0, alpha, betas(1), 'U_TN_k0_beta0')

  ! N = 0 and N = 1
  call fill()
  call run('U', 'N', 'N', 0, 2, alpha, betas(3), 'n0')
  call fill()
  call run('L', 'C', 'C', 1, 3, alpha, betas(3), 'L_CC_n1')

contains

  subroutine fill()
    integer :: i, j
    do j = 1, LD
      do i = 1, LD
        a(i,j) = cmplx(0.1d0*i + 0.3d0*j, 0.2d0*i - 0.1d0*j*j, kind=8)
        b(i,j) = cmplx(-0.2d0*i + 0.5d0*j, 0.15d0*i*j - 0.3d0, kind=8)
        c(i,j) = cmplx(1.0d0*i + 10.0d0*j, -1.0d0*i + 0.5d0*j, kind=8)
      end do
    end do
  end subroutine

  subroutine pack(name, x, m, n)
    character(*), intent(in) :: name
    complex*16, intent(in) :: x(LD,LD)
    integer, intent(in) :: m, n
    double precision :: t(2*LD*LD)
    integer :: i, j, p
    p = 0
    do j = 1, n
      do i = 1, m
        t(p+1) = dble(x(i,j))
        t(p+2) = aimag(x(i,j))
        p = p + 2
      end do
    end do
    call print_array(name, t, p)
  end subroutine

  subroutine run(uplo, ta, tb, n, k, al, be, name)
    character, intent(in) :: uplo, ta, tb
    integer, intent(in) :: n, k
    complex*16, intent(in) :: al, be
    character(*), intent(in) :: name
    integer :: ra, ca, rb, cb
    if (ta == 'N') then
      ra = n; ca = k
    else
      ra = k; ca = n
    end if
    if (tb == 'N') then
      rb = k; cb = n
    else
      rb = n; cb = k
    end if
    call begin_test(name)
    call pack('A', a, ra, ca)
    call pack('B', b, rb, cb)
    call pack('C0', c, n, n)
    call zgemmtr(uplo, ta, tb, n, k, al, a, LD, b, LD, be, c, LD)
    call pack('C', c, n, n)
    call end_test()
  end subroutine

end program
