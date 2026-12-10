program test_zlansf
  use test_utils
  implicit none

  ! ZLANSF (norm of a complex symmetric matrix in RFP format) is not in
  ! reference LAPACK, so the reference value is ZLANSY on the dense matrix the
  ! RFP array (built by ZTRTTF) represents.

  ! One-norm battery: every column in turn holds the largest column sum
  call test_battery()

contains

  ! One-norm battery. For N = 3..6, every transr/uplo, and every entry (p,q)
  ! with p <= q, A has small entries everywhere, a dominant entry 12 - 9i
  ! (modulus 15) at (p,q) and (q,p), and, when p < q, 8 added to the real part
  ! of the diagonal of column b (b = p or b = q), so that column b holds the
  ! largest column sum and every WORK accumulation decides the result in some
  ! case.
  subroutine test_battery()
    complex*16 :: full(20,20), rfp(500)
    double precision :: work(50), result, zlansy
    character :: transr, uplo
    character(len=40) :: label
    integer :: n, p, q, ib, b, it, iu, info, k
    external :: zlansy

    k = 0
    do n = 3, 6
      do q = 1, n
        do p = 1, q
          do ib = 1, 2
            if (p == q .and. ib == 2) cycle
            if (p == q) then
              b = 0
            else if (ib == 1) then
              b = p
            else
              b = q
            end if
            call build_battery_matrix(n, p, q, b, full)
            do it = 1, 2
              do iu = 1, 2
                transr = 'N'
                if (it == 2) transr = 'C'
                uplo = 'L'
                if (iu == 2) uplo = 'U'
                ! The RFP array is what ZLANSF would read; ZLANSY reads the
                ! same triangle of the dense matrix.
                call ztrttf(transr, uplo, n, full, 20, rfp, info)
                result = zlansy('1', uplo, n, full, 20, work)
                k = k + 1
                write(label, '("battery_",I0)') k
                call begin_test(trim(label))
                call print_int('N', n)
                call print_int('p', p)
                call print_int('q', q)
                call print_int('b', b)
                call print_char('transr', transr)
                call print_char('uplo', uplo)
                call print_scalar('result', result)
                call end_test()
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine

  subroutine build_battery_matrix(n, p, q, b, h)
    integer, intent(in) :: n, p, q, b
    complex*16, intent(out) :: h(20,20)
    double precision :: re, im
    integer :: i, j

    h = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, j
        if (i == j) then
          re = 0.03125d0 * dble(mod(3*i, 7) + 1)
          im = 0.015625d0 * dble(mod(i, 3))
        else
          re = 0.0625d0 * dble(mod(5*i + 3*j, 13) + 1) * (-1.0d0)**(i+j)
          im = 0.03125d0 * dble(mod(2*i + 7*j, 11))
        end if
        h(i,j) = dcmplx(re, im)
        h(j,i) = h(i,j)
      end do
    end do
    h(p,q) = (12.0d0, -9.0d0)
    h(q,p) = (12.0d0, -9.0d0)
    if (b > 0) h(b,b) = h(b,b) + (8.0d0, 0.0d0)
  end subroutine

end program
