program test_dlansf
  use test_utils
  implicit none

  ! Test all 8 dispatch paths (2 noe x 2 ifm x 2 ilu) for each of 4 norms.
  ! Use DTRTTF to build RFP arrays from full symmetric matrices.

  ! Odd N=5, Even N=4
  call test_all_combos(5, 'odd5')
  call test_all_combos(4, 'even4')

  ! Edge cases
  call test_n_zero()
  call test_n_one()

  ! Larger odd N=7 for extra coverage
  call test_all_combos(7, 'odd7')

  ! One-norm battery: every column in turn holds the largest column sum
  call test_battery()

contains

  subroutine test_all_combos(n, prefix)
    integer, intent(in) :: n
    character(len=*), intent(in) :: prefix
    character :: transr, uplo
    character(len=80) :: label
    integer :: it, iu

    do it = 1, 2
      do iu = 1, 2
        if (it == 1) then
          transr = 'N'
        else
          transr = 'T'
        end if
        if (iu == 1) then
          uplo = 'L'
        else
          uplo = 'U'
        end if

        ! Max norm
        write(label, '(A,"_",A1,A1,"_max")') trim(prefix), transr, uplo
        call test_one(n, transr, uplo, 'M', trim(label))

        ! One norm
        write(label, '(A,"_",A1,A1,"_one")') trim(prefix), transr, uplo
        call test_one(n, transr, uplo, '1', trim(label))

        ! Infinity norm
        write(label, '(A,"_",A1,A1,"_inf")') trim(prefix), transr, uplo
        call test_one(n, transr, uplo, 'I', trim(label))

        ! Frobenius norm
        write(label, '(A,"_",A1,A1,"_frob")') trim(prefix), transr, uplo
        call test_one(n, transr, uplo, 'F', trim(label))
      end do
    end do
  end subroutine

  subroutine test_one(n, transr, uplo, norm, label)
    integer, intent(in) :: n
    character, intent(in) :: transr, uplo, norm
    character(len=*), intent(in) :: label
    double precision :: full(20,20), rfp(500), work(50)
    double precision :: result, dlansf
    integer :: info, nt
    external :: dlansf

    nt = n * (n + 1) / 2

    call build_sym_matrix(n, full)
    call dtrttf(transr, uplo, n, full, 20, rfp, info)
    if (info /= 0) then
      print *, 'DTRTTF failed: ', label, ' info=', info
      stop
    end if

    result = dlansf(norm, transr, uplo, n, rfp, work)

    call begin_test(label)
    call print_array('input', rfp, nt)
    call print_scalar('result', result)
    call end_test()
  end subroutine

  subroutine build_sym_matrix(n, h)
    integer, intent(in) :: n
    double precision, intent(out) :: h(20,20)
    integer :: i, j

    h = 0.0d0
    ! Fill with a deterministic symmetric matrix
    do i = 1, n
      do j = 1, n
        if (i == j) then
          h(i,j) = dble(n + i)
        else
          h(i,j) = dble(i + j) * 0.5d0 * (-1.0d0)**(i+j)
        end if
      end do
    end do
  end subroutine

  subroutine test_n_zero()
    double precision :: rfp(1), work(1), result, dlansf
    external :: dlansf

    result = dlansf('M', 'N', 'L', 0, rfp, work)
    call begin_test('n_zero_max')
    call print_scalar('result', result)
    call end_test()

    result = dlansf('1', 'N', 'L', 0, rfp, work)
    call begin_test('n_zero_one')
    call print_scalar('result', result)
    call end_test()

    result = dlansf('F', 'N', 'L', 0, rfp, work)
    call begin_test('n_zero_frob')
    call print_scalar('result', result)
    call end_test()
  end subroutine

  subroutine test_n_one()
    double precision :: rfp(1), work(1), result, dlansf
    external :: dlansf

    rfp(1) = -7.5d0

    result = dlansf('M', 'N', 'L', 1, rfp, work)
    call begin_test('n_one_max')
    call print_array('input', rfp, 1)
    call print_scalar('result', result)
    call end_test()

    result = dlansf('1', 'N', 'L', 1, rfp, work)
    call begin_test('n_one_one')
    call print_array('input', rfp, 1)
    call print_scalar('result', result)
    call end_test()

    result = dlansf('F', 'N', 'L', 1, rfp, work)
    call begin_test('n_one_frob')
    call print_array('input', rfp, 1)
    call print_scalar('result', result)
    call end_test()
  end subroutine

  ! One-norm battery. For N = 3..6, every transr/uplo, and every entry (p,q)
  ! with p <= q, A has small entries everywhere, a dominant entry 16 at (p,q)
  ! and (q,p), and, when p < q, a boost of 8 on the diagonal of column b
  ! (b = p or b = q), so that column b holds the largest column sum and every
  ! WORK accumulation decides the result in some case.
  subroutine test_battery()
    double precision :: full(20,20), rfp(500), work(50), result, dlansf
    character :: transr, uplo
    character(len=40) :: label
    integer :: n, p, q, ib, b, it, iu, info, k
    external :: dlansf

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
                if (it == 2) transr = 'T'
                uplo = 'L'
                if (iu == 2) uplo = 'U'
                call dtrttf(transr, uplo, n, full, 20, rfp, info)
                result = dlansf('1', transr, uplo, n, rfp, work)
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
    double precision, intent(out) :: h(20,20)
    integer :: i, j

    h = 0.0d0
    do j = 1, n
      do i = 1, j
        if (i == j) then
          h(i,j) = 0.03125d0 * dble(mod(3*i, 7) + 1)
        else
          h(i,j) = 0.0625d0 * dble(mod(5*i + 3*j, 13) + 1) * (-1.0d0)**(i+j)
        end if
        h(j,i) = h(i,j)
      end do
    end do
    h(p,q) = 16.0d0
    h(q,p) = 16.0d0
    if (b > 0) h(b,b) = h(b,b) + 8.0d0
  end subroutine

end program
