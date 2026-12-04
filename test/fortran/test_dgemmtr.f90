program test_dgemmtr
  use test_utils
  implicit none

  ! Every case prints the inputs (A, B, C before the call; packed, column-major,
  ! tight leading dimensions) and C after the call, so the JS test reproduces
  ! the call exactly. The triangle of C that UPLO excludes is filled with the
  ! sentinel 999 and must come back unchanged.

  ! uplo x transa x transb, rectangular K /= N, alpha and beta "other"
  call run_case('upper_nn', 'U', 'N', 'N', 4, 3, 2.0d0, 0.5d0)
  call run_case('upper_nt', 'U', 'N', 'T', 4, 3, 2.0d0, 0.5d0)
  call run_case('upper_tn', 'U', 'T', 'N', 4, 3, 2.0d0, 0.5d0)
  call run_case('upper_tt', 'U', 'T', 'T', 4, 3, 2.0d0, 0.5d0)
  call run_case('lower_nn', 'L', 'N', 'N', 4, 3, 2.0d0, 0.5d0)
  call run_case('lower_nt', 'L', 'N', 'T', 4, 3, 2.0d0, 0.5d0)
  call run_case('lower_tn', 'L', 'T', 'N', 4, 3, 2.0d0, 0.5d0)
  call run_case('lower_tt', 'L', 'T', 'T', 4, 3, 2.0d0, 0.5d0)

  ! K > N
  call run_case('upper_nn_k_gt_n', 'U', 'N', 'N', 3, 5, -1.5d0, 0.25d0)
  call run_case('lower_tt_k_gt_n', 'L', 'T', 'T', 3, 5, -1.5d0, 0.25d0)

  ! beta = 0 (C overwritten, NaN-free) and beta = 1 (no scaling)
  call run_case('upper_nn_beta0', 'U', 'N', 'N', 4, 3, 2.0d0, 0.0d0)
  call run_case('lower_nt_beta0', 'L', 'N', 'T', 4, 3, 2.0d0, 0.0d0)
  call run_case('upper_tn_beta0', 'U', 'T', 'N', 4, 3, 2.0d0, 0.0d0)
  call run_case('lower_tt_beta0', 'L', 'T', 'T', 4, 3, 2.0d0, 0.0d0)
  call run_case('upper_nn_beta1', 'U', 'N', 'N', 4, 3, 2.0d0, 1.0d0)
  call run_case('lower_nt_beta1', 'L', 'N', 'T', 4, 3, 2.0d0, 1.0d0)
  call run_case('upper_tn_beta1', 'U', 'T', 'N', 4, 3, 2.0d0, 1.0d0)
  call run_case('lower_tt_beta1', 'L', 'T', 'T', 4, 3, 2.0d0, 1.0d0)

  ! alpha = 1
  call run_case('lower_nn_alpha1', 'L', 'N', 'N', 4, 3, 1.0d0, 0.5d0)

  ! alpha = 0: beta = 0, 1, other
  call run_case('upper_alpha0_beta0', 'U', 'N', 'N', 4, 3, 0.0d0, 0.0d0)
  call run_case('lower_alpha0_beta0', 'L', 'N', 'N', 4, 3, 0.0d0, 0.0d0)
  call run_case('upper_alpha0_beta1', 'U', 'N', 'N', 4, 3, 0.0d0, 1.0d0)
  call run_case('upper_alpha0_beta', 'U', 'T', 'T', 4, 3, 0.0d0, 3.0d0)
  call run_case('lower_alpha0_beta', 'L', 'T', 'T', 4, 3, 0.0d0, 3.0d0)

  ! K = 0: only the beta scaling of the triangle
  call run_case('upper_k0', 'U', 'N', 'N', 4, 0, 2.0d0, 3.0d0)
  call run_case('lower_k0_t', 'L', 'T', 'T', 4, 0, 2.0d0, 3.0d0)
  call run_case('lower_k0_beta0', 'L', 'N', 'T', 4, 0, 2.0d0, 0.0d0)

  ! N = 1 and N = 0
  call run_case('upper_n1', 'U', 'T', 'N', 1, 3, 2.0d0, 0.5d0)
  call run_case('lower_n1', 'L', 'N', 'T', 1, 3, 2.0d0, 0.5d0)
  call run_case('n0', 'U', 'N', 'N', 0, 3, 2.0d0, 0.5d0)

contains

  subroutine run_case(name, uplo, ta, tb, n, k, alpha, beta)
    character(*), intent(in) :: name
    character, intent(in) :: uplo, ta, tb
    integer, intent(in) :: n, k
    double precision, intent(in) :: alpha, beta
    double precision :: a(25), b(25), c(25), c0(25)
    integer :: nra, nca, nrb, ncb, lda, ldb, ldc, i, j

    if (ta == 'N') then
      nra = n; nca = k
    else
      nra = k; nca = n
    end if
    if (tb == 'N') then
      nrb = k; ncb = n
    else
      nrb = n; ncb = k
    end if
    lda = max(1, nra); ldb = max(1, nrb); ldc = max(1, n)

    a = 0.0d0; b = 0.0d0; c = 0.0d0
    do j = 1, nca
      do i = 1, nra
        a(i + (j-1)*lda) = sin(dble(3*i + 7*j)) * 2.0d0
      end do
    end do
    do j = 1, ncb
      do i = 1, nrb
        b(i + (j-1)*ldb) = cos(dble(5*i + 2*j)) * 1.5d0
      end do
    end do
    do j = 1, n
      do i = 1, n
        if ((uplo == 'U' .and. i <= j) .or. (uplo == 'L' .and. i >= j)) then
          c(i + (j-1)*ldc) = dble(i) - 0.5d0*dble(j) + 0.25d0
        else
          c(i + (j-1)*ldc) = 999.0d0
        end if
      end do
    end do
    c0 = c

    call dgemmtr(uplo, ta, tb, n, k, alpha, a, lda, b, ldb, beta, c, ldc)

    call begin_test(name)
    call print_int('N', n)
    call print_int('K', k)
    call print_scalar('alpha', alpha)
    call print_scalar('beta', beta)
    call print_array('A', a, nra*nca)
    call print_array('B', b, nrb*ncb)
    call print_array('C0', c0, n*n)
    call print_array('C', c, n*n)
    call end_test()
  end subroutine

end program
