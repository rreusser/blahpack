program test_zgtts2
  use test_utils
  implicit none
  double precision :: dl_r(20), d_r(20), du_r(20), du2_r(20), b_r(80), packed_r(80)
  complex*16 :: dl(10), d(10), du(10), du2(10), b(10, 4), packed(40)
  equivalence (dl, dl_r)
  equivalence (d, d_r)
  equivalence (du, du_r)
  equivalence (du2, du2_r)
  equivalence (b, b_r)
  equivalence (packed, packed_r)
  integer :: ipiv(10), info, n, nrhs, jj, ii, it, is
  double precision :: sc
  character(len=16) :: tname

  ! ============================================================
  ! Test 1: 5x5 no-transpose, single RHS, complex tridiag
  n = 5
  nrhs = 1
  dl(1) = (-1.0d0, 0.0d0); dl(2) = (-1.0d0, 0.0d0)
  dl(3) = (-1.0d0, 0.0d0); dl(4) = (-1.0d0, 0.0d0)
  d(1) = (2.0d0, 1.0d0); d(2) = (2.0d0, 1.0d0)
  d(3) = (2.0d0, 1.0d0); d(4) = (2.0d0, 1.0d0); d(5) = (2.0d0, 1.0d0)
  du(1) = (-1.0d0, 0.0d0); du(2) = (-1.0d0, 0.0d0)
  du(3) = (-1.0d0, 0.0d0); du(4) = (-1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0); b(2,1) = (0.0d0, 0.0d0)
  b(3,1) = (0.0d0, 0.0d0); b(4,1) = (0.0d0, 0.0d0); b(5,1) = (1.0d0, 0.0d0)

  call ZGTTRF(n, dl, d, du, du2, ipiv, info)
  call ZGTTS2(0, n, nrhs, dl, d, du, du2, ipiv, b, 10)
  ! Pack B columns contiguously
  do jj = 1, nrhs
    do ii = 1, n
      packed((jj-1)*n + ii) = b(ii, jj)
    end do
  end do
  call begin_test('notrans_single_rhs')
  call print_array('B', packed_r, 2*n*nrhs)
  call end_test()

  ! ============================================================
  ! Test 2: 5x5 transpose (itrans=1), single RHS
  dl(1) = (-1.0d0, 0.0d0); dl(2) = (-1.0d0, 0.0d0)
  dl(3) = (-1.0d0, 0.0d0); dl(4) = (-1.0d0, 0.0d0)
  d(1) = (2.0d0, 1.0d0); d(2) = (2.0d0, 1.0d0)
  d(3) = (2.0d0, 1.0d0); d(4) = (2.0d0, 1.0d0); d(5) = (2.0d0, 1.0d0)
  du(1) = (-1.0d0, 0.0d0); du(2) = (-1.0d0, 0.0d0)
  du(3) = (-1.0d0, 0.0d0); du(4) = (-1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0); b(2,1) = (0.0d0, 0.0d0)
  b(3,1) = (0.0d0, 0.0d0); b(4,1) = (0.0d0, 0.0d0); b(5,1) = (1.0d0, 0.0d0)

  call ZGTTRF(n, dl, d, du, du2, ipiv, info)
  call ZGTTS2(1, n, nrhs, dl, d, du, du2, ipiv, b, 10)
  do jj = 1, nrhs
    do ii = 1, n
      packed((jj-1)*n + ii) = b(ii, jj)
    end do
  end do
  call begin_test('trans_single_rhs')
  call print_array('B', packed_r, 2*n*nrhs)
  call end_test()

  ! ============================================================
  ! Test 3: 5x5 conjugate transpose (itrans=2), single RHS
  dl(1) = (-1.0d0, 0.0d0); dl(2) = (-1.0d0, 0.0d0)
  dl(3) = (-1.0d0, 0.0d0); dl(4) = (-1.0d0, 0.0d0)
  d(1) = (2.0d0, 1.0d0); d(2) = (2.0d0, 1.0d0)
  d(3) = (2.0d0, 1.0d0); d(4) = (2.0d0, 1.0d0); d(5) = (2.0d0, 1.0d0)
  du(1) = (-1.0d0, 0.0d0); du(2) = (-1.0d0, 0.0d0)
  du(3) = (-1.0d0, 0.0d0); du(4) = (-1.0d0, 0.0d0)
  b(1,1) = (1.0d0, 0.0d0); b(2,1) = (0.0d0, 0.0d0)
  b(3,1) = (0.0d0, 0.0d0); b(4,1) = (0.0d0, 0.0d0); b(5,1) = (1.0d0, 0.0d0)

  call ZGTTRF(n, dl, d, du, du2, ipiv, info)
  call ZGTTS2(2, n, nrhs, dl, d, du, du2, ipiv, b, 10)
  do jj = 1, nrhs
    do ii = 1, n
      packed((jj-1)*n + ii) = b(ii, jj)
    end do
  end do
  call begin_test('conjtrans_single_rhs')
  call print_array('B', packed_r, 2*n*nrhs)
  call end_test()

  ! ============================================================
  ! Test 4: 5x5 no-transpose, multiple RHS (2 columns)
  dl(1) = (-1.0d0, 0.0d0); dl(2) = (-1.0d0, 0.0d0)
  dl(3) = (-1.0d0, 0.0d0); dl(4) = (-1.0d0, 0.0d0)
  d(1) = (2.0d0, 1.0d0); d(2) = (2.0d0, 1.0d0)
  d(3) = (2.0d0, 1.0d0); d(4) = (2.0d0, 1.0d0); d(5) = (2.0d0, 1.0d0)
  du(1) = (-1.0d0, 0.0d0); du(2) = (-1.0d0, 0.0d0)
  du(3) = (-1.0d0, 0.0d0); du(4) = (-1.0d0, 0.0d0)
  nrhs = 2
  b(1,1) = (1.0d0, 0.0d0); b(2,1) = (0.0d0, 0.0d0)
  b(3,1) = (0.0d0, 0.0d0); b(4,1) = (0.0d0, 0.0d0); b(5,1) = (1.0d0, 0.0d0)
  b(1,2) = (1.0d0, 1.0d0); b(2,2) = (1.0d0, 1.0d0)
  b(3,2) = (1.0d0, 1.0d0); b(4,2) = (1.0d0, 1.0d0); b(5,2) = (1.0d0, 1.0d0)

  call ZGTTRF(n, dl, d, du, du2, ipiv, info)
  call ZGTTS2(0, n, nrhs, dl, d, du, du2, ipiv, b, 10)
  do jj = 1, nrhs
    do ii = 1, n
      packed((jj-1)*n + ii) = b(ii, jj)
    end do
  end do
  call begin_test('notrans_multi_rhs')
  call print_array('B', packed_r, 2*n*nrhs)
  call end_test()

  ! ============================================================
  ! Test 5: N=1
  n = 1; nrhs = 1
  d(1) = (5.0d0, 2.0d0)
  b(1,1) = (10.0d0, 4.0d0)
  call ZGTTRF(n, dl, d, du, du2, ipiv, info)
  call ZGTTS2(0, n, nrhs, dl, d, du, du2, ipiv, b, 10)
  do jj = 1, nrhs
    do ii = 1, n
      packed((jj-1)*n + ii) = b(ii, jj)
    end do
  end do
  call begin_test('n_one')
  call print_array('B', packed_r, 2*n*nrhs)
  call end_test()

  ! ============================================================
  ! Test 6: N=2, no-transpose
  n = 2; nrhs = 1
  dl(1) = (3.0d0, 1.0d0)
  d(1) = (4.0d0, 1.0d0); d(2) = (7.0d0, 2.0d0)
  du(1) = (1.0d0, 0.5d0)
  b(1,1) = (5.0d0, 1.0d0); b(2,1) = (10.0d0, 3.0d0)

  call ZGTTRF(n, dl, d, du, du2, ipiv, info)
  call ZGTTS2(0, n, nrhs, dl, d, du, du2, ipiv, b, 10)
  do jj = 1, nrhs
    do ii = 1, n
      packed((jj-1)*n + ii) = b(ii, jj)
    end do
  end do
  call begin_test('n_two_notrans')
  call print_array('B', packed_r, 2*n*nrhs)
  call end_test()

  ! ============================================================
  ! Test 7: 5x5 with pivoting forced, no-transpose
  n = 5; nrhs = 1
  dl(1) = (10.0d0, 1.0d0); dl(2) = (10.0d0, 1.0d0)
  dl(3) = (10.0d0, 1.0d0); dl(4) = (10.0d0, 1.0d0)
  d(1) = (1.0d0, 0.0d0); d(2) = (1.0d0, 0.0d0)
  d(3) = (1.0d0, 0.0d0); d(4) = (1.0d0, 0.0d0); d(5) = (1.0d0, 0.0d0)
  du(1) = (2.0d0, 0.5d0); du(2) = (2.0d0, 0.5d0)
  du(3) = (2.0d0, 0.5d0); du(4) = (2.0d0, 0.5d0)
  b(1,1) = (3.0d0, 1.0d0); b(2,1) = (13.0d0, 2.0d0)
  b(3,1) = (13.0d0, 2.0d0); b(4,1) = (13.0d0, 2.0d0); b(5,1) = (11.0d0, 1.0d0)

  call ZGTTRF(n, dl, d, du, du2, ipiv, info)
  call ZGTTS2(0, n, nrhs, dl, d, du, du2, ipiv, b, 10)
  do jj = 1, nrhs
    do ii = 1, n
      packed((jj-1)*n + ii) = b(ii, jj)
    end do
  end do
  call begin_test('pivot_notrans')
  call print_array('B', packed_r, 2*n*nrhs)
  call end_test()

  ! ============================================================
  ! Test 8: 5x5 with pivoting forced, conjugate transpose
  dl(1) = (10.0d0, 1.0d0); dl(2) = (10.0d0, 1.0d0)
  dl(3) = (10.0d0, 1.0d0); dl(4) = (10.0d0, 1.0d0)
  d(1) = (1.0d0, 0.0d0); d(2) = (1.0d0, 0.0d0)
  d(3) = (1.0d0, 0.0d0); d(4) = (1.0d0, 0.0d0); d(5) = (1.0d0, 0.0d0)
  du(1) = (2.0d0, 0.5d0); du(2) = (2.0d0, 0.5d0)
  du(3) = (2.0d0, 0.5d0); du(4) = (2.0d0, 0.5d0)
  b(1,1) = (3.0d0, 1.0d0); b(2,1) = (13.0d0, 2.0d0)
  b(3,1) = (13.0d0, 2.0d0); b(4,1) = (13.0d0, 2.0d0); b(5,1) = (11.0d0, 1.0d0)

  call ZGTTRF(n, dl, d, du, du2, ipiv, info)
  call ZGTTS2(2, n, nrhs, dl, d, du, du2, ipiv, b, 10)
  do jj = 1, nrhs
    do ii = 1, n
      packed((jj-1)*n + ii) = b(ii, jj)
    end do
  end do
  call begin_test('pivot_conjtrans')
  call print_array('B', packed_r, 2*n*nrhs)
  call end_test()

  ! ============================================================
  ! Tests 9-14: every entry scaled by 1e-160 (|D|**2 underflows) or
  ! 1e160 (|D|**2 overflows), mixed pivoting, two right-hand sides,
  ! for each of ITRANS = 0, 1, 2
  do is = 1, 2
    do it = 0, 2
      if ( is == 1 ) then
        sc = 1.0d-160
      else
        sc = 1.0d160
      end if
      n = 5; nrhs = 2
      dl(1) = sc*(10.0d0, 1.0d0); dl(2) = sc*(0.5d0, 0.25d0)
      dl(3) = sc*(10.0d0, -3.0d0); dl(4) = sc*(1.0d0, 2.0d0)
      d(1) = sc*(1.0d0, 0.0d0); d(2) = sc*(4.0d0, -1.0d0)
      d(3) = sc*(0.5d0, 0.5d0); d(4) = sc*(3.0d0, 1.0d0); d(5) = sc*(2.0d0, -2.0d0)
      du(1) = sc*(2.0d0, 0.5d0); du(2) = sc*(1.0d0, -1.0d0)
      du(3) = sc*(2.0d0, 0.5d0); du(4) = sc*(0.5d0, 1.5d0)
      b(1,1) = sc*(3.0d0, 1.0d0); b(2,1) = sc*(13.0d0, 2.0d0)
      b(3,1) = sc*(1.0d0, -2.0d0); b(4,1) = sc*(5.0d0, 2.0d0); b(5,1) = sc*(11.0d0, 1.0d0)
      b(1,2) = sc*(-1.0d0, 4.0d0); b(2,2) = sc*(2.0d0, 0.0d0)
      b(3,2) = sc*(0.0d0, 3.0d0); b(4,2) = sc*(-7.0d0, 1.0d0); b(5,2) = sc*(1.0d0, 1.0d0)
      call ZGTTRF(n, dl, d, du, du2, ipiv, info)
      call ZGTTS2(it, n, nrhs, dl, d, du, du2, ipiv, b, 10)
      do jj = 1, nrhs
        do ii = 1, n
          packed((jj-1)*n + ii) = b(ii, jj)
        end do
      end do
      if ( is == 1 ) then
        write(tname, '(A,I1)') 'tiny_itrans', it
      else
        write(tname, '(A,I1)') 'huge_itrans', it
      end if
      call begin_test(trim(tname))
      call print_int_array('ipiv', ipiv, n)
      call print_array('B', packed_r, 2*n*nrhs)
      call end_test()
    end do
  end do

end program
