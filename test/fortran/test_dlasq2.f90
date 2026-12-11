program test_dlasq2
  use test_utils
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf, ieee_is_nan, ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none

  double precision :: z(100)
  integer :: info, n, k

  ! ============================================================
  ! Test 1: N=0 — quick return
  ! ============================================================
  n = 0
  z = 0.0d0
  call dlasq2(n, z, info)

  call begin_test('n0')
  call print_int('info', info)
  call end_test()

  ! ============================================================
  ! Test 2: N=1
  ! ============================================================
  n = 1
  z = 0.0d0
  z(1) = 4.0d0
  call dlasq2(n, z, info)

  call begin_test('n1')
  call print_int('info', info)
  call print_array('z', z, 4)
  call end_test()

  ! ============================================================
  ! Test 3: N=2 — 2-by-2 case
  ! ============================================================
  n = 2
  z = 0.0d0
  z(1) = 4.0d0
  z(2) = 1.0d0
  z(3) = 3.0d0
  call dlasq2(n, z, info)

  call begin_test('n2')
  call print_int('info', info)
  call print_array('z', z, 8)
  call end_test()

  ! ============================================================
  ! Test 4: N=2 where z(3) > z(1) — swap case
  ! ============================================================
  n = 2
  z = 0.0d0
  z(1) = 2.0d0
  z(2) = 1.0d0
  z(3) = 5.0d0
  call dlasq2(n, z, info)

  call begin_test('n2_swap')
  call print_int('info', info)
  call print_array('z', z, 8)
  call end_test()

  ! ============================================================
  ! Test 5: N=3 — basic case
  ! ============================================================
  n = 3
  z = 0.0d0
  z(1) = 4.0d0
  z(2) = 1.0d0
  z(3) = 3.0d0
  z(4) = 0.5d0
  z(5) = 2.0d0
  call dlasq2(n, z, info)

  call begin_test('n3_basic')
  call print_int('info', info)
  call print_array('z', z, 12)
  call end_test()

  ! ============================================================
  ! Test 6: N=4 — larger case
  ! ============================================================
  n = 4
  z = 0.0d0
  z(1) = 4.0d0
  z(2) = 1.0d0
  z(3) = 3.0d0
  z(4) = 0.5d0
  z(5) = 5.0d0
  z(6) = 0.3d0
  z(7) = 2.0d0
  call dlasq2(n, z, info)

  call begin_test('n4_basic')
  call print_int('info', info)
  call print_array('z', z, 16)
  call end_test()

  ! ============================================================
  ! Test 7: N=3 diagonal case (all e = 0)
  ! ============================================================
  n = 3
  z = 0.0d0
  z(1) = 4.0d0
  z(2) = 0.0d0
  z(3) = 3.0d0
  z(4) = 0.0d0
  z(5) = 2.0d0
  call dlasq2(n, z, info)

  call begin_test('n3_diagonal')
  call print_int('info', info)
  call print_array('z', z, 10)
  call end_test()

  ! ============================================================
  ! Test 10: N=5 — larger case
  ! ============================================================
  n = 5
  z = 0.0d0
  z(1) = 9.0d0
  z(2) = 1.0d0
  z(3) = 8.0d0
  z(4) = 0.5d0
  z(5) = 7.0d0
  z(6) = 0.3d0
  z(7) = 6.0d0
  z(8) = 0.2d0
  z(9) = 5.0d0
  call dlasq2(n, z, info)

  call begin_test('n5_basic')
  call print_int('info', info)
  call print_array('z', z, 20)
  call end_test()

  ! ============================================================
  ! Test 11: N=3 with Z values that trigger reversal
  ! (small first, large last)
  ! ============================================================
  n = 3
  z = 0.0d0
  z(1) = 1.0d0
  z(2) = 0.5d0
  z(3) = 2.0d0
  z(4) = 0.3d0
  z(5) = 10.0d0
  call dlasq2(n, z, info)

  call begin_test('n3_reversal')
  call print_int('info', info)
  call print_array('z', z, 12)
  call end_test()

  ! ============================================================
  ! Test 12: N=4 with identity-like bidiagonal
  ! ============================================================
  n = 4
  z = 0.0d0
  z(1) = 1.0d0
  z(2) = 0.1d0
  z(3) = 1.0d0
  z(4) = 0.1d0
  z(5) = 1.0d0
  z(6) = 0.1d0
  z(7) = 1.0d0
  call dlasq2(n, z, info)

  call begin_test('n4_identity_like')
  call print_int('info', info)
  call print_array('z', z, 16)
  call end_test()

  ! ============================================================
  ! Test 13: N=2 with z(3)=0, z(2)=0 — edge case
  ! ============================================================
  n = 2
  z = 0.0d0
  z(1) = 4.0d0
  z(2) = 0.0d0
  z(3) = 3.0d0
  call dlasq2(n, z, info)

  call begin_test('n2_zero_offdiag')
  call print_int('info', info)
  call print_array('z', z, 8)
  call end_test()


  ! ============================================================
  ! Cases that reach the special branches (signed zeros, ties at the
  ! comparison boundaries, tiny e's that split, the safmin guards of the
  ! initial dqd pass, mid-iteration splits, subnormal, huge and Inf
  ! entries), compared bit for bit by the JS tests. The last case runs
  ! DLASQ2X (below), the reference DLASQ2 with its iteration limit
  ! NBIG = 100*( N0-I0+1 ) made NBIGF*( N0-I0+1 ), to reach INFO = 2.
  ! ============================================================

  ! n1_zero_q
  n = 1
  z = 0.0d0
  z(1) = 0.0d0
  call dlasq2(n, z, info)
  call begin_test('n1_zero_q')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n2_signed_zeros
  n = 2
  z = 0.0d0
  z(1) = 0.0d0
  z(2) = 0.0d0
  z(3) = sign( 0.0d0, -1.0d0 )
  call dlasq2(n, z, info)
  call begin_test('n2_signed_zeros')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n3_reversal_tie
  n = 3
  z = 0.0d0
  z(1) = 2.0d0
  z(2) = 1d-30
  z(3) = 4.0d0
  z(4) = 4.0d0
  z(5) = 3.0d0
  call dlasq2(n, z, info)
  call begin_test('n3_reversal_tie')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n4_safmin_tie
  n = 4
  z = 0.0d0
  z(1) = 1000.0d0
  z(2) = 1d-300
  z(3) = 1.3350443151043208d-307
  z(4) = 6.452714189670884d-307
  z(5) = 35.0d0
  z(6) = 1d300
  z(7) = 1.0d0
  call dlasq2(n, z, info)
  call begin_test('n4_safmin_tie')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n3_safmin_tie
  n = 3
  z = 0.0d0
  z(1) = 7.0d0
  z(2) = 18.0d0
  z(3) = 5.5626846462680035d-307
  z(4) = 1.0d0
  z(5) = 1.0d0
  call dlasq2(n, z, info)
  call begin_test('n3_safmin_tie')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n5_tol2_splits
  n = 5
  z = 0.0d0
  z(1) = 2.0d0
  z(2) = 1d-8
  z(3) = 1.0d0
  z(4) = 9.860761315262648d-28
  z(5) = 1.5d0
  z(6) = 1d-8
  z(7) = 8.0d0
  z(8) = 4.0d0
  z(9) = 2.5d0
  call dlasq2(n, z, info)
  call begin_test('n5_tol2_splits')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n8_initial_splits
  n = 8
  z = 0.0d0
  z(1) = 10.0d0
  z(2) = 1d-8
  z(3) = 3.0d0
  z(4) = 1.4791141972893971d-27
  z(5) = 6.0d0
  z(6) = 1.0d0
  z(7) = 100.0d0
  z(8) = 1d-200
  z(9) = 6.0d0
  z(10) = 1.4791141972893971d-27
  z(11) = 7.0d0
  z(12) = 0.0d0
  z(13) = 10.0d0
  z(14) = 1d-300
  z(15) = 0.0d0
  call dlasq2(n, z, info)
  call begin_test('n8_initial_splits')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n9_tol2_interior
  n = 9
  z = 0.0d0
  z(1) = 2.0d0
  z(2) = 1.0d0
  z(3) = 1.0d0
  z(4) = 2.0d0
  z(5) = 0.0d0
  z(6) = 1.9721522630525295d-27
  z(7) = 1.0d0
  z(8) = 9.860761315262648d-28
  z(9) = 0.5d0
  z(10) = 3.0d0
  z(11) = 1.0d0
  z(12) = 3.0d0
  z(13) = 2.0d0
  z(14) = 4.930380657631324d-28
  z(15) = 0.0d0
  z(16) = 3.0d0
  z(17) = 2.0d0
  call dlasq2(n, z, info)
  call begin_test('n9_tol2_interior')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n6_graded_a
  n = 6
  z = 0.0d0
  z(1) = 1.25d0
  z(2) = 80.0d0
  z(3) = 1.1920928955078125d-7
  z(4) = 4.76837158203125d-7
  z(5) = 1024.0d0
  z(6) = 0.00048828125d0
  z(7) = 0.0001220703125d0
  z(8) = 6.0d0
  z(9) = 0.00146484375d0
  z(10) = 1.0d0
  z(11) = 134217728.0d0
  call dlasq2(n, z, info)
  call begin_test('n6_graded_a')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n7_graded_b
  n = 7
  z = 0.0d0
  z(1) = 32768.0d0
  z(2) = 128.0d0
  z(3) = 5.960464477539062d-7
  z(4) = 0.000732421875d0
  z(5) = 768.0d0
  z(6) = 0.00002288818359375d0
  z(7) = 2.60770320892334d-8
  z(8) = 1073741824.0d0
  z(9) = 9663676416.0d0
  z(10) = 0.0000016689300537109375d0
  z(11) = 1.6298145055770874d-9
  z(12) = 0.017578125d0
  z(13) = 34359738368.0d0
  call dlasq2(n, z, info)
  call begin_test('n7_graded_b')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n8_graded_c
  n = 8
  z = 0.0d0
  z(1) = 128.0d0
  z(2) = 20971520.0d0
  z(3) = 1.4901161193847656d-8
  z(4) = 0.375d0
  z(5) = 41943040.0d0
  z(6) = 56.0d0
  z(7) = 8.940696716308594d-8
  z(8) = 402653184.0d0
  z(9) = 0.000001430511474609375d0
  z(10) = 0.0006103515625d0
  z(11) = 0.015625d0
  z(12) = 962072674304.0d0
  z(13) = 9663676416.0d0
  z(14) = 262144.0d0
  z(15) = 0.00000286102294921875d0
  call dlasq2(n, z, info)
  call begin_test('n8_graded_c')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n9_graded_d
  n = 9
  z = 0.0d0
  z(1) = 6144.0d0
  z(2) = 98304.0d0
  z(3) = 3.0d0
  z(4) = 0.0000057220458984375d0
  z(5) = 51539607552.0d0
  z(6) = 6291456.0d0
  z(7) = 0.01171875d0
  z(8) = 0.015625d0
  z(9) = 0.125d0
  z(10) = 0.000732421875d0
  z(11) = 412316860416.0d0
  z(12) = 112.0d0
  z(13) = 20480.0d0
  z(14) = 171798691840.0d0
  z(15) = 4.0d0
  z(16) = 2097152.0d0
  z(17) = 0.0000016689300537109375d0
  call dlasq2(n, z, info)
  call begin_test('n9_graded_d')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n10_graded_e
  n = 10
  z = 0.0d0
  z(1) = 8.940696716308594d-8
  z(2) = 100663296.0d0
  z(3) = 0.0234375d0
  z(4) = 0.0009765625d0
  z(5) = 32768.0d0
  z(6) = 4.6566128730773926d-9
  z(7) = 0.140625d0
  z(8) = 7516192768.0d0
  z(9) = 37748736.0d0
  z(10) = 262144.0d0
  z(11) = 131072.0d0
  z(12) = 0.03125d0
  z(13) = 0.078125d0
  z(14) = 17179869184.0d0
  z(15) = 3.725290298461914d-9
  z(16) = 0.0003662109375d0
  z(17) = 0.001953125d0
  z(18) = 50331648.0d0
  z(19) = 0.0078125d0
  call dlasq2(n, z, info)
  call begin_test('n10_graded_e')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n10_extreme_a
  n = 10
  z = 0.0d0
  z(1) = 1d-100
  z(2) = 1.0d0
  z(3) = 1.0d0
  z(4) = 1d-100
  z(5) = transfer( 1_int64, 0.0d0 )
  z(6) = 0.0d0
  z(7) = transfer( 1_int64, 0.0d0 )
  z(8) = 1.0d0
  z(9) = transfer( 2024_int64, 0.0d0 )
  z(10) = 1d300
  z(11) = 1d300
  z(12) = 6.675221575521604d-308
  z(13) = transfer( 2024_int64, 0.0d0 )
  z(14) = 1d-300
  z(15) = 6.675221575521604d-308
  z(16) = 3.0d0
  z(17) = 10000000000.0d0
  z(18) = 10000000000.0d0
  z(19) = transfer( 1_int64, 0.0d0 )
  call dlasq2(n, z, info)
  call begin_test('n10_extreme_a')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n10_extreme_b
  n = 10
  z = 0.0d0
  z(1) = 1d-300
  z(2) = 1.0d0
  z(3) = 0.0d0
  z(4) = 1d-300
  z(5) = 3.0d0
  z(6) = 1d-300
  z(7) = 1.0d0
  z(8) = 1d300
  z(9) = transfer( 2024_int64, 0.0d0 )
  z(10) = 1d-100
  z(11) = transfer( 2024_int64, 0.0d0 )
  z(12) = transfer( 2024_int64, 0.0d0 )
  z(13) = 6.675221575521604d-308
  z(14) = transfer( 1_int64, 0.0d0 )
  z(15) = 6.675221575521604d-308
  z(16) = 1.0d0
  z(17) = 1d-300
  z(18) = 1d300
  z(19) = transfer( 1_int64, 0.0d0 )
  call dlasq2(n, z, info)
  call begin_test('n10_extreme_b')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n10_extreme_c
  n = 10
  z = 0.0d0
  z(1) = 1d-200
  z(2) = 1d200
  z(3) = 1d-100
  z(4) = 1.0d0
  z(5) = 1d-200
  z(6) = 1d-300
  z(7) = transfer( 1_int64, 0.0d0 )
  z(8) = 6.675221575521604d-308
  z(9) = 3.0d0
  z(10) = transfer( 2024_int64, 0.0d0 )
  z(11) = 3.0d0
  z(12) = transfer( 2024_int64, 0.0d0 )
  z(13) = 3.0d0
  z(14) = 2.2250738585072014d-308
  z(15) = transfer( 2024_int64, 0.0d0 )
  z(16) = transfer( 1_int64, 0.0d0 )
  z(17) = transfer( 1_int64, 0.0d0 )
  z(18) = 1d300
  z(19) = 3.0d0
  call dlasq2(n, z, info)
  call begin_test('n10_extreme_c')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n10_subnormal_scale
  n = 10
  z = 0.0d0
  z(1) = transfer( 67108864_int64, 0.0d0 )
  z(2) = transfer( 4194304_int64, 0.0d0 )
  z(3) = transfer( 4194304_int64, 0.0d0 )
  z(4) = transfer( 2097152_int64, 0.0d0 )
  z(5) = transfer( 167772160_int64, 0.0d0 )
  z(6) = transfer( 16777216_int64, 0.0d0 )
  z(7) = transfer( 786432_int64, 0.0d0 )
  z(8) = transfer( 25165824_int64, 0.0d0 )
  z(9) = transfer( 917504_int64, 0.0d0 )
  z(10) = transfer( 2097152_int64, 0.0d0 )
  z(11) = transfer( 2097152_int64, 0.0d0 )
  z(12) = transfer( 786432_int64, 0.0d0 )
  z(13) = transfer( 335544320_int64, 0.0d0 )
  z(14) = transfer( 50331648_int64, 0.0d0 )
  z(15) = transfer( 134217728_int64, 0.0d0 )
  z(16) = transfer( 16777216_int64, 0.0d0 )
  z(17) = transfer( 603979776_int64, 0.0d0 )
  z(18) = transfer( 2097152_int64, 0.0d0 )
  z(19) = transfer( 33554432_int64, 0.0d0 )
  call dlasq2(n, z, info)
  call begin_test('n10_subnormal_scale')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n8_inf_entries
  n = 8
  z = 0.0d0
  z(1) = sign( 0.0d0, -1.0d0 )
  z(2) = 0.0d0
  z(3) = 1.0d0
  z(4) = 0.0d0
  z(5) = sign( 0.0d0, -1.0d0 )
  z(6) = ieee_value( 0.0d0, ieee_positive_inf )
  z(7) = 1.0d0
  z(8) = ieee_value( 0.0d0, ieee_positive_inf )
  z(9) = 0.0d0
  z(10) = 2.0d0
  z(11) = 0.0d0
  z(12) = 0.0d0
  z(13) = ieee_value( 0.0d0, ieee_positive_inf )
  z(14) = 1.0d0
  z(15) = sign( 0.0d0, -1.0d0 )
  call dlasq2(n, z, info)
  call begin_test('n8_inf_entries')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n7_iteration_limit_two_blocks
  n = 7
  z = 0.0d0
  z(1) = 0.25d0
  z(2) = 0.5d0
  z(3) = 2.0d0
  z(4) = 0.25d0
  z(5) = 4.0d0
  z(6) = 2.0d0
  z(7) = 4.0d0
  z(8) = 1d-300
  z(9) = 3.0d0
  z(10) = 1d-300
  z(11) = 1.0d0
  z(12) = 2.0d0
  z(13) = 4.0d0
  call dlasq2x(n, z, info, 1)
  call begin_test('n7_iteration_limit_two_blocks')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n5_iteration_limit_restore_two_passes: a split with SIGMA = 0 leaves the marker Z(4*N1-1) = -0 under
  ! the last block and a nonzero Z(4*N1); INFO = 2 then takes a second
  ! restore pass over I0..N0 with SIGMA = -Z(4*N1-1) (ticket 0059)
  n = 5
  z = 0.0d0
  z(1) = 512.0d0
  z(2) = 0.015625d0
  z(3) = 0.03125d0
  z(4) = 2.384185791015625d-7
  z(5) = 4.0d0
  z(6) = 4194304.0d0
  z(7) = 0.03125d0
  z(8) = 2.0d0
  z(9) = 524288.0d0
  call dlasq2x(n, z, info, 1)
  call begin_test('n5_iteration_limit_restore_two_passes')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()


  ! n7_iteration_limit_restore_two_passes: a split with SIGMA = 0 leaves the marker Z(4*N1-1) = -0 under
  ! the last block and a nonzero Z(4*N1); INFO = 2 then takes a second
  ! restore pass over I0..N0 with SIGMA = -Z(4*N1-1) (ticket 0059)
  n = 7
  z = 0.0d0
  z(1) = 4096.0d0
  z(2) = 4096.0d0
  z(3) = 3.725290298461914d-9
  z(4) = 1.1920928955078125d-7
  z(5) = 1.0d0
  z(6) = 1.9073486328125d-6
  z(7) = 1.220703125d-4
  z(8) = 8.0d0
  z(9) = 8388608.0d0
  z(10) = 9.313225746154785d-10
  z(11) = 1024.0d0
  z(12) = 2097152.0d0
  z(13) = 0.03125d0
  call dlasq2x(n, z, info, 1)
  call begin_test('n7_iteration_limit_restore_two_passes')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n6_iteration_limit_restore_zero_shift: as above, with I0 = 2, where the
  ! second restore pass, with SIGMA = +0, still changes Z by rounding
  ! ((q + 0 + e) - e' /= q): the scan must pass the -0 marker and reach I1 = 1
  n = 6
  z = 0.0d0
  z(1) = 3.3d6
  z(2) = 5.8d-5
  z(3) = 1.9d-16
  z(4) = 1.3d-26
  z(5) = 4.0d-6
  z(6) = 1.5d4
  z(7) = 3.5d-3
  z(8) = 2.2d0
  z(9) = 2.4d11
  z(10) = 1.1d-14
  z(11) = 7.3d-11
  call dlasq2x(n, z, info, 1)
  call begin_test('n6_iteration_limit_restore_zero_shift')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! n5_flip_tie: after the two initial dqd passes, the smallest d of the
  ! flip test (DEEMIN, at KMIN = 2) equals HALF*Z(4*N0-3) exactly, so the
  ! qd array is flipped (PP = 2); z(9) = q(5) was solved for the tie
  n = 5
  z = 0.0d0
  z(1) = 1.0d0
  z(2) = 0.28d0
  z(3) = 0.97d0
  z(4) = 0.037d0
  z(5) = 2.0d0
  z(6) = 0.31d0
  z(7) = 7.2d0
  z(8) = 0.1d0
  z(9) = 1.4721828323228852d0
  call dlasq2(n, z, info)
  call begin_test('n5_flip_tie')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()

  ! Test: N=10 random qd array on which DLASQ5 sets its in/out TAU to zero
  ! (TAU < EPS*(SIGMA+TAU)/2) and DLASQ3 then updates SIGMA with that zero;
  ! a caller that kept the nonzero TAU differs from the reference in the last bits
  n = 10
  z = 0.0d0
  z(1) = 0.7759037971496582d0
  z(2) = 0.013742121243110033d0
  z(3) = 2.720310425758362d0
  z(4) = 0.6032981841214562d0
  z(5) = 1.0236065149307252d0
  z(6) = 0.04731882806201138d0
  z(7) = 2.6397154092788697d0
  z(8) = 0.2357449206574219d0
  z(9) = 0.4332000970840454d0
  z(10) = 0.0837172364252444d0
  z(11) = 0.37637553215026853d0
  z(12) = 0.21761050135189094d0
  z(13) = 1.2987732648849488d0
  z(14) = 0.2346139523871993d0
  z(15) = 0.862424349784851d0
  z(16) = 0.00624104981898627d0
  z(17) = 1.3011593580245973d0
  z(18) = 0.010697407925129477d0
  z(19) = 2.932300066947937d0
  call dlasq2(n, z, info)
  call begin_test('n10_tau_zeroed')
  call print_int('info', info)
  call print_finite(z, 4*n)
  call end_test()



contains

  ! Prints Z(1:n) with each non-finite entry replaced by 0, and 'zclass'
  ! (0 finite, 1 +Inf, 2 -Inf, 3 NaN), since Inf and NaN are not JSON.
  subroutine print_finite(z, n)
    integer, intent(in) :: n
    double precision, intent(in) :: z(n)
    double precision :: v(n)
    integer :: c(n), i
    do i = 1, n
      if (ieee_is_nan(z(i))) then
        v(i) = 0.0d0; c(i) = 3
      else if (.not. ieee_is_finite(z(i))) then
        v(i) = 0.0d0
        if (z(i) > 0.0d0) then
          c(i) = 1
        else
          c(i) = 2
        end if
      else
        v(i) = z(i); c(i) = 0
      end if
    end do
    call print_array('z', v, n)
    call print_int_array('zclass', c, n)
  end subroutine

end program

! DLASQ2X: the reference DLASQ2 (LAPACK 3.12.1, SRC/dlasq2.f; comments
! removed, fixed form converted to free form) with one change: the dqds
! iteration limit NBIG = 100*( N0-I0+1 ) is NBIGF*( N0-I0+1 ), so a test
! can reach the INFO = 2 exit, as the JS tests do with NBIG_FACTOR.
SUBROUTINE DLASQ2X( N, Z, INFO, NBIGF )
INTEGER            INFO, N, NBIGF
DOUBLE PRECISION   Z( * )
DOUBLE PRECISION   CBIAS
PARAMETER          ( CBIAS = 1.50D0 )
DOUBLE PRECISION   ZERO, HALF, ONE, TWO, FOUR, HUNDRD
PARAMETER          ( ZERO = 0.0D0, HALF = 0.5D0, ONE = 1.0D0, &
     &                     TWO = 2.0D0, FOUR = 4.0D0, HUNDRD = 100.0D0 )
LOGICAL            IEEE
INTEGER            I0, I1, I4, IINFO, IPN4, ITER, IWHILA, IWHILB, &
     &                   K, KMIN, N0, N1, NBIG, NDIV, NFAIL, PP, SPLT, &
     &                   TTYPE
DOUBLE PRECISION   D, DEE, DEEMIN, DESIG, DMIN, DMIN1, DMIN2, DN, &
     &                   DN1, DN2, E, EMAX, EMIN, EPS, G, OLDEMN, QMAX, &
     &                   QMIN, S, SAFMIN, SIGMA, T, TAU, TEMP, TOL, &
     &                   TOL2, TRACE, ZMAX, TEMPE, TEMPQ
EXTERNAL           DLASQ3, DLASRT, XERBLA
INTEGER            ILAENV
DOUBLE PRECISION   DLAMCH
EXTERNAL           DLAMCH, ILAENV
INTRINSIC          ABS, DBLE, MAX, MIN, SQRT
INFO = 0
EPS = DLAMCH( 'Precision' )
SAFMIN = DLAMCH( 'Safe minimum' )
TOL = EPS*HUNDRD
TOL2 = TOL**2
IF( N.LT.0 ) THEN
INFO = -1
CALL XERBLA( 'DLASQ2', 1 )
RETURN
ELSE IF( N.EQ.0 ) THEN
RETURN
ELSE IF( N.EQ.1 ) THEN
IF( Z( 1 ).LT.ZERO ) THEN
INFO = -201
CALL XERBLA( 'DLASQ2', 2 )
END IF
RETURN
ELSE IF( N.EQ.2 ) THEN
IF( Z( 1 ).LT.ZERO ) THEN
INFO = -201
CALL XERBLA( 'DLASQ2', 2 )
RETURN
ELSE IF( Z( 2 ).LT.ZERO ) THEN
INFO = -202
CALL XERBLA( 'DLASQ2', 2 )
RETURN
ELSE IF( Z( 3 ).LT.ZERO ) THEN
INFO = -203
CALL XERBLA( 'DLASQ2', 2 )
RETURN
ELSE IF( Z( 3 ).GT.Z( 1 ) ) THEN
D = Z( 3 )
Z( 3 ) = Z( 1 )
Z( 1 ) = D
END IF
Z( 5 ) = Z( 1 ) + Z( 2 ) + Z( 3 )
IF( Z( 2 ).GT.Z( 3 )*TOL2 ) THEN
T = HALF*( ( Z( 1 )-Z( 3 ) )+Z( 2 ) )
S = Z( 3 )*( Z( 2 ) / T )
IF( S.LE.T ) THEN
S = Z( 3 )*( Z( 2 ) / ( T*( ONE+SQRT( ONE+S / T ) ) ) )
ELSE
S = Z( 3 )*( Z( 2 ) / ( T+SQRT( T )*SQRT( T+S ) ) )
END IF
T = Z( 1 ) + ( S+Z( 2 ) )
Z( 3 ) = Z( 3 )*( Z( 1 ) / T )
Z( 1 ) = T
END IF
Z( 2 ) = Z( 3 )
Z( 6 ) = Z( 2 ) + Z( 1 )
RETURN
END IF
Z( 2*N ) = ZERO
EMIN = Z( 2 )
QMAX = ZERO
ZMAX = ZERO
D = ZERO
E = ZERO
DO 10 K = 1, 2*( N-1 ), 2
IF( Z( K ).LT.ZERO ) THEN
INFO = -( 200+K )
CALL XERBLA( 'DLASQ2', 2 )
RETURN
ELSE IF( Z( K+1 ).LT.ZERO ) THEN
INFO = -( 200+K+1 )
CALL XERBLA( 'DLASQ2', 2 )
RETURN
END IF
D = D + Z( K )
E = E + Z( K+1 )
QMAX = MAX( QMAX, Z( K ) )
EMIN = MIN( EMIN, Z( K+1 ) )
ZMAX = MAX( QMAX, ZMAX, Z( K+1 ) )
10 CONTINUE
IF( Z( 2*N-1 ).LT.ZERO ) THEN
INFO = -( 200+2*N-1 )
CALL XERBLA( 'DLASQ2', 2 )
RETURN
END IF
D = D + Z( 2*N-1 )
QMAX = MAX( QMAX, Z( 2*N-1 ) )
ZMAX = MAX( QMAX, ZMAX )
IF( E.EQ.ZERO ) THEN
DO 20 K = 2, N
Z( K ) = Z( 2*K-1 )
20 CONTINUE
CALL DLASRT( 'D', N, Z, IINFO )
Z( 2*N-1 ) = D
RETURN
END IF
TRACE = D + E
IF( TRACE.EQ.ZERO ) THEN
Z( 2*N-1 ) = ZERO
RETURN
END IF
IEEE = ( ILAENV( 10, 'DLASQ2', 'N', 1, 2, 3, 4 ).EQ.1 )
DO 30 K = 2*N, 2, -2
Z( 2*K ) = ZERO
Z( 2*K-1 ) = Z( K )
Z( 2*K-2 ) = ZERO
Z( 2*K-3 ) = Z( K-1 )
30 CONTINUE
I0 = 1
N0 = N
IF( CBIAS*Z( 4*I0-3 ).LT.Z( 4*N0-3 ) ) THEN
IPN4 = 4*( I0+N0 )
DO 40 I4 = 4*I0, 2*( I0+N0-1 ), 4
TEMP = Z( I4-3 )
Z( I4-3 ) = Z( IPN4-I4-3 )
Z( IPN4-I4-3 ) = TEMP
TEMP = Z( I4-1 )
Z( I4-1 ) = Z( IPN4-I4-5 )
Z( IPN4-I4-5 ) = TEMP
40 CONTINUE
END IF
PP = 0
DO 80 K = 1, 2
D = Z( 4*N0+PP-3 )
DO 50 I4 = 4*( N0-1 ) + PP, 4*I0 + PP, -4
IF( Z( I4-1 ).LE.TOL2*D ) THEN
Z( I4-1 ) = -ZERO
D = Z( I4-3 )
ELSE
D = Z( I4-3 )*( D / ( D+Z( I4-1 ) ) )
END IF
50 CONTINUE
EMIN = Z( 4*I0+PP+1 )
D = Z( 4*I0+PP-3 )
DO 60 I4 = 4*I0 + PP, 4*( N0-1 ) + PP, 4
Z( I4-2*PP-2 ) = D + Z( I4-1 )
IF( Z( I4-1 ).LE.TOL2*D ) THEN
Z( I4-1 ) = -ZERO
Z( I4-2*PP-2 ) = D
Z( I4-2*PP ) = ZERO
D = Z( I4+1 )
ELSE IF( SAFMIN*Z( I4+1 ).LT.Z( I4-2*PP-2 ) .AND. &
     &               SAFMIN*Z( I4-2*PP-2 ).LT.Z( I4+1 ) ) THEN
TEMP = Z( I4+1 ) / Z( I4-2*PP-2 )
Z( I4-2*PP ) = Z( I4-1 )*TEMP
D = D*TEMP
ELSE
Z( I4-2*PP ) = Z( I4+1 )*( Z( I4-1 ) / Z( I4-2*PP-2 ) )
D = Z( I4+1 )*( D / Z( I4-2*PP-2 ) )
END IF
EMIN = MIN( EMIN, Z( I4-2*PP ) )
60 CONTINUE
Z( 4*N0-PP-2 ) = D
QMAX = Z( 4*I0-PP-2 )
DO 70 I4 = 4*I0 - PP + 2, 4*N0 - PP - 2, 4
QMAX = MAX( QMAX, Z( I4 ) )
70 CONTINUE
PP = 1 - PP
80 CONTINUE
TTYPE = 0
DMIN1 = ZERO
DMIN2 = ZERO
DN    = ZERO
DN1   = ZERO
DN2   = ZERO
G     = ZERO
TAU   = ZERO
ITER = 2
NFAIL = 0
NDIV = 2*( N0-I0 )
DO 160 IWHILA = 1, N + 1
IF( N0.LT.1 ) &
     &      GO TO 170
DESIG = ZERO
IF( N0.EQ.N ) THEN
SIGMA = ZERO
ELSE
SIGMA = -Z( 4*N0-1 )
END IF
IF( SIGMA.LT.ZERO ) THEN
INFO = 1
RETURN
END IF
EMAX = ZERO
IF( N0.GT.I0 ) THEN
EMIN = ABS( Z( 4*N0-5 ) )
ELSE
EMIN = ZERO
END IF
QMIN = Z( 4*N0-3 )
QMAX = QMIN
DO 90 I4 = 4*N0, 8, -4
IF( Z( I4-5 ).LE.ZERO ) &
     &         GO TO 100
IF( QMIN.GE.FOUR*EMAX ) THEN
QMIN = MIN( QMIN, Z( I4-3 ) )
EMAX = MAX( EMAX, Z( I4-5 ) )
END IF
QMAX = MAX( QMAX, Z( I4-7 )+Z( I4-5 ) )
EMIN = MIN( EMIN, Z( I4-5 ) )
90 CONTINUE
I4 = 4
100 CONTINUE
I0 = I4 / 4
PP = 0
IF( N0-I0.GT.1 ) THEN
DEE = Z( 4*I0-3 )
DEEMIN = DEE
KMIN = I0
DO 110 I4 = 4*I0+1, 4*N0-3, 4
DEE = Z( I4 )*( DEE /( DEE+Z( I4-2 ) ) )
IF( DEE.LE.DEEMIN ) THEN
DEEMIN = DEE
KMIN = ( I4+3 )/4
END IF
110 CONTINUE
IF( (KMIN-I0)*2.LT.N0-KMIN .AND. &
     &         DEEMIN.LE.HALF*Z(4*N0-3) ) THEN
IPN4 = 4*( I0+N0 )
PP = 2
DO 120 I4 = 4*I0, 2*( I0+N0-1 ), 4
TEMP = Z( I4-3 )
Z( I4-3 ) = Z( IPN4-I4-3 )
Z( IPN4-I4-3 ) = TEMP
TEMP = Z( I4-2 )
Z( I4-2 ) = Z( IPN4-I4-2 )
Z( IPN4-I4-2 ) = TEMP
TEMP = Z( I4-1 )
Z( I4-1 ) = Z( IPN4-I4-5 )
Z( IPN4-I4-5 ) = TEMP
TEMP = Z( I4 )
Z( I4 ) = Z( IPN4-I4-4 )
Z( IPN4-I4-4 ) = TEMP
120 CONTINUE
END IF
END IF
DMIN = -MAX( ZERO, QMIN-TWO*SQRT( QMIN )*SQRT( EMAX ) )
NBIG = NBIGF*( N0-I0+1 )
DO 140 IWHILB = 1, NBIG
IF( I0.GT.N0 ) &
     &         GO TO 150
CALL DLASQ3( I0, N0, Z, PP, DMIN, SIGMA, DESIG, QMAX, &
     &                   NFAIL, &
     &                   ITER, NDIV, IEEE, TTYPE, DMIN1, DMIN2, DN, DN1, &
     &                   DN2, G, TAU )
PP = 1 - PP
IF( PP.EQ.0 .AND. N0-I0.GE.3 ) THEN
IF( Z( 4*N0 ).LE.TOL2*QMAX .OR. &
     &             Z( 4*N0-1 ).LE.TOL2*SIGMA ) THEN
SPLT = I0 - 1
QMAX = Z( 4*I0-3 )
EMIN = Z( 4*I0-1 )
OLDEMN = Z( 4*I0 )
DO 130 I4 = 4*I0, 4*( N0-3 ), 4
IF( Z( I4 ).LE.TOL2*Z( I4-3 ) .OR. &
     &                   Z( I4-1 ).LE.TOL2*SIGMA ) THEN
Z( I4-1 ) = -SIGMA
SPLT = I4 / 4
QMAX = ZERO
EMIN = Z( I4+3 )
OLDEMN = Z( I4+4 )
ELSE
QMAX = MAX( QMAX, Z( I4+1 ) )
EMIN = MIN( EMIN, Z( I4-1 ) )
OLDEMN = MIN( OLDEMN, Z( I4 ) )
END IF
130 CONTINUE
Z( 4*N0-1 ) = EMIN
Z( 4*N0 ) = OLDEMN
I0 = SPLT + 1
END IF
END IF
140 CONTINUE
INFO = 2
I1 = I0
N1 = N0
145 CONTINUE
TEMPQ = Z( 4*I0-3 )
Z( 4*I0-3 ) = Z( 4*I0-3 ) + SIGMA
DO K = I0+1, N0
TEMPE = Z( 4*K-5 )
Z( 4*K-5 ) = Z( 4*K-5 ) * (TEMPQ / Z( 4*K-7 ))
TEMPQ = Z( 4*K-3 )
Z( 4*K-3 ) = Z( 4*K-3 ) + SIGMA + TEMPE - Z( 4*K-5 )
END DO
IF( I1.GT.1 ) THEN
N1 = I1-1
DO WHILE( ( I1.GE.2 ) .AND. ( Z(4*I1-5).GE.ZERO ) )
I1 = I1 - 1
END DO
SIGMA = -Z(4*N1-1)
GO TO 145
END IF
DO K = 1, N
Z( 2*K-1 ) = Z( 4*K-3 )
IF( K.LT.N0 ) THEN
Z( 2*K ) = Z( 4*K-1 )
ELSE
Z( 2*K ) = 0
END IF
END DO
RETURN
150 CONTINUE
160 CONTINUE
INFO = 3
RETURN
170 CONTINUE
DO 180 K = 2, N
Z( K ) = Z( 4*K-3 )
180 CONTINUE
CALL DLASRT( 'D', N, Z, IINFO )
E = ZERO
DO 190 K = N, 1, -1
E = E + Z( K )
190 CONTINUE
Z( 2*N+1 ) = TRACE
Z( 2*N+2 ) = E
Z( 2*N+3 ) = DBLE( ITER )
Z( 2*N+4 ) = DBLE( NDIV ) / DBLE( N**2 )
Z( 2*N+5 ) = HUNDRD*NFAIL / DBLE( ITER )
RETURN
END
