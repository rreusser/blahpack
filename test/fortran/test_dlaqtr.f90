program test_dlaqtr
  use test_utils
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  double precision :: T(4,4), B(4), X(8), WORK(4)
  double precision :: SCALE, W
  integer :: INFO, N
  logical :: LTRAN, LREAL
  ! Battery (ticket 0110): every LTRAN x LREAL over input families chosen to
  ! reach each scaling and perturbation branch, on real Schur forms with a
  ! 2x2 block first, in the middle, last, none, or as many as fit.
  integer :: iseed, fam, ic, itr, irl, irep, ik
  logical :: ltr, lrl
  integer, parameter :: ns(5) = (/ 1, 2, 3, 4, 7 /)

  ! Test 1: N=0 quick return
  N = 0
  LTRAN = .FALSE.; LREAL = .TRUE.
  W = 0.0d0; SCALE = -1.0d0; INFO = -1
  T = 0.0d0; B = 0.0d0; X = 0.0d0; WORK = 0.0d0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('n0_quick')
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 2: real, no-transpose, N=1
  N = 1
  LTRAN = .FALSE.; LREAL = .TRUE.
  T = 0.0d0; T(1,1) = 2.0d0
  B = 0.0d0; W = 0.0d0
  X = 0.0d0; X(1) = 6.0d0
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('real_notran_n1')
  call print_scalar('X1', X(1))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 3: real, no-transpose, N=3 upper triangular (no 2x2 blocks)
  N = 3
  LTRAN = .FALSE.; LREAL = .TRUE.
  T = 0.0d0
  T(1,1) = 2.0d0; T(1,2) = 1.0d0; T(1,3) = 3.0d0
  T(2,2) = 3.0d0; T(2,3) = -1.0d0
  T(3,3) = 4.0d0
  B = 0.0d0; W = 0.0d0
  X = 0.0d0
  X(1) = 10.0d0; X(2) = 5.0d0; X(3) = 8.0d0
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('real_notran_n3_triangular')
  call print_scalar('X1', X(1))
  call print_scalar('X2', X(2))
  call print_scalar('X3', X(3))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 4: real, transposed, same system
  N = 3
  LTRAN = .TRUE.; LREAL = .TRUE.
  T = 0.0d0
  T(1,1) = 2.0d0; T(1,2) = 1.0d0; T(1,3) = 3.0d0
  T(2,2) = 3.0d0; T(2,3) = -1.0d0
  T(3,3) = 4.0d0
  B = 0.0d0; W = 0.0d0
  X = 0.0d0
  X(1) = 10.0d0; X(2) = 5.0d0; X(3) = 8.0d0
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('real_trans_n3_triangular')
  call print_scalar('X1', X(1))
  call print_scalar('X2', X(2))
  call print_scalar('X3', X(3))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 5: real, no-transpose, N=3 with 2x2 block in bottom-right (Schur form)
  N = 3
  LTRAN = .FALSE.; LREAL = .TRUE.
  T = 0.0d0
  T(1,1) = 5.0d0; T(1,2) = 2.0d0; T(1,3) = 1.0d0
  T(2,2) = 1.0d0; T(2,3) = 3.0d0
  T(3,2) = -4.0d0; T(3,3) = 1.0d0
  B = 0.0d0; W = 0.0d0
  X = 0.0d0
  X(1) = 1.0d0; X(2) = 2.0d0; X(3) = 3.0d0
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('real_notran_n3_2x2block')
  call print_scalar('X1', X(1))
  call print_scalar('X2', X(2))
  call print_scalar('X3', X(3))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 6: real, transposed, with 2x2 block
  N = 3
  LTRAN = .TRUE.; LREAL = .TRUE.
  T = 0.0d0
  T(1,1) = 5.0d0; T(1,2) = 2.0d0; T(1,3) = 1.0d0
  T(2,2) = 1.0d0; T(2,3) = 3.0d0
  T(3,2) = -4.0d0; T(3,3) = 1.0d0
  B = 0.0d0; W = 0.0d0
  X = 0.0d0
  X(1) = 1.0d0; X(2) = 2.0d0; X(3) = 3.0d0
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('real_trans_n3_2x2block')
  call print_scalar('X1', X(1))
  call print_scalar('X2', X(2))
  call print_scalar('X3', X(3))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 7: complex, no-transpose, N=2 (strictly upper triangular)
  ! First block must be 1x1
  N = 2
  LTRAN = .FALSE.; LREAL = .FALSE.
  T = 0.0d0
  T(1,1) = 3.0d0; T(1,2) = 1.0d0
  T(2,2) = 2.0d0
  B = 0.0d0; B(1) = 0.5d0; B(2) = 0.25d0
  W = 1.5d0
  X = 0.0d0
  X(1) = 4.0d0; X(2) = 3.0d0   ! real parts
  X(3) = 1.0d0; X(4) = 2.0d0   ! imaginary parts
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('complex_notran_n2')
  call print_scalar('X1', X(1))
  call print_scalar('X2', X(2))
  call print_scalar('X3', X(3))
  call print_scalar('X4', X(4))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 8: complex, transposed, N=2
  N = 2
  LTRAN = .TRUE.; LREAL = .FALSE.
  T = 0.0d0
  T(1,1) = 3.0d0; T(1,2) = 1.0d0
  T(2,2) = 2.0d0
  B = 0.0d0; B(1) = 0.5d0; B(2) = 0.25d0
  W = 1.5d0
  X = 0.0d0
  X(1) = 4.0d0; X(2) = 3.0d0
  X(3) = 1.0d0; X(4) = 2.0d0
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('complex_trans_n2')
  call print_scalar('X1', X(1))
  call print_scalar('X2', X(2))
  call print_scalar('X3', X(3))
  call print_scalar('X4', X(4))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 9: complex, no-transpose, N=3 with 2x2 block (first must be 1x1)
  N = 3
  LTRAN = .FALSE.; LREAL = .FALSE.
  T = 0.0d0
  T(1,1) = 4.0d0; T(1,2) = 1.0d0; T(1,3) = 0.5d0
  T(2,2) = 1.0d0; T(2,3) = 2.0d0
  T(3,2) = -3.0d0; T(3,3) = 1.0d0
  B = 0.0d0; B(1) = 0.3d0; B(2) = 0.2d0; B(3) = 0.1d0
  W = 0.8d0
  X = 0.0d0
  X(1) = 1.0d0; X(2) = 2.0d0; X(3) = 3.0d0
  X(4) = 0.5d0; X(5) = 0.25d0; X(6) = 0.125d0
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('complex_notran_n3_2x2')
  call print_scalar('X1', X(1))
  call print_scalar('X2', X(2))
  call print_scalar('X3', X(3))
  call print_scalar('X4', X(4))
  call print_scalar('X5', X(5))
  call print_scalar('X6', X(6))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 10: complex, transposed, N=3 with 2x2 block
  N = 3
  LTRAN = .TRUE.; LREAL = .FALSE.
  T = 0.0d0
  T(1,1) = 4.0d0; T(1,2) = 1.0d0; T(1,3) = 0.5d0
  T(2,2) = 1.0d0; T(2,3) = 2.0d0
  T(3,2) = -3.0d0; T(3,3) = 1.0d0
  B = 0.0d0; B(1) = 0.3d0; B(2) = 0.2d0; B(3) = 0.1d0
  W = 0.8d0
  X = 0.0d0
  X(1) = 1.0d0; X(2) = 2.0d0; X(3) = 3.0d0
  X(4) = 0.5d0; X(5) = 0.25d0; X(6) = 0.125d0
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('complex_trans_n3_2x2')
  call print_scalar('X1', X(1))
  call print_scalar('X2', X(2))
  call print_scalar('X3', X(3))
  call print_scalar('X4', X(4))
  call print_scalar('X5', X(5))
  call print_scalar('X6', X(6))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! Test 11: real, no-transpose, N=4 with 2x2 blocks and zero RHS
  N = 4
  LTRAN = .FALSE.; LREAL = .TRUE.
  T = 0.0d0
  T(1,1) = 2.0d0; T(1,2) = 1.0d0; T(1,3) = 0.5d0; T(1,4) = 0.25d0
  T(2,2) = 3.0d0; T(2,3) = 1.0d0; T(2,4) = 0.5d0
  T(3,3) = 1.0d0; T(3,4) = 2.0d0
  T(4,3) = -3.0d0; T(4,4) = 1.0d0
  B = 0.0d0; W = 0.0d0
  X = 0.0d0
  X(1) = 0.0d0; X(2) = 0.0d0; X(3) = 1.0d0; X(4) = 0.0d0
  WORK = 0.0d0
  SCALE = 0.0d0; INFO = 0
  call DLAQTR(LTRAN, LREAL, N, T, 4, B, W, SCALE, X, WORK, INFO)
  call begin_test('real_notran_n4_zero_rhs')
  call print_scalar('X1', X(1))
  call print_scalar('X2', X(2))
  call print_scalar('X3', X(3))
  call print_scalar('X4', X(4))
  call print_scalar('SCALE', SCALE)
  call print_int('INFO', INFO)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs. T is real
  ! Schur form: 1x1 blocks and standardized 2x2 blocks (equal diagonal,
  ! off-diagonals of opposite sign). When LREAL = .FALSE. the first block is
  ! 1x1 (B(1) is its imaginary part). Block layout (REP): 1 a 2x2 block at
  ! the first allowed row, 2 in the middle, 3 last, 4 none, 5 as many as fit
  ! (the special block is that block, the middle 1x1, or the last 2x2).
  ! Families (dentry/oentry/bentry/xentry/ventry):
  ! 1 well conditioned; 2 special block tiny or zero (SMIN perturbation,
  ! INFO = 1 or 2; complex: W and B(1) tiny too); 3 special block tiny and a
  ! right-hand side near BIGNUM * SMIN (rescale before the division);
  ! 4 right-hand side above BIGNUM (initial rescale); 5 special column's
  ! off-diagonals near BIGNUM (WORK test rescales); 6 log-uniform over the
  ! whole range; 7 large off-diagonals (growth); 8 log-uniform over half the
  ! range; 9 every entry near SMLNUM (SMIN = SMLNUM); 10 special block, B and
  ! W near BIGNUM; 11 special block near EPS * ||T|| (the SMIN threshold).
  ! ========================================================================
  iseed = 20261206
  ic = 0
  do fam = 1, 11
    do irl = 1, 2
      do itr = 1, 2
        lrl = (irl == 1)
        ltr = (itr == 2)
        do irep = 1, 5
          if (fam == 1) then
            do ik = 1, 5
              call run_case(fam, irep, ltr, lrl, ns(ik), ns(ik) + mod(ik, 3))
            end do
          else
            call run_case(fam, irep, ltr, lrl, 5 + mod(irep, 2), 6 + mod(irep + fam, 3))
          end if
        end do
      end do
    end do
  end do

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant from the code. Tags give base.js line, occurrence, mutant.
  call run_given('232-del_235-m1_235-bnd_and1', .true., .true., 3, &
    (/ 2.8927584713735938d290, 0.0d0, 0.0d0, &
      -1.5705251430809471d-19, -1.6551236487852608d288, 0.0d0, &
      -7.046216439641413d-17, 5.893860406536613d-20, 6.423214119196871d274 /), &
    (/ 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, &
    (/ -9.9792015476736d291, -0.14093810279897323d0, 6.964354137057869d-307 /))
  call run_given('107-bnd_356-bnd_357-m1_and1', .false., .false., 4, &
    (/ 0.5803489617911861d0, 0.0d0, 0.0d0, &
      0.0d0, 1.7431344719338857d0, -0.5111432175669555d0, &
      0.0d0, 0.0d0, -1.0000078738667109d0, &
      1.1724597127979899d0, 0.3431130793612045d0, -2.8472156482623143d-306, &
      1.3150806936039965d0, -1.3808816216797017d0, 2.0593179919904663d-293, &
      0.3431130793612045d0 /), &
    (/ -3.054936363499605d-151, 1.0020841800044864d-292, 2.220446049250313d-16, &
      9.9792015476736d291 /), -1.0020841800044864d-292, &
    (/ -1.055766145077937d282, -6.679291787614154d282, -4.7590431608122815d287, &
      1.0192300815790508d289, -1.1598516764671313d290, -2.4479477060168896d281, &
      1.5175309807924614d285, 1.201811897299251d280 /))
  call run_given('319-bnd_371-del_371-short_and1', .false., .false., 4, &
    (/ 3.3323298463606513d126, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 1.4898979377927953d-297, &
      -1.5007479454345411d142, 0.0d0, 0.0d0, &
      4.8240539582500173d27, 1.4898979377927953d-297, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      -7.010311628350412d-307 /), &
    (/ -1.899577448097792d0, 1.6462084272160236d0, 1.3837445883004669d0, &
      -1.1325768493733261d0 /), -1.5383657843518843d0, &
    (/ -7.153948528131839d291, -6.011859552215041d291, 1.3693878628968752d283, &
      6.770769440033061d284, 1.0903632192401607d287, -1.4289541063436136d287, &
      2.9376405527864418d286, -3.5169303145919735d286 /))
  call run_given('469-del_499-del_499-m1_and1', .true., .false., 5, &
    (/ 2.225189988549643d-13, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, -1.0711097019124356d0, &
      3.1838095945211374d-15, -1.9538908704200544d-291, 0.0d0, &
      0.0d0, 1.9992218078110469d0, 7.507930370512924d-304, &
      3.1838095945211374d-15, 0.0d0, 0.0d0, &
      1.3877871592472246d0, -1.2609718801737633d0, -1.4149041163804494d0, &
      -1.560675053880169d-14, 4.7096393949577415d-303, -1.732736777389765d0, &
      1.321287166476849d0, -1.1376223099127516d0, -1.22894326489696d-305, &
      -1.560675053880169d-14 /), &
    (/ 5.310276697430237d-92, -5.0225174824531777d-11, 3.677854759384185d-20, &
      8.41841928751782d-13, -2.5465300798448505d-16 /), 8.726074462586405d-12, &
    (/ 3.4453643892844426d-16, -3.589627254946764d287, -6.709871356467483d-16, &
      -9.41654357403103d-12, 1.059292765361859d0, -2.678686963303452d-20, &
      -1.6291912960426845d-14, -1.5052121907962543d0, -5.758634879907365d-18, &
      3.273390607896142d150 /))
  call run_given('424-m1_427-bnd_449-bnd', .true., .false., 1, &
    (/ -2.66634934470525d273 /), &
    (/ 0.0d0 /), 1.200816991525413d289, &
    (/ -1.0020841800044864d-292, -9.9792015476736d291 /))
  call run_given('192-del_192-short_193-del', .false., .true., 3, &
    (/ 0.0d0, 4.0609757467932755d74, 0.0d0, &
      -1.5623463421185155d-293, 0.0d0, 0.0d0, &
      -1.8814369635104375d0, -1.1851095604640942d0, -5.325557083069753d-294 /), &
    (/ 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, &
    (/ -9.9792015476736d291, -2.0d0, -1.5022578702784413d0 /))
  call run_given('282-del_282-short_283-del', .true., .true., 3, &
    (/ -3.231427789398725d-229, -2.0d0, 0.0d0, &
      1.0020841800044864d-292, -3.231427789398725d-229, 0.0d0, &
      0.0d0, 0.0d0, 5.802563066339659d-6 /), &
    (/ 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, &
    (/ -5.522276897616895d-182, 2.8869780476426614d299, -1.2639808045615864d-262 /))
  call run_given('151-bnd_209-del_209-short', .false., .true., 3, &
    (/ -2.2158278651204453d276, 0.0d0, 0.0d0, &
      0.5d0, -2.5258054791896348d283, -4.501709510838286d137, &
      -9.9792015476736d291, 1.6956132967718251d189, -2.5258054791896348d283 /), &
    (/ 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, &
    (/ -5.3717920990448285d286, -7.265997718586031d280, 8.183996334337382d287 /))
  call run_given('492-del_492-short_493-del', .true., .false., 4, &
    (/ -3.620342043407386d-11, 0.0d0, 0.0d0, &
      0.0d0, -1.0714464054915892d-294, -2.81204057410927d-18, &
      -1.499029624342115d71, 0.0d0, -8.887885652511381d-294, &
      6.119957561548864d-218, -2.81204057410927d-18, 0.0d0, &
      -6.685478666228408d-300, -2.837766498424887d-294, -1.1449486797306916d-298, &
      -5.049559375751967d-15 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0 /), 0.0d0, &
    (/ -7.567745518270863d291, -2.9738676709412726d289, -1.0660987245711759d289, &
      1.600676183491911d281, 1.8304423634892125d282, -9.879423702286818d289, &
      -4.6380687823613875d280, -1.6894579303887843d286 /))
  call run_given('261-del_261-m1', .true., .true., 2, &
    (/ 9.290979774203586d-296, 0.0d0, -39709743482593.77d0, &
      2.500081136267078d-305 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ -6.0964955737436934d286, 5.328306371544912d280 /))
  call run_given('465-del_465-m1', .true., .false., 2, &
    (/ 0.3745713556998276d0, 0.0d0, -1.632503670469161d0, &
      0.0d0 /), &
    (/ 3.940214959271636d-20, -2.2894447259713034d-16 /), -9.306593559403599d-14, &
    (/ 1.0557312421260422d281, -0.008913560066227691d0, -3.197183568292688d291, &
      1.0063327173569444d285 /))
  call run_given('172-bnd_201-m1', .false., .true., 3, &
    (/ 1.446123581469762d286, 0.0d0, 0.0d0, &
      -9.9792015476736d291, -2.203869949890323d-12, -0.40086712567176064d0, &
      0.0d0, 1.5206985782506487d-178, -2.203869949890323d-12 /), &
    (/ 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, &
    (/ 5.3886017340969915d286, -1.6204639150582734d291, -1.2190088220464656d285 /))
  call run_given('467-m1_499-m1', .true., .false., 5, &
    (/ -1.1864222032886103d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, -2.776528426107977d-17, &
      1.7750841615605562d0, 1.6432596386074763d-302, 0.0d0, &
      0.0d0, -8.880163505916346d-11, -3.889888026501256d-299, &
      1.7750841615605562d0, 0.0d0, 0.0d0, &
      -3.027135429922088d-12, -8.44268664371093d-17, 1.1805461973081558d-15, &
      -1.4549504078249216d0, 1.1221788591702186d-292, 3.9356846215670714d-16, &
      3.342787708779381d-20, 6.754620024147059d-18, -1.562906695272778d-295, &
      -1.4549504078249216d0 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0 /), 0.0d0, &
    (/ -4.9896007738368d291, -4.0d0, -3.054936363499605d-151, &
      1.0d0, 4.0d0, 0.5d0, &
      1.0d0, -4.9896007738368d291, 9.9792015476736d291, &
      2.220446049250313d-16 /))
  call run_given('467-m1_499-m1', .true., .false., 5, &
    (/ 1.7523054539935223d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, -4.877276031831196d-292, &
      1.8408871143315393d0, -1.0d0, 0.0d0, &
      0.0d0, -1.4868956198498489d-292, 1.0d0, &
      1.8408871143315393d0, 0.0d0, 0.0d0, &
      -1.1970528628438784d-294, 1.7312307032128162d-302, 4.2410732753683727d-308, &
      1.3547705506695298d0, 0.0d0, 1.2217389839933303d-292, &
      1.5461518776840363d-294, -6.5356654530509804d-298, -1.1697354100184355d-299, &
      1.6382425276740653d0 /), &
    (/ -1.5118176059386776d0, 1.680111803431116d0, -1.0220435331678221d0, &
      1.5204202977569867d0, -1.1935589966334212d0 /), -1.770215804581631d0, &
    (/ 1.5673944240202534d282, -1.4741313761156314d280, -1.7457619746014393d282, &
      3.203937850367287d291, 1.9421991030888867d280, 3.96638942563274d288, &
      -8.778367732172144d283, -3.42190203465995d290, 2.718477618921965d291, &
      5.247426591033851d284 /))
  call run_given('253-bnd', .true., .true., 1, &
    (/ -2.004168360008973d-292 /), &
    (/ 0.0d0 /), 0.0d0, &
    (/ -2.0d0 /))
  call run_given('160-bnd', .false., .true., 1, &
    (/ 2.004168360008973d-292 /), &
    (/ 0.0d0 /), 0.0d0, &
    (/ 2.0d0 /))
  call run_given('328-bnd', .false., .false., 1, &
    (/ -2.004168360008973d-292 /), &
    (/ 0.0d0 /), 0.0d0, &
    (/ -3.054936363499605d-151, 2.0d0 /))
  call run_given('263-m1', .true., .true., 2, &
    (/ -1.9882924231236794d284, -1.0020841800044864d-292, 4.0d0, &
      -1.9882924231236794d284 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ 2.2430367272775493d291, -1.37233791912945d286 /))
  call run_given('257-del', .true., .true., 2, &
    (/ 0.0d0, 0.0d0, 4.0d0, &
      0.0d0 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ 9.9792015476736d291, 2.260301018068008d-18 /))
  call run_given('164-del', .false., .true., 2, &
    (/ -8.881784197001252d-16, 0.0d0, -0.4739479764709007d0, &
      6.319653668090574d-308 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ -1.1666680933752414d0, 9.9792015476736d291 /))
  call run_given('332-del', .false., .false., 2, &
    (/ 0.0d0, 0.0d0, 3.70011438248404d-306, &
      0.0d0 /), &
    (/ 0.10028342581367289d0, -0.5364623496013052d0 /), -0.32270974913738193d0, &
    (/ -9.9792015476736d291, 4.9896007738368d291, -0.5d0, &
      -0.25d0 /))
  call run_given('232-m1', .true., .true., 2, &
    (/ -1.1921077094970392d-13, 0.0d0, -5.007259642572182d291, &
      -2.5182189072146194d-20 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ -1.9235586882212938d0, 1.8620666604778109d0 /))
  call run_given('266-bnd', .true., .true., 2, &
    (/ -1.551108456464388d-239, 1.0d0, -1.0d0, &
      -1.551108456464388d-239 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ 0.5d0, 4.9896007738368d291 /))
  call run_given('201-bnd', .false., .true., 2, &
    (/ 0.0d0, 0.08802649801970763d0, -0.8020261134030419d0, &
      0.0d0 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ 4.9896007738368d291, 2.8068803474588243d283 /))
  call run_given('179-short', .false., .true., 2, &
    (/ 0.581140161220478d0, 0.0d0, 2.469204541348804d294, &
      -1.5968110819398879d128 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ -0.18135976194467385d0, -4.9896007738368d291 /))
  call run_given('459-del', .true., .false., 2, &
    (/ 0.0d0, 0.0d0, 2.0d0, &
      2.2898090717198885d-292 /), &
    (/ -9.314099084940245d-15, 1.0802701583804107d-18 /), -3.750769542354584d-17, &
    (/ -1.0020841800044864d-292, -1.0d0, -9.9792015476736d291, &
      -3.273390607896142d150 /))
  call run_given('266-m1', .true., .true., 3, &
    (/ -6.7552534079032686d286, 0.0d0, 0.0d0, &
      5.140316395074196d43, -1.4691107333330395d170, 1.0301750707580593d0, &
      -1.6895178750901717d-127, -2.422424100748428d-307, -1.4691107333330395d170 /), &
    (/ 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, &
    (/ 0.0d0, -5.6638489576319205d289, -1.1995652006937028d0 /))
  call run_given('400-bnd', .false., .false., 3, &
    (/ -8.423094844812922d269, 0.0d0, 0.0d0, &
      7.233732423379049d74, 9.9792015476736d291, 2.4805564319143727d289, &
      1.5537021157238445d288, -1.8987868671689703d-291, 9.9792015476736d291 /), &
    (/ 1.1940849460152001d89, -3.161846031609182d267, -1.8855786660033637d293 /), 7.134877756347249d39, &
    (/ -3.303030304225039d281, -0.4541386679998314d0, 0.5d0, &
      -4.2551103401430556d-293, -1.0761304358802749d-19, -6.1261382764376665d290 /))
  call run_given('467-m1', .true., .false., 3, &
    (/ 0.7051401518774871d0, 0.0d0, 0.0d0, &
      0.7525864205102373d0, -0.01850900008273726d0, -0.4071122395839133d0, &
      0.7199695155583181d0, 0.9192356094341891d0, -0.01850900008273726d0 /), &
    (/ 0.5276479886507839d0, 0.17974525372485872d0, 0.9784793537009877d0 /), -0.6975023474998318d0, &
    (/ 2.9394997119512326d280, -2.9536562047589605d291, 1.5027128034347001d289, &
      -2.4386234881633815d285, -2.2878484676903765d287, -4.962425851375534d290 /))
  call run_given('287-m1', .true., .true., 3, &
    (/ 7.065840091460669d-308, -2.5856828470424495d-16, 0.0d0, &
      1.2050414828361676d-15, 7.065840091460669d-308, 0.0d0, &
      -1.2866256401346186d0, 1.066810740189073d0, -2.856882819501069d-16 /), &
    (/ 0.0d0, 0.0d0, 0.0d0 /), 0.0d0, &
    (/ -4.9896007738368d291, -3.273390607896142d150, 0.5d0 /))
  call run_given('470-bnd', .true., .false., 3, &
    (/ 3.273390607896142d150, 0.0d0, 0.0d0, &
      3.126152528131981d-306, 9.9792015476736d291, -5.233697139205602d274, &
      3.4051177975590036d-294, 1.9160866061766104d0, 9.9792015476736d291 /), &
    (/ -6.910691480760025d46, -4.9896007738368d291, -4.9896007738368d291 /), 9.9792015476736d291, &
    (/ -3.054936363499605d-151, -0.43268836076962225d0, -0.25d0, &
      2.0d0, -1.0020841800044864d-292, 2.0d0 /))
  call run_given('382-bnd', .false., .false., 3, &
    (/ -2.6326271359228267d154, 0.0d0, 0.0d0, &
      4.0d0, -4.1120102443092313d-141, 6.2244811653261015d-52, &
      -1.0d0, -8.075827215067123d179, -4.1120102443092313d-141 /), &
    (/ 0.44619145125438986d0, 0.9499117526923826d0, 0.0d0 /), -0.5259732667012016d0, &
    (/ 2.220446049250313d-16, 0.25d0, 1.0020841800044864d-292, &
      -9.242832634659115d-295, -4.9896007738368d291, 2.220446049250313d-16 /))
  call run_given('399-del', .false., .false., 4, &
    (/ -1.564505920657466d-16, 0.0d0, 0.0d0, &
      0.0d0, -3.389612785926383d194, -4.3638231385305975d-13, &
      0.0d0, 0.0d0, -2.8345621091311416d124, &
      1.3800641886897782d205, 4.347705740777028d-17, 1.3715650427022785d0, &
      -6.178577220194459d70, -1.0079767618081362d90, -1.9738570842770193d0, &
      4.347705740777028d-17 /), &
    (/ 0.0d0, 0.0d0, 0.0d0, &
      0.0d0 /), 0.0d0, &
    (/ -4.9896007738368d291, -9.9792015476736d291, 4.0d0, &
      3.273390607896142d150, -2.0d0, -1.0d0, &
      -9.9792015476736d291, -2.220446049250313d-16 /))
  call run_given('455-bnd', .true., .false., 5, &
    (/ -1.0020841800044864d-292, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      -1.0d0, -0.4138771013421365d0, 0.0d0, &
      0.0d0, 0.0d0, 0.6140052432259568d0, &
      -1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.5d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      2.0d0 /), &
    (/ -2.5239663637173496d-300, -3.481109938069729d-302, -1.7340457464985d-301, &
      -3.5432713471467707d-299, -1.4642955294147782d-307 /), -3.718051913159335d-297, &
    (/ 2.0d0, -3.273390607896142d150, 3.054936363499605d-151, &
      4.9896007738368d291, 3.273390607896142d150, -3.054936363499605d-151, &
      1.0020841800044864d-292, 1.0020841800044864d-292, 2.220446049250313d-16, &
      2.220446049250313d-16 /))
  call run_given('252-bnd', .true., .true., 2, &
    (/ 1.0d0, 0.0d0, -1.4389194998215562d0, &
      1.0d0 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ 6.935204389098865d291, 7.169512001393239d284 /))
  call run_given('327-bnd', .false., .false., 1, &
    (/ 0.5d0 /), &
    (/ 0.5d0 /), 0.25d0, &
    (/ 7.484401160755199d291, 7.484401160755199d291 /))
  call run_given('454-bnd', .true., .false., 2, &
    (/ 1.0d0, 0.0d0, -1.2126719967516753d0, &
      1.0d0 /), &
    (/ 0.0d0, 0.0d0 /), 0.0d0, &
    (/ 8.229101985633645d291, 1.1282071782292912d283, 0.0d0, &
      0.0d0 /))
  ! Ticket 0167: B(1) is not used by the solve, but DLANGE('M',N,1,B) reads
  ! it; a NaN there makes DLANGE return NaN, and MAX( XNORM, ABS(W), NaN )
  ! then drops B, so the large B(3) does not enter SMIN and T(3,3) = 1e-8 is
  ! not perturbed.
  call run_given('nanb1', .false., .false., 3, &
    (/ 1.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d0, 0.0d0, 0.0d0, 0.0d0, 1.0d-8 /), &
    (/ ieee_value(1.0d0, ieee_quiet_nan), 0.0d0, 1.0d10 /), 1.0d-30, &
    (/ 1.0d0, 2.0d0, 3.0d0, 4.0d0, 5.0d0, 6.0d0 /))

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  double precision function sgnrand(lo, hi)
    ! Random sign times 10**U(lo, hi), clamped to the overflow threshold.
    double precision, intent(in) :: lo, hi
    double precision :: e
    e = lo + (hi - lo) * urand()
    sgnrand = 10.0d0**e
    if (sgnrand > huge(sgnrand)) sgnrand = huge(sgnrand)
    if (urand() < 0.5d0) sgnrand = -sgnrand
  end function

  double precision function posrand(lo, hi)
    double precision, intent(in) :: lo, hi
    posrand = abs(sgnrand(lo, hi))
  end function

  double precision function dentry(f, sp)
    ! A diagonal entry (a 1x1 block, or the diagonal of a 2x2 block).
    integer, intent(in) :: f
    logical, intent(in) :: sp
    dentry = sign(1.0d0 + urand(), urand() - 0.5d0)
    select case (f)
    case (2, 3)
      if (sp) then
        dentry = sgnrand(-305.0d0, -299.0d0)
        if (urand() < 0.3d0) dentry = 0.0d0
      end if
    case (6)
      dentry = sgnrand(-300.0d0, 300.0d0)
    case (8)
      dentry = sgnrand(-150.0d0, 150.0d0)
    case (9)
      dentry = sgnrand(-307.0d0, -296.0d0)
    case (10)
      if (sp) dentry = sgnrand(289.0d0, 291.5d0)
    case (11)
      if (sp) dentry = sgnrand(-14.0d0, -11.5d0)
    end select
  end function

  double precision function bentry(f, sp)
    ! The magnitude of an off-diagonal of a 2x2 block.
    integer, intent(in) :: f
    logical, intent(in) :: sp
    bentry = 0.5d0 + urand()
    select case (f)
    case (2, 3)
      if (sp) bentry = posrand(-305.0d0, -299.0d0)
    case (6)
      bentry = posrand(-300.0d0, 300.0d0)
    case (8)
      bentry = posrand(-150.0d0, 150.0d0)
    case (9)
      bentry = posrand(-307.0d0, -296.0d0)
    case (10)
      if (sp) bentry = posrand(289.0d0, 291.5d0)
    case (11)
      if (sp) bentry = posrand(-14.0d0, -11.5d0)
    end select
  end function

  double precision function oentry(f, sp)
    ! An entry above the diagonal blocks; sp: in the special block's columns.
    integer, intent(in) :: f
    logical, intent(in) :: sp
    oentry = 2.0d0 * urand() - 1.0d0
    select case (f)
    case (5)
      if (sp) oentry = sgnrand(290.0d0, 291.3d0)
    case (6)
      oentry = sgnrand(-5.0d0, 295.0d0)
    case (7)
      oentry = sgnrand(40.0d0, 120.0d0)
    case (8)
      oentry = sgnrand(-5.0d0, 150.0d0)
    case (9)
      oentry = sgnrand(-310.0d0, -296.0d0)
    case (11)
      oentry = 1000.0d0 * oentry
    end select
  end function

  double precision function xentry(f)
    ! A right-hand side entry (real or imaginary part).
    integer, intent(in) :: f
    xentry = 2.0d0 * urand() - 1.0d0
    select case (f)
    case (3)
      xentry = sgnrand(270.0d0, 292.0d0)
    case (4)
      xentry = sgnrand(285.0d0, 308.25d0)
    case (5)
      xentry = sgnrand(0.0d0, 3.0d0)
    case (6)
      xentry = sgnrand(-5.0d0, 300.0d0)
    case (8)
      xentry = sgnrand(-5.0d0, 150.0d0)
    case (9)
      xentry = sgnrand(-1.0d0, 2.0d0)
    case (10)
      xentry = sgnrand(-1.0d0, 3.0d0)
    end select
  end function

  double precision function ventry(f, first)
    ! An entry of the B vector (first: B(1), the first diagonal's imaginary
    ! part), or W when first is .TRUE. and the caller says so.
    integer, intent(in) :: f
    logical, intent(in) :: first
    ventry = 2.0d0 * urand() - 1.0d0
    select case (f)
    case (2)
      if (first) ventry = sgnrand(-305.0d0, -299.0d0)
    case (5)
      if (.not. first) ventry = sgnrand(290.0d0, 291.3d0)
    case (6)
      ventry = sgnrand(-300.0d0, 295.0d0)
    case (7)
      ventry = sgnrand(40.0d0, 120.0d0)
    case (8)
      ventry = sgnrand(-150.0d0, 150.0d0)
    case (9)
      ventry = sgnrand(-310.0d0, -296.0d0)
    case (10)
      ventry = sgnrand(289.0d0, 291.5d0)
    end select
  end function

  subroutine run_case(f, rep, ltr, lrl, n, ldt)
    integer, intent(in) :: f, rep, n, ldt
    logical, intent(in) :: ltr, lrl
    double precision :: t(9, 9), bv(9), x0(18), wv, p, q
    integer :: blk(9), i, j, jsp, first, m, n1
    logical :: insp
    character(len=64) :: nm
    blk = 0
    first = 1
    if (.not. lrl) first = 2
    jsp = (n + 1) / 2
    select case (rep)
    case (1)
      if (first + 1 <= n) then
        blk(first) = 1
        jsp = first
      end if
    case (2)
      m = max(first, n / 2)
      if (m + 1 <= n) then
        blk(m) = 1
        jsp = m
      end if
    case (3)
      if (n - 1 >= first) then
        blk(n - 1) = 1
        jsp = n - 1
      end if
    case (5)
      j = first
      do while (j + 1 <= n)
        blk(j) = 1
        jsp = j
        j = j + 2
      end do
    end select
    t = 0.0d0
    j = 1
    do while (j <= n)
      if (blk(j) == 1) then
        t(j, j) = dentry(f, j == jsp)
        t(j + 1, j + 1) = t(j, j)
        p = bentry(f, j == jsp)
        q = bentry(f, j == jsp)
        if (urand() < 0.5d0) then
          t(j, j + 1) = p
          t(j + 1, j) = -q
        else
          t(j, j + 1) = -p
          t(j + 1, j) = q
        end if
        j = j + 2
      else
        t(j, j) = dentry(f, j == jsp)
        j = j + 1
      end if
    end do
    do j = 2, n
      insp = (j == jsp) .or. (j == jsp + 1 .and. blk(jsp) == 1)
      do i = 1, j - 1
        if (i == j - 1 .and. blk(i) == 1) cycle
        t(i, j) = oentry(f, insp)
      end do
    end do
    bv = 0.0d0
    wv = 0.0d0
    n1 = n
    if (.not. lrl) then
      n1 = 2 * n
      do i = 1, n
        bv(i) = ventry(f, i == 1)
      end do
      wv = ventry(f, .true.)
      if (f == 1 .or. f == 5) wv = sign(0.5d0 + urand(), urand() - 0.5d0)
    end if
    x0 = 0.0d0
    do i = 1, n1
      x0(i) = xentry(f)
    end do
    write(nm, '(A,I0,A,I0,A,L1,L1)') '_f', f, 'r', rep, '_', ltr, lrl
    call finish(nm, ltr, lrl, n, ldt, t, bv, wv, x0)
  end subroutine

  subroutine print_vals(name, arr, n)
    ! print_array, with an infinity written as 1e999 (JSON.parse reads it
    ! back as Infinity) and a NaN as the string "NaN".
    character(*), intent(in) :: name
    integer, intent(in) :: n
    double precision, intent(in) :: arr(n)
    integer :: i
    write(*, '(A,A,A)', advance='no') ',"', trim(name), '":['
    do i = 1, n
      if (i > 1) write(*, '(A)', advance='no') ','
      if (arr(i) /= arr(i)) then
        write(*, '(A)', advance='no') '"NaN"'
      else if (arr(i) > huge(arr(i))) then
        write(*, '(A)', advance='no') '1e999'
      else if (arr(i) < -huge(arr(i))) then
        write(*, '(A)', advance='no') '-1e999'
      else
        write(*, '(ES25.17E3)', advance='no') arr(i)
      end if
    end do
    write(*, '(A)', advance='no') ']'
  end subroutine

  subroutine finish(tag, ltr, lrl, n, ldt, t, bv, wv, x0)
    ! Solve with T stored at leading dimension LDT, print.
    character(*), intent(in) :: tag
    integer, intent(in) :: n, ldt
    logical, intent(in) :: ltr, lrl
    double precision, intent(in) :: t(9, 9), bv(9), wv, x0(18)
    double precision :: tp(90), xb(18), bb(9), wk(9), sc, wa(1)
    integer :: i, j, inf, n1, il
    character(len=80) :: nm
    n1 = n
    if (.not. lrl) n1 = 2 * n
    tp = 0.0d0
    do j = 1, n
      do i = 1, n
        tp(i + (j - 1) * ldt) = t(i, j)
      end do
    end do
    xb = x0
    bb = bv
    wk = 0.0d0
    sc = -1.0d0
    call dlaqtr(ltr, lrl, n, tp, ldt, bb, wv, sc, xb, wk, inf)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    il = 0
    if (ltr) il = 1
    call print_int('ltran', il)
    il = 0
    if (lrl) il = 1
    call print_int('lreal', il)
    call print_int('N', n)
    call print_int('ldt', ldt)
    call print_vals('T', tp, ldt * n)
    call print_vals('b', bv, n)
    wa(1) = wv
    call print_vals('w', wa, 1)
    call print_vals('x0', x0, n1)
    call print_vals('x', xb, n1)
    call print_scalar('scale', sc)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, ltr, lrl, n, tv, bv, wv, xv)
    ! A case found by mutating base.js (ticket 0110): T as N*N, column-major
    ! (stored with LDT = N + 1); B (N entries) and W are read only when
    ! LREAL = .FALSE.; XV has N (real) or 2*N (complex) entries.
    character(*), intent(in) :: tag
    integer, intent(in) :: n
    logical, intent(in) :: ltr, lrl
    double precision, intent(in) :: tv(*), bv(*), wv, xv(*)
    double precision :: t(9, 9), b9(9), x0(18)
    integer :: i, j, n1
    character(len=2) :: fl
    t = 0.0d0
    b9 = 0.0d0
    x0 = 0.0d0
    n1 = n
    if (.not. lrl) n1 = 2 * n
    do j = 1, n
      do i = 1, n
        t(i, j) = tv(i + (j - 1) * n)
      end do
      b9(j) = bv(j)
    end do
    x0(1:n1) = xv(1:n1)
    write(fl, '(L1,L1)') ltr, lrl
    call finish('_' // tag // '_' // fl, ltr, lrl, n, n + 1, t, b9, wv, x0)
  end subroutine

end program
