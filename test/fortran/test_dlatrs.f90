program test_dlatrs
  use test_utils
  implicit none
  double precision :: a(100), x(10), cnorm(10), scale
  integer :: info, n
  ! Battery (ticket 0110): every UPLO x TRANS x DIAG x NORMIN over input
  ! families chosen to reach each scaling branch of the careful solve.
  integer :: iseed, fam, ic, iu, it, idg, inm, ik, irep
  character :: cu, ct, cdg, cnm
  integer, parameter :: ns(4) = (/ 1, 2, 4, 7 /)
  integer, parameter :: ldas(4) = (/ 1, 4, 4, 9 /)

  ! Test 1: Upper triangular, no transpose, non-unit diagonal, 3x3
  ! A = [[2, 1, 1], [0, 3, 2], [0, 0, 4]] (column-major)
  ! b = [1, 2, 3]
  n = 3
  a = 0.0d0
  a(1) = 2.0d0; a(4) = 1.0d0; a(7) = 1.0d0
  a(5) = 3.0d0; a(8) = 2.0d0
  a(9) = 4.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatrs('U', 'N', 'N', 'N', n, a, n, x, scale, cnorm, info)
  call begin_test('upper_N_nonunit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_array('cnorm', cnorm, n)
  call print_int('info', info)
  call end_test()

  ! Test 2: Lower triangular, no transpose, non-unit diagonal, 3x3
  ! A = [[2, 0, 0], [1, 3, 0], [1, 2, 4]] (column-major)
  ! b = [1, 2, 3]
  a = 0.0d0
  a(1) = 2.0d0
  a(2) = 1.0d0; a(5) = 3.0d0
  a(3) = 1.0d0; a(6) = 2.0d0; a(9) = 4.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatrs('L', 'N', 'N', 'N', n, a, n, x, scale, cnorm, info)
  call begin_test('lower_N_nonunit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_array('cnorm', cnorm, n)
  call print_int('info', info)
  call end_test()

  ! Test 3: Upper triangular, transpose, non-unit diagonal, 3x3
  a = 0.0d0
  a(1) = 2.0d0; a(4) = 1.0d0; a(7) = 1.0d0
  a(5) = 3.0d0; a(8) = 2.0d0
  a(9) = 4.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatrs('U', 'T', 'N', 'N', n, a, n, x, scale, cnorm, info)
  call begin_test('upper_T_nonunit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 4: Lower triangular, transpose, non-unit diagonal, 3x3
  a = 0.0d0
  a(1) = 2.0d0
  a(2) = 1.0d0; a(5) = 3.0d0
  a(3) = 1.0d0; a(6) = 2.0d0; a(9) = 4.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatrs('L', 'T', 'N', 'N', n, a, n, x, scale, cnorm, info)
  call begin_test('lower_T_nonunit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 5: Upper triangular, unit diagonal
  a = 0.0d0
  a(1) = 99.0d0; a(4) = 1.0d0; a(7) = 1.0d0
  a(5) = 99.0d0; a(8) = 2.0d0
  a(9) = 99.0d0
  x(1) = 1.0d0; x(2) = 2.0d0; x(3) = 3.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatrs('U', 'N', 'U', 'N', n, a, n, x, scale, cnorm, info)
  call begin_test('upper_N_unit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 6: N=0
  call dlatrs('U', 'N', 'N', 'N', 0, a, 1, x, scale, cnorm, info)
  call begin_test('n_zero')
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 7: N=1
  a(1) = 5.0d0
  x(1) = 10.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatrs('U', 'N', 'N', 'N', 1, a, 1, x, scale, cnorm, info)
  call begin_test('n_one')
  call print_array('x', x, 1)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 8: 4x4 upper, non-transpose, with normin='Y' (pre-computed norms)
  n = 4
  a = 0.0d0
  a(1) = 3.0d0; a(5) = 1.0d0; a(9) = 2.0d0; a(13) = 1.0d0
  a(6) = 4.0d0; a(10) = 1.0d0; a(14) = 2.0d0
  a(11) = 2.0d0; a(15) = 1.0d0
  a(16) = 5.0d0
  x(1) = 1.0d0; x(2) = 1.0d0; x(3) = 1.0d0; x(4) = 1.0d0
  ! Pre-compute norms manually
  cnorm(1) = 0.0d0
  cnorm(2) = 1.0d0
  cnorm(3) = 3.0d0
  cnorm(4) = 4.0d0
  scale = 0.0d0
  call dlatrs('U', 'N', 'N', 'Y', n, a, n, x, scale, cnorm, info)
  call begin_test('upper_N_normin_Y')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 9: Lower triangular, transpose, unit diagonal
  n = 3
  a = 0.0d0
  a(1) = 99.0d0
  a(2) = 1.0d0; a(5) = 99.0d0
  a(3) = 2.0d0; a(6) = 3.0d0; a(9) = 99.0d0
  x(1) = 6.0d0; x(2) = 5.0d0; x(3) = 4.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatrs('L', 'T', 'U', 'N', n, a, n, x, scale, cnorm, info)
  call begin_test('lower_T_unit')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! Test 10: Identity matrix (upper)
  n = 3
  a = 0.0d0
  a(1) = 1.0d0
  a(5) = 1.0d0
  a(9) = 1.0d0
  x(1) = 7.0d0; x(2) = 8.0d0; x(3) = 9.0d0
  scale = 0.0d0
  cnorm = 0.0d0
  call dlatrs('U', 'N', 'N', 'N', n, a, n, x, scale, cnorm, info)
  call begin_test('identity')
  call print_array('x', x, n)
  call print_scalar('scale', scale)
  call print_int('info', info)
  call end_test()

  ! ========================================================================
  ! Battery (ticket 0110): inputs are printed with the outputs; the unused
  ! triangle (and the diagonal when DIAG = 'U') and the rows past N are 0
  ! here and poisoned by the JS test. Families (entry/xentry):
  ! 1 well conditioned; 2 one diagonal below SMLNUM; 3 one small diagonal
  ! and a huge right-hand side; 4 one column norm above BIGNUM; 5 one column
  ! norm and its diagonal above BIGNUM; 6 one zero diagonal; 7 log-uniform
  ! over the whole range; 8 large off-diagonals (growth); 9 one column of
  ! off-diagonals near BIGNUM / (N-1); 10 log-uniform over half the range;
  ! 11 one column of off-diagonals near the overflow threshold, so its norm
  ! overflows (the DLANGE recomputation); 12 every off-diagonal there.
  ! The special column is the first, middle or last (REP = 1, 2, 3).
  ! ========================================================================
  iseed = 20261205
  ic = 0
  do fam = 1, 12
    do iu = 1, 2
      do it = 1, 2
        do idg = 1, 2
          do inm = 1, 2
            cu = 'U'; if (iu == 2) cu = 'L'
            ct = 'N'; if (it == 2) ct = 'T'
            cdg = 'N'; if (idg == 2) cdg = 'U'
            cnm = 'N'; if (inm == 2) cnm = 'Y'
            if (fam == 1) then
              do ik = 1, 4
                call run_case(fam, 1, cu, ct, cdg, cnm, ns(ik), ldas(ik))
              end do
            else if (fam == 7) then
              do irep = 1, 2
                call run_case(fam, irep, cu, ct, cdg, cnm, 6, 6 + irep)
              end do
            else if (fam == 8) then
              do irep = 1, 3
                call run_case(fam, irep, cu, ct, cdg, cnm, 5, 4 + irep)
              end do
            else
              do irep = 1, 3
                call run_case(fam, irep, cu, ct, cdg, cnm, 5, 5 + 2 * (irep - 1))
              end do
            end if
          end do
        end do
      end do
    end do
  end do

  ! Cases found by mutating base.js (ticket 0110): each one separates the
  ! named mutant from the code. Tags give base.js line, occurrence, mutant.
  call run_given('341-4-p1', 'L', 'N', 'N', 'Y', 3, &
    (/ -0.9081514039580484d0, 9.9792015476736d+291, -0.06044051286784957d0, &
      0.0d0, -0.9220335082719259d0, -0.8354558152311742d0, &
      0.0d0, 0.0d0, 9.463475778621867d-289 /), &
    (/ -0.5796473685557244d0, -0.7649729995825202d0, -0.5353492952582191d0 /))
  call run_given('351-1-bnd', 'U', 'T', 'U', 'N', 3, &
    (/ -9.9792015476736d+291, 0.0d0, 0.0d0, &
      1.902143530500802d-151, -2.620436397705844d+288, 0.0d0, &
      9.9792015476736d+291, 1d-300, -4.9896007738368d+291 /), &
    (/ -1d-300, -7.932490844719076d-152, 1.1606232657089868d-67 /))
  call run_given('116-2-bnd_124-1-del', 'U', 'N', 'U', 'Y', 4, &
    (/ 4.9896007738368d+291, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, -0.12175339792005413d0, &
      0.0d0, 0.0d0, 2.0d0, &
      -7.675926478139749d+154, 0.8936892058205275d0, 0.0d0, &
      1.7976931348623157d+308, 0.4959852367155184d0, -9.9792015476736d+291, &
      -1.2708723998635596d-289 /), &
    (/ -9.9792015476736d+291, 3.0d0, -1.0d0, &
      1.7976931348623157d+308 /))
  call run_given('329-2-del_329-2-short', 'U', 'N', 'N', 'N', 5, &
    (/ -0.39865943482083244d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.8827860913624923d0, &
      -1d+300, 0.0d0, 0.0d0, &
      0.0d0, -0.5923767795750763d0, -0.31228779689981034d0, &
      0.8110646464913454d0, 0.0d0, 0.0d0, &
      -0.027260254615573354d0, 0.789662524028524d0, 0.10092581952965163d0, &
      0.002167392988767114d0, 0.0d0, 1d-300, &
      -1.1772278176760485d+153, 0.9372757216623406d0, 1d-300, &
      9.9792015476736d+291 /), &
    (/ 0.7535267992660062d0, -1.7976931348623157d+308, -0.9654448171916626d0, &
      0.868025612955925d0, 0.22880124357938825d0 /))
  call run_given('100-1-bnd_336-2-short', 'U', 'N', 'N', 'Y', 2, &
    (/ 0.5805347876532632d0, 0.0d0, 0.6955176180673379d0, &
      0.3474581871868383d0 /), &
    (/ -0.0573092657408254d0, -1d-300 /), &
    (/ 1.7976931348623157d+308, 1.2912533656847398d+153 /))
  call run_given('233-1-bnd', 'U', 'N', 'N', 'Y', 5, &
    (/ 4.9896007738368d+291, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, -0.6962402005196736d0, &
      -0.005604735112564985d0, 0.0d0, 0.0d0, &
      0.0d0, -0.9465008359153293d0, 0.6961092062742027d0, &
      -0.6265022426967054d0, 0.0d0, 0.0d0, &
      0.9951897142432582d0, 0.33310321128606013d0, 3.4517461539320383d-293, &
      -0.31389690344869015d0, 0.0d0, 0.03800229124631849d0, &
      2.1136302445505464d+158, 0.7058458373443437d0, 0.6594569849127239d0, &
      0.018010887791407804d0 /), &
    (/ 9.9792015476736d+291, 2.6029105673547746d-302, -0.5162642065045723d0, &
      -0.2821664741645411d0, 0.9509191857422326d0 /))
  call run_given('341-2-short', 'L', 'N', 'N', 'Y', 2, &
    (/ -1.5326756092958978d-301, -3.9506525435677376d-261, 0.0d0, &
      0.9218277092659044d0 /), &
    (/ -0.29001405708958117d0, -0.9898796593723258d0 /), &
    (/ 1.9561484283043917d-153, 0.7603880491854568d0 /))
  call run_given('292-1-del', 'L', 'N', 'N', 'N', 2, &
    (/ -0.02741774778227213d0, 0.8681834712010732d0, 0.0d0, &
      0.20520746205244556d0 /), &
    (/ -1d+300, 0.8368391486987654d0 /))
  call run_given('267-1-del_279-1-p1_279-2-p1', 'L', 'N', 'U', 'Y', 3, &
    (/ -1d+300, -9.201353004777951d+284, 9.223873434429743d-154, &
      0.0d0, 5.183714459648157d-159, 2.0d0, &
      0.0d0, 0.0d0, -2.6468593672908437d-152 /), &
    (/ -1.6735071745296293d-154, -1d+300, 2.0d0 /))
  call run_given('430-2-del', 'L', 'T', 'N', 'Y', 4, &
    (/ 3.0d0, -0.6749564323923347d0, -9.9792015476736d+291, &
      0.5d0, 0.0d0, -1.0d0, &
      1.0d0, -3.3121669799470475d+98, 0.0d0, &
      0.0d0, -1.0d0, 1d+300, &
      0.0d0, 0.0d0, 0.0d0, &
      0.0d0 /), &
    (/ 1.6166970547304306d+156, 2.0d0, 2.7667746436224646d+282, &
      0.5d0 /))
  call run_given('261-1-bnd', 'U', 'N', 'U', 'Y', 5, &
    (/ 0.5d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 2.0d0, &
      -3.7822445644979716d-282, 0.0d0, 0.0d0, &
      0.0d0, 3.631700437832d-115, 1.0020841800044864d-292, &
      4.9896007738368d+291, 0.0d0, 0.0d0, &
      -1d-300, 2.5379863894624306d-159, 1.0d0, &
      4.1654280290681093d+161, 0.0d0, -1.0020841800044864d-292, &
      0.0d0, -2.529857507105756d-302, -9.9792015476736d+291, &
      -4.13047107582888d+302 /), &
    (/ 0.26103852096062075d0, -0.7930569070359026d0, 0.7138635710412d0, &
      -1.0020841800044864d-292, 2.0d0 /))
  call run_given('328-2-bnd', 'L', 'N', 'N', 'Y', 1, &
    (/ -3.2842901918255884d-302 /), &
    (/ 0.5388959513692633d0 /), &
    (/ 9.9792015476736d+291 /))
  call run_given('267-1-short', 'L', 'N', 'U', 'N', 3, &
    (/ 1.0d0, -0.09724850072397317d0, 0.0d0, &
      0.0d0, 0.0d0, 0.9619142375709089d0, &
      0.0d0, 0.0d0, -1d-300 /), &
    (/ 3.0d0, 1d-300, -1.7976931348623157d+308 /))
  call run_given('305-2-del', 'L', 'N', 'N', 'N', 5, &
    (/ 1.0d0, 3.0d0, -0.24223727883875246d0, &
      -5.18447611519434d-154, -1.0d0, 0.0d0, &
      -0.008588464468991641d0, 2.0d0, 1.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      1.0d0, 4.9896007738368d+291, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      9.168787298078592d-300, 0.9525403100776209d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      1.0d0 /), &
    (/ -0.3171059495383436d0, -2.2128216438493272d+293, 0.3770517527018915d0, &
      -0.2696467839505742d0, -9.9792015476736d+291 /))
  call run_given('266-1-bnd_274-1-short', 'U', 'N', 'U', 'Y', 2, &
    (/ -4.9896007738368d+291, 0.0d0, 0.19524877387809036d0, &
      0.0d0 /), &
    (/ -9.9792015476736d+291, -5.2075819859273344d-284 /), &
    (/ 1.0d0, 1d-300 /))
  call run_given('420-4-del', 'U', 'T', 'N', 'Y', 3, &
    (/ -1d+300, 0.0d0, 0.0d0, &
      0.0d0, 1.0020841800044864d-292, 0.0d0, &
      4.715969661102961d+151, 4.9896007738368d+291, 9.9792015476736d+291 /), &
    (/ 1d+300, -9.9792015476736d+291, 1.0020841800044864d-292 /))
  call run_given('279-1-short', 'L', 'N', 'U', 'Y', 2, &
    (/ -1d+300, -1.7976931348623157d+308, 0.0d0, &
      -4.9896007738368d+291 /), &
    (/ -1d+300, 5.283913692717909d+298 /), &
    (/ 2.2106128088342114d-153, 5.8027050772763185d-151 /))
  call run_given('164-1-del', 'L', 'N', 'N', 'Y', 1, &
    (/ -0.7542808129239272d0 /), &
    (/ 0.0d0 /))
  call run_given('341-2-m1', 'L', 'N', 'U', 'Y', 5, &
    (/ -0.1098842104477269d0, 0.2926099511294673d0, 3.0d0, &
      1d-300, 2.954167187863315d+150, 0.0d0, &
      0.5d0, 0.757775671667315d0, -1.0020841800044864d-292, &
      1d+300, 0.0d0, 0.0d0, &
      3.0d0, -1.0d0, -9.9792015476736d+291, &
      0.0d0, 0.0d0, 0.0d0, &
      -7.670138741399244d+281, 3.357656214996734d+152, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      -1.0d0 /), &
    (/ 1.0550621375635117d-158, -1.2489092634390358d-291, 0.9741894584028932d0, &
      -0.1644675858153345d0, 0.5d0 /))
  call run_given('298-2-bnd', 'U', 'N', 'N', 'Y', 3, &
    (/ -1.0d0, 0.0d0, 0.0d0, &
      4.9896007738368d+291, -1d-300, 0.0d0, &
      3.0d0, 3.0d0, 0.4096475911371631d0 /), &
    (/ -1d+300, 2.0d0, 1.0020841800044864d-292 /))
  call run_given('315-1-del', 'L', 'N', 'N', 'N', 5, &
    (/ 1.0020841800044864d-292, 8.815632634154218d+153, -0.2609246751577242d0, &
      1.1827381977498808d+152, 1d+300, 0.0d0, &
      0.0d0, 3.0d0, 1.7976931348623157d+308, &
      -1d-300, 0.0d0, 0.0d0, &
      0.6009033991028105d0, 1.0d0, 0.4201235768478939d0, &
      0.0d0, 0.0d0, 0.0d0, &
      -0.01912052976857892d0, 9.184250841857251d+152, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      1.511163755318583d+296 /), &
    (/ -1d-300, -0.3675487215479597d0, 6.390606541845675d+151, &
      -2.160127429742233d-153, -1.1450540862672198d+175 /))
  call run_given('317-1-del', 'L', 'N', 'N', 'Y', 5, &
    (/ 0.0d0, 0.2689507395350146d0, -0.8811126378742571d0, &
      0.21942239032100064d0, 0.3420998516222926d0, 0.0d0, &
      0.7698701851860947d0, 0.2581182090836196d0, -0.6176704846404821d0, &
      -9.9792015476736d+291, 0.0d0, 0.0d0, &
      0.5d0, 1d+300, -0.5066809940648642d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.037959953322056705d0, -0.7333236680055613d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      0.28253573797761256d0 /), &
    (/ -1d+300, -0.13567323663070485d0, 0.7001057321671889d0, &
      -0.5911925079259986d0, -0.8833309439398958d0 /))
  call run_given('407-3-bnd', 'L', 'T', 'U', 'N', 5, &
    (/ -1d-300, 3.0d0, 9.9792015476736d+291, &
      -9.9792015476736d+291, 1.0020841800044864d-292, 0.0d0, &
      8.722420081447508d-159, 1d-300, -1.0020841800044864d-292, &
      1.0d0, 0.0d0, 0.0d0, &
      -1d+300, -0.2469413891653257d0, 2.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      2.0d0, -1d-300, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      1.7264061780451598d+298 /), &
    (/ -1.0020841800044864d-292, 0.5d0, 4.9896007738368d+291, &
      2.0d0, 0.20294534191626368d0 /))
  call run_given('288-1-bnd', 'U', 'N', 'N', 'Y', 2, &
    (/ 0.5d0, 0.0d0, 1.0d0, &
      -1.0020841800044864d-292 /), &
    (/ -2.3286896964418227d+295, -1.0020841800044864d-292 /))
  call run_given('286-1-bnd', 'U', 'N', 'N', 'Y', 3, &
    (/ -0.030130052487426506d0, 0.0d0, 0.0d0, &
      2.0d0, 1.0020841800044864d-292, 0.0d0, &
      1d-300, -9.616589289952598d+153, -2.3197532228358367d+157 /), &
    (/ 0.0d0, 0.0d0, -1.7976931348623157d+308 /), &
    (/ 3.0d0, 4.9896007738368d+291, 2.024396466499839d-307 /))
  call run_given('279-1-m1', 'L', 'N', 'U', 'Y', 5, &
    (/ 0.19844361822979684d0, 0.4719228276386498d0, 0.24601167498436372d0, &
      0.3722300116774766d0, -0.7661318945540729d0, 0.0d0, &
      0.3189965017694032d0, 0.2674411177949241d0, -8.719882734416956d-207, &
      -0.8165469485412105d0, 0.0d0, 0.0d0, &
      -0.6093686156018491d0, 0.5750823913026053d0, -0.32128112172767576d0, &
      0.0d0, 0.0d0, 0.0d0, &
      -0.8590245097219127d0, -0.28080020532049244d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      9.9792015476736d+291 /), &
    (/ 0.546991038856558d0, -0.09822508837013744d0, -0.29540157285304813d0, &
      -0.846656411814809d0, -0.7448347246948792d0 /), &
    (/ 2.0d0, 2.0d0, 3.2545151733467216d+150, &
      9.9792015476736d+291, 1.0d0 /))
  call run_given('287-1-bnd', 'L', 'N', 'N', 'Y', 3, &
    (/ 0.5d0, -1d+300, 0.40493998276299803d0, &
      0.0d0, 3.0d0, 2.9705581511561604d+302, &
      0.0d0, 0.0d0, 1.0d0 /), &
    (/ 1.0d0, 1d+300, -1d+300 /), &
    (/ 1.0d0, 1.221812429832705d+282, 1.8195666177024184d-152 /))
  call run_given('406-2-bnd', 'U', 'T', 'N', 'Y', 5, &
    (/ -8.098194866946776d-152, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, -0.9303476335156465d0, &
      2.0d0, 0.0d0, 0.0d0, &
      0.0d0, -7.021424051819153d-287, -1.0d0, &
      1d-300, 0.0d0, 0.0d0, &
      -3.634125966674261d+152, 0.859214757503576d0, 1d-300, &
      -1d+300, 0.0d0, 3.0d0, &
      -0.28085814569185397d0, 2.0d0, 1.0d0, &
      1.0d0 /), &
    (/ 2.0d0, 7.677892819246322d+280, -7.079930658699387d-158, &
      0.0d0, 1.0d0 /), &
    (/ 3.0d0, 2.0d0, 0.22033961919152167d0, &
      0.7956902430372732d0, 0.47117571135571956d0 /))
  call run_given('174-1-del', 'U', 'N', 'N', 'Y', 3, &
    (/ 2.0493025937471283d-286, 0.0d0, 0.0d0, &
      -1d-300, 7.980931655403545d-295, 0.0d0, &
      -3.180469393488515d-281, 4.9896007738368d+291, -1d+300 /), &
    (/ 3.429934904314096d-157, -4.504312970225515d-153, 0.0d0 /))
  call run_given('359-1-bnd', 'U', 'T', 'N', 'N', 2, &
    (/ 1.0d0, 0.0d0, 1024.0d0, &
      -1.0d0 /), &
    (/ 9.516908214257812d+285, 9.7453140114d+288 /))
  call run_given('171-1-bnd', 'U', 'N', 'N', 'N', 5, &
    (/ 1.0619770181653914d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.2954886114669446d0, &
      1.638546462468126d0, 0.0d0, 0.0d0, &
      0.0d0, 0.0d0, 0.0d0, &
      1.0020841800044864d-292, 0.0d0, 0.0d0, &
      0.092631605031263d0, 0.8593857604355486d0, -0.30352435973637004d0, &
      1.8330429554139465d0, 0.0d0, 0.9059032843941373d0, &
      -0.4834991877356075d0, -0.1708482723547371d0, 0.553086533934384d0, &
      1.3626879175951183d0 /), &
    (/ 5.0874930634570745d-11, -1.2823807553771795d-10, 9.809683030382584d-11, &
      2.5370766560254044d-11, -5.29471563794404d-11 /))
  call run_given('120-1-bnd_116-1-bnd', 'U', 'N', 'N', 'N', 4, &
    (/ 1.0d0, 0.0d0, 0.0d0, &
      0.0d0, 0.25d0, 1.0d0, &
      0.0d0, 0.0d0, 1.7870742915909389d+308, &
      1.0618843271376822d+306, 1.0d0, 0.0d0, &
      1.7976931348623157d+308, 1.7976931348623157d+308, 0.5d0, &
      1.0d0 /), &
    (/ 1.0d0, 2.0d0, 3.0d0, &
      4.0d0 /))
  ! NORMIN = 'Y' with a CNORM that understates column 3 (0, while
  ! |A(2,3)| = 2**500) and states 2**480 for column 2: GROW = 1/(1+2**480) >
  ! SMLNUM takes the unscaled solve, which the careful solve would rescale.
  call run_given('185-del-grow', 'U', 'N', 'U', 'Y', 3, &
    (/ 1.0d0, 0.0d0, 0.0d0, 1.0d0, 1.0d0, 0.0d0, 0.0d0, 2.0d0**500, 1.0d0 /), &
    (/ 0.0d0, 0.0d0, 1.0d0 /), (/ 0.0d0, 2.0d0**480, 0.0d0 /))

contains

  double precision function urand()
    ! Park-Miller minimal standard LCG, uniform in (0, 1).
    iseed = int( mod( int(iseed, 8) * 16807_8, 2147483647_8 ) )
    urand = dble(iseed) / 2147483647.0d0
  end function

  double precision function sgnrand(lo, hi)
    ! Random sign times 10**U(lo, hi).
    double precision, intent(in) :: lo, hi
    double precision :: e
    e = lo + (hi - lo) * urand()
    sgnrand = 10.0d0**e
    if (urand() < 0.5d0) sgnrand = -sgnrand
  end function

  double precision function moder(isdiag)
    logical, intent(in) :: isdiag
    if (isdiag) then
      moder = sign(1.0d0 + urand(), urand() - 0.5d0)
    else
      moder = 2.0d0 * urand() - 1.0d0
    end if
  end function

  double precision function entry(f, isdiag, sp)
    ! sp: this entry is in the family's special column.
    integer, intent(in) :: f
    logical, intent(in) :: isdiag, sp
    entry = moder(isdiag)
    select case (f)
    case (2)
      if (isdiag .and. sp) entry = sign(1.0d-300 * (1.0d0 + urand()), urand() - 0.5d0)
    case (3)
      if (isdiag .and. sp) entry = sign(1.0d-200 * (1.0d0 + urand()), urand() - 0.5d0)
    case (4)
      if (.not. isdiag .and. sp) entry = sgnrand(299.0d0, 300.0d0)
    case (5)
      if (sp) entry = sgnrand(299.0d0, 300.0d0)
    case (6)
      if (isdiag .and. sp) entry = 0.0d0
    case (7)
      if (isdiag) then
        entry = sgnrand(-300.0d0, 300.0d0)
      else
        entry = sgnrand(-5.0d0, 295.0d0)
      end if
    case (8)
      if (.not. isdiag) entry = sgnrand(40.0d0, 120.0d0)
    case (9)
      if (.not. isdiag .and. sp) entry = sgnrand(290.0d0, 291.3d0)
    case (10)
      if (isdiag) then
        entry = sgnrand(-150.0d0, 150.0d0)
      else
        entry = sgnrand(-5.0d0, 150.0d0)
      end if
    case (11)
      if (.not. isdiag .and. sp) entry = sgnrand(307.7d0, 308.25d0)
    case (12)
      if (.not. isdiag) entry = sgnrand(306.0d0, 308.25d0)
    end select
    if (abs(entry) > huge(entry)) entry = sign(huge(entry), entry)
  end function

  double precision function xentry(f)
    integer, intent(in) :: f
    select case (f)
    case (3)
      xentry = sgnrand(149.0d0, 151.0d0)
    case (5, 9)
      xentry = sgnrand(-1.0d0, 300.0d0)
    case (7)
      xentry = sgnrand(-5.0d0, 300.0d0)
    case (10)
      xentry = sgnrand(-5.0d0, 150.0d0)
    case (12)
      xentry = sgnrand(-300.0d0, 300.0d0)
    case default
      xentry = 2.0d0 * urand() - 1.0d0
    end select
  end function

  subroutine run_case(f, rep, cu, ct, cdg, cnm, n, lda)
    integer, intent(in) :: f, rep, n, lda
    character, intent(in) :: cu, ct, cdg, cnm
    double precision :: a(9, 9), x0(9)
    integer :: i, j, jsp
    character(len=64) :: nm
    jsp = 1
    if (rep == 2) jsp = (n + 1) / 2
    if (rep == 3) jsp = n
    a = 0.0d0
    do j = 1, n
      do i = 1, n
        if ((cu == 'U' .and. i <= j) .or. (cu == 'L' .and. i >= j)) then
          a(i, j) = entry(f, i == j, j == jsp)
        end if
      end do
    end do
    do i = 1, n
      x0(i) = xentry(f)
    end do
    write(nm, '(A,I0,A,I0,A,A,A,A,A)') '_f', f, 'r', rep, '_', cu, ct, cdg, cnm
    call finish(nm, cu, ct, cdg, cnm, n, lda, a, x0)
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

  subroutine finish(tag, cu, ct, cdg, cnm, n, lda, a, x0, cnv)
    ! Column norms (NORMIN = 'Y', or CNV when given) or a stale CNORM
    ! (NORMIN = 'N'), solve, print.
    character(*), intent(in) :: tag
    integer, intent(in) :: n, lda
    character, intent(in) :: cu, ct, cdg, cnm
    double precision, intent(in) :: a(9, 9), x0(9)
    double precision, intent(in), optional :: cnv(*)
    double precision :: ap(81), xb(9), cn0(9), cn(9), sc
    double precision :: dasum
    external :: dasum
    integer :: i, j, inf
    character(len=80) :: nm
    cn0 = 3.0d0
    if (present(cnv)) then
      cn0(1:n) = cnv(1:n)
    else if (cnm == 'Y') then
      do j = 1, n
        if (cu == 'U') then
          cn0(j) = dasum(j - 1, a(1, j), 1)
        else
          cn0(j) = 0.0d0
          if (j < n) cn0(j) = dasum(n - j, a(j + 1, j), 1)
        end if
      end do
    end if
    ap = 0.0d0
    do j = 1, n
      do i = 1, n
        ap(i + (j - 1) * lda) = a(i, j)
      end do
    end do
    xb = x0
    cn = cn0
    sc = -1.0d0
    call dlatrs(cu, ct, cdg, cnm, n, ap, lda, xb, sc, cn, inf)
    ic = ic + 1
    write(nm, '(A,I0,A)') 'battery_', ic, trim(tag)
    call begin_test(nm)
    call print_char('uplo', cu)
    call print_char('trans', ct)
    call print_char('diag', cdg)
    call print_char('normin', cnm)
    call print_int('N', n)
    call print_int('lda', lda)
    call print_vals('A', ap, lda * n)
    call print_vals('x0', x0, n)
    call print_vals('cnorm0', cn0, n)
    call print_vals('x', xb, n)
    call print_scalar('scale', sc)
    call print_vals('cnorm', cn, n)
    call print_int('info', inf)
    call end_test()
  end subroutine

  subroutine run_given(tag, cu, ct, cdg, cnm, n, av, xv, cnv)
    ! A case found by mutating base.js (ticket 0110): A as N*N, column-major
    ! (stored with LDA = N + 1); CNV, when given, is the input CNORM.
    character(*), intent(in) :: tag
    integer, intent(in) :: n
    character, intent(in) :: cu, ct, cdg, cnm
    double precision, intent(in) :: av(*), xv(*)
    double precision, intent(in), optional :: cnv(*)
    double precision :: a(9, 9), x0(9)
    integer :: i, j
    a = 0.0d0
    x0 = 0.0d0
    do j = 1, n
      do i = 1, n
        a(i, j) = av(i + (j - 1) * n)
      end do
      x0(j) = xv(j)
    end do
    if (present(cnv)) then
      call finish('_' // tag // '_' // cu // ct // cdg // cnm, cu, ct, cdg, cnm, n, n + 1, a, x0, cnv)
    else
      call finish('_' // tag // '_' // cu // ct // cdg // cnm, cu, ct, cdg, cnm, n, n + 1, a, x0)
    end if
  end subroutine

end program
