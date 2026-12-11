program test_zlarrv
  ! ZLARRV is called by ZSTEMR after DLARRE. Each case reproduces what ZSTEMR
  ! does between the two calls (no scaling: every matrix here has a norm in
  ! [RMIN, RMAX]), prints DLARRE's outputs (the inputs ZLARRV sees), then
  ! calls ZLARRV and prints every output.
  use test_utils
  implicit none

  integer, parameter :: NMAX = 97
  double precision :: d0(NMAX), e0(NMAX)
  integer :: i
  ! Optional edits of DLARRE's output, applied by run_case when nonzero:
  integer :: pert_k = 0, shift_row = 0, shift_w = 0
  double precision :: pert_f = 0.0d0, pert_g = 0.0d0, shift_val = 0.0d0
  ! The edits of test_dlarrv.f90 (cases x_*, which repeat its matrices):
  ! SHIFT1 is added to the (zero) shift of every 1x1 block and taken off its
  ! eigenvalue; PERT moves the eigenvalue approximations alternately down and
  ! up by that fraction of the neighboring gaps, widening WERR; GERSMOD = 1
  ! (2) widens the Gershgorin bound of the first (last) row of each block;
  ! GAPMOD lowers WGAP(1) to exactly MINRGP*|W(1)|.
  double precision :: D(NMAX), E(NMAX), SHIFT1 = 0.0d0, PERT = 0.0d0
  integer :: GERSMOD = 0, N, ITYP, ISD
  logical :: GAPMOD = .false.
  ! If gapset_k > 0, WGAP(gapset_k) is set to gapset_v (a smaller gap is
  ! still a valid estimate)
  integer :: gapset_k = 0
  double precision :: gapset_v = 0.0d0
  character(len=32) :: CNAME
  double precision :: epsm
  double precision :: dlamch
  external :: dlamch

  epsm = dlamch('Precision')

  ! 1x1 matrix: the singleton-block path.
  d0(1) = 2.5d0
  call run_case('n1', 'A', 1, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! 2x2 matrix.
  d0(1) = 1.0d0; d0(2) = 3.0d0
  e0(1) = 0.5d0
  call run_case('n2', 'A', 2, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! 6x6 irregular, well separated eigenvalues.
  do i = 1, 6
    d0(i) = 2.0d0 + sin(dble(i))
    e0(i) = 0.5d0 + 0.3d0*cos(dble(i))
  end do
  call run_case('n6_all', 'A', 6, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! 9x9 that splits into blocks of sizes 4, 1 and 4.
  do i = 1, 9
    d0(i) = 1.0d0 + 0.5d0*dble(i) + 0.1d0*sin(dble(3*i))
    e0(i) = 0.4d0 + 0.2d0*cos(dble(2*i))
  end do
  e0(4) = 0.0d0
  e0(5) = 0.0d0
  call run_case('n9_split', 'A', 9, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! Wilkinson W21+: close pairs of eigenvalues (clusters, new RRRs).
  do i = 1, 21
    d0(i) = abs(dble(11 - i))
    e0(i) = 1.0d0
  end do
  call run_case('wilk21', 'A', 21, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  ! The same matrix, only eigenvectors DOL..DOU.
  call run_case('wilk21_dol3_dou10', 'A', 21, d0, e0, 0.0d0, 0.0d0, 0, 0, 3, 10)
  call run_case('wilk21_dol1_dou6', 'A', 21, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, 6)
  call run_case('wilk21_dol16_dou21', 'A', 21, d0, e0, 0.0d0, 0.0d0, 0, 0, 16, 21)
  call run_case('wilk21_dol11_dou11', 'A', 21, d0, e0, 0.0d0, 0.0d0, 0, 0, 11, 11)

  ! Two Wilkinson W7+ glued by a tiny off-diagonal: tight clusters.
  do i = 1, 7
    d0(i) = abs(dble(4 - i))
    d0(i+7) = abs(dble(4 - i))
    e0(i) = 1.0d0
    e0(i+7) = 1.0d0
  end do
  e0(7) = 1.0d-7
  call run_case('glued_w7', 'A', 14, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! The same negated and moved down by 5, followed by a 2x2 block of larger
  ! eigenvalues: a child cluster at the right end of a block that is not the
  ! last (the next block's eigenvalues are still relative to its shift).
  do i = 1, 14
    d0(i) = -d0(i) - 5.0d0
  end do
  e0(14) = 0.0d0
  d0(15) = -2.0d0
  d0(16) = -1.0d0
  e0(15) = 0.5d0
  call run_case('glued_w7_then_block', 'A', 16, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! Three such copies, the first two glued by 1e-8 and the third moved down
  ! by 1e-5 (glued by 1e-8), then the 2x2 block: clusters of three at depth
  ! 0 that hold a tight pair, so the tree has depth 2 at the right end of a
  ! block that is not the last.
  do i = 1, 7
    d0(i) = -abs(dble(4 - i)) - 5.0d0
    d0(i+7) = d0(i)
    d0(i+14) = d0(i) - 1.0d-5
    e0(i) = 1.0d0
    e0(i+7) = 1.0d0
    e0(i+14) = 1.0d0
  end do
  e0(7) = 1.0d-8
  e0(14) = 1.0d-8
  e0(21) = 0.0d0
  d0(22) = -2.0d0
  d0(23) = -1.0d0
  e0(22) = 0.5d0
  call run_case('glued3_w7_then_block', 'A', 23, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  call run_case('glued_w7_dol4_dou9', 'A', 14, d0, e0, 0.0d0, 0.0d0, 0, 0, 4, 9)

  ! 1-2-1 Toeplitz: clustered at both ends of the spectrum.
  do i = 1, 12
    d0(i) = 2.0d0
    e0(i) = 1.0d0
  end do
  call run_case('toeplitz12', 'A', 12, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! RANGE = 'V' and RANGE = 'I' on an irregular 10x10.
  do i = 1, 10
    d0(i) = 3.0d0*sin(dble(i)) + 0.2d0*dble(i)
    e0(i) = 0.7d0 + 0.25d0*cos(dble(5*i))
  end do
  call run_case('n10_range_v', 'V', 10, d0, e0, -1.0d0, 2.0d0, 0, 0, 1, -1)
  call run_case('n10_range_i', 'I', 10, d0, e0, 0.0d0, 0.0d0, 3, 7, 1, -1)
  call run_case('n10_all', 'A', 10, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! Wilkinson W21+ restricted to an index range inside the clusters.
  do i = 1, 21
    d0(i) = abs(dble(11 - i))
    e0(i) = 1.0d0
  end do
  call run_case('wilk21_range_i', 'I', 21, d0, e0, 0.0d0, 0.0d0, 12, 19, 1, -1)

  ! The split 9x9 again: RANGE = V selects no eigenvalue of the first block,
  ! and DOL..DOU skips the first two blocks.
  do i = 1, 9
    d0(i) = 1.0d0 + 0.5d0*dble(i) + 0.1d0*sin(dble(3*i))
    e0(i) = 0.4d0 + 0.2d0*cos(dble(2*i))
  end do
  e0(4) = 0.0d0
  e0(5) = 0.0d0
  call run_case('n9_split_range_v', 'V', 9, d0, e0, 3.4d0, 6.0d0, 0, 0, 1, -1)
  call run_case('n9_split_dol6_dou9', 'A', 9, d0, e0, 0.0d0, 0.0d0, 0, 0, 6, 9)

  ! Matrices found by a random search that take the rarer paths of the
  ! Rayleigh-quotient iteration (inputs printed to 17 digits):
  ! a correction of the wrong sign forces bisection:
  d0(1:18) = (/ 8.0000000004587157d0, &
      7.0000000001413509d0, &
      6.0000000000199112d0, &
      5.0000000000821503d0, &
      4.0000000007618484d0, &
      3.0000000007988237d0, &
      2.0000000005623613d0, &
      1.0000000003372405d0, &
      1.9787219720251060d-10, &
      1.0000000003550840d0, &
      2.0000000001962581d0, &
      3.0000000001534923d0, &
      4.0000000007362715d0, &
      5.0000000001257323d0, &
      6.0000000005243006d0, &
      7.0000000004864971d0, &
      8.0000000005062173d0, &
      9.0000000009317151d0 /)
  e0(1:18) = (/ 1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0 /)
  call run_case('rqi_bisect', 'A', 18, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  ! MAXITR iterations, then bisection and a second step (STP2II):
  d0(1:18) = (/ 8.0000000005053966d0, &
      7.0000000007472423d0, &
      6.0000000005566951d0, &
      5.0000000003802025d0, &
      4.0000000008958665d0, &
      3.0000000007873369d0, &
      2.0000000004206551d0, &
      1.0000000009844301d0, &
      1.7506272387442557d-10, &
      1.0000000000417759d0, &
      2.0000000005938898d0, &
      3.0000000001193414d0, &
      4.0000000000095639d0, &
      5.0000000000048370d0, &
      6.0000000007237890d0, &
      7.0000000000928546d0, &
      8.0000000006000551d0, &
      9.0000000004627800d0 /)
  e0(1:18) = (/ 1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0 /)
  call run_case('rqi_maxitr', 'A', 18, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  ! the bisection interval collapses after a correction:
  d0(1:18) = (/ 1.0000040733306776d0, &
      2.0000131987391589d0, &
      1.0317420310475883d-5, &
      1.0000013457471264d0, &
      2.0000040860589343d0, &
      1.5901643240560106d-5, &
      1.0000066462679587d0, &
      2.0000083661009316d0, &
      2.5252659897461421d-5, &
      1.0000105589448820d0, &
      2.0000028005619956d0, &
      1.4130876432818826d-5, &
      1.0000077117251280d0, &
      2.0000201776585147d0, &
      1.7574097899378490d-6, &
      1.0000056630844674d0, &
      2.0000008817305308d0, &
      1.4727091792508568d-5 /)
  e0(1:18) = (/ 1.3609699540138426d-5, &
      8.8313466188767392d-6, &
      6.0174592318395642d-5, &
      7.6087408998649501d-5, &
      6.6436021948033518d-5, &
      3.2781661599923755d-5, &
      1.5261260251407222d-5, &
      5.7956041400984915d-6, &
      1.0920492488050966d-6, &
      5.2200837077346513d-5, &
      1.6267162195622400d-5, &
      9.6996267846328861d-6, &
      4.0105000463978014d-5, &
      6.8583773573754320d-5, &
      2.9358090416816364d-5, &
      4.5845768633048342d-5, &
      4.3451659392102899d-5, &
      2.3594145546399289d-5 /)
  call run_case('rqi_collapse', 'A', 18, d0, e0, 0.0d0, 0.0d0, 0, 0, 2, 16)

  ! More matrices from the random search (random, graded, clustered and split
  ! tridiagonals; inputs printed to 17 digits), chosen so that the tests check
  ! every statement of the cluster and Rayleigh-quotient code:
  d0(1:19) = (/ -8.9826117360621238d-2, &
      6.5825767475003626d-6, &
      2.8355793236892303d-3, &
      -1.0493327558675299d-2, &
      -2.2421117850584343d-2, &
      2.3171782032814265d-8, &
      5.0875342439214251d-7, &
      1.5852879656218135d-3, &
      8.5397278015584264d-5, &
      3.3455187882366905d-7, &
      4.4090123784643988d-6, &
      2.1691398609112655d-8, &
      1.3146208334443688d-8, &
      1.1903497644974830d-7, &
      1.9277145538571950d-4, &
      5.4631960117991045d-7, &
      -1.3772007166720859d-2, &
      -1.3097681421685972d-1, &
      7.5374439036107624d-7 /)
  e0(1:19) = (/ 1.4613338819062257d-7, &
      2.2450991281485619d-7, &
      6.3886562600038571d-8, &
      1.5527886916745649d-2, &
      4.3057026348446636d-1, &
      7.2743219124554787d-7, &
      1.4495559792101373d-1, &
      1.4209903653490134d-8, &
      9.8963563496184664d-3, &
      2.7604748201238077d-4, &
      1.9671077438922111d-7, &
      2.7978528747538939d-8, &
      1.8677666833609944d-3, &
      2.1713711321074100d-4, &
      5.6664633100801831d-2, &
      1.6723715900382536d-4, &
      4.2822644547992620d-4, &
      5.5947475539344205d-7, &
      4.4931782392276010d-1 /)
  call run_case('search_496', 'I', 19, d0, e0, 0.0d0, 0.0d0, 8, 14, 1, -1)
  d0(1:15) = (/ 1.8156830211127019d-6, &
      -2.4973709129771937d-1, &
      9.3209598068507111d-7, &
      2.8693207313987392d-3, &
      1.7066810168657109d-3, &
      7.6927894505286571d-7, &
      2.9940732666159944d-8, &
      5.7389949310948568d-8, &
      4.2133360682059543d-8, &
      1.0107990788964202d-5, &
      7.3059976408017420d-5, &
      5.3146146761453541d-8, &
      1.0130476849530357d-4, &
      -4.0987595390265547d-1, &
      4.9702381223671662d-5 /)
  e0(1:15) = (/ 2.6962055547247628d-2, &
      5.0226844616704737d-4, &
      4.3350997015046211d-3, &
      1.6049337685849874d-2, &
      9.2595954219829941d-7, &
      5.1391839088293668d-8, &
      1.6218583538418781d-7, &
      9.2124146837282137d-4, &
      8.5517716526659349d-2, &
      1.5939860870854160d-5, &
      0.0000000000000000d0, &
      5.4554307566531701d-4, &
      4.5646386942197152d-5, &
      4.5007467908707248d-5, &
      1.2083927964592635d-3 /)
  call run_case('search_408', 'I', 15, d0, e0, 0.0d0, 0.0d0, 7, 8, 1, -1)
  d0(1:11) = (/ 1.0000000285269157d0, &
      2.0000000277424586d0, &
      2.7357842299123071d-9, &
      1.0000000245188001d0, &
      2.0000000019207889d0, &
      3.5692762922919652d-8, &
      1.0000000029374705d0, &
      2.0000000278598420d0, &
      5.1909545083120736d-8, &
      1.0000000014308179d0, &
      2.0000000099129989d0 /)
  e0(1:11) = (/ 1.5408868481219223d-4, &
      0.0000000000000000d0, &
      0.0000000000000000d0, &
      2.1374847112149700d-4, &
      1.5954811436992526d-4, &
      3.5531389726485682d-4, &
      2.8327986929210742d-4, &
      7.9470677174300043d-5, &
      6.6621240945416909d-5, &
      3.3990061928485226d-4, &
      2.7552770557894506d-4 /)
  call run_case('search_2948', 'I', 11, d0, e0, 0.0d0, 0.0d0, 2, 9, 1, -1)
  d0(1:5) = (/ 1.0000000000036282d0, &
      2.0000000000027978d0, &
      1.1612508368892830d-13, &
      1.0000000000030402d0, &
      2.0000000000043245d0 /)
  e0(1:5) = (/ 7.4776627650482901d-6, &
      7.7530407433118617d-6, &
      6.9966088367156975d-6, &
      0.0000000000000000d0, &
      3.7858967780182061d-6 /)
  call run_case('search_2780', 'I', 5, d0, e0, 0.0d0, 0.0d0, 1, 2, 1, -1)
  d0(1:4) = (/ 1.9315976373485842d-6, &
      4.0354468397261077d-6, &
      2.3556978000809694d-5, &
      1.8260989265163094d-7 /)
  e0(1:4) = (/ 9.2884715377779230d-7, &
      4.4714501987037306d-4, &
      3.9298267086852693d-3, &
      2.0999167616847013d-6 /)
  call run_case('search_504', 'A', 4, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  d0(1:11) = (/ 1.0000112192847190d0, &
      2.0005912486619777d0, &
      3.2796309410754767d-4, &
      1.0006576958216538d0, &
      2.0001117779437934d0, &
      4.7672768718596983d-4, &
      1.0004871500565478d0, &
      2.0005216386213927d0, &
      5.1831339987177627d-4, &
      1.0004808877410221d0, &
      2.0001340948422253d0 /)
  e0(1:11) = (/ 0.0000000000000000d0, &
      0.0000000000000000d0, &
      4.8827022343212289d-7, &
      2.9708477822930964d-7, &
      3.7800198676924514d-9, &
      5.3758762400786916d-8, &
      5.5543151362310801d-8, &
      5.5783769639495000d-7, &
      1.5051225004324053d-7, &
      1.4488642532575503d-7, &
      2.9938328084264363d-7 /)
  call run_case('search_68', 'I', 11, d0, e0, 0.0d0, 0.0d0, 4, 9, 1, -1)
  d0(1:11) = (/ 3.1079044190165689d-7, &
      3.0815482494778949d-5, &
      6.6337246251727003d-6, &
      4.7695256419710501d-5, &
      3.1692080753940246d-7, &
      1.0649406223822428d-6, &
      2.6142584670224068d-4, &
      -3.7645857334628235d-1, &
      7.0739342865478285d-4, &
      1.3226690824808839d-7, &
      5.0306457160540917d-4 /)
  e0(1:11) = (/ 1.1752053052362763d-8, &
      1.1393248394146073d-7, &
      8.2961187868697273d-1, &
      5.0370270928944503d-3, &
      1.0817440743163693d-6, &
      7.9042310112581643d-2, &
      1.4303258766189518d-3, &
      1.0334499955048671d-6, &
      1.4418647863520711d-7, &
      0.0000000000000000d0, &
      1.0794584556112469d-7 /)
  call run_case('search_2120', 'I', 11, d0, e0, 0.0d0, 0.0d0, 4, 11, 1, -1)
  d0(1:11) = (/ 1.8250246558687011d-1, &
      5.0943747526063250d-3, &
      4.5198557556638775d-3, &
      1.5082004597235144d-3, &
      2.6132994032346805d-4, &
      2.5167743587230284d-5, &
      8.9669555614968576d-6, &
      5.0214035317748652d-7, &
      5.6999357358085956d-8, &
      2.1076201123519014d-8, &
      1.4018965731347995d-8 /)
  e0(1:11) = (/ 6.5016895703649720d-3, &
      1.3254713460266326d-3, &
      5.4730460710236293d-3, &
      1.0900842634305526d-3, &
      1.8219533555839426d-4, &
      4.2428183675560114d-5, &
      4.3922451997847946d-7, &
      2.2215320942538634d-6, &
      4.4849068502731524d-7, &
      8.1026573560052455d-8, &
      1.4684093836599956d-8 /)
  call run_case('search_649', 'A', 11, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  d0(1:11) = (/ 3.6926995708100219d-3, &
      2.2566087083220100d-2, &
      1.5901131339649532d-1, &
      1.3892312274617147d-3, &
      4.9833376880558673d-2, &
      1.1059474049910996d-1, &
      1.0907432476938202d-4, &
      4.4810043083984175d-2, &
      3.0954193364823059d-3, &
      8.1376891096005270d-4, &
      9.9142360105258298d-1 /)
  e0(1:11) = (/ 2.5501860981079439d-3, &
      4.3811576225383474d-3, &
      2.8517407298132738d-4, &
      2.3046304340579735d-4, &
      2.6548894214115092d-6, &
      1.2216590906049813d-6, &
      9.5413389405087062d-2, &
      1.1831204511625941d-1, &
      2.0178878738308039d-5, &
      3.4995537067233521d-4, &
      2.8580069166828366d-3 /)
  call run_case('search_877', 'A', 11, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  d0(1:18) = (/ 8.0000000009454482d0, &
      7.0000000001809592d0, &
      6.0000000007414496d0, &
      5.0000000009958887d0, &
      4.0000000007192780d0, &
      3.0000000005452390d0, &
      2.0000000008933294d0, &
      1.0000000000052636d0, &
      1.9862242969981148d-10, &
      1.0000000003104661d0, &
      2.0000000000147833d0, &
      3.0000000005068856d0, &
      4.0000000008614940d0, &
      5.0000000006899867d0, &
      6.0000000009970202d0, &
      7.0000000008555832d0, &
      8.0000000008940138d0, &
      9.0000000004344347d0 /)
  e0(1:18) = (/ 1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0, &
      1.0000000000000000d0 /)
  call run_case('search_1151', 'A', 18, d0, e0, 0.0d0, 0.0d0, 0, 0, 2, 16)

  ! Random 1-D Anderson-like matrices (inputs printed to 17 digits) whose DLARRE
  ! output is then made inaccurate for one eigenvalue (moved by 0.1 or -0.1 of
  ! its gap, with an error bound that does not contain it): the Rayleigh-quotient
  ! correction leaves the interval, bisection restarts with a new twist index,
  ! and the support of the final vector is narrower than an earlier iterate's,
  ! so the entries in between are zeroed.
  d0(1:26) = (/ -8.8523168526334683d-1, &
      -2.1000080252339592d-1, &
      6.2003345065071502d-1, &
      -3.1043812330209719d-1, &
      -3.1485749936010832d-1, &
      -9.0952127974082098d-1, &
      4.7505865394013602d-1, &
      -3.0268024921751069d-2, &
      3.2517258824090245d-1, &
      8.1667034142332007d-2, &
      1.5627450146028155d-1, &
      8.7845077134559468d-1, &
      -4.2343499685613373d-1, &
      -7.3742169050684581d-1, &
      -7.1004257147074301d-1, &
      -7.3756807982825423d-1, &
      4.4821918176141495d-1, &
      -1.0152119835438533d-1, &
      8.1372960811486705d-1, &
      4.9297162254681792d-1, &
      -7.9278221982113717d-1, &
      -2.4409945366861918d-1, &
      2.8009994187246656d-1, &
      -6.5915754765017365d-1, &
      -3.8714034146446719d-1, &
      -3.4687947044396061d-1 /)
  e0(1:26) = (/ 1.7457511011758603d-1, &
      1.6227129437215604d-1, &
      2.0392236418395260d-1, &
      1.6770826582503717d-1, &
      7.1474112075286825d-2, &
      1.4037682667440449d-1, &
      1.1648094504624298d-1, &
      5.1375032956665213d-2, &
      1.8714819486119649d-1, &
      2.1911133076657574d-1, &
      1.6071622804812527d-1, &
      6.6508957933206062d-2, &
      1.8501957392483648d-1, &
      1.0325770850131860d-1, &
      8.5349060107853258d-2, &
      1.9787550536370996d-1, &
      1.0451635302750001d-1, &
      1.8950364300795375d-1, &
      8.3986805110515317d-2, &
      1.0180169906758710d-1, &
      8.4741715471172555d-2, &
      5.7933578757304365d-2, &
      5.4271721906448800d-2, &
      1.5833381099073385d-1, &
      2.4417738281650775d-1, &
      7.6031745231656178d-2 /)
  pert_k = 24; pert_f = -0.1d0; pert_g = 0.3d0
  call run_case('support_shrinks_top', 'A', 26, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  pert_k = 0
  d0(1:27) = (/ -4.1894628968951375d-1, &
      3.5642431455742263d-1, &
      9.1229174925686052d-1, &
      -6.7496010190670774d-1, &
      -7.7701607532942774d-1, &
      -7.4817472657654882d-1, &
      -3.0574660771504125d-1, &
      9.2262245392354991d-1, &
      4.9933102464413692d-1, &
      1.6188840351857481d-1, &
      7.6271694747519603d-1, &
      -5.2904074741299434d-1, &
      -4.9121884240821734d-1, &
      -3.6282023929891682d-1, &
      8.5958045146518147d-1, &
      -3.4339462866170734d-1, &
      -4.1709110039240826d-3, &
      -2.3487010307798650d-1, &
      -5.6270267790451989d-1, &
      -8.4400430670792126d-1, &
      9.6044722617350020d-1, &
      -4.1922793660535462d-1, &
      -2.7486848680089815d-1, &
      -7.2165691852918679d-1, &
      7.2517431115659403d-1, &
      8.0702927535090518d-1, &
      -4.8534857943595910d-1 /)
  e0(1:27) = (/ 1.5247383838629153d-1, &
      2.2668407277958252d-1, &
      1.1629987364156419d-1, &
      1.9672595182436342d-1, &
      2.2976974485061918d-1, &
      9.6066533327873502d-2, &
      9.5299035284023087d-2, &
      1.9941659345482293d-1, &
      1.0279037344188072d-1, &
      2.1817871591009658d-1, &
      1.7223227846376060d-1, &
      7.3882703243493691d-2, &
      7.3690484962138647d-2, &
      1.1850741394852034d-1, &
      1.8018634903081426d-1, &
      1.0481800130618893d-1, &
      9.3909230274083891d-2, &
      9.4500165037497613d-2, &
      2.3172484920989328d-1, &
      7.0018250902169343d-2, &
      7.7148181722404480d-2, &
      1.9993860539313058d-1, &
      1.3913047038223028d-1, &
      9.9910670472493635d-2, &
      2.3123274681878320d-1, &
      1.1622025655092166d-1, &
      2.4593800567250684d-1 /)
  pert_k = 21; pert_f = -0.1d0; pert_g = 2.0d0
  call run_case('support_shrinks_bottom', 'A', 27, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  pert_k = 0

  ! The split 9x9 with a nonzero shift for its 1x1 block (DLARRE stores 0 there;
  ! ZLARRV adds the shift to the eigenvalue):
  do i = 1, 9
    d0(i) = 1.0d0 + 0.5d0*dble(i) + 0.1d0*sin(dble(3*i))
    e0(i) = 0.4d0 + 0.2d0*cos(dble(2*i))
  end do
  e0(4) = 0.0d0
  e0(5) = 0.0d0
  shift_row = 5; shift_w = 5; shift_val = 0.75d0
  call run_case('n9_split_singleton_shift', 'A', 9, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  shift_row = 0

  ! An Anderson-like matrix made inaccurate in the same way, where the restarted
  ! bisection must use the refined eigenvalue array of this block:
  d0(1:20) = (/ -3.0175626948227841d-3, &
      7.9050699210757647d-1, &
      -9.6868509827436045d-1, &
      2.9038727422331889d-1, &
      -3.4027012632408482d-2, &
      5.8557952601347507d-1, &
      -6.2016889778090256d-1, &
      -2.6758287083498367d-2, &
      -2.1190157718811231d-1, &
      1.4798320660989694d-1, &
      -7.5126458895111003d-1, &
      -3.1828086808794764d-1, &
      -9.8833539976999640d-1, &
      -1.4434470818453549d-1, &
      -7.5671146326767147d-1, &
      4.8048700873937045d-1, &
      -7.7805584042838327d-1, &
      9.9917161956867950d-2, &
      -2.6249742539150578d-1, &
      -4.6283134383394686d-1 /)
  e0(1:20) = (/ 7.9406279992469214d-2, &
      2.0393629843947453d-1, &
      6.4921455541929809d-2, &
      2.3434873485488078d-1, &
      7.7982863299369903d-2, &
      1.5635952856981150d-1, &
      7.4510895774535180d-2, &
      1.1911307511102831d-1, &
      1.5305747276505266d-1, &
      5.7772842309344499d-2, &
      2.2705575291200780d-1, &
      9.3016686416932615d-2, &
      2.3216387980595415d-1, &
      1.3168915088674737d-1, &
      5.2665627270116214d-2, &
      2.2348528760943986d-1, &
      1.0091748089480207d-1, &
      1.6770614136131712d-1, &
      7.7157344732443872d-2, &
      1.4587425332912346d-1 /)
  pert_k = 4; pert_f = -0.3d0; pert_g = 0.3d0
  call run_case('bisect_restart', 'A', 20, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  pert_k = 0

  ! Two tight pairs that fill the cluster list (N/2 clusters of two):
  d0(1:4) = (/ 1.0d0, 1.0d0, 5.0d0, 5.0d0 /)
  e0(1:4) = (/ 1.0d-6, 1.0d-3, 1.0d-6, 0.0d0 /)
  call run_case('two_pairs4', 'A', 4, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! Wilkinson W31+, its top pair only (M = 2): the pair is still a cluster after
  ! the first new representation, so the tree has depth M:
  do i = 1, 31
    d0(i) = abs(dble(16 - i))
    e0(i) = 1.0d0
  end do
  call run_case('wilk31_top_pair', 'I', 31, d0, e0, 0.0d0, 0.0d0, 30, 31, 1, -1)

  ! Wilkinson W11+ moved left by 10, then a 2x2 block: a cluster at the right
  ! end of the first block, followed by larger eigenvalues of the next block:
  do i = 1, 11
    d0(i) = abs(dble(6 - i)) - 10.0d0
    e0(i) = 1.0d0
  end do
  e0(11) = 0.0d0
  d0(12) = 0.0d0
  d0(13) = 1.0d0
  e0(12) = 0.5d0
  call run_case('split_cluster_end', 'A', 13, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! An Anderson-like matrix with its second eigenvalue moved: the support of
  ! that eigenvector shrinks at its end, which is the last row of the matrix:
  d0(1:28) = (/ 8.2710327937059813d-1, &
      9.4296473495175093d-1, &
      -8.6698787681909728d-1, &
      -5.1720218386052808d-1, &
      -8.1422188722881406d-1, &
      2.7449567574917211d-1, &
      7.6006238049549246d-1, &
      9.3427775789757939d-1, &
      -8.5837380174022870d-1, &
      9.0628602384250767d-1, &
      -8.0027031842187002d-1, &
      6.3857598932767545d-1, &
      -9.8804880691580377d-1, &
      -9.5110445789935971d-1, &
      6.3129645140535917d-1, &
      -2.2017769165016499d-1, &
      5.9437810210424269d-2, &
      8.5683269160835640d-1, &
      8.0386423385661576d-1, &
      7.8266447480591905d-1, &
      -9.5150596740366944d-1, &
      8.9639359456314782d-1, &
      3.3866458657506593d-2, &
      -1.3063437659222843d-1, &
      -8.5671151666725076d-1, &
      6.1385795714000446d-1, &
      -1.4312311352578422d-1, &
      1.1168671135659070d-1 /)
  e0(1:28) = (/ 1.2134391938127956d-1, &
      1.9373825130724270d-1, &
      2.2541029691690212d-1, &
      1.1749375965455551d-1, &
      7.9829843687732674d-2, &
      1.6889929868057113d-1, &
      1.7951664466068712d-1, &
      2.1487835457545945d-1, &
      1.0449600051906252d-1, &
      1.0314550257118651d-1, &
      2.1256958192694042d-1, &
      1.8458717713517164d-1, &
      2.3346319066111160d-1, &
      2.1009549888921480d-1, &
      1.2333472536524048d-1, &
      7.7910154212652960d-2, &
      1.2756632583230093d-1, &
      1.5709257341986627d-1, &
      1.2358643670965519d-1, &
      1.1956408300281809d-1, &
      1.1201252134759350d-1, &
      2.1613941008685489d-1, &
      1.3692519093823724d-1, &
      5.7988199923953390d-2, &
      1.5116985371590302d-1, &
      2.2054723708162510d-1, &
      1.5609522925370778d-1, &
      2.4196344870191766d-1 /)
  pert_k = 2; pert_f = 0.1d0; pert_g = 0.6d0
  call run_case('support_shrinks_last_row', 'A', 28, d0, e0, 0.0d0, 0.0d0, 0, 0, 1, -1)
  pert_k = 0

  ! The matrices of test_dlarrv.f90 (ZLARRV takes the same inputs as DLARRV):
  ! N = 1: a single 1x1 block
  N = 1
  D(1) = 3.5d0
  E(1) = 0.0d0
  call run_case('x_n1', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! N = 2
  N = 2
  D(1) = 2.0d0
  D(2) = -1.0d0
  E(1) = 0.75d0
  E(2) = 0.0d0
  call run_case('x_n2', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! N = 6, irregular entries, all eigenvalues
  N = 6
  do I = 1, N
    D(I) = sin( dble(I) ) * 3.0d0 + 0.5d0
    E(I) = cos( dble(I) * 0.7d0 ) + 0.25d0
  end do
  E(N) = 0.0d0
  call run_case('x_n6_all', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! N = 9 that splits into blocks (sizes 3, 1, 5)
  N = 9
  do I = 1, N
    D(I) = cos( dble(I) * 1.3d0 ) * 2.0d0 + dble(I) * 0.1d0
    E(I) = sin( dble(I) * 0.9d0 ) + 0.1d0
  end do
  E(3) = 0.0d0
  E(4) = 0.0d0
  E(N) = 0.0d0
  call run_case('x_n9_split', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! Wilkinson W21+ (pairs of close eigenvalues)
  N = 21
  do I = 1, N
    D(I) = dble( abs( 11 - I ) )
    E(I) = 1.0d0
  end do
  E(N) = 0.0d0
  call run_case('x_wilkinson21', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! Two glued copies of W21+: tight clusters (new RRRs via DLARRF)
  N = 42
  do I = 1, 21
    D(I) = dble( abs( 11 - I ) )
    D(I+21) = dble( abs( 11 - I ) )
    E(I) = 1.0d0
    E(I+21) = 1.0d0
  end do
  E(21) = 1.0d-6
  E(N) = 0.0d0
  call run_case('x_glued_wilkinson', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! Eigenvalues in a value range
  N = 12
  do I = 1, N
    D(I) = sin( dble(I) * 2.1d0 ) * 4.0d0
    E(I) = cos( dble(I) * 0.4d0 ) * 1.5d0 + 0.2d0
  end do
  E(N) = 0.0d0
  call run_case('x_n12_value', 'V', N, D, E, -1.5d0, 2.5d0, 0, 0, 1, -1)

  ! Eigenvalues by index
  N = 12
  do I = 1, N
    D(I) = sin( dble(I) * 2.1d0 ) * 4.0d0
    E(I) = cos( dble(I) * 0.4d0 ) * 1.5d0 + 0.2d0
  end do
  E(N) = 0.0d0
  call run_case('x_n12_index', 'I', N, D, E, 0.0d0, 0.0d0, 3, 9, 1, -1)

  ! Index range on the clustered Wilkinson matrix
  N = 21
  do I = 1, N
    D(I) = dble( abs( 11 - I ) )
    E(I) = 1.0d0
  end do
  E(N) = 0.0d0
  call run_case('x_wilkinson21_index', 'I', N, D, E, 0.0d0, 0.0d0, 12, 21, 1, -1)

  ! Subset of eigenvectors (DOL > 1, DOU < M) on the glued matrix
  N = 42
  do I = 1, 21
    D(I) = dble( abs( 11 - I ) )
    D(I+21) = dble( abs( 11 - I ) )
    E(I) = 1.0d0
    E(I+21) = 1.0d0
  end do
  E(21) = 1.0d-6
  E(N) = 0.0d0
  call run_case('x_glued_subset', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 30, 37)

  ! Subset of eigenvectors on a split matrix: whole blocks outside DOL:DOU
  N = 9
  do I = 1, N
    D(I) = cos( dble(I) * 1.3d0 ) * 2.0d0 + dble(I) * 0.1d0
    E(I) = sin( dble(I) * 0.9d0 ) + 0.1d0
  end do
  E(3) = 0.0d0
  E(4) = 0.0d0
  E(N) = 0.0d0
  call run_case('x_n9_subset', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 5, 6)

  ! Subset of eigenvectors on the W21+ (singletons outside DOL:DOU skipped)
  N = 21
  do I = 1, N
    D(I) = dble( abs( 11 - I ) )
    E(I) = 1.0d0
  end do
  E(N) = 0.0d0
  call run_case('x_wilkinson21_subset', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 3, 8)

  ! Value range that leaves the middle (1x1) block of a split matrix empty
  N = 9
  do I = 1, N
    D(I) = cos( dble(I) * 1.3d0 ) * 2.0d0 + dble(I) * 0.1d0
    E(I) = sin( dble(I) * 0.9d0 ) + 0.1d0
  end do
  E(3) = 0.0d0
  E(4) = 0.0d0
  E(N) = 0.0d0
  call run_case('x_n9_value_empty_block', 'V', N, D, E, -5.0d0, 0.5d0, 0, 0, 1, -1)

  ! The split matrix with nonzero shifts on its 1x1 blocks
  N = 9
  do I = 1, N
    D(I) = cos( dble(I) * 1.3d0 ) * 2.0d0 + dble(I) * 0.1d0
    E(I) = sin( dble(I) * 0.9d0 ) + 0.1d0
  end do
  E(3) = 0.0d0
  E(4) = 0.0d0
  E(N) = 0.0d0
  SHIFT1 = 0.375d0
  call run_case('x_n9_shifted_singleton', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  SHIFT1 = 0.0d0

  ! Copies of a 2x2 block glued by tiny entries: every eigenvalue is in a
  ! tight pair, so the cluster lists fill all of their slots
  do N = 4, 8, 4
    do I = 1, N, 2
      D(I) = 1.0d0
      D(I+1) = -1.0d0
      E(I) = 1.0d0
      E(I+1) = 1.0d-13 * dble(I)
    end do
    E(N) = 0.0d0
    write(CNAME, '(A,I0)') 'pairs', N
    call run_case('x_'//trim(CNAME), 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
    call run_case('x_'//trim(CNAME)//'_subset', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 2, N-1)
  end do

  ! Random matrices of several kinds (see GEN), all eigenvectors and a subset
  do ITYP = 1, 8
    do ISD = 1, 4
      N = 4 + mod( ISD*5 + ITYP*3, 15 )
      call gen( ITYP, ISD, N, D, E )
      write(CNAME, '(A,I0,A,I0)') 'fuzz', ITYP, '_', ISD
      call run_case('x_'//trim(CNAME), 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
      call run_case('x_'//trim(CNAME)//'_subset', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, &
                    max( 1, N/3), min( N, max( 1, N/3 ) + N/4 ) )
    end do
  end do

  ! Poor eigenvalue approximations: the support of an eigenvector shrinks
  ! between iterations, at its start and at its end
  PERT = 0.05d0
  call gen( 8, 199, 17, D, E )
  call run_case('x_support_shrinks_start', 'A', 17, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  PERT = 0.3d0
  call gen( 2, 113, 15, D, E )
  call run_case('x_support_shrinks_end', 'A', 15, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  do ITYP = 1, 8
    do ISD = 1, 2
      N = 6 + mod( ISD*7 + ITYP*5, 13 )
      call gen( ITYP, ISD + 10, N, D, E )
      write(CNAME, '(A,I0,A,I0)') 'perturbed', ITYP, '_', ISD
      call run_case('x_'//trim(CNAME), 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
    end do
  end do
  PERT = 0.0d0

  ! Spectral diameter from Gershgorin bounds that are wider at the first
  ! (GERSMOD = 1) or last (GERSMOD = 2) row of a block
  do ISD = 1, 2
    GERSMOD = ISD
    call gen( 4, ISD + 2, 25 + 5*ISD, D, E )
    write(CNAME, '(A,I0)') 'gers', ISD
    call run_case('x_'//trim(CNAME), 'A', 25 + 5*ISD, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  end do
  GERSMOD = 0

  ! A gap exactly at the threshold that separates clusters
  GAPMOD = .true.
  N = 6
  do I = 1, N
    D(I) = sin( dble(I) ) * 3.0d0 + 0.5d0
    E(I) = cos( dble(I) * 0.7d0 ) + 0.25d0
  end do
  E(N) = 0.0d0
  call run_case('x_gap_at_threshold', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  GAPMOD = .false.

  ! Two blocks, the second above the first
  N = 6
  D(1:6) = (/ 1.0d0, 2.0d0, 1.5d0, 10.0d0, 11.0d0, 12.0d0 /)
  E(1:6) = (/ 0.5d0, 0.3d0, 0.0d0, 0.4d0, 0.2d0, 0.0d0 /)
  call run_case('x_ascending_blocks', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! Tight pairs, all eigenvalues negative
  N = 4
  D(1:4) = (/ -9.0d0, -11.0d0, -9.0d0, -11.0d0 /)
  E(1:4) = (/ 1.0d0, 1.0d-13, 1.0d0, 0.0d0 /)
  call run_case('x_negative_pairs', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  call run_case('x_negative_pairs_subset', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 1, 3)

  ! Wilkinson W41+, its two largest eigenvalues (a pair closer than the
  ! precision of a shift: a second representation separates them)
  N = 41
  do I = 1, N
    D(I) = dble( abs( 21 - I ) )
    E(I) = 1.0d0
  end do
  E(N) = 0.0d0
  call run_case('x_wilkinson41_top_pair', 'I', N, D, E, 0.0d0, 0.0d0, 40, 41, 1, -1)

  ! The support_shrinks_* matrices after a 2x2 block (two eigenvalues, so
  ! the perturbation of each eigenvalue keeps its sign)
  PERT = 0.05d0
  call gen( 8, 199, 17, D(3), E(3) )
  D(1) = 100.0d0
  D(2) = 103.0d0
  E(1) = 1.0d0
  E(2) = 0.0d0
  call run_case('x_support_shrinks_start_second_block', 'A', 19, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  PERT = 0.3d0
  call gen( 2, 113, 15, D(3), E(3) )
  D(1) = 100.0d0
  D(2) = 103.0d0
  E(1) = 1.0d0
  E(2) = 0.0d0
  call run_case('x_support_shrinks_end_second_block', 'A', 17, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  PERT = 0.0d0

  ! Random cases found by searching a large pool of inputs for ones that
  ! reach rarely taken branches (named p<type>_<seed>_<pert>_<gersmod>)
  call gen( 4, 105, 46, D, E )
  call run_case('x_p4_5_0_0_i', 'I', 46, D, E, 0.0d0, 0.0d0, 11, 26, 1, -1)
  PERT = 0.3d0
  call gen( 1, 105, 12, D, E )
  call run_case('x_p1_5_2_0_s', 'A', 12, D, E, 0.0d0, 0.0d0, 0, 0, 4, 7)
  call gen( 2, 111, 27, D, E )
  call run_case('x_p2_11_2_0', 'A', 27, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  ! The same matrix after a 2x2 block: its support shrinks by more than one
  ! row at its end, in a block after the first
  call gen( 2, 111, 27, D(3), E(3) )
  D(1) = 100.0d0
  D(2) = 103.0d0
  E(1) = 1.0d0
  E(2) = 0.0d0
  call run_case('x_p2_11_2_0_second_block', 'A', 29, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  PERT = 0.05d0
  call gen( 4, 103, 36, D, E )
  call run_case('x_p4_3_1_0_i', 'I', 36, D, E, 0.0d0, 0.0d0, 9, 21, 1, -1)
  PERT = 0.0d0
  GERSMOD = 1
  call gen( 4, 103, 36, D, E )
  call run_case('x_p4_3_0_1', 'A', 36, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  GERSMOD = 0
  call gen( 1, 108, 33, D, E )
  call run_case('x_p1_8_0_0_i', 'I', 33, D, E, 0.0d0, 0.0d0, 8, 19, 1, -1)

  ! Random matrices (DLARNV) found to take the rarer paths of the
  ! Rayleigh quotient iteration:
  ! rejected corrections, bisection and the second step (STP2II)
  call gen( 8, 269, 7, D, E )
  call run_case('x_rq_bisection', 'A', 7, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  ! interval collapsed to bisection accuracy after a correction
  call gen( 2, 247, 13, D, E )
  call run_case('x_rq_converged', 'A', 13, D, E, 0.0d0, 0.0d0, 0, 0, 4, 7)
  ! MAXITR corrections without convergence: bisection is forced
  call gen( 8, 162, 18, D, E )
  call run_case('x_rq_maxitr', 'A', 18, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)
  ! Glued Wilkinson blocks where DLARRF finds no new representation (INFO = -2)
  call gen( 4, 70, 48, D, E )
  call run_case('x_dlarrf_fails', 'A', 48, D, E, 0.0d0, 0.0d0, 0, 0, 1, -1)

  ! The same failing block after a larger block (shifted down by 100) whose
  ! top cluster gets a new representation first: DLARRF writes LPLUS(1:48) of
  ! that block, and on the failure only LPLUS(1:IN-1) of the failing block
  ! is copied into Z (entry IN of the intermediate workspace is stale)
  call gen( 4, 3, 49, D, E )
  D(1:49) = D(1:49) - 100.0d0
  call gen( 4, 70, 48, D(50), E(50) )
  call run_case('x_dlarrf_fails_second_block', 'V', 97, D, E, -89.3d0, 12.0d0, 0, 0, 1, -1)

  ! The x_n12_index matrix with the right gap of its third eigenvalue
  ! lowered so that, at the first iterate, RESID = TOL*GAP exactly: the
  ! residual test is strict, so the iterate is accepted without a Rayleigh
  ! quotient correction
  N = 12
  do I = 1, N
    D(I) = sin( dble(I) * 2.1d0 ) * 4.0d0
    E(I) = cos( dble(I) * 0.4d0 ) * 1.5d0 + 0.2d0
  end do
  E(N) = 0.0d0
  gapset_k = 3
  gapset_v = 0.915406218682024d0
  call run_case('x_resid_at_threshold', 'I', N, D, E, 0.0d0, 0.0d0, 3, 9, 1, -1)
  gapset_k = 0

  ! Two glued copies of an 8x8 block, its 15th and 16th eigenvalues (a pair):
  ! the pair is still a cluster after the first new representation, so the
  ! representation tree has three levels, one more than M = 2
  N = 16
  D(1:8) = (/ 0.9571657180786133d0, 0.15844440460205078d0, -0.4963560104370117d0, &
    -0.10196208953857422d0, -0.10466289520263672d0, -0.8648099899291992d0, &
    -0.944683313369751d0, -0.13536477088928223d0 /)
  E(1:8) = (/ -0.10886669158935547d0, -0.03667736053466797d0, -0.46461009979248047d0, &
    -0.21786022186279297d0, -0.44193553924560547d0, 0.0848436951637268d0, &
    -0.0006210282444953918d0, 6.501656847561322d-16 /)
  D(9:16) = D(1:8)
  E(9:16) = E(1:8)
  E(16) = 0.0d0
  call run_case('x_tree_depth_m', 'I', N, D, E, 0.0d0, 0.0d0, 15, 16, 1, -1)

  ! A cluster that ends a block (W21+ shifted by -100, its top pair) is
  ! refined at depth 1 with only its first eigenvalue wanted (DOL = DOU = 20):
  ! the gap after the block's last eigenvalue is not updated from the next
  ! block's eigenvalues, and the skipped last eigenvalue keeps it
  N = 25
  do I = 1, 21
    D(I) = dble( abs( 11 - I ) ) - 100.0d0
    E(I) = 1.0d0
  end do
  E(21) = 0.0d0
  do I = 0, 3
    D(22+I) = -50.0d0 + dble(I)*0.7d0
    E(22+I) = 0.5d0
  end do
  E(25) = 0.0d0
  call run_case('cluster_ends_block_subset', 'A', N, D, E, 0.0d0, 0.0d0, 0, 0, 20, 20)

  ! A 2x2 representation given directly (no DLARRE): row 1 is nearly
  ! decoupled (L(1) = 1E-9), so Z = (1, ~5E-10) and ZTZ = 1, and the first
  ! iterate LAMBDA = 1 has MINGMA = D(1) - 1 = 2*EPS: |RQCORR| equals
  ! RQTOL*|LAMBDA| = 2*EPS exactly, and the strict test accepts LAMBDA
  call run_direct('rqcorr_at_threshold', 2, 2, 1, (/ 1.0d0 + 2.0d0*epsm, 3.0d0 /), &
    (/ 1.0d-9, 0.0d0 /), (/ 2 /), (/ 1.0d0, 3.0d0 /), (/ 1.0d-10, 1.0d-10 /), &
    (/ 1.9d0, 0.0d0 /), (/ 1, 1 /), (/ 1, 2 /), (/ 0.5d0, 3.5d0, 0.5d0, 3.5d0 /), &
    0.0d0, 4.0d0, dlamch('Safe minimum'))

  ! A 2x2 representation given directly (no DLARRE) with an error bound of
  ! a few ulps on its first eigenvalue: the first Rayleigh quotient
  ! correction is accepted and leaves the interval narrower than
  ! RQTOL*|LAMBDA|, which ends the iteration (USEDBS); the residual there
  ! equals the first one, so the first iterate is kept (STP2II)
  call run_direct('rq_converged_direct', 2, 2, 1, (/ -0.709723949432373d0, 1.0d0 /), &
    (/ 2.5906026363372803d0, 0.0d0 /), (/ 2 /), &
    (/ -4.62625126859186d0, 0.15341232203507138d0 /), &
    (/ 1.5408512028276078d-15, 1.5341232203507138d-9 /), (/ 4.77966349810191d0, 0.0d0 /), &
    (/ 1, 1 /), (/ 1, 2 /), (/ -100.0d0, 100.0d0, -100.0d0, 100.0d0 /), &
    -100.0d0, 100.0d0, dlamch('Safe minimum'))

  ! An accepted Rayleigh-quotient step lands exactly on LAMBDA = 1 with
  ! [LEFT, RIGHT] = [1 - 2**-51, 1], so RIGHT - LEFT equals RQTOL*|LAMBDA|
  ! exactly: the iteration goes on (strict <) instead of stopping (USEDBS)
  call run_direct('rq_interval_at_threshold', 2, 2, 1, (/ -0.24304532294498693d0, 5.7107925302849392d0 /), &
    (/ 4.9084778634316972d0, 0.0d0 /), (/ 2 /), &
    (/ -1.3879814147949219d0, 0.99999999999999956d0 /), &
    (/ 1.0000000000000001d-15, 4.4408920985006262d-16 /), (/ 2.3879814147949214d0, 0.0d0 /), &
    (/ 1, 1 /), (/ 1, 2 /), (/ -100.0d0, 100.0d0, -100.0d0, 100.0d0 /), &
    -100.0d0, 100.0d0, dlamch('Safe minimum'))

  ! The rq_converged_direct block (whose first eigenvector takes the second
  ! step, STP2II), then a 3x3 block whose second approximation equals D(1)
  ! of the block: the first pivot of the stationary transform is zero, the
  ! transform runs into a NaN past the twist index, and DLAR1V recomputes
  ! it with pivots of magnitude PIVMIN; PIVMIN is chosen so that the twist
  ! index is 2 with a residual small enough to accept the iterate at once
  ! (no second step for it)
  call run_direct('stp2ii_reset', 5, 5, 2, &
    (/ -0.709723949432373d0, 1.0d0, 0.5d0, 1.0d0, 0.6d0 /), &
    (/ 2.5906026363372803d0, 0.0d0, 0.5d0, 0.5d0, 0.0d0 /), (/ 2, 5 /), &
    (/ -4.62625126859186d0, 0.15341232203507138d0, -3.0d0, 0.5d0, 3.0d0 /), &
    (/ 1.5408512028276078d-15, 1.5341232203507138d-9, 1.0d-3, 1.0d-3, 1.0d-3 /), &
    (/ 4.77966349810191d0, 0.0d0, 2.0d0, 2.0d0, 0.0d0 /), &
    (/ 1, 1, 2, 2, 2 /), (/ 1, 2, 1, 2, 3 /), &
    (/ -100.0d0, 100.0d0, -100.0d0, 100.0d0, -100.0d0, 100.0d0, -100.0d0, 100.0d0, &
       -100.0d0, 100.0d0 /), -100.0d0, 100.0d0, 0.2916666666666665d0)

contains

  ! ZLARRV, all eigenvectors wanted, on a representation, its blocks and
  ! its eigenvalue approximations given directly (no DLARRE)
  subroutine run_direct(name, n, m, nsplit, d0in, l0in, isplit, w0, werr0, wgap0, &
                        iblock, indexw, gers, vl, vu, pivmin)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n, m, nsplit, isplit(*), iblock(*), indexw(*)
    double precision, intent(in) :: d0in(*), l0in(*), w0(*), werr0(*), wgap0(*)
    double precision, intent(in) :: gers(*), vl, vu, pivmin
    double precision :: dd(NMAX), ll(NMAX), w(NMAX), werr(NMAX), wgap(NMAX)
    double precision :: work(12*NMAX), eps, rtol1, rtol2
    integer :: isuppz(2*NMAX), iwork(7*NMAX), info, j
    complex*16 :: z(NMAX, NMAX)
    complex*16 :: zp(NMAX*NMAX)
    double precision :: zp_r(2*NMAX*NMAX)
    equivalence (zp, zp_r)
    double precision :: dlamch
    external :: dlamch, zlarrv
    eps = dlamch('Precision')
    rtol1 = sqrt(eps)
    rtol2 = max(sqrt(eps)*5.0d-3, 4.0d0*eps)
    dd(1:n) = d0in(1:n)
    ll(1:n) = l0in(1:n)
    w(1:m) = w0(1:m)
    werr(1:m) = werr0(1:m)
    wgap(1:m) = wgap0(1:m)
    call begin_test(name)
    call print_int('dlarre_info', 0)
    call print_int('n', n)
    call print_int('m', m)
    call print_int('nsplit', nsplit)
    call print_int('dol', 1)
    call print_int('dou', m)
    call print_scalar('vl', vl)
    call print_scalar('vu', vu)
    call print_scalar('pivmin', pivmin)
    call print_scalar('rtol1', rtol1)
    call print_scalar('rtol2', rtol2)
    call print_array('d_in', dd, n)
    call print_array('l_in', ll, n)
    call print_int_array('isplit', isplit, nsplit)
    call print_array('w_in', w, m)
    call print_array('werr_in', werr, m)
    call print_array('wgap_in', wgap, m)
    call print_int_array('iblock', iblock, m)
    call print_int_array('indexw', indexw, m)
    call print_array('gers', gers, 2*n)
    z = (99.0d0, -99.0d0)
    isuppz = 0
    work = 0.0d0
    iwork = 0
    call zlarrv(n, vl, vu, dd, ll, pivmin, isplit, m, 1, m, 1.0d-3, &
                rtol1, rtol2, w, werr, wgap, iblock, indexw, gers, z, NMAX, &
                isuppz, work, iwork, info)
    do j = 1, m
      zp((j-1)*n+1:j*n) = z(1:n, j)
    end do
    call print_int('info', info)
    call print_array('z', zp_r, 2*n*m)
    call print_int_array('isuppz', isuppz, 2*m)
    call print_array('w', w, m)
    call print_array('werr', werr, m)
    call print_array('wgap', wgap, m)
    call print_array('d', dd, n)
    call print_array('l', ll, n)
    call end_test()
  end subroutine

  subroutine gen(ityp, iseed, N, D, E)
    integer, intent(in) :: ityp, iseed, N
    double precision, intent(out) :: D(*), E(*)
    double precision :: X(2*NMAX), r
    integer :: ISEED4(4), I, ip
    ISEED4 = (/ mod(iseed,4096), ityp, 7, 1 /)
    call DLARNV( 1, ISEED4, 2*N, X )
    ip = 0
    do I = 1, N
      ip = ip + 1
      r = X(ip)
      select case (ityp)
      case (1)
        ! uniform in (-1, 1)
        D(I) = r*2-1
        ip = ip + 1
        E(I) = X(ip)*2-1
      case (3)
        ! 1-2-1 Toeplitz (no randomness)
        D(I) = 2.0d0
        E(I) = 1.0d0
      case (5)
        ! tiny diagonal, unit off-diagonal
        D(I) = dble(I) * 1.0d-8 * r
        E(I) = 1.0d0
      case (6)
        ! Clement-like: zero diagonal
        D(I) = 0.0d0
        E(I) = sqrt(dble(I*(N-I)))
      case (7)
        ! nearly a multiple of the identity
        D(I) = 1.0d0 + r*1.0d-10
        ip = ip + 1
        E(I) = X(ip)*1.0d-5
      case (2)
        ! graded
        D(I) = 10.0d0**(-dble(I)*16.0d0/N) * (r+0.5d0)
        ip = ip + 1
        E(I) = 10.0d0**(-dble(I)*16.0d0/N) * X(ip)
      case (4)
        ! Wilkinson W21+ blocks glued by random tiny off-diagonals
        D(I) = dble(abs(mod(I-1,21)-10))
        E(I) = 1.0d0
        if (mod(I,21)==0) E(I) = 10.0d0**(-r*14)
      case default
        ! diagonal 0, 1, 2 repeating, small random off-diagonals
        D(I) = dble(mod(I,3))
        ip = ip + 1
        E(I) = X(ip)*1.0d-3
      end select
    end do
    E(N) = 0.0d0
  end subroutine

  subroutine run_case(name, rng, n, din, ein, vlin, vuin, il, iu, dol, douin)
    character(len=*), intent(in) :: name
    character(len=1), intent(in) :: rng
    integer, intent(in) :: n, il, iu, dol, douin
    double precision, intent(in) :: din(*), ein(*), vlin, vuin

    double precision :: d(NMAX), e(NMAX), e2(NMAX), w(NMAX), werr(NMAX)
    double precision :: wgap(NMAX), gers(2*NMAX), work(12*NMAX)
    double precision :: dsave(NMAX), lsave(NMAX), wsave(NMAX)
    double precision :: werrsave(NMAX), wgapsave(NMAX)
    double precision :: vl, vu, rtol1, rtol2, thresh, pivmin, eps, gap
    integer :: isplit(NMAX), iblock(NMAX), indexw(NMAX), iwork(7*NMAX)
    integer :: isuppz(2*NMAX)
    integer :: nsplit, m, info, iinfo, j, dou
    complex*16 :: z(NMAX, NMAX)
    complex*16 :: zp(NMAX*NMAX)
    double precision :: zp_r(2*NMAX*NMAX)
    equivalence (zp, zp_r)
    double precision :: dlamch
    external :: dlamch, dlarre, dlarrr, zlarrv

    eps = dlamch('Precision')
    d(1:n) = din(1:n)
    e = 0.0d0
    if (n > 1) e(1:n-1) = ein(1:n-1)
    e(n) = 0.0d0
    vl = vlin
    vu = vuin

    call dlarrr(n, d, e, iinfo)
    if (iinfo == 0) then
      thresh = eps
    else
      thresh = -eps
    end if
    e2 = 0.0d0
    do j = 1, n - 1
      e2(j) = e(j)**2
    end do
    rtol1 = sqrt(eps)
    rtol2 = max(sqrt(eps)*5.0d-3, 4.0d0*eps)

    w = 0.0d0; werr = 0.0d0; wgap = 0.0d0; gers = 0.0d0
    isplit = 0; iblock = 0; indexw = 0
    call dlarre(rng, n, vl, vu, il, iu, d, e, e2, rtol1, rtol2, thresh, &
                nsplit, isplit, m, w, werr, wgap, iblock, indexw, gers, &
                pivmin, work, iwork, iinfo)
    ! DLARRE leaves NSPLIT and ISPLIT unset when N = 1 (ZSTEMR never calls it
    ! there); give ZLARRV the one block.
    if (n == 1) then
      nsplit = 1
      isplit(1) = 1
    end if

    if (pert_k > 0) then
      gap = min(wgap(pert_k), wgap(pert_k-1))
      w(pert_k) = w(pert_k) + pert_f*gap
      werr(pert_k) = abs(pert_f*gap)*pert_g
    end if
    if (shift_row > 0) then
      e(shift_row) = shift_val
      w(shift_w) = w(shift_w) - shift_val
    end if

    if (SHIFT1 /= 0.0d0) then
      do j = 1, m
        if (iblock(j) == 1) then
          if (isplit(1) == 1) w(j) = w(j) - SHIFT1
        else if (isplit(iblock(j)) - isplit(iblock(j)-1) == 1) then
          w(j) = w(j) - SHIFT1
        end if
      end do
      do j = 1, nsplit
        if (j == 1) then
          if (isplit(1) == 1) e(1) = e(1) + SHIFT1
        else if (isplit(j) - isplit(j-1) == 1) then
          e(isplit(j)) = e(isplit(j)) + SHIFT1
        end if
      end do
    end if
    if (PERT /= 0.0d0) then
      do j = 1, m
        gap = wgap(j)
        if (j > 1) gap = min(gap, wgap(j-1))
        if (mod(j, 2) == 0) then
          w(j) = w(j) + PERT*gap
        else
          w(j) = w(j) - PERT*gap
        end if
        werr(j) = werr(j) + PERT*gap
      end do
      do j = 1, m - 1
        wgap(j) = max(0.0d0, (w(j+1) - werr(j+1)) - (w(j) + werr(j)))
      end do
    end if
    if (GERSMOD /= 0) then
      do j = 1, nsplit
        if (GERSMOD == 1) then
          if (j == 1) then
            gers(1) = -1.0d300
          else
            gers(2*isplit(j-1) + 1) = -1.0d300
          end if
        else
          gers(2*isplit(j)) = 1.0d300
        end if
      end do
    end if
    if (GAPMOD) wgap(1) = 1.0d-3*abs(w(1))
    if (gapset_k > 0) wgap(gapset_k) = gapset_v

    dou = douin
    if (dou < 0) dou = m

    call begin_test(name)
    call print_int('dlarre_info', iinfo)
    call print_int('n', n)
    call print_int('m', m)
    call print_int('nsplit', nsplit)
    call print_int('dol', dol)
    call print_int('dou', dou)
    call print_scalar('vl', vl)
    call print_scalar('vu', vu)
    call print_scalar('pivmin', pivmin)
    call print_scalar('rtol1', rtol1)
    call print_scalar('rtol2', rtol2)
    call print_array('d_in', d, n)
    call print_array('l_in', e, n)
    call print_int_array('isplit', isplit, nsplit)
    call print_array('w_in', w, m)
    call print_array('werr_in', werr, m)
    call print_array('wgap_in', wgap, m)
    call print_int_array('iblock', iblock, m)
    call print_int_array('indexw', indexw, m)
    call print_array('gers', gers, 2*n)

    z = (99.0d0, -99.0d0)
    isuppz = 0
    work = 0.0d0
    iwork = 0
    call zlarrv(n, vl, vu, d, e, pivmin, isplit, m, dol, dou, 1.0d-3, &
                rtol1, rtol2, w, werr, wgap, iblock, indexw, gers, z, NMAX, &
                isuppz, work, iwork, info)

    ! Pack the N-by-M block of Z contiguously before printing.
    do j = 1, m
      zp((j-1)*n+1:j*n) = z(1:n, j)
    end do
    call print_int('info', info)
    call print_array('z', zp_r, 2*n*m)
    call print_int_array('isuppz', isuppz, 2*m)
    call print_array('w', w, m)
    call print_array('werr', werr, m)
    call print_array('wgap', wgap, m)
    call print_array('d', d, n)
    call print_array('l', e, n)
    call end_test()
  end subroutine

end program
