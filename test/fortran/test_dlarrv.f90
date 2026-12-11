program test_dlarrv
  ! Exercises DLARRV the way DSTEMR does: DLARRE first computes the root
  ! representations, eigenvalue approximations and Gershgorin intervals; the
  ! test prints those (the inputs to DLARRV), then calls DLARRV and prints
  ! every output. The JS test replays the printed inputs.
  use test_utils
  implicit none

  integer, parameter :: NMAX = 48
  double precision :: D(NMAX), E(NMAX)
  ! Added to the (zero) shift of every 1x1 block after DLARRE, and taken off
  ! its eigenvalue, so that W = W + SIGMA is exercised
  double precision :: SHIFT1
  ! Fraction of the neighboring gaps by which the eigenvalue approximations
  ! are moved (alternately down and up) after DLARRE, with WERR widened to
  ! keep each eigenvalue inside its interval: poorer approximations make the
  ! Rayleigh quotient iteration take more steps
  double precision :: PERT
  ! 1: the Gershgorin lower bound of the first row of each block is replaced
  ! by -1e300; 2: the upper bound of the last row of each block by 1e300
  ! (still enclosures, but they set the spectral diameter DLARRV computes)
  integer :: GERSMOD
  ! If set, WGAP(1) is lowered to exactly MINRGP*|W(1)|, the threshold of the
  ! test that splits clusters (a smaller gap is still a valid estimate)
  logical :: GAPMOD
  ! If GAPSET_K > 0, WGAP(GAPSET_K) is set to GAPSET_V (a smaller gap is
  ! still a valid estimate)
  integer :: GAPSET_K
  double precision :: GAPSET_V
  integer :: N, I, ITYP, ISD
  double precision :: EPSM
  double precision :: DLAMCH
  external :: DLAMCH
  character(len=32) :: CNAME

  SHIFT1 = 0.0d0
  PERT = 0.0d0
  GERSMOD = 0
  GAPMOD = .false.
  GAPSET_K = 0
  GAPSET_V = 0.0d0
  EPSM = DLAMCH( 'Precision' )

  ! N = 1: a single 1x1 block
  N = 1
  D(1) = 3.5d0
  E(1) = 0.0d0
  call run_case('n1', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)

  ! N = 2
  N = 2
  D(1) = 2.0d0
  D(2) = -1.0d0
  E(1) = 0.75d0
  E(2) = 0.0d0
  call run_case('n2', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)

  ! N = 6, irregular entries, all eigenvalues
  N = 6
  do I = 1, N
    D(I) = sin( dble(I) ) * 3.0d0 + 0.5d0
    E(I) = cos( dble(I) * 0.7d0 ) + 0.25d0
  end do
  E(N) = 0.0d0
  call run_case('n6_all', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)

  ! N = 9 that splits into blocks (sizes 3, 1, 5)
  N = 9
  do I = 1, N
    D(I) = cos( dble(I) * 1.3d0 ) * 2.0d0 + dble(I) * 0.1d0
    E(I) = sin( dble(I) * 0.9d0 ) + 0.1d0
  end do
  E(3) = 0.0d0
  E(4) = 0.0d0
  E(N) = 0.0d0
  call run_case('n9_split', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)

  ! Wilkinson W21+ (pairs of close eigenvalues)
  N = 21
  do I = 1, N
    D(I) = dble( abs( 11 - I ) )
    E(I) = 1.0d0
  end do
  E(N) = 0.0d0
  call run_case('wilkinson21', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)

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
  call run_case('glued_wilkinson', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)

  ! Eigenvalues in a value range
  N = 12
  do I = 1, N
    D(I) = sin( dble(I) * 2.1d0 ) * 4.0d0
    E(I) = cos( dble(I) * 0.4d0 ) * 1.5d0 + 0.2d0
  end do
  E(N) = 0.0d0
  call run_case('n12_value', N, D, E, 'V', -1.5d0, 2.5d0, 0, 0, 0, 0)

  ! Eigenvalues by index
  N = 12
  do I = 1, N
    D(I) = sin( dble(I) * 2.1d0 ) * 4.0d0
    E(I) = cos( dble(I) * 0.4d0 ) * 1.5d0 + 0.2d0
  end do
  E(N) = 0.0d0
  call run_case('n12_index', N, D, E, 'I', 0.0d0, 0.0d0, 3, 9, 0, 0)

  ! Index range on the clustered Wilkinson matrix
  N = 21
  do I = 1, N
    D(I) = dble( abs( 11 - I ) )
    E(I) = 1.0d0
  end do
  E(N) = 0.0d0
  call run_case('wilkinson21_index', N, D, E, 'I', 0.0d0, 0.0d0, 12, 21, 0, 0)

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
  call run_case('glued_subset', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 30, 37)

  ! Subset of eigenvectors on a split matrix: whole blocks outside DOL:DOU
  N = 9
  do I = 1, N
    D(I) = cos( dble(I) * 1.3d0 ) * 2.0d0 + dble(I) * 0.1d0
    E(I) = sin( dble(I) * 0.9d0 ) + 0.1d0
  end do
  E(3) = 0.0d0
  E(4) = 0.0d0
  E(N) = 0.0d0
  call run_case('n9_subset', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 5, 6)

  ! Subset of eigenvectors on the W21+ (singletons outside DOL:DOU skipped)
  N = 21
  do I = 1, N
    D(I) = dble( abs( 11 - I ) )
    E(I) = 1.0d0
  end do
  E(N) = 0.0d0
  call run_case('wilkinson21_subset', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 3, 8)

  ! Value range that leaves the middle (1x1) block of a split matrix empty
  N = 9
  do I = 1, N
    D(I) = cos( dble(I) * 1.3d0 ) * 2.0d0 + dble(I) * 0.1d0
    E(I) = sin( dble(I) * 0.9d0 ) + 0.1d0
  end do
  E(3) = 0.0d0
  E(4) = 0.0d0
  E(N) = 0.0d0
  call run_case('n9_value_empty_block', N, D, E, 'V', -5.0d0, 0.5d0, 0, 0, 0, 0)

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
  call run_case('n9_shifted_singleton', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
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
    call run_case(trim(CNAME), N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
    call run_case(trim(CNAME)//'_subset', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 2, N-1)
  end do

  ! Random matrices of several kinds (see GEN), all eigenvectors and a subset
  do ITYP = 1, 8
    do ISD = 1, 4
      N = 4 + mod( ISD*5 + ITYP*3, 15 )
      call gen( ITYP, ISD, N, D, E )
      write(CNAME, '(A,I0,A,I0)') 'fuzz', ITYP, '_', ISD
      call run_case(trim(CNAME), N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
      call run_case(trim(CNAME)//'_subset', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, &
                    max( 1, N/3 ), min( N, max( 1, N/3 ) + N/4 ) )
    end do
  end do

  ! Poor eigenvalue approximations: the support of an eigenvector shrinks
  ! between iterations, at its start and at its end
  PERT = 0.05d0
  call gen( 8, 199, 17, D, E )
  call run_case('support_shrinks_start', 17, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  PERT = 0.3d0
  call gen( 2, 113, 15, D, E )
  call run_case('support_shrinks_end', 15, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  do ITYP = 1, 8
    do ISD = 1, 2
      N = 6 + mod( ISD*7 + ITYP*5, 13 )
      call gen( ITYP, ISD + 10, N, D, E )
      write(CNAME, '(A,I0,A,I0)') 'perturbed', ITYP, '_', ISD
      call run_case(trim(CNAME), N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
    end do
  end do
  PERT = 0.0d0

  ! Spectral diameter from Gershgorin bounds that are wider at the first
  ! (GERSMOD = 1) or last (GERSMOD = 2) row of a block
  do ISD = 1, 2
    GERSMOD = ISD
    call gen( 4, ISD + 2, 25 + 5*ISD, D, E )
    write(CNAME, '(A,I0)') 'gers', ISD
    call run_case(trim(CNAME), 25 + 5*ISD, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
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
  call run_case('gap_at_threshold', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  GAPMOD = .false.

  ! Two blocks, the second above the first
  N = 6
  D(1:6) = (/ 1.0d0, 2.0d0, 1.5d0, 10.0d0, 11.0d0, 12.0d0 /)
  E(1:6) = (/ 0.5d0, 0.3d0, 0.0d0, 0.4d0, 0.2d0, 0.0d0 /)
  call run_case('ascending_blocks', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)

  ! Tight pairs, all eigenvalues negative
  N = 4
  D(1:4) = (/ -9.0d0, -11.0d0, -9.0d0, -11.0d0 /)
  E(1:4) = (/ 1.0d0, 1.0d-13, 1.0d0, 0.0d0 /)
  call run_case('negative_pairs', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  call run_case('negative_pairs_subset', N, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 1, 3)

  ! Wilkinson W41+, its two largest eigenvalues (a pair closer than the
  ! precision of a shift: a second representation separates them)
  N = 41
  do I = 1, N
    D(I) = dble( abs( 21 - I ) )
    E(I) = 1.0d0
  end do
  E(N) = 0.0d0
  call run_case('wilkinson41_top_pair', N, D, E, 'I', 0.0d0, 0.0d0, 40, 41, 0, 0)

  ! The support_shrinks_* matrices after a 2x2 block (two eigenvalues, so
  ! the perturbation of each eigenvalue keeps its sign)
  PERT = 0.05d0
  call gen( 8, 199, 17, D(3), E(3) )
  D(1) = 100.0d0
  D(2) = 103.0d0
  E(1) = 1.0d0
  E(2) = 0.0d0
  call run_case('support_shrinks_start_second_block', 19, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  PERT = 0.3d0
  call gen( 2, 113, 15, D(3), E(3) )
  D(1) = 100.0d0
  D(2) = 103.0d0
  E(1) = 1.0d0
  E(2) = 0.0d0
  call run_case('support_shrinks_end_second_block', 17, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  PERT = 0.0d0

  ! Random cases found by searching a large pool of inputs for ones that
  ! reach rarely taken branches (named p<type>_<seed>_<pert>_<gersmod>)
  call gen( 4, 105, 46, D, E )
  call run_case('p4_5_0_0_i', 46, D, E, 'I', 0.0d0, 0.0d0, 11, 26, 0, 0)
  PERT = 0.3d0
  call gen( 1, 105, 12, D, E )
  call run_case('p1_5_2_0_s', 12, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 4, 7)
  call gen( 2, 111, 27, D, E )
  call run_case('p2_11_2_0', 27, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  ! The same matrix after a 2x2 block: its support shrinks by more than one
  ! row at its end, in a block after the first
  call gen( 2, 111, 27, D(3), E(3) )
  D(1) = 100.0d0
  D(2) = 103.0d0
  E(1) = 1.0d0
  E(2) = 0.0d0
  call run_case('p2_11_2_0_second_block', 29, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  PERT = 0.05d0
  call gen( 4, 103, 36, D, E )
  call run_case('p4_3_1_0_i', 36, D, E, 'I', 0.0d0, 0.0d0, 9, 21, 0, 0)
  PERT = 0.0d0
  GERSMOD = 1
  call gen( 4, 103, 36, D, E )
  call run_case('p4_3_0_1', 36, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  GERSMOD = 0
  call gen( 1, 108, 33, D, E )
  call run_case('p1_8_0_0_i', 33, D, E, 'I', 0.0d0, 0.0d0, 8, 19, 0, 0)

  ! Random matrices (DLARNV) found to take the rarer paths of the
  ! Rayleigh quotient iteration:
  ! rejected corrections, bisection and the second step (STP2II)
  call gen( 8, 269, 7, D, E )
  call run_case('rq_bisection', 7, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  ! interval collapsed to bisection accuracy after a correction
  call gen( 2, 247, 13, D, E )
  call run_case('rq_converged', 13, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 4, 7)
  ! MAXITR corrections without convergence: bisection is forced
  call gen( 8, 162, 18, D, E )
  call run_case('rq_maxitr', 18, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)
  ! Glued Wilkinson blocks where DLARRF finds no new representation (INFO = -2)
  call gen( 4, 70, 48, D, E )
  call run_case('dlarrf_fails', 48, D, E, 'A', 0.0d0, 0.0d0, 0, 0, 0, 0)

  ! The n12_index matrix with the right gap of its third eigenvalue lowered
  ! so that, at the first iterate, RESID = TOL*GAP exactly: the residual
  ! test is strict, so the iterate is accepted without a Rayleigh quotient
  ! correction
  N = 12
  do I = 1, N
    D(I) = sin( dble(I) * 2.1d0 ) * 4.0d0
    E(I) = cos( dble(I) * 0.4d0 ) * 1.5d0 + 0.2d0
  end do
  E(N) = 0.0d0
  GAPSET_K = 3
  GAPSET_V = 0.915406218682024d0
  call run_case('resid_at_threshold', N, D, E, 'I', 0.0d0, 0.0d0, 3, 9, 0, 0)
  GAPSET_K = 0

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
  call run_case('tree_depth_m', N, D, E, 'I', 0.0d0, 0.0d0, 15, 16, 0, 0)

  ! A 2x2 representation given directly (no DLARRE): row 1 is nearly
  ! decoupled (L(1) = 1E-9), so Z = (1, ~5E-10) and ZTZ = 1, and the first
  ! iterate LAMBDA = 1 has MINGMA = D(1) - 1 = 2*EPS: |RQCORR| equals
  ! RQTOL*|LAMBDA| = 2*EPS exactly, and the strict test accepts LAMBDA
  call run_direct('rqcorr_at_threshold', 2, 2, 1, (/ 1.0d0 + 2.0d0*EPSM, 3.0d0 /), &
    (/ 1.0d-9, 0.0d0 /), (/ 2 /), (/ 1.0d0, 3.0d0 /), (/ 1.0d-10, 1.0d-10 /), &
    (/ 1.9d0, 0.0d0 /), (/ 1, 1 /), (/ 1, 2 /), (/ 0.5d0, 3.5d0, 0.5d0, 3.5d0 /), &
    0.0d0, 4.0d0, DLAMCH( 'Safe minimum' ))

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
    -100.0d0, 100.0d0, DLAMCH( 'Safe minimum' ))

  ! An accepted Rayleigh-quotient step lands exactly on LAMBDA = 1 with
  ! [LEFT, RIGHT] = [1 - 2**-51, 1], so RIGHT - LEFT equals RQTOL*|LAMBDA|
  ! exactly: the iteration goes on (strict <) instead of stopping (USEDBS)
  call run_direct('rq_interval_at_threshold', 2, 2, 1, (/ -0.24304532294498693d0, 5.7107925302849392d0 /), &
    (/ 4.9084778634316972d0, 0.0d0 /), (/ 2 /), &
    (/ -1.3879814147949219d0, 0.99999999999999956d0 /), &
    (/ 1.0000000000000001d-15, 4.4408920985006262d-16 /), (/ 2.3879814147949214d0, 0.0d0 /), &
    (/ 1, 1 /), (/ 1, 2 /), (/ -100.0d0, 100.0d0, -100.0d0, 100.0d0 /), &
    -100.0d0, 100.0d0, DLAMCH( 'Safe minimum' ))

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

  ! DLARRV, all eigenvectors wanted, on a representation, its blocks and
  ! its eigenvalue approximations given directly (no DLARRE)
  subroutine run_direct(name, N, M, NSPLIT, D0, L0, ISPLIT, W0, WERR0, WGAP0, &
                        IBLOCK, INDEXW, GERS, VL, VU, PIVMIN)
    character(*), intent(in) :: name
    integer, intent(in) :: N, M, NSPLIT, ISPLIT(*), IBLOCK(*), INDEXW(*)
    double precision, intent(in) :: D0(*), L0(*), W0(*), WERR0(*), WGAP0(*)
    double precision, intent(in) :: GERS(*), VL, VU, PIVMIN
    integer, parameter :: LDZ = NMAX
    double precision :: DD(NMAX), LL(NMAX), W(NMAX), WERR(NMAX), WGAP(NMAX)
    double precision :: Z(LDZ, NMAX), WORK(12*NMAX), EPS, RTOL1, RTOL2
    integer :: ISUPPZ(2*NMAX), IWORK(7*NMAX), INFO
    double precision :: DLAMCH
    external :: DLAMCH, DLARRV
    EPS = DLAMCH( 'Precision' )
    RTOL1 = sqrt( EPS )
    RTOL2 = max( sqrt( EPS )*5.0d-3, 4.0d0 * EPS )
    DD(1:N) = D0(1:N)
    LL(1:N) = L0(1:N)
    W(1:M) = W0(1:M)
    WERR(1:M) = WERR0(1:M)
    WGAP(1:M) = WGAP0(1:M)
    call begin_test(name)
    call print_int('n', N)
    call print_int('m', M)
    call print_int('dol', 1)
    call print_int('dou', M)
    call print_int('nsplit', NSPLIT)
    call print_scalar('vl', VL)
    call print_scalar('vu', VU)
    call print_scalar('pivmin', PIVMIN)
    call print_scalar('rtol1', RTOL1)
    call print_scalar('rtol2', RTOL2)
    call print_array('d_in', DD, N)
    call print_array('l_in', LL, N)
    call print_int_array('isplit', ISPLIT, NSPLIT)
    call print_array('w_in', W, M)
    call print_array('werr_in', WERR, M)
    call print_array('wgap_in', WGAP, M)
    call print_int_array('iblock', IBLOCK, M)
    call print_int_array('indexw', INDEXW, M)
    call print_array('gers', GERS, 2*N)
    Z = -7.5d0
    ISUPPZ = -99
    call DLARRV( N, VL, VU, DD, LL, PIVMIN, ISPLIT, M, 1, M, 1.0d-3, &
                 RTOL1, RTOL2, W, WERR, WGAP, IBLOCK, INDEXW, GERS, Z, LDZ, &
                 ISUPPZ, WORK, IWORK, INFO )
    call print_int('info', INFO)
    call print_array('w', W, M)
    call print_array('werr', WERR, M)
    call print_array('wgap', WGAP, M)
    call print_array('d', DD, N)
    call print_array('l', LL, N)
    call print_int_array('isuppz', ISUPPZ, 2*M)
    call print_matrix('z', Z, LDZ, N, M)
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

  subroutine run_case(name, N, D0, E0, RANGE, VL0, VU0, IL, IU, DOL0, DOU0)
    character(*), intent(in) :: name
    integer, intent(in) :: N, IL, IU, DOL0, DOU0
    double precision, intent(in) :: D0(*), E0(*), VL0, VU0
    character, intent(in) :: RANGE
    integer, parameter :: LDZ = NMAX
    double precision :: D(NMAX), E(NMAX), E2(NMAX), W(NMAX), WERR(NMAX)
    double precision :: WGAP(NMAX), GERS(2*NMAX), Z(LDZ, NMAX)
    double precision :: WORK(12*NMAX), WORKE(6*NMAX)
    integer :: ISPLIT(NMAX), IBLOCK(NMAX), INDEXW(NMAX), ISUPPZ(2*NMAX)
    integer :: IWORK(7*NMAX), IWORKE(5*NMAX)
    double precision :: VL, VU, RTOL1, RTOL2, THRESH, PIVMIN, EPS
    integer :: NSPLIT, M, INFO, J, DOL, DOU
    double precision :: TG, DEL
    double precision :: DLAMCH
    external :: DLAMCH, DLARRE, DLARRR, DLARRV, DLARNV

    D(1:N) = D0(1:N)
    E(1:N) = E0(1:N)
    VL = VL0
    VU = VU0
    EPS = DLAMCH( 'Precision' )

    ! As DSTEMR (TRYRAC = .TRUE.)
    call DLARRR( N, D, E, INFO )
    if ( INFO == 0 ) then
      THRESH = EPS
    else
      THRESH = -EPS
    end if
    do J = 1, N - 1
      E2( J ) = E( J )**2
    end do
    RTOL1 = sqrt( EPS )
    RTOL2 = max( sqrt( EPS )*5.0d-3, 4.0d0 * EPS )

    call DLARRE( RANGE, N, VL, VU, IL, IU, D, E, E2, RTOL1, RTOL2, &
                 THRESH, NSPLIT, ISPLIT, M, W, WERR, WGAP, IBLOCK, &
                 INDEXW, GERS, PIVMIN, WORKE, IWORKE, INFO )
    if ( INFO /= 0 ) then
      print *, 'DLARRE failed', INFO
      stop 1
    end if
    if ( N == 1 ) then
      ! DLARRE's N = 1 path leaves NSPLIT and ISPLIT unset (DSTEMR never
      ! calls DLARRV for N = 1); a caller passes the one block.
      NSPLIT = 1
      ISPLIT( 1 ) = 1
    end if

    if ( SHIFT1 /= 0.0d0 ) then
      do J = 1, M
        if ( IBLOCK( J ) == 1 ) then
          if ( ISPLIT( 1 ) == 1 ) then
            W( J ) = W( J ) - SHIFT1
          end if
        else if ( ISPLIT( IBLOCK( J ) ) - ISPLIT( IBLOCK( J ) - 1 ) == 1 ) then
          W( J ) = W( J ) - SHIFT1
        end if
      end do
      do J = 1, NSPLIT
        if ( J == 1 ) then
          if ( ISPLIT( 1 ) == 1 ) E( 1 ) = E( 1 ) + SHIFT1
        else if ( ISPLIT( J ) - ISPLIT( J - 1 ) == 1 ) then
          E( ISPLIT( J ) ) = E( ISPLIT( J ) ) + SHIFT1
        end if
      end do
    end if

    if ( PERT /= 0.0d0 ) then
      do J = 1, M
        TG = WGAP( J )
        if ( J > 1 ) TG = min( TG, WGAP( J-1 ) )
        DEL = PERT * TG
        if ( mod( J, 2 ) == 0 ) then
          W( J ) = W( J ) + DEL
        else
          W( J ) = W( J ) - DEL
        end if
        WERR( J ) = WERR( J ) + DEL
      end do
      do J = 1, M - 1
        WGAP( J ) = max( 0.0d0, ( W(J+1) - WERR(J+1) ) - ( W(J) + WERR(J) ) )
      end do
    end if

    if ( GERSMOD /= 0 ) then
      do J = 1, NSPLIT
        if ( GERSMOD == 1 ) then
          if ( J == 1 ) then
            GERS( 1 ) = -1.0d300
          else
            GERS( 2*ISPLIT( J-1 ) + 1 ) = -1.0d300
          end if
        else
          GERS( 2*ISPLIT( J ) ) = 1.0d300
        end if
      end do
    end if

    if ( GAPMOD ) then
      WGAP( 1 ) = 1.0d-3 * abs( W( 1 ) )
    end if
    if ( GAPSET_K > 0 ) then
      WGAP( GAPSET_K ) = GAPSET_V
    end if

    if ( DOL0 == 0 ) then
      DOL = 1
      DOU = M
    else
      DOL = DOL0
      DOU = DOU0
    end if

    call begin_test(name)
    ! Inputs to DLARRV (outputs of DLARRE)
    call print_int('n', N)
    call print_int('m', M)
    call print_int('dol', DOL)
    call print_int('dou', DOU)
    call print_int('nsplit', NSPLIT)
    call print_scalar('vl', VL)
    call print_scalar('vu', VU)
    call print_scalar('pivmin', PIVMIN)
    call print_scalar('rtol1', RTOL1)
    call print_scalar('rtol2', RTOL2)
    call print_array('d_in', D, N)
    call print_array('l_in', E, N)
    call print_int_array('isplit', ISPLIT, NSPLIT)
    call print_array('w_in', W, M)
    call print_array('werr_in', WERR, M)
    call print_array('wgap_in', WGAP, M)
    call print_int_array('iblock', IBLOCK, M)
    call print_int_array('indexw', INDEXW, M)
    call print_array('gers', GERS, 2*N)

    ! Sentinels: entries DLARRV does not write keep them
    Z = -7.5d0
    ISUPPZ = -99
    call DLARRV( N, VL, VU, D, E, PIVMIN, ISPLIT, M, DOL, DOU, 1.0d-3, &
                 RTOL1, RTOL2, W, WERR, WGAP, IBLOCK, INDEXW, GERS, Z, &
                 LDZ, ISUPPZ, WORK, IWORK, INFO )

    ! Outputs of DLARRV
    call print_int('info', INFO)
    call print_array('w', W, M)
    call print_array('werr', WERR, M)
    call print_array('wgap', WGAP, M)
    call print_array('d', D, N)
    call print_array('l', E, N)
    call print_int_array('isuppz', ISUPPZ, 2*M)
    call print_matrix('z', Z, LDZ, N, M)
    call end_test()
  end subroutine

end program
