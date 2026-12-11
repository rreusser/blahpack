/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-lines-per-function, max-depth, max-lines */

// MODULES //

import { maxnum, minnum } from '../../../util.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import dlarnv from '../../dlarnv/lib/base.js';
import dlarra from '../../dlarra/lib/base.js';
import dlarrb from '../../dlarrb/lib/base.js';
import dlarrc from '../../dlarrc/lib/base.js';
import dlarrd from '../../dlarrd/lib/base.js';
import dlarrk from '../../dlarrk/lib/base.js';
import dlasq2 from '../../dlasq2/lib/base.js';


// VARIABLES //

const abs = Math.abs;
const sqrt = Math.sqrt;
const log = Math.log;

const ZERO = 0.0;
const ONE = 1.0;
const TWO = 2.0;
const FOUR = 4.0;
const HNDRD = 100.0;
const PERT = 8.0;
const HALF = ONE / TWO;
const FOURTH = ONE / FOUR;
const FAC = HALF;
const MAXGROWTH = 64.0;
const FUDGE = 2.0;
const MAXTRY = 6;
const ALLRNG = 1;
const INDRNG = 2;
const VALRNG = 3;

// The reference fixes FORCEB = .FALSE.: bisection is never forced to compute the initial eigenvalue approximations for RANGE = 'A'.
const FORCEB = false;

const SAFMIN = dlamch( 'safe-minimum' );
const EPS = dlamch( 'precision' );
const RTL = sqrt( EPS );
const BSRTOL = sqrt( EPS );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const ISEED = new Int32Array( 4 );
const MM_OUT = new Int32Array( 1 );
const TMP_OUT = new Float64Array( 1 );
const TMP1_OUT = new Float64Array( 1 );
const CNT_OUT = new Int32Array( 1 );
const CNT1_OUT = new Int32Array( 1 );
const CNT2_OUT = new Int32Array( 1 );


// MAIN //

/**
* Computes the base representations `L*D*L^T` and eigenvalue approximations for the unreduced blocks of a symmetric tridiagonal matrix.
*
* ## Notes
*
* -   Sets any "small" off-diagonal element of `T` to zero, splitting it into unreduced blocks. For each block `T_i` it finds a shift `sigma_i` such that `T_i - sigma_i*I = L_i*D_i*L_i^T` is a definite factorization, stored with `D_i` in `d` and the off-diagonal of `L_i` in `e` (the last element of each block's `e` holds `sigma_i`), and approximations to the wanted eigenvalues of `L_i*D_i*L_i^T`, by dqds (`dlasq2`) or bisection (`dlarrb`).
* -   `il` and `iu` are 1-based eigenvalue indices, as in the reference.
* -   `ISPLIT`, `IBLOCK` and `INDEXW` are 0-based (CONVENTIONS S12). Where the reference stores 0 in `IBLOCK`/`INDEXW` (entries past the eigenvalues found for `range` `'value'` or `'index'`), the JS stores -1.
*
* @private
* @param {('all'|'value'|'index')} range - `'all'`: all eigenvalues; `'value'`: the eigenvalues in the half-open interval `(vl[0], vu[0]]`; `'index'`: the `il`-th through `iu`-th eigenvalues of the entire matrix
* @param {NonNegativeInteger} N - order of the matrix
* @param {Float64Array} vl - in/out (length-1 array): for `range` `'value'`, the lower bound of the interval; on exit for `'all'` and `'index'`, a lower bound on the wanted eigenvalues (unchanged for `'value'`)
* @param {Float64Array} vu - in/out (length-1 array): for `range` `'value'`, the upper bound of the interval; on exit for `'all'` and `'index'`, an upper bound on the wanted eigenvalues (unchanged for `'value'`)
* @param {integer} il - for `range` `'index'`, the 1-based index of the smallest eigenvalue to compute
* @param {integer} iu - for `range` `'index'`, the 1-based index of the largest eigenvalue to compute
* @param {Float64Array} d - in: the `N` diagonal elements of `T`; out: the `N` diagonal elements of the diagonal matrices `D_i`
* @param {integer} strideD - stride length for `d`
* @param {NonNegativeInteger} offsetD - starting index for `d`
* @param {Float64Array} e - in: the `N-1` subdiagonal elements of `T` in its first `N-1` entries (the `N`-th is not read); out: the subdiagonals of the unit bidiagonal matrices `L_i`, with `e` at the last row of block `i` holding the shift `sigma_i`, length `N`
* @param {integer} strideE - stride length for `e`
* @param {NonNegativeInteger} offsetE - starting index for `e`
* @param {Float64Array} E2 - in: the squares of the subdiagonal elements of `T` in its first `N-1` entries; out: overwritten (split points set to zero), length `N`
* @param {integer} strideE2 - stride length for `E2`
* @param {NonNegativeInteger} offsetE2 - starting index for `E2`
* @param {number} rtol1 - bisection tolerance relative to the eigenvalue gap: an eigenvalue has converged when `|right-left| <= max( rtol1*gap, rtol2*max(|left|,|right|) )`
* @param {number} rtol2 - bisection tolerance relative to the eigenvalue's magnitude
* @param {number} spltol - splitting threshold
* @param {Int32Array} nsplit - output (length-1 array): the number of blocks `T` splits into (not set when `N <= 1`)
* @param {Int32Array} ISPLIT - output: 0-based splitting points: `ISPLIT[k]` is the last row of block `k`, length `N`
* @param {integer} strideISPLIT - stride length for `ISPLIT`
* @param {NonNegativeInteger} offsetISPLIT - starting index for `ISPLIT`
* @param {Int32Array} m - output (length-1 array): the number of eigenvalues found
* @param {Float64Array} w - output: the first `m[0]` entries hold the eigenvalue approximations of the `L_i*D_i*L_i^T`, block by block, ascending within each block, length `N`
* @param {integer} strideW - stride length for `w`
* @param {NonNegativeInteger} offsetW - starting index for `w`
* @param {Float64Array} WERR - output: the error bound on each eigenvalue in `w`, length `N`
* @param {integer} strideWERR - stride length for `WERR`
* @param {NonNegativeInteger} offsetWERR - starting index for `WERR`
* @param {Float64Array} WGAP - output: the separation from the right neighbor of each eigenvalue in `w`, length `N`
* @param {integer} strideWGAP - stride length for `WGAP`
* @param {NonNegativeInteger} offsetWGAP - starting index for `WGAP`
* @param {Int32Array} IBLOCK - output: 0-based block number of each eigenvalue in `w` (the reference stores 1-based), -1 past the eigenvalues found, length `N`
* @param {integer} strideIBLOCK - stride length for `IBLOCK`
* @param {NonNegativeInteger} offsetIBLOCK - starting index for `IBLOCK`
* @param {Int32Array} INDEXW - output: 0-based index of each eigenvalue in `w` within its block (the reference stores 1-based), -1 past the eigenvalues found, length `N`
* @param {integer} strideINDEXW - stride length for `INDEXW`
* @param {NonNegativeInteger} offsetINDEXW - starting index for `INDEXW`
* @param {Float64Array} GERS - output: the `N` Gershgorin intervals `[GERS[2i], GERS[2i+1]]` of the original matrix, length `2*N`
* @param {integer} strideGERS - stride length for `GERS`
* @param {NonNegativeInteger} offsetGERS - starting index for `GERS`
* @param {Float64Array} pivmin - output (length-1 array): the minimum pivot in the Sturm sequence for `T`
* @param {Float64Array} WORK - workspace, length `6*N`
* @param {integer} strideWork - stride length for `WORK`
* @param {NonNegativeInteger} offsetWork - starting index for `WORK`
* @param {Int32Array} IWORK - integer workspace, length `5*N`
* @param {integer} strideIWork - stride length for `IWORK`
* @param {NonNegativeInteger} offsetIWork - starting index for `IWORK`
* @returns {integer} status code: 0 = success; -1 = `dlarrd` or `dlarrk` failed; -4 = `dlarrb` failed; -5 = `dlasq2` failed; -6 = `dlasq2` returned a negative eigenvalue of a definite representation; 2 = no base representation could be found in `MAXTRY` = 6 tries
*/
function dlarre( range, N, vl, vu, il, iu, d, strideD, offsetD, e, strideE, offsetE, E2, strideE2, offsetE2, rtol1, rtol2, spltol, nsplit, ISPLIT, strideISPLIT, offsetISPLIT, m, w, strideW, offsetW, WERR, strideWERR, offsetWERR, WGAP, strideWGAP, offsetWGAP, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, GERS, strideGERS, offsetGERS, pivmin, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let usedqd, ibegin, wbegin, isleft, isrght, sgndef, dpivot, clwdth, spdiam;
	let irange, iinfo, avgap, sigma, norep, emax, eabs, eold, dmax, tmp1;
	let wend = 0;
	let indl = 0;
	let indu = 0;
	let cnt1 = 0;
	let cnt2 = 0;
	let mb = 0;
	let mm = 0;
	let i = 0;
	let rtol, iend, jblk, idum, vl0, vu0;
	let tau, tmp, s1, s2, gl, gu, IN, M, j;

	// 1-based base pointers: X(i) is X[ bX + i*strideX ]
	const bD = offsetD - strideD;
	const bE = offsetE - strideE;
	const bE2 = offsetE2 - strideE2;
	const bIS = offsetISPLIT - strideISPLIT;
	const bW = offsetW - strideW;
	const bWERR = offsetWERR - strideWERR;
	const bWGAP = offsetWGAP - strideWGAP;
	const bIB = offsetIBLOCK - strideIBLOCK;
	const bIW = offsetINDEXW - strideINDEXW;
	const bG = offsetGERS - strideGERS;
	const bWk = offsetWork - strideWork;

	nsplit[ 0 ] = 0;
	M = 0;
	m[ 0 ] = 0;

	// Quick return if possible
	if ( N <= 0 ) {
		return 0;
	}

	// Decode RANGE
	if ( range === 'all' ) {
		irange = ALLRNG;
	} else if ( range === 'value' ) {
		irange = VALRNG;
	} else {
		irange = INDRNG;
	}

	// Treat case of 1x1 matrix for quick return
	if ( N === 1 ) {
		if (
			irange === ALLRNG ||
			( irange === VALRNG && d[ bD + strideD ] > vl[ 0 ] && d[ bD + strideD ] <= vu[ 0 ] ) ||
			( irange === INDRNG && il === 1 && iu === 1 )
		) {
			m[ 0 ] = 1;
			w[ bW + strideW ] = d[ bD + strideD ];

			// The reference WERR = 0 and WGAP = 0 are the values for the trivial block.
			WERR[ bWERR + strideWERR ] = ZERO;
			WGAP[ bWGAP + strideWGAP ] = ZERO;
			IBLOCK[ bIB + strideIBLOCK ] = 0;
			INDEXW[ bIW + strideINDEXW ] = 0;
			GERS[ bG + strideGERS ] = d[ bD + strideD ];
			GERS[ bG + ( 2 * strideGERS ) ] = d[ bD + strideD ];
		}

		// Store the shift for the initial RRR, which is zero in this case
		e[ bE + strideE ] = ZERO;
		return 0;
	}

	// General case: tridiagonal matrix of order > 1

	// Init WERR, WGAP. Compute Gerschgorin intervals and spectral diameter. Compute maximum off-diagonal entry and pivmin.
	gl = d[ bD + strideD ];
	gu = d[ bD + strideD ];
	eold = ZERO;
	emax = ZERO;
	e[ bE + ( N * strideE ) ] = ZERO;
	for ( i = 1; i <= N; i++ ) {
		WERR[ bWERR + ( i * strideWERR ) ] = ZERO;
		WGAP[ bWGAP + ( i * strideWGAP ) ] = ZERO;
		eabs = abs( e[ bE + ( i * strideE ) ] );
		if ( eabs >= emax ) {
			emax = eabs;
		}
		tmp1 = eabs + eold;
		GERS[ bG + ( ( ( 2 * i ) - 1 ) * strideGERS ) ] = d[ bD + ( i * strideD ) ] - tmp1;
		gl = minnum( gl, GERS[ bG + ( ( ( 2 * i ) - 1 ) * strideGERS ) ] );
		GERS[ bG + ( 2 * i * strideGERS ) ] = d[ bD + ( i * strideD ) ] + tmp1;
		gu = maxnum( gu, GERS[ bG + ( 2 * i * strideGERS ) ] );
		eold = eabs;
	}

	// The minimum pivot allowed in the Sturm sequence for T
	const pvmn = SAFMIN * maxnum( ONE, emax * emax );
	pivmin[ 0 ] = pvmn;

	// Compute the spectral diameter from the Gerschgorin bounds (an overestimate by at most a factor of SQRT(2))
	spdiam = gu - gl;

	// Compute splitting points
	dlarra( N, d, strideD, offsetD, e, strideE, offsetE, E2, strideE2, offsetE2, spltol, spdiam, nsplit, ISPLIT, strideISPLIT, offsetISPLIT );

	// Can force use of bisection instead of faster DQDS. Option left in the code for future multisection work.
	usedqd = ( irange === ALLRNG && !FORCEB );

	if ( irange === ALLRNG && !FORCEB ) {
		// Set interval [VL,VU] that contains all eigenvalues
		vl[ 0 ] = gl;
		vu[ 0 ] = gu;
	} else {
		// We call DLARRD to find crude approximations to the eigenvalues in the desired range. In case IRANGE = INDRNG, we also obtain the interval (VL,VU] that contains all the wanted eigenvalues. An interval [LEFT,RIGHT] has converged if RIGHT-LEFT < RTOL*MAX(ABS(LEFT),ABS(RIGHT)). DLARRD needs a WORK of size 4*N, IWORK of size 3*N
		vl0 = vl[ 0 ];
		vu0 = vu[ 0 ];

		// The reference passes VL and VU both as DLARRD's bounds and as its outputs WL and WU.
		iinfo = dlarrd( range, 'block', N, vl0, vu0, il, iu, GERS, strideGERS, offsetGERS, BSRTOL, d, strideD, offsetD, e, strideE, offsetE, E2, strideE2, offsetE2, pvmn, nsplit[ 0 ], ISPLIT, strideISPLIT, offsetISPLIT, MM_OUT, w, strideW, offsetW, WERR, strideWERR, offsetWERR, vl, vu, IBLOCK, strideIBLOCK, offsetIBLOCK, INDEXW, strideINDEXW, offsetINDEXW, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork );
		if ( iinfo !== 0 ) {
			// `dlarrd` zeroes WL and WU on entry, where the reference leaves them untouched until it sets them; only its INFO = 4 exit has set them by then
			if ( iinfo !== 4 ) {
				vl[ 0 ] = vl0;
				vu[ 0 ] = vu0;
			}
			return -1;
		}
		mm = MM_OUT[ 0 ];

		// Make sure that the entries M+1 to N in W, WERR, IBLOCK, INDEXW are 0
		for ( i = mm + 1; i <= N; i++ ) {
			w[ bW + ( i * strideW ) ] = ZERO;
			WERR[ bWERR + ( i * strideWERR ) ] = ZERO;
			IBLOCK[ bIB + ( i * strideIBLOCK ) ] = -1;
			INDEXW[ bIW + ( i * strideINDEXW ) ] = -1;
		}
	}

	// Loop over unreduced blocks
	ibegin = 1;
	wbegin = 1;
	for ( jblk = 1; jblk <= nsplit[ 0 ]; jblk++ ) {
		iend = ISPLIT[ bIS + ( jblk * strideISPLIT ) ] + 1; // ISPLIT is 0-based; IEND is the reference's 1-based last row
		IN = iend - ibegin + 1;

		// 1 X 1 block
		if ( IN === 1 ) {
			if (
				irange === ALLRNG ||
				( irange === VALRNG && d[ bD + ( ibegin * strideD ) ] > vl[ 0 ] && d[ bD + ( ibegin * strideD ) ] <= vu[ 0 ] ) ||
				( irange === INDRNG && IBLOCK[ bIB + ( wbegin * strideIBLOCK ) ] === jblk - 1 )
			) {
				M += 1;
				w[ bW + ( M * strideW ) ] = d[ bD + ( ibegin * strideD ) ];
				WERR[ bWERR + ( M * strideWERR ) ] = ZERO;

				// The gap for a single block doesn't matter for the later algorithm and is assigned an arbitrary large value
				WGAP[ bWGAP + ( M * strideWGAP ) ] = ZERO;
				IBLOCK[ bIB + ( M * strideIBLOCK ) ] = jblk - 1;
				INDEXW[ bIW + ( M * strideINDEXW ) ] = 0;
				wbegin += 1;
			}

			// E( IEND ) holds the shift for the initial RRR
			e[ bE + ( iend * strideE ) ] = ZERO;
			ibegin = iend + 1;
			continue;
		}

		// Blocks of size larger than 1x1

		// E( IEND ) will hold the shift for the initial RRR, for now set it =0
		e[ bE + ( iend * strideE ) ] = ZERO;

		// Find local outer bounds GL,GU for the block
		gl = d[ bD + ( ibegin * strideD ) ];
		gu = d[ bD + ( ibegin * strideD ) ];
		for ( i = ibegin; i <= iend; i++ ) {
			gl = minnum( GERS[ bG + ( ( ( 2 * i ) - 1 ) * strideGERS ) ], gl );
			gu = maxnum( GERS[ bG + ( 2 * i * strideGERS ) ], gu );
		}
		spdiam = gu - gl;

		if ( !( irange === ALLRNG && !FORCEB ) ) {
			// Count the number of eigenvalues in the current block.
			mb = 0;
			for ( i = wbegin; i <= mm; i++ ) {
				if ( IBLOCK[ bIB + ( i * strideIBLOCK ) ] === jblk - 1 ) {
					mb += 1;
				} else {
					break;
				}
			}

			if ( mb === 0 ) {
				// No eigenvalue in the current block lies in the desired range. E( IEND ) holds the shift for the initial RRR
				e[ bE + ( iend * strideE ) ] = ZERO;
				ibegin = iend + 1;
				continue;
			}

			// Decide whether dqds or bisection is more efficient
			usedqd = ( mb > FAC * IN && !FORCEB );
			wend = wbegin + mb - 1;

			// Calculate gaps for the current block. In later stages, when representations for individual eigenvalues are different, we use SIGMA = E( IEND ).
			sigma = ZERO;
			for ( i = wbegin; i <= wend - 1; i++ ) {
				WGAP[ bWGAP + ( i * strideWGAP ) ] = maxnum( ZERO, w[ bW + ( ( i + 1 ) * strideW ) ] - WERR[ bWERR + ( ( i + 1 ) * strideWERR ) ] - ( w[ bW + ( i * strideW ) ] + WERR[ bWERR + ( i * strideWERR ) ] ) );
			}
			WGAP[ bWGAP + ( wend * strideWGAP ) ] = maxnum( ZERO, vu[ 0 ] - sigma - ( w[ bW + ( wend * strideW ) ] + WERR[ bWERR + ( wend * strideWERR ) ] ) );

			// Find local index of the first and last desired evalue.
			indl = INDEXW[ bIW + ( wbegin * strideINDEXW ) ] + 1;
			indu = INDEXW[ bIW + ( wend * strideINDEXW ) ] + 1;
		}

		if ( ( irange === ALLRNG && !FORCEB ) || usedqd ) {
			// Case of DQDS. Find approximations to the extremal eigenvalues of the block
			iinfo = dlarrk( IN, 1, gl, gu, d, strideD, bD + ( ibegin * strideD ), E2, strideE2, bE2 + ( ibegin * strideE2 ), pvmn, RTL, TMP_OUT, TMP1_OUT );
			if ( iinfo !== 0 ) {
				m[ 0 ] = M;
				return -1;
			}
			tmp = TMP_OUT[ 0 ];
			tmp1 = TMP1_OUT[ 0 ];
			isleft = maxnum( gl, tmp - tmp1 - ( HNDRD * EPS * abs( tmp - tmp1 ) ) );

			iinfo = dlarrk( IN, IN, gl, gu, d, strideD, bD + ( ibegin * strideD ), E2, strideE2, bE2 + ( ibegin * strideE2 ), pvmn, RTL, TMP_OUT, TMP1_OUT );
			if ( iinfo !== 0 ) {
				m[ 0 ] = M;
				return -1;
			}
			tmp = TMP_OUT[ 0 ];
			tmp1 = TMP1_OUT[ 0 ];
			isrght = minnum( gu, tmp + tmp1 + ( HNDRD * EPS * abs( tmp + tmp1 ) ) );

			// Improve the estimate of the spectral diameter
			spdiam = isrght - isleft;
		} else {
			// Case of bisection. Find approximations to the wanted extremal eigenvalues
			isleft = maxnum( gl, w[ bW + ( wbegin * strideW ) ] - WERR[ bWERR + ( wbegin * strideWERR ) ] - ( HNDRD * EPS * abs( w[ bW + ( wbegin * strideW ) ] - WERR[ bWERR + ( wbegin * strideWERR ) ] ) ) );
			isrght = minnum( gu, w[ bW + ( wend * strideW ) ] + WERR[ bWERR + ( wend * strideWERR ) ] + ( HNDRD * EPS * abs( w[ bW + ( wend * strideW ) ] + WERR[ bWERR + ( wend * strideWERR ) ] ) ) );
		}

		// Decide whether the base representation for the current block L_JBLK D_JBLK L_JBLK^T = T_JBLK - sigma_JBLK I should be on the left or the right end of the current block. The strategy is to shift to the end which is "more populated". Furthermore, decide whether to use DQDS for the computation of the eigenvalue approximations at the end of DLARRE or bisection. dqds is chosen if all eigenvalues are desired or the number of eigenvalues to be computed is large compared to the blocksize.
		if ( irange === ALLRNG && !FORCEB ) {
			// If all the eigenvalues have to be computed, we use dqd
			usedqd = true;

			// INDL is the local index of the first eigenvalue to compute
			indl = 1;
			indu = IN;

			// MB = number of eigenvalues to compute
			mb = IN;
			wend = wbegin + mb - 1;

			// Define 1/4 and 3/4 points of the spectrum
			s1 = isleft + ( FOURTH * spdiam );
			s2 = isrght - ( FOURTH * spdiam );
		} else if ( usedqd ) {
			// DLARRD has computed IBLOCK and INDEXW for each eigenvalue approximation. Choose sigma
			s1 = isleft + ( FOURTH * spdiam );
			s2 = isrght - ( FOURTH * spdiam );
		} else {
			tmp = minnum( isrght, vu[ 0 ] ) - maxnum( isleft, vl[ 0 ] );
			s1 = maxnum( isleft, vl[ 0 ] ) + ( FOURTH * tmp );
			s2 = minnum( isrght, vu[ 0 ] ) - ( FOURTH * tmp );
		}

		// Compute the negcount at the 1/4 and 3/4 points
		if ( mb > 1 ) {
			dlarrc( 'tridiagonal', IN, s1, s2, d, strideD, bD + ( ibegin * strideD ), e, strideE, bE + ( ibegin * strideE ), pvmn, CNT_OUT, CNT1_OUT, CNT2_OUT );
			cnt1 = CNT1_OUT[ 0 ];
			cnt2 = CNT2_OUT[ 0 ];
		}

		if ( mb === 1 ) {
			sigma = gl;
			sgndef = ONE;
		} else if ( cnt1 - indl >= indu - cnt2 ) {
			if ( irange === ALLRNG && !FORCEB ) {
				sigma = maxnum( isleft, gl );
			} else if ( usedqd ) {
				// Use Gerschgorin bound as shift to get pos def matrix for dqds
				sigma = isleft;
			} else {
				// Use approximation of the first desired eigenvalue of the block as shift
				sigma = maxnum( isleft, vl[ 0 ] );
			}
			sgndef = ONE;
		} else {
			if ( irange === ALLRNG && !FORCEB ) {
				sigma = minnum( isrght, gu );
			} else if ( usedqd ) {
				// Use Gerschgorin bound as shift to get neg def matrix for dqds
				sigma = isrght;
			} else {
				// Use approximation of the first desired eigenvalue of the block as shift
				sigma = minnum( isrght, vu[ 0 ] );
			}
			sgndef = -ONE;
		}

		// An initial SIGMA has been chosen that will be used for computing T - SIGMA I = L D L^T. Define the increment TAU of the shift in case the initial shift needs to be refined to obtain a factorization with not too much element growth.
		if ( usedqd ) {
			// The initial SIGMA was to the outer end of the spectrum the matrix is definite and we need not retreat.
			tau = ( spdiam * EPS * N ) + ( TWO * pvmn );
			tau = maxnum( tau, TWO * EPS * abs( sigma ) );
		} else if ( mb > 1 ) {
			clwdth = w[ bW + ( wend * strideW ) ] + WERR[ bWERR + ( wend * strideWERR ) ] - w[ bW + ( wbegin * strideW ) ] - WERR[ bWERR + ( wbegin * strideWERR ) ];
			avgap = abs( clwdth / ( wend - wbegin ) );
			if ( sgndef === ONE ) {
				tau = HALF * maxnum( WGAP[ bWGAP + ( wbegin * strideWGAP ) ], avgap );
				tau = maxnum( tau, WERR[ bWERR + ( wbegin * strideWERR ) ] );
			} else {
				tau = HALF * maxnum( WGAP[ bWGAP + ( ( wend - 1 ) * strideWGAP ) ], avgap );
				tau = maxnum( tau, WERR[ bWERR + ( wend * strideWERR ) ] );
			}
		} else {
			tau = WERR[ bWERR + ( wbegin * strideWERR ) ];
		}

		norep = true;
		for ( idum = 1; idum <= MAXTRY; idum++ ) {
			// Compute L D L^T factorization of tridiagonal matrix T - sigma I. Store D in WORK(1:IN), L in WORK(IN+1:2*IN), and reciprocals of pivots in WORK(2*IN+1:3*IN)
			dpivot = d[ bD + ( ibegin * strideD ) ] - sigma;
			WORK[ bWk + strideWork ] = dpivot;
			dmax = abs( WORK[ bWk + strideWork ] );
			j = ibegin;
			for ( i = 1; i <= IN - 1; i++ ) {
				WORK[ bWk + ( ( ( 2 * IN ) + i ) * strideWork ) ] = ONE / WORK[ bWk + ( i * strideWork ) ];
				tmp = e[ bE + ( j * strideE ) ] * WORK[ bWk + ( ( ( 2 * IN ) + i ) * strideWork ) ];
				WORK[ bWk + ( ( IN + i ) * strideWork ) ] = tmp;
				dpivot = ( d[ bD + ( ( j + 1 ) * strideD ) ] - sigma ) - ( tmp * e[ bE + ( j * strideE ) ] );
				WORK[ bWk + ( ( i + 1 ) * strideWork ) ] = dpivot;
				dmax = maxnum( dmax, abs( dpivot ) );
				j += 1;
			}

			// Check for element growth
			norep = dmax > MAXGROWTH * spdiam;
			if ( usedqd && !norep ) {
				// Ensure the definiteness of the representation. All entries of D (of L D L^T) must have the same sign
				for ( i = 1; i <= IN; i++ ) {
					tmp = sgndef * WORK[ bWk + ( i * strideWork ) ];
					if ( tmp < ZERO ) {
						norep = true;
					}
				}
			}
			if ( !norep ) {
				// An initial RRR is found
				break;
			}
			// Note that in the case of IRANGE=ALLRNG, we use the Gerschgorin shift which makes the matrix definite. So we should end up here really only in the case of IRANGE = VALRNG or INDRNG.
			if ( idum === MAXTRY - 1 ) {
				if ( sgndef === ONE ) {
					// The fudged Gerschgorin shift should succeed
					sigma = gl - ( FUDGE * spdiam * EPS * N ) - ( FUDGE * TWO * pvmn );
				} else {
					sigma = gu + ( FUDGE * spdiam * EPS * N ) + ( FUDGE * TWO * pvmn );
				}
			} else {
				sigma -= sgndef * tau;
				tau *= TWO;
			}
		}
		if ( norep ) {
			// If the program reaches this point, no base representation could be found in MAXTRY iterations.
			m[ 0 ] = M;
			return 2;
		}

		// At this point, we have found an initial base representation T - SIGMA I = L D L^T with not too much element growth. Store the shift.
		e[ bE + ( iend * strideE ) ] = sigma;

		// Store D and L.
		dcopy( IN, WORK, strideWork, offsetWork, d, strideD, bD + ( ibegin * strideD ) );
		dcopy( IN - 1, WORK, strideWork, bWk + ( ( IN + 1 ) * strideWork ), e, strideE, bE + ( ibegin * strideE ) );

		if ( mb > 1 ) {
			// Perturb each entry of the base representation by a small multiple of its value. This aims at breaking up eigenvalue clusters so that the relatively robust representations can then distinguish them.
			ISEED[ 0 ] = 1;
			ISEED[ 1 ] = 1;
			ISEED[ 2 ] = 1;
			ISEED[ 3 ] = 1;
			dlarnv( 2, ISEED, 1, 0, ( 2 * IN ) - 1, WORK, strideWork, offsetWork );
			for ( i = 1; i <= IN - 1; i++ ) {
				d[ bD + ( ( ibegin + i - 1 ) * strideD ) ] *= ONE + ( EPS * PERT * WORK[ bWk + ( i * strideWork ) ] );
				e[ bE + ( ( ibegin + i - 1 ) * strideE ) ] *= ONE + ( EPS * PERT * WORK[ bWk + ( ( IN + i ) * strideWork ) ] );
			}
			d[ bD + ( iend * strideD ) ] *= ONE + ( EPS * FOUR * WORK[ bWk + ( IN * strideWork ) ] );
		}

		// Don't update the Gerschgorin intervals because keeping track of the updates would be too much work in DLARRV. We update W instead and use it to locate the proper Gerschgorin intervals.

		// Compute the required eigenvalues of L D L' by bisection or dqds
		if ( !usedqd ) {
			// If DLARRD has been used, shift the eigenvalue approximations according to their representation. This is necessary for a uniform DLARRV since dqds computes eigenvalues of the shifted representation. In DLARRV, W will always hold the UNshifted eigenvalue approximation.
			for ( j = wbegin; j <= wend; j++ ) {
				w[ bW + ( j * strideW ) ] -= sigma;
				WERR[ bWERR + ( j * strideWERR ) ] += abs( w[ bW + ( j * strideW ) ] ) * EPS;
			}

			// Call DLARRB to reduce eigenvalue error of the approximations from DLARRD
			for ( i = ibegin; i <= iend - 1; i++ ) {
				WORK[ bWk + ( i * strideWork ) ] = d[ bD + ( i * strideD ) ] * ( e[ bE + ( i * strideE ) ] * e[ bE + ( i * strideE ) ] );
			}

			// Use bisection to find EV from INDL to INDU
			iinfo = dlarrb( IN, d, strideD, bD + ( ibegin * strideD ), WORK, strideWork, bWk + ( ibegin * strideWork ), indl, indu, rtol1, rtol2, indl - 1, w, strideW, bW + ( wbegin * strideW ), WGAP, strideWGAP, bWGAP + ( wbegin * strideWGAP ), WERR, strideWERR, bWERR + ( wbegin * strideWERR ), WORK, strideWork, bWk + ( ( ( 2 * N ) + 1 ) * strideWork ), IWORK, strideIWork, offsetIWork, pvmn, spdiam, IN );
			if ( iinfo !== 0 ) {
				m[ 0 ] = M;
				return -4;
			}

			// DLARRB computes all gaps correctly except for the last one. Record distance to VU/GU
			WGAP[ bWGAP + ( wend * strideWGAP ) ] = maxnum( ZERO, ( vu[ 0 ] - sigma ) - ( w[ bW + ( wend * strideW ) ] + WERR[ bWERR + ( wend * strideWERR ) ] ) );
			for ( i = indl; i <= indu; i++ ) {
				M += 1;
				IBLOCK[ bIB + ( M * strideIBLOCK ) ] = jblk - 1;
				INDEXW[ bIW + ( M * strideINDEXW ) ] = i - 1;
			}
		} else {
			// Call dqds to get all eigs (and then possibly delete unwanted eigenvalues). Note that dqds finds the eigenvalues of the L D L^T representation of T to high relative accuracy. High relative accuracy might be lost when the shift of the RRR is subtracted to obtain the eigenvalues of T. However, T is not guaranteed to define its eigenvalues to high relative accuracy anyway. Set RTOL to the order of the tolerance used in DLASQ2. This is an ESTIMATED error, the worst case bound is 4*N*EPS which is usually too large and requires unnecessary work to be done by bisection when computing the eigenvectors
			rtol = log( IN ) * FOUR * EPS;
			j = ibegin;
			for ( i = 1; i <= IN - 1; i++ ) {
				WORK[ bWk + ( ( ( 2 * i ) - 1 ) * strideWork ) ] = abs( d[ bD + ( j * strideD ) ] );
				WORK[ bWk + ( 2 * i * strideWork ) ] = e[ bE + ( j * strideE ) ] * e[ bE + ( j * strideE ) ] * WORK[ bWk + ( ( ( 2 * i ) - 1 ) * strideWork ) ];
				j += 1;
			}
			WORK[ bWk + ( ( ( 2 * IN ) - 1 ) * strideWork ) ] = abs( d[ bD + ( iend * strideD ) ] );
			WORK[ bWk + ( 2 * IN * strideWork ) ] = ZERO;
			iinfo = dlasq2( IN, WORK, strideWork, offsetWork );
			if ( iinfo !== 0 ) {
				// If IINFO = -5 then an index is part of a tight cluster and should be changed. The index is in IWORK(1) and the gap is in WORK(N+1)
				m[ 0 ] = M;
				return -5;
			}
			// Test that all eigenvalues are positive as expected
			for ( i = 1; i <= IN; i++ ) {
				if ( WORK[ bWk + ( i * strideWork ) ] < ZERO ) {
					m[ 0 ] = M;
					return -6;
				}
			}
			if ( sgndef > ZERO ) {
				for ( i = indl; i <= indu; i++ ) {
					M += 1;
					w[ bW + ( M * strideW ) ] = WORK[ bWk + ( ( IN - i + 1 ) * strideWork ) ];
					IBLOCK[ bIB + ( M * strideIBLOCK ) ] = jblk - 1;
					INDEXW[ bIW + ( M * strideINDEXW ) ] = i - 1;
				}
			} else {
				for ( i = indl; i <= indu; i++ ) {
					M += 1;
					w[ bW + ( M * strideW ) ] = -WORK[ bWk + ( i * strideWork ) ];
					IBLOCK[ bIB + ( M * strideIBLOCK ) ] = jblk - 1;
					INDEXW[ bIW + ( M * strideINDEXW ) ] = i - 1;
				}
			}

			for ( i = M - mb + 1; i <= M; i++ ) {
				// The value of RTOL below should be the tolerance in DLASQ2
				WERR[ bWERR + ( i * strideWERR ) ] = rtol * abs( w[ bW + ( i * strideW ) ] );
			}
			for ( i = M - mb + 1; i <= M - 1; i++ ) {
				// Compute the right gap between the intervals
				WGAP[ bWGAP + ( i * strideWGAP ) ] = maxnum( ZERO, w[ bW + ( ( i + 1 ) * strideW ) ] - WERR[ bWERR + ( ( i + 1 ) * strideWERR ) ] - ( w[ bW + ( i * strideW ) ] + WERR[ bWERR + ( i * strideWERR ) ] ) );
			}
			WGAP[ bWGAP + ( M * strideWGAP ) ] = maxnum( ZERO, ( vu[ 0 ] - sigma ) - ( w[ bW + ( M * strideW ) ] + WERR[ bWERR + ( M * strideWERR ) ] ) );
		}

		// Proceed with the next block
		ibegin = iend + 1;
		wbegin = wend + 1;
	}
	m[ 0 ] = M;
	return 0;
}


// EXPORTS //

export default dlarre;
