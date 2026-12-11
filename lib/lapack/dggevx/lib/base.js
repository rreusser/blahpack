/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-lines-per-function, no-unused-vars */

// MODULES //

import { maxnum } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';
import dlange from '../../dlange/lib/base.js';
import dlascl from '../../dlascl/lib/base.js';
import dlacpy from '../../dlacpy/lib/base.js';
import dlaset from '../../dlaset/lib/base.js';
import dggbal from '../../dggbal/lib/base.js';
import dggbak from '../../dggbak/lib/base.js';
import dgeqrf from '../../dgeqrf/lib/base.js';
import dormqr from '../../dormqr/lib/base.js';
import dorgqr from '../../dorgqr/lib/base.js';
import dgghrd from '../../dgghrd/lib/base.js';
import dhgeqz from '../../dhgeqz/lib/base.js';
import dtgevc from '../../dtgevc/lib/base.js';
import dtgsna from '../../dtgsna/lib/base.js';
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const TSIZE = 4160; // T part of the dormqr optimum, ( NBMAX + 1 ) * LDT, with the reference parameter NBMAX = 64
const ZERO = 0.0;
const ONE = 1.0;

// Machine constants (hoisted to module scope)
const EPS = dlamch( 'precision' );
const SMLNUM_BASE = dlamch( 'safe-minimum' );
const SMLNUM = Math.sqrt( SMLNUM_BASE ) / EPS;
const BIGNUM = ONE / SMLNUM;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const M_DGGEVX = new Int32Array( 1 );
const ILO_OUT = new Int32Array( 1 );
const IHI_OUT = new Int32Array( 1 );
const RCONDE_S = new Float64Array( 2 );
const RCONDV_S = new Float64Array( 2 );
const MCNT_DGGEVX = new Int32Array( 1 );


// FUNCTIONS //

/**
* Returns the optimal workspace length (the reference's MAXWRK, its workspace query), with the dormqr optimum's T part (`TSIZE`) added to the DORMQR term so that the blocked QR steps run.
*
* @private
* @param {string} jobvl - specifies whether to compute left eigenvectors
* @param {NonNegativeInteger} N - order of the matrices
* @param {PositiveInteger} minwrk - the reference's minimum workspace length (MINWRK)
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( jobvl, N, minwrk ) {
	let maxwrk;
	if ( N === 0 ) {
		return 1;
	}
	maxwrk = minwrk;
	maxwrk = Math.max( maxwrk, N + ( N * ilaenv( 1, 'DGEQRF', ' ', N, 1, N, 0 ) ) );
	maxwrk = Math.max( maxwrk, N + ( N * ilaenv( 1, 'DORMQR', ' ', N, 1, N, 0 ) ) + TSIZE );
	if ( jobvl === 'compute-vectors' ) {
		maxwrk = Math.max( maxwrk, N + ( N * ilaenv( 1, 'DORGQR', ' ', N, 1, N, 0 ) ) );
	}
	return maxwrk;
}


// MAIN //

/**
* Computes for a pair of N-by-N real nonsymmetric matrices (A,B) the generalized eigenvalues, and optionally, the left and/or right generalized eigenvectors. Optionally also computes a balancing transformation to improve the conditioning of the eigenvalues and eigenvectors (ILO, IHI, LSCALE, RSCALE, ABNRM, and BBNRM), reciprocal condition numbers for the eigenvalues (RCONDE), and reciprocal condition numbers for the right eigenvectors (RCONDV).
*
* @private
* @param {('none'|'permute'|'scale'|'both')} balanc - balancing option (`'none'`, `'permute'`, `'scale'`, or `'both'`)
* @param {('no-vectors'|'compute-vectors')} jobvl - `'compute-vectors'` to compute left eigenvectors, `'no-vectors'` otherwise
* @param {('no-vectors'|'compute-vectors')} jobvr - `'compute-vectors'` to compute right eigenvectors, `'no-vectors'` otherwise
* @param {('none'|'eigenvalues'|'right-vectors'|'both')} sense - reciprocal condition numbers to compute (`'none'`, `'eigenvalues'`, `'right-vectors'`, or `'both'`)
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {Float64Array} A - input matrix A (N x N), overwritten on exit
* @param {integer} strideA1 - first dimension stride of A
* @param {integer} strideA2 - second dimension stride of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - input matrix B (N x N), overwritten on exit
* @param {integer} strideB1 - first dimension stride of B
* @param {integer} strideB2 - second dimension stride of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} ALPHAR - output: real parts of alpha (length N)
* @param {integer} strideALPHAR - stride for ALPHAR
* @param {NonNegativeInteger} offsetALPHAR - offset for ALPHAR
* @param {Float64Array} ALPHAI - output: imaginary parts of alpha (length N)
* @param {integer} strideALPHAI - stride for ALPHAI
* @param {NonNegativeInteger} offsetALPHAI - offset for ALPHAI
* @param {Float64Array} BETA - output: beta values (length N)
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - offset for BETA
* @param {Float64Array} VL - output: left eigenvectors (N x N)
* @param {integer} strideVL1 - first dimension stride of VL
* @param {integer} strideVL2 - second dimension stride of VL
* @param {NonNegativeInteger} offsetVL - offset for VL
* @param {Float64Array} VR - output: right eigenvectors (N x N)
* @param {integer} strideVR1 - first dimension stride of VR
* @param {integer} strideVR2 - second dimension stride of VR
* @param {NonNegativeInteger} offsetVR - offset for VR
* @param {Int32Array} ilo - output (length-1 array): `ilo` (0-based)
* @param {Int32Array} ihi - output (length-1 array): iLO and IHI are integer values such that on exit A(i,j) = 0 and B(i,j) = 0 if i > j and j = 0,...,ilo-1 or i = ihi+1,...,N-1 (0-based)
* @param {Float64Array} LSCALE - output: left permutation/scaling factors (length N); its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideLSCALE - stride for LSCALE
* @param {NonNegativeInteger} offsetLSCALE - offset for LSCALE
* @param {Float64Array} RSCALE - output: right permutation/scaling factors (length N); its permutation entries (outside `ilo`..`ihi`) are 0-based row/column indices
* @param {integer} strideRSCALE - stride for RSCALE
* @param {NonNegativeInteger} offsetRSCALE - offset for RSCALE
* @param {Float64Array} abnrm - output (length-1 array): the one-norm of the balanced matrix A
* @param {Float64Array} bbnrm - output (length-1 array): the one-norm of the balanced matrix B
* @param {Float64Array} RCONDE - output: reciprocal condition numbers of eigenvalues (length N)
* @param {integer} strideRCONDE - stride for RCONDE
* @param {NonNegativeInteger} offsetRCONDE - offset for RCONDE
* @param {Float64Array} RCONDV - output: reciprocal condition numbers of right eigenvectors (length N)
* @param {integer} strideRCONDV - stride for RCONDV
* @param {NonNegativeInteger} offsetRCONDV - offset for RCONDV
* @param {Float64Array} work - real workspace (stride 1) of length at least `2*N` if `balanc` is 'none' or 'permute' and no eigenvectors are computed, else `6*N`; at least `10*N` if `sense` is 'eigenvalues' or 'both'; at least `2*N*(N+4)+16` if `sense` is 'right-vectors' or 'both' (all at least 1). For optimal performance at least `max( minimum, N + N*NB + TSIZE )` (`NB` from `ilaenv`, `TSIZE = 4160`), the reference's `N + N*NB` with the dormqr optimum's T part, which enables the blocked QR steps
* @param {integer} strideWork - stride for work (must be 1)
* @param {NonNegativeInteger} offsetWork - starting index for work
* @param {Int32Array} iwork - caller-provided integer workspace of length max(1,N+6); not referenced when sense='none' or 'eigenvalues'
* @param {integer} strideIwork - stride for iwork (must be 1)
* @param {NonNegativeInteger} offsetIwork - starting index for iwork
* @param {Uint8Array} bwork - caller-provided logical workspace of length max(1,N); not referenced when sense='none'
* @param {integer} strideBwork - stride for bwork (must be 1)
* @param {NonNegativeInteger} offsetBwork - starting index for bwork
* @returns {integer} status code (0 = success)
*/
function dggevx( balanc, jobvl, jobvr, sense, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, ilo, ihi, LSCALE, strideLSCALE, offsetLSCALE, RSCALE, strideRSCALE, offsetRSCALE, abnrm, bbnrm, RCONDE, strideRCONDE, offsetRCONDE, RCONDV, strideRCONDV, offsetRCONDV, work, strideWork, offsetWork, iwork, strideIwork, offsetIwork, bwork, strideBwork, offsetBwork ) { // eslint-disable-line max-params
	const m = M_DGGEVX;
	m[ 0 ] = 0;
	const iloOut = ILO_OUT;
	iloOut[ 0 ] = 0;
	const ihiOut = IHI_OUT;
	ihiOut[ 0 ] = 0;
	let iwrk1Len, SNSWORK, workVL, workVR, workCN, oVLdst, ilascl;
	/** @type {('both'|'eigenvalues'|'eigenvectors')} */
	let snaJob;
	let ilbscl, anrmto, bnrmto, oBsrc, icols;
	/** @type {('none'|'initialize'|'update')} */
	let compvr;
	/** @type {('eigenvalues'|'schur')} */
	let chtemp;
	/** @type {('left'|'right'|'both')} */
	let evside;
	/** @type {('none'|'initialize'|'update')} */
	let compvl;
	let pair, jVal, iIdx, oVLI, ierr, info, mm;

	const ilvl = ( jobvl === 'compute-vectors' );
	const ilvr = ( jobvr === 'compute-vectors' );
	const ilv = ilvl || ilvr;
	const wantsn = ( sense === 'none' );
	const wantse = ( sense === 'eigenvalues' );
	const wantsv = ( sense === 'right-vectors' );
	const wantsb = ( sense === 'both' );

	info = 0;
	abnrm[ 0 ] = ZERO;
	bbnrm[ 0 ] = ZERO;

	// Quick return
	if ( N === 0 ) {
		ilo[ 0 ] = 0;
		ihi[ 0 ] = -1;
		abnrm[ 0 ] = ZERO;
		bbnrm[ 0 ] = ZERO;
		return 0;
	}

	// Work array layout (stride-1 from offsetWork), as in the Fortran DGGEVX:
	//   - dlange, dggbal, dhgeqz and dtgevc use WORK from its start (WORK(1));
	//   - the QR step puts TAU at WORK[0..IROWS-1] (ITAU=1) and gives
	//     dgeqrf/dormqr/dorgqr the rest (IWRK=ITAU+IROWS), whose length picks
	//     their block size;
	//   - the sense loop holds the selected eigenvector pairs at WORK[0..4N-1]
	//     and the dtgevc/dtgsna scratch after them (IWRK1).
	const oSCR = offsetWork;

	// Unused-but-required sentinel for dtgevc 'backtransform' mode
	const SELECT = new Uint8Array( 1 );

	// Sense-loop scratch (workVL, workVR, SNSWORK/workCN) is carved from the
	// caller work array inside the loop below; see the layout comment there.

	// Tiny per-eigenvalue output buffers for dtgsna (2 elements each, not Fortran workspace)
	const rcondeS = RCONDE_S;	const rcondvS = RCONDV_S;	const MCNT = MCNT_DGGEVX;

	// Scale A if max element outside range [SMLNUM, BIGNUM]
	const anrm = dlange( 'max', N, N, A, strideA1, strideA2, offsetA, work, 1, oSCR );
	ilascl = false;
	anrmto = 0.0;
	if ( anrm > ZERO && anrm < SMLNUM ) {
		anrmto = SMLNUM;
		ilascl = true;
	} else if ( anrm > BIGNUM ) {
		anrmto = BIGNUM;
		ilascl = true;
	}
	if ( ilascl ) {
		dlascl( 'general', 0, 0, anrm, anrmto, N, N, A, strideA1, strideA2, offsetA );
	}

	// Scale B if max element outside range [SMLNUM, BIGNUM]
	const bnrm = dlange( 'max', N, N, B, strideB1, strideB2, offsetB, work, 1, oSCR );
	ilbscl = false;
	bnrmto = 0.0;
	if ( bnrm > ZERO && bnrm < SMLNUM ) {
		bnrmto = SMLNUM;
		ilbscl = true;
	} else if ( bnrm > BIGNUM ) {
		bnrmto = BIGNUM;
		ilbscl = true;
	}
	if ( ilbscl ) {
		dlascl( 'general', 0, 0, bnrm, bnrmto, N, N, B, strideB1, strideB2, offsetB );
	}

	// Permute and/or scale A, B to isolate and balance eigenvalues
	dggbal( balanc, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, iloOut, ihiOut, LSCALE, strideLSCALE, offsetLSCALE, RSCALE, strideRSCALE, offsetRSCALE, work, 1, oSCR );
	ilo[ 0 ] = iloOut[ 0 ] + 1; // 1-based in the body, as in the reference; 0-based on return
	ihi[ 0 ] = ihiOut[ 0 ] + 1;

	// Compute ABNRM (and BBNRM) from the (possibly scaled) matrix A (and B) using the 1-norm. If A was scaled, unscale the norm back to the original space.
	abnrm[ 0 ] = dlange( 'one-norm', N, N, A, strideA1, strideA2, offsetA, work, 1, oSCR );
	if ( ilascl ) {
		work[ oSCR ] = abnrm[ 0 ];
		dlascl( 'general', 0, 0, anrmto, anrm, 1, 1, work, 1, 1, oSCR );
		abnrm[ 0 ] = work[ oSCR ];
	}
	bbnrm[ 0 ] = dlange( 'one-norm', N, N, B, strideB1, strideB2, offsetB, work, 1, oSCR );
	if ( ilbscl ) {
		work[ oSCR ] = bbnrm[ 0 ];
		dlascl( 'general', 0, 0, bnrmto, bnrm, 1, 1, work, 1, 1, oSCR );
		bbnrm[ 0 ] = work[ oSCR ];
	}

	// Compute number of rows and columns of the submatrices to work on
	const irows = ihi[ 0 ] + 1 - ilo[ 0 ];
	if ( ilv || !wantsn ) {
		icols = N + 1 - ilo[ 0 ];
	} else {
		icols = irows;
	}

	// Compute offsets for submatrix (ilo-1, ilo-1) in 0-based indexing
	const oBI = offsetB + ( ( ilo[ 0 ] - 1 ) * strideB1 ) + ( ( ilo[ 0 ] - 1 ) * strideB2 );
	const oAI = offsetA + ( ( ilo[ 0 ] - 1 ) * strideA1 ) + ( ( ilo[ 0 ] - 1 ) * strideA2 );

	// QR factorize the submatrix B(ilo:ihi, ilo:N) (or B(ilo:ihi, ilo:ihi)); TAU stored in work[oTAU..]
	const oTAU = offsetWork;
	const oQRW = oTAU + irows;
	dgeqrf( irows, icols, B, strideB1, strideB2, oBI, work, 1, oTAU, work, 1, oQRW );

	// Apply the orthogonal transformation to A: A(ilo:ihi, ilo:...) = Q^T * A(ilo:ihi, ilo:...)
	dormqr( 'left', 'transpose', irows, icols, irows, B, strideB1, strideB2, oBI, work, 1, oTAU, A, strideA1, strideA2, oAI, work, 1, oQRW );

	// Initialize VL and/or VR
	if ( ilvl ) {
		// Set VL to identity
		dlaset( 'all', N, N, ZERO, ONE, VL, strideVL1, strideVL2, offsetVL );

		// Copy lower triangular part of B(ilo+1:ihi, ilo:ihi-1) to VL
		if ( irows > 1 ) {
			oBsrc = offsetB + ( ilo[ 0 ] * strideB1 ) + ( ( ilo[ 0 ] - 1 ) * strideB2 );
			oVLdst = offsetVL + ( ilo[ 0 ] * strideVL1 ) + ( ( ilo[ 0 ] - 1 ) * strideVL2 );
			dlacpy( 'lower', irows - 1, irows - 1, B, strideB1, strideB2, oBsrc, VL, strideVL1, strideVL2, oVLdst );
		}
		// Generate orthogonal matrix Q from the QR factorization
		oVLI = offsetVL + ( ( ilo[ 0 ] - 1 ) * strideVL1 ) + ( ( ilo[ 0 ] - 1 ) * strideVL2 );
		dorgqr( irows, irows, irows, VL, strideVL1, strideVL2, oVLI, work, 1, oTAU, work, 1, oQRW );
	}
	if ( ilvr ) {
		dlaset( 'all', N, N, ZERO, ONE, VR, strideVR1, strideVR2, offsetVR );
	}

	// Reduce to generalized Hessenberg form
	if ( ilv || !wantsn ) {
		compvl = ( ilvl ) ? 'update' : 'none';
		compvr = ( ilvr ) ? 'update' : 'none';
		dgghrd( compvl, compvr, N, ilo[ 0 ] - 1, ihi[ 0 ] - 1, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR );
	} else {
		dgghrd( 'none', 'none', irows, 0, irows - 1, A, strideA1, strideA2, oAI, B, strideB1, strideB2, oBI, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR );
	}

	// Perform QZ iteration, computing Schur form. dhgeqz takes 0-based ilo/ihi.
	if ( ilv || !wantsn ) {
		chtemp = 'schur';
	} else {
		chtemp = 'eigenvalues';
	}
	compvl = ( ilvl ) ? 'update' : 'none';
	compvr = ( ilvr ) ? 'update' : 'none';

	// Note: dhgeqz is always called with the full matrix A/B and 0-based ilo..ihi.
	ierr = dhgeqz( chtemp, compvl, compvr, N, ilo[ 0 ] - 1, ihi[ 0 ] - 1, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, work, 1, oSCR );
	if ( ierr !== 0 ) {
		if ( ierr > 0 && ierr <= N ) {
			info = ierr;
		} else if ( ierr > N && ierr <= 2 * N ) {
			info = ierr - N;
		} else {
			info = N + 1;
		}
		const result = cleanup( info, ilascl, ilbscl, anrmto, anrm, bnrmto, bnrm, N, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, ilo[ 0 ], ihi[ 0 ], abnrm[ 0 ], bbnrm[ 0 ] );
		ilo[ 0 ] = result.ilo;
		ihi[ 0 ] = result.ihi;
		abnrm[ 0 ] = result.abnrm;
		bbnrm[ 0 ] = result.bbnrm;
		return result.info;
	}

	// Compute eigenvectors
	if ( ilv || !wantsn ) {
		if ( ilv ) {
			if ( ilvl ) {
				evside = ( ilvr ) ? 'both' : 'left';
			} else {
				evside = 'right';
			}
			ierr = dtgevc( evside, 'backtransform', SELECT, 1, 0, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, N, m, work, 1, oSCR );
			if ( ierr !== 0 ) {
				info = N + 2;
				const result = cleanup( info, ilascl, ilbscl, anrmto, anrm, bnrmto, bnrm, N, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, ilo[ 0 ], ihi[ 0 ], abnrm[ 0 ], bbnrm[ 0 ] );
				ilo[ 0 ] = result.ilo;
				ihi[ 0 ] = result.ihi;
				abnrm[ 0 ] = result.abnrm;
				bbnrm[ 0 ] = result.bbnrm;
				return result.info;
			}
		}
		if ( !wantsn ) {
			// Compute reciprocal condition numbers one eigenvalue at a time, using DTGEVC (in 'selected' mode) to recompute a pair of eigenvectors and DTGSNA to estimate their condition numbers. We cannot reuse VL/VR because DTGSNA requires eigenvectors of the Schur form (S,T), not the back-transformed eigenvectors.

			// Map dggevx SENSE to dtgsna JOB: 'right-vectors' → 'eigenvectors'.
			if ( wantse ) {
				snaJob = 'eigenvalues';
			} else if ( wantsv ) {
				snaJob = 'eigenvectors';
			} else {
				snaJob = 'both';
			}
			// Sense-loop scratch is carved from the caller work array, free once
			// the eigenvectors have been back-transformed. Layout, all stride-1
			// from oSCR (the Fortran's WORK(1), WORK(IWRK) and WORK(IWRK1) with
			// MM = 2):
			//   [oSCR    .. oSCR+2N)  workVL (2 cols x N rows, col-major ld=N)
			//   [oSCR+2N .. oSCR+4N)  workVR (2 cols x N rows, col-major ld=N)
			//   [oSCR+4N .. end    )  SNSWORK (dtgsna) / workCN (dtgevc 'selected')
			// dtgevc and dtgsna run sequentially, so SNSWORK and workCN share space.
			// SNSWORK needs max(iwrk1Len, 6N); the reference minimum guarantees it.
			if ( wantsv || wantsb ) {
				iwrk1Len = ( 2 * N * ( N + 2 ) ) + 16;
			} else {
				iwrk1Len = Math.max( N, 1 );
			}
			workVL = work.subarray( oSCR, oSCR + ( 2 * N ) );
			workVR = work.subarray( oSCR + ( 2 * N ), oSCR + ( 4 * N ) );
			SNSWORK = work.subarray( oSCR + ( 4 * N ) );
			workCN = SNSWORK; // dtgevc scratch; same buffer (sequential usage)
			pair = false;
			for ( iIdx = 0; iIdx < N; iIdx++ ) {
				if ( pair ) {
					pair = false;
					continue; // eslint-disable-line no-continue
				}
				mm = 1;
				if ( iIdx < N - 1 ) {
					if ( A[ offsetA + ( ( iIdx + 1 ) * strideA1 ) + ( iIdx * strideA2 ) ] !== ZERO ) {
						pair = true;
						mm = 2;
					}
				}
				for ( jVal = 0; jVal < N; jVal++ ) {
					bwork[ offsetBwork + jVal ] = 0;
				}
				bwork[ offsetBwork + iIdx ] = 1;
				if ( mm === 2 ) {
					bwork[ offsetBwork + iIdx + 1 ] = 1;
				}

				// Compute a pair of eigenvectors of (S,T) for DTGSNA.
				if ( wantse || wantsb ) {
					ierr = dtgevc( 'both', 'selected', bwork, 1, offsetBwork, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, workVL, 1, N, 0, workVR, 1, N, 0, mm, m, workCN, 1, 0 );
					if ( ierr !== 0 ) {
						info = N + 2;
						const result = cleanup( info, ilascl, ilbscl, anrmto, anrm, bnrmto, bnrm, N, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, ilo[ 0 ], ihi[ 0 ], abnrm[ 0 ], bbnrm[ 0 ] );
						ilo[ 0 ] = result.ilo;
						ihi[ 0 ] = result.ihi;
						abnrm[ 0 ] = result.abnrm;
						bbnrm[ 0 ] = result.bbnrm;
						return result.info;
					}
				}

				rcondeS[ 0 ] = ZERO;
				rcondeS[ 1 ] = ZERO;
				rcondvS[ 0 ] = ZERO;
				rcondvS[ 1 ] = ZERO;
				MCNT[ 0 ] = 0;
				dtgsna( snaJob, 'selected', bwork, 1, offsetBwork, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, workVL, 1, N, 0, workVR, 1, N, 0, rcondeS, 1, 0, rcondvS, 1, 0, mm, MCNT, SNSWORK, 1, 0, iwork, 1, offsetIwork );

				// Copy per-eigenvalue results back into caller's output arrays.
				if ( wantse || wantsb ) {
					RCONDE[ offsetRCONDE + ( iIdx * strideRCONDE ) ] = rcondeS[ 0 ];
					if ( mm === 2 ) {
						RCONDE[ offsetRCONDE + ( ( iIdx + 1 ) * strideRCONDE ) ] = rcondeS[ 1 ];
					}
				}
				if ( wantsv || wantsb ) {
					RCONDV[ offsetRCONDV + ( iIdx * strideRCONDV ) ] = rcondvS[ 0 ];
					if ( mm === 2 ) {
						RCONDV[ offsetRCONDV + ( ( iIdx + 1 ) * strideRCONDV ) ] = rcondvS[ 1 ];
					}
				}
			}
		}
	}

	// Undo balancing on VL and VR, and normalize eigenvectors
	if ( ilvl ) {
		dggbak( balanc, 'left', N, ilo[ 0 ] - 1, ihi[ 0 ] - 1, LSCALE, strideLSCALE, offsetLSCALE, RSCALE, strideRSCALE, offsetRSCALE, N, VL, strideVL1, strideVL2, offsetVL );
		normalizeEigenvectors( N, ALPHAI, strideALPHAI, offsetALPHAI, VL, strideVL1, strideVL2, offsetVL );
	}
	if ( ilvr ) {
		dggbak( balanc, 'right', N, ilo[ 0 ] - 1, ihi[ 0 ] - 1, LSCALE, strideLSCALE, offsetLSCALE, RSCALE, strideRSCALE, offsetRSCALE, N, VR, strideVR1, strideVR2, offsetVR );
		normalizeEigenvectors( N, ALPHAI, strideALPHAI, offsetALPHAI, VR, strideVR1, strideVR2, offsetVR );
	}

	const result = cleanup( info, ilascl, ilbscl, anrmto, anrm, bnrmto, bnrm, N, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, ilo[ 0 ], ihi[ 0 ], abnrm[ 0 ], bbnrm[ 0 ] );
	ilo[ 0 ] = result.ilo;
	ihi[ 0 ] = result.ihi;
	abnrm[ 0 ] = result.abnrm;
	bbnrm[ 0 ] = result.bbnrm;
	return result.info;
}

/**
* Undoes scaling on eigenvalue output arrays and packages the return value.
*
* @private
* @param {integer} info - info code
* @param {boolean} ilascl - whether A was scaled
* @param {boolean} ilbscl - whether B was scaled
* @param {number} anrmto - scaled norm of A
* @param {number} anrm - original norm of A
* @param {number} bnrmto - scaled norm of B
* @param {number} bnrm - original norm of B
* @param {NonNegativeInteger} N - problem size
* @param {Float64Array} ALPHAR - real parts of alpha
* @param {integer} strideALPHAR - stride for ALPHAR
* @param {NonNegativeInteger} offsetALPHAR - offset for ALPHAR
* @param {Float64Array} ALPHAI - imaginary parts of alpha
* @param {integer} strideALPHAI - stride for ALPHAI
* @param {NonNegativeInteger} offsetALPHAI - offset for ALPHAI
* @param {Float64Array} BETA - beta values
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - offset for BETA
* @param {integer} ilo - ilo output
* @param {integer} ihi - ihi output
* @param {number} abnrm - abnrm output
* @param {number} bbnrm - bbnrm output
* @returns {{info: number, ilo: number, ihi: number, abnrm: number, bbnrm: number}} result object
*/
function cleanup( info, ilascl, ilbscl, anrmto, anrm, bnrmto, bnrm, N, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, ilo, ihi, abnrm, bbnrm ) {
	if ( ilascl ) {
		dlascl( 'general', 0, 0, anrmto, anrm, N, 1, ALPHAR, strideALPHAR, 1, offsetALPHAR );
		dlascl( 'general', 0, 0, anrmto, anrm, N, 1, ALPHAI, strideALPHAI, 1, offsetALPHAI );
	}
	if ( ilbscl ) {
		dlascl( 'general', 0, 0, bnrmto, bnrm, N, 1, BETA, strideBETA, 1, offsetBETA );
	}
	return {
		'info': info,
		'ilo': ilo - 1, // 0-based on return (CONVENTIONS S12)
		'ihi': ihi - 1,
		'abnrm': abnrm,
		'bbnrm': bbnrm
	};
}

/**
* Normalizes eigenvectors by their infinity norm, handling complex conjugate pairs.
*
* @private
* @param {NonNegativeInteger} N - problem size
* @param {Float64Array} ALPHAI - imaginary parts of eigenvalues
* @param {integer} strideALPHAI - stride for ALPHAI
* @param {NonNegativeInteger} offsetALPHAI - offset for ALPHAI
* @param {Float64Array} V - eigenvector matrix
* @param {integer} strideV1 - first dimension stride of V
* @param {integer} strideV2 - second dimension stride of V
* @param {NonNegativeInteger} offsetV - offset for V
*/
function normalizeEigenvectors( N, ALPHAI, strideALPHAI, offsetALPHAI, V, strideV1, strideV2, offsetV ) {
	let temp, jc, jr;

	for ( jc = 0; jc < N; jc++ ) {
		if ( ALPHAI[ offsetALPHAI + ( jc * strideALPHAI ) ] < ZERO ) {
			continue;
		}
		temp = ZERO;
		if ( ALPHAI[ offsetALPHAI + ( jc * strideALPHAI ) ] === ZERO ) {
			for ( jr = 0; jr < N; jr++ ) {
				temp = maxnum( temp, Math.abs( V[ offsetV + ( jr * strideV1 ) + ( jc * strideV2 ) ] ) );
			}
		} else {
			for ( jr = 0; jr < N; jr++ ) {
				temp = maxnum( temp, Math.abs( V[ offsetV + ( jr * strideV1 ) + ( jc * strideV2 ) ] ) + Math.abs( V[ offsetV + ( jr * strideV1 ) + ( ( jc + 1 ) * strideV2 ) ] ) );
			}
		}
		if ( temp < SMLNUM ) {
			continue;
		}
		temp = ONE / temp;
		if ( ALPHAI[ offsetALPHAI + ( jc * strideALPHAI ) ] === ZERO ) {
			for ( jr = 0; jr < N; jr++ ) {
				V[ offsetV + ( jr * strideV1 ) + ( jc * strideV2 ) ] *= temp;
			}
		} else {
			for ( jr = 0; jr < N; jr++ ) {
				V[ offsetV + ( jr * strideV1 ) + ( jc * strideV2 ) ] *= temp;
				V[ offsetV + ( jr * strideV1 ) + ( ( jc + 1 ) * strideV2 ) ] *= temp;
			}
		}
	}
}


// EXPORTS //

export default dggevx;
export { computeOptimalWorkSize };
