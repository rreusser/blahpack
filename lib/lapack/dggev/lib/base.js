/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, max-statements, max-lines-per-function */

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
import ilaenv from '../../ilaenv/lib/base.js';


// VARIABLES //

const TSIZE = 4160; // T part of the dormqr optimum, ( NBMAX + 1 ) * LDT, with the reference parameter NBMAX = 64
const ZERO = 0.0;
const ONE = 1.0;

// Machine constants (hoisted to module scope)
const EPS = dlamch( 'precision' );
const SMLNUM_BASE = dlamch( 'safe-minimum' );
const BIGNUM_BASE = ONE / SMLNUM_BASE; // eslint-disable-line no-unused-vars
const SMLNUM = Math.sqrt( SMLNUM_BASE ) / EPS;
const BIGNUM = ONE / SMLNUM;

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const M_DGGEV = new Int32Array( 1 );
const ILO_OUT = new Int32Array( 1 );
const IHI_OUT = new Int32Array( 1 );


// FUNCTIONS //

/**
* Returns the optimal workspace length (the reference's MAXWRK, its workspace query), with the dormqr optimum's T part (`TSIZE`) added to the DORMQR term so that the blocked QR steps run.
*
* @private
* @param {string} jobvl - specifies whether to compute left eigenvectors
* @param {NonNegativeInteger} N - order of the matrices
* @returns {PositiveInteger} optimal workspace length
*/
function computeOptimalWorkSize( jobvl, N ) {
	let maxwrk;
	if ( N === 0 ) {
		return 1;
	}
	maxwrk = Math.max( 1, N * ( 7 + ilaenv( 1, 'DGEQRF', ' ', N, 1, N, 0 ) ) );
	maxwrk = Math.max( maxwrk, ( N * ( 7 + ilaenv( 1, 'DORMQR', ' ', N, 1, N, 0 ) ) ) + TSIZE );
	if ( jobvl === 'compute-vectors' ) {
		maxwrk = Math.max( maxwrk, N * ( 7 + ilaenv( 1, 'DORGQR', ' ', N, 1, N, -1 ) ) );
	}
	return maxwrk;
}


// MAIN //

/**
* Computes the generalized eigenvalues and, optionally, the left and/or right
* generalized eigenvectors for a pair of N-by-N real nonsymmetric matrices (A,B).
*
* A generalized eigenvalue for a pair of matrices (A,B) is a scalar lambda or
* a ratio alpha/beta = lambda, such that A - lambda*B is singular. It is
* usually represented as the pair (alpha,beta), as there is a reasonable
* interpretation for beta=0, and even for both being zero.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - `'compute-vectors'` to compute left eigenvectors, `'no-vectors'` to not
* @param {('no-vectors'|'compute-vectors')} jobvr - `'compute-vectors'` to compute right eigenvectors, `'no-vectors'` to not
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
* @param {Float64Array} WORK - workspace of length at least `max(1,8*N)`; for optimal performance at least `max( 8*N, 7*N + N*NB + TSIZE )` (`NB` from `ilaenv`, `TSIZE = 4160`), the reference's `N*(7+NB)` with the dormqr optimum's T part, which enables the blocked QR steps
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @returns {integer} info - 0 on success, 1..N if QZ iteration failed, N+1 for other errors
*/
function dggev( jobvl, jobvr, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, WORK, strideWork, offsetWork ) { // eslint-disable-line max-len
	const m = M_DGGEV;
	m[ 0 ] = 0;
	const iloOut = ILO_OUT;
	iloOut[ 0 ] = 0;
	const ihiOut = IHI_OUT;
	ihiOut[ 0 ] = 0;
	let ilascl, ilbscl, anrmto, bnrmto, oVLdst, icols;
	/** @type {('none'|'initialize'|'update')} */
	let compvr;
	/** @type {('eigenvalues'|'schur')} */
	let chtemp;
	/** @type {('left'|'right'|'both')} */
	let evside;
	/** @type {('none'|'initialize'|'update')} */
	let compvl;
	let oBsrc, ierr, info, oVLI;

	const ilvl = ( jobvl === 'compute-vectors' );
	const ilvr = ( jobvr === 'compute-vectors' );
	const ilv = ilvl || ilvr;

	info = 0;

	// Quick return
	if ( N === 0 ) {
		return 0;
	}

	// Partition WORK as the Fortran DGGEV does:
	//   WORK[0..N-1]   : LSCALE  (Fortran: WORK(ILEFT), ILEFT=1)
	//   WORK[N..2N-1]  : RSCALE  (Fortran: WORK(IRIGHT), IRIGHT=N+1)
	//   WORK[2N..]     : scratch (Fortran: WORK(IWRK), IWRK=2N+1), used by dggbal
	//     - the QR step puts TAU at WORK[2N..2N+IROWS-1] (ITAU=IWRK) and gives
	//       dgeqrf/dormqr/dorgqr the rest, WORK[2N+IROWS..] (IWRK=ITAU+IROWS);
	//       they adapt their block size to its length
	//     - dhgeqz and dtgevc reuse WORK[2N..] (IWRK=ITAU)
	const oLSCALE = offsetWork;                              // WORK[0..N-1]
	const oRSCALE = offsetWork + ( N * strideWork );         // WORK[N..2N-1]
	const oTAU = offsetWork + ( 2 * N * strideWork );     // WORK[2N..] (TAU, then dhgeqz/dtgevc scratch)
	const SELECT = new Uint8Array( 1 ); // unused but required by dtgevc

	// Scale A if max element outside range [SMLNUM, BIGNUM]
	const anrm = dlange( 'max', N, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork );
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
	const bnrm = dlange( 'max', N, N, B, strideB1, strideB2, offsetB, WORK, strideWork, offsetWork );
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

	// Permute the matrices A, B to isolate eigenvalues
	// Dggbal scratch: WORK[2N..8N-1] = 6*N elements (Fortran: WORK(IWRK), IWRK=2N+1)
	dggbal( 'permute', N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, iloOut, ihiOut, WORK, strideWork, oLSCALE, WORK, strideWork, oRSCALE, WORK, strideWork, offsetWork + ( 2 * N * strideWork ) );
	const ilo = iloOut[ 0 ] + 1; // 1-based here, as in the reference; the callees take it 0-based
	const ihi = ihiOut[ 0 ] + 1;

	// Compute number of rows and columns of the submatrices to work on
	const irows = ihi + 1 - ilo;
	if ( ilv ) {
		icols = N + 1 - ilo;
	} else {
		icols = irows;
	}

	// Compute offsets for submatrix (ilo-1, ilo-1) in 0-based indexing
	const oBI = offsetB + ( ( ilo - 1 ) * strideB1 ) + ( ( ilo - 1 ) * strideB2 );
	const oAI = offsetA + ( ( ilo - 1 ) * strideA1 ) + ( ( ilo - 1 ) * strideA2 );

	// QR scratch follows TAU (Fortran: IWRK = ITAU + IROWS)
	const oWRK = oTAU + ( irows * strideWork );

	// QR factorize the submatrix B(ilo:ihi, ilo:N)
	dgeqrf( irows, icols, B, strideB1, strideB2, oBI, WORK, strideWork, oTAU, WORK, strideWork, oWRK );

	// Apply the orthogonal transformation to A: A(ilo:ihi, ilo:N) = Q^T * A(ilo:ihi, ilo:N)
	dormqr( 'left', 'transpose', irows, icols, irows, B, strideB1, strideB2, oBI, WORK, strideWork, oTAU, A, strideA1, strideA2, oAI, WORK, strideWork, oWRK );

	// Initialize VL and/or VR
	if ( ilvl ) {
		// Set VL to identity
		dlaset( 'all', N, N, ZERO, ONE, VL, strideVL1, strideVL2, offsetVL );

		// Copy lower triangular part of B(ilo+1:ihi, ilo:ihi-1) to VL
		if ( irows > 1 ) {
			// Fortran: B(ILO+1, ILO) -> 0-based: (ilo, ilo-1)
			oBsrc = offsetB + ( ilo * strideB1 ) + ( ( ilo - 1 ) * strideB2 );
			oVLdst = offsetVL + ( ilo * strideVL1 ) + ( ( ilo - 1 ) * strideVL2 );
			dlacpy( 'lower', irows - 1, irows - 1, B, strideB1, strideB2, oBsrc, VL, strideVL1, strideVL2, oVLdst );
		}

		// Generate orthogonal matrix Q from the QR factorization
		oVLI = offsetVL + ( ( ilo - 1 ) * strideVL1 ) + ( ( ilo - 1 ) * strideVL2 );
		dorgqr( irows, irows, irows, VL, strideVL1, strideVL2, oVLI, WORK, strideWork, oTAU, WORK, strideWork, oWRK );
	}

	if ( ilvr ) {
		// Set VR to identity
		dlaset( 'all', N, N, ZERO, ONE, VR, strideVR1, strideVR2, offsetVR );
	}

	// Reduce to generalized Hessenberg form
	if ( ilv ) {
		// Map jobvl/jobvr: 'compute-vectors' -> 'update', 'no-vectors' -> 'none'
		compvl = ( ilvl ) ? 'update' : 'none';
		compvr = ( ilvr ) ? 'update' : 'none';
		dgghrd( compvl, compvr, N, ilo - 1, ihi - 1, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR );
	} else {
		// Not computing eigenvectors: work on the submatrix only
		dgghrd( 'none', 'none', irows, 0, irows - 1, A, strideA1, strideA2, oAI, B, strideB1, strideB2, oBI, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR );
	}

	// Perform QZ iteration, computing Schur form
	// Note: dhgeqz takes 0-based ilo/ihi
	if ( ilv ) {
		chtemp = 'schur';
	} else {
		chtemp = 'eigenvalues';
	}
	compvl = ( ilvl ) ? 'update' : 'none';
	compvr = ( ilvr ) ? 'update' : 'none';

	// TAU no longer needed after QR steps; reuse WORK[2N..] (6*N avail) for QZ scratch
	ierr = dhgeqz( chtemp, compvl, compvr, N, ilo - 1, ihi - 1, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, WORK, strideWork, oTAU );
	if ( ierr !== 0 ) {
		if ( ierr > 0 && ierr <= N ) {
			info = ierr;
		} else if ( ierr > N && ierr <= 2 * N ) {
			info = ierr - N;
		} else {
			info = N + 1;
		}
		return cleanup( info, ilascl, ilbscl, anrmto, anrm, bnrmto, bnrm, N, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA );
	}

	// Compute eigenvectors
	if ( ilv ) {
		if ( ilvl ) {
			if ( ilvr ) {
				evside = 'both';
			} else {
				evside = 'left';
			}
		} else {
			evside = 'right';
		}
		// Dtgevc also needs 6*N scratch; reuse WORK[2N..] (TAU no longer needed)
		ierr = dtgevc( evside, 'backtransform', SELECT, 1, 0, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, VL, strideVL1, strideVL2, offsetVL, VR, strideVR1, strideVR2, offsetVR, N, m, WORK, strideWork, oTAU );
		if ( ierr !== 0 ) {
			info = N + 2;
			return cleanup( info, ilascl, ilbscl, anrmto, anrm, bnrmto, bnrm, N, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA );
		}

		// Undo balancing on VL and VR, and normalize eigenvectors
		if ( ilvl ) {
			dggbak( 'permute', 'left', N, ilo - 1, ihi - 1, WORK, strideWork, oLSCALE, WORK, strideWork, oRSCALE, N, VL, strideVL1, strideVL2, offsetVL );
			normalizeEigenvectors( N, ALPHAI, strideALPHAI, offsetALPHAI, VL, strideVL1, strideVL2, offsetVL );
		}
		if ( ilvr ) {
			dggbak( 'permute', 'right', N, ilo - 1, ihi - 1, WORK, strideWork, oLSCALE, WORK, strideWork, oRSCALE, N, VR, strideVR1, strideVR2, offsetVR );
			normalizeEigenvectors( N, ALPHAI, strideALPHAI, offsetALPHAI, VR, strideVR1, strideVR2, offsetVR );
		}
	}

	return cleanup( info, ilascl, ilbscl, anrmto, anrm, bnrmto, bnrm, N, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA );
}

/**
* Undo scaling on eigenvalue output arrays.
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
* @returns {integer} info code
*/
function cleanup( info, ilascl, ilbscl, anrmto, anrm, bnrmto, bnrm, N, ALPHAR, strideALPHAR, offsetALPHAR, ALPHAI, strideALPHAI, offsetALPHAI, BETA, strideBETA, offsetBETA ) {
	if ( ilascl ) {
		dlascl( 'general', 0, 0, anrmto, anrm, N, 1, ALPHAR, strideALPHAR, 1, offsetALPHAR );
		dlascl( 'general', 0, 0, anrmto, anrm, N, 1, ALPHAI, strideALPHAI, 1, offsetALPHAI );
	}
	if ( ilbscl ) {
		dlascl( 'general', 0, 0, bnrmto, bnrm, N, 1, BETA, strideBETA, 1, offsetBETA );
	}
	return info;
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
			// Real eigenvalue: find max |V(jr,jc)|
			for ( jr = 0; jr < N; jr++ ) {
				temp = maxnum( temp, Math.abs( V[ offsetV + ( jr * strideV1 ) + ( jc * strideV2 ) ] ) );
			}
		} else {
			// Complex eigenvalue pair: find max( |V(jr,jc)| + |V(jr,jc+1)| )
			for ( jr = 0; jr < N; jr++ ) {
				temp = maxnum( temp, Math.abs( V[ offsetV + ( jr * strideV1 ) + ( jc * strideV2 ) ] ) + Math.abs( V[ offsetV + ( jr * strideV1 ) + ( ( jc + 1 ) * strideV2 ) ] ) );
			}
		}
		if ( temp < SMLNUM ) {
			continue;
		}
		temp = ONE / temp;
		if ( ALPHAI[ offsetALPHAI + ( jc * strideALPHAI ) ] === ZERO ) {
			// Real eigenvalue: scale column jc
			for ( jr = 0; jr < N; jr++ ) {
				V[ offsetV + ( jr * strideV1 ) + ( jc * strideV2 ) ] *= temp;
			}
		} else {
			// Complex eigenvalue pair: scale columns jc and jc+1
			for ( jr = 0; jr < N; jr++ ) {
				V[ offsetV + ( jr * strideV1 ) + ( jc * strideV2 ) ] *= temp;
				V[ offsetV + ( jr * strideV1 ) + ( ( jc + 1 ) * strideV2 ) ] *= temp;
			}
		}
	}
}


// EXPORTS //

export default dggev;
export { computeOptimalWorkSize };
