/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import { maxnum } from '../../../util.js';
import dcopy from '../../../blas/dcopy/lib/base.js';
import dlamch from '../../dlamch/lib/base.js';
import zlange from '../../zlange/lib/base.js';
import zggsvp3, { computeWorkSize as zggsvp3WorkSize, computeOptimalWorkSize as zggsvp3OptimalWorkSize } from '../../zggsvp3/lib/base.js';
import ztgsja from '../../ztgsja/lib/base.js';


// VARIABLES //

const ULP = dlamch( 'precision' );
const UNFL = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const NCYCLE = new Int32Array( 1 );


// FUNCTIONS //

/**
* Returns the minimum WORK length (in complex elements) (from `offsetWork`) that `zggsvd3` needs.
*
* As in the reference, WORK(1:N) holds TAU for `zggsvp3` and WORK(N+1:) is the `zggsvp3` workspace; `ztgsja` (`2*L`, with `L > 0` only when `P > 0`) and the sort (`N`) fit in that.
*
* @private
* @param {string} jobu - `'compute-U'` or `'none'`
* @param {string} jobv - `'compute-V'` or `'none'`
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A and B
* @param {NonNegativeInteger} p - number of rows of B
* @returns {NonNegativeInteger} minimum workspace length
*/
function computeWorkSize( jobu, jobv, M, N, p ) {
	if ( N === 0 ) {
		return 0;
	}
	return N + zggsvp3WorkSize( jobu, jobv, M, p, N );
}


/**
* Returns the optimal complex WORK length for `zggsvd3`: the reference's LWKOPT, `max( 1, 2*N, N + LWKOPT(ZGGSVP3) )`.
*
* @private
* @param {string} jobv - `'compute-V'` or `'none'`
* @param {string} jobq - `'compute-Q'` or `'none'`
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A and B
* @param {NonNegativeInteger} p - number of rows of B
* @returns {NonNegativeInteger} optimal workspace length
*/
function computeOptimalWorkSize( jobv, jobq, M, N, p ) {
	return Math.max( 1, 2 * N, N + zggsvp3OptimalWorkSize( jobv, jobq, M, p, N ) );
}

// MAIN //

/**
* Computes the generalized singular value decomposition (GSVD) of an M-by-N complex matrix A and a P-by-N complex matrix B.
*
* @private
* @param {('compute-U'|'none')} jobu - `'compute-U'` or `'none'`
* @param {('compute-V'|'none')} jobv - `'compute-V'` or `'none'`
* @param {('compute-Q'|'none')} jobq - `'compute-Q'` or `'none'`
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A and B
* @param {NonNegativeInteger} p - number of rows of B
* @param {Int32Array} K - output: K[0] receives first dimension of subblocks
* @param {Int32Array} l - output: l[0] receives second dimension of subblocks
* @param {Complex128Array} A - M-by-N matrix A (overwritten with triangular R)
* @param {integer} strideA1 - stride of first dimension of A (complex elements)
* @param {integer} strideA2 - stride of second dimension of A (complex elements)
* @param {NonNegativeInteger} offsetA - starting index for A (complex elements)
* @param {Complex128Array} B - P-by-N matrix B (overwritten)
* @param {integer} strideB1 - stride of first dimension of B (complex elements)
* @param {integer} strideB2 - stride of second dimension of B (complex elements)
* @param {NonNegativeInteger} offsetB - starting index for B (complex elements)
* @param {Float64Array} ALPHA - output array for alpha values (length N)
* @param {integer} strideALPHA - stride for ALPHA
* @param {NonNegativeInteger} offsetALPHA - starting index for ALPHA
* @param {Float64Array} BETA - output array for beta values (length N)
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - starting index for BETA
* @param {Complex128Array} U - M-by-M unitary matrix U
* @param {integer} strideU1 - stride of first dimension of U (complex elements)
* @param {integer} strideU2 - stride of second dimension of U (complex elements)
* @param {NonNegativeInteger} offsetU - starting index for U (complex elements)
* @param {Complex128Array} V - P-by-P unitary matrix V
* @param {integer} strideV1 - stride of first dimension of V (complex elements)
* @param {integer} strideV2 - stride of second dimension of V (complex elements)
* @param {NonNegativeInteger} offsetV - starting index for V (complex elements)
* @param {Complex128Array} Q - N-by-N unitary matrix Q
* @param {integer} strideQ1 - stride of first dimension of Q (complex elements)
* @param {integer} strideQ2 - stride of second dimension of Q (complex elements)
* @param {NonNegativeInteger} offsetQ - starting index for Q (complex elements)
* @param {Complex128Array} WORK - complex workspace of length at least `N + W` (WORK(1:N) holds TAU and `zggsvp3` gets the rest), where W is `zggsvp3`'s minimum: `max(1, N+1, P if jobv = 'compute-V', M if jobu = 'compute-U' or (P > 0 and N > 1))` when `M + P > 0`, else 1; 0 when `N = 0`; for optimum performance the reference's LWKOPT, `max(2*N, N + LWKOPT(ZGGSVP3))` with `LWKOPT(ZGGSVP3) = max((N+1)*NB, M, min(N,P), P if jobv = 'compute-V', N if jobq = 'compute-Q')` (`NB = 32`), which enables `zgeqp3`'s blocked path
* @param {integer} strideWork - stride for WORK (complex elements)
* @param {NonNegativeInteger} offsetWork - starting index for WORK (complex elements)
* @param {Float64Array} RWORK - real workspace of length at least 2*N
* @param {integer} strideRWork - stride for RWORK
* @param {NonNegativeInteger} offsetRWork - starting index for RWORK
* @param {Int32Array} IWORK - integer array of length at least `N`; on exit, the sorting information, 0-based: for `i = K, ..., min(M,K+L)-1`, swapping `ALPHA[i]` with `ALPHA[IWORK[i]]` sorts the generalized singular values in decreasing order (the reference stores the same positions 1-based)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} info - 0 for success, 1 if Jacobi procedure failed to converge
*/
function zggsvd3( jobu, jobv, jobq, M, N, p, K, l, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHA, strideALPHA, offsetALPHA, BETA, strideBETA, offsetBETA, U, strideU1, strideU2, offsetU, V, strideV1, strideV2, offsetV, Q, strideQ1, strideQ2, offsetQ, WORK, strideWork, offsetWork, RWORK, strideRWork, offsetRWork, IWORK, strideIWork, offsetIWork ) {
	let isub, smax, temp, i, j;

	// WORK is complex. zggsvp3 takes separate TAU (first N elements) and inner WORK (from N onward).
	const oWt = offsetWork;
	const oWi = offsetWork + ( N * strideWork );


	// Compute the Frobenius/one-norm of matrices A and B
	const anorm = zlange( 'one-norm', M, N, A, strideA1, strideA2, offsetA, RWORK, strideRWork, offsetRWork );
	const bnorm = zlange( 'one-norm', p, N, B, strideB1, strideB2, offsetB, RWORK, strideRWork, offsetRWork );

	// Get machine precision and set up threshold for determining the effective numerical rank of A and B.
	const tola = Math.max( M, N ) * maxnum( anorm, UNFL ) * ULP;
	const tolb = Math.max( p, N ) * maxnum( bnorm, UNFL ) * ULP;

	// Preprocessing
	zggsvp3( jobu, jobv, jobq, M, p, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, tola, tolb, K, l, U, strideU1, strideU2, offsetU, V, strideV1, strideV2, offsetV, Q, strideQ1, strideQ2, offsetQ, IWORK, strideIWork, offsetIWork, RWORK, strideRWork, offsetRWork, WORK, strideWork, oWt, WORK, strideWork, oWi );

	const kval = K[ 0 ];
	const lval = l[ 0 ];

	// Compute the GSVD of the two upper "triangular" matrices
	const ncycle = NCYCLE;
	// Reference xGGSVD3 forwards JOBU/JOBV/JOBQ = 'U'/'V'/'Q' to xTGSJA, where they
	// mean "update the matrices xGGSVP3 produced" (xTGSJA's 'update' option):
	const info = ztgsja( ( jobu === 'none' ) ? 'none' : 'update', ( jobv === 'none' ) ? 'none' : 'update', ( jobq === 'none' ) ? 'none' : 'update', M, p, N, kval, lval, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, tola, tolb, ALPHA, strideALPHA, offsetALPHA, BETA, strideBETA, offsetBETA, U, strideU1, strideU2, offsetU, V, strideV1, strideV2, offsetV, Q, strideQ1, strideQ2, offsetQ, WORK, strideWork, offsetWork, ncycle );

	// Sort the singular values and store the pivot indices in IWORK (0-based positions; the reference stores K + ISUB, 1-based). Copy ALPHA to RWORK, then sort ALPHA in RWORK.
	dcopy( N, ALPHA, strideALPHA, offsetALPHA, RWORK, strideRWork, offsetRWork );
	const ibnd = Math.min( lval, M - kval );
	for ( i = 0; i < ibnd; i++ ) {
		// Scan for the largest ALPHA(K+I)
		isub = i;
		smax = RWORK[ offsetRWork + ( ( kval + i ) * strideRWork ) ];
		for ( j = i + 1; j < ibnd; j++ ) {
			temp = RWORK[ offsetRWork + ( ( kval + j ) * strideRWork ) ];
			if ( temp > smax ) {
				isub = j;
				smax = temp;
			}
		}
		if ( isub === i ) {
			IWORK[ offsetIWork + ( ( kval + i ) * strideIWork ) ] = kval + i;
		} else {
			RWORK[ offsetRWork + ( ( kval + isub ) * strideRWork ) ] = RWORK[ offsetRWork + ( ( kval + i ) * strideRWork ) ];
			RWORK[ offsetRWork + ( ( kval + i ) * strideRWork ) ] = smax;
			IWORK[ offsetIWork + ( ( kval + i ) * strideIWork ) ] = kval + isub;
		}
	}

	return info;
}


// EXPORTS //

export default zggsvd3;
export { computeWorkSize, computeOptimalWorkSize };
