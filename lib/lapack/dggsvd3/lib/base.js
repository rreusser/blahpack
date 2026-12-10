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
import dlange from '../../dlange/lib/base.js';
import dggsvp3, { computeWorkSize as dggsvp3WorkSize, computeOptimalWorkSize as dggsvp3OptimalWorkSize } from '../../dggsvp3/lib/base.js';
import dtgsja from '../../dtgsja/lib/base.js';


// VARIABLES //

const ULP = dlamch( 'precision' );
const UNFL = dlamch( 'safe-minimum' );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const NCYCLE = new Int32Array( 1 );


// FUNCTIONS //

/**
* Returns the minimum WORK length (from `offsetWork`) that `dggsvd3` needs.
*
* As in the reference, WORK(1:N) holds TAU for `dggsvp3` and WORK(N+1:) is the `dggsvp3` workspace; `dtgsja` (`2*L`, with `L > 0` only when `P > 0`) and the sort (`N`) fit in that.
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
	return N + dggsvp3WorkSize( jobu, jobv, M, p, N );
}


/**
* Returns the optimal WORK length for `dggsvd3`: the reference's LWKOPT, `max( 1, 2*N, N + LWKOPT(DGGSVP3) )`.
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
	return Math.max( 1, 2 * N, N + dggsvp3OptimalWorkSize( jobv, jobq, M, p, N ) );
}

// MAIN //

/**
* Computes the singular value decomposition (SVD).
*
*   Uᵀ·A·Q = D1·(0 R),    Vᵀ·B·Q = D2·(0 R)
*
* where U, V and Q are orthogonal matrices.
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
* @param {Float64Array} A - M-by-N matrix A (overwritten with triangular R)
* @param {integer} strideA1 - stride of first dimension of A
* @param {integer} strideA2 - stride of second dimension of A
* @param {NonNegativeInteger} offsetA - starting index for A
* @param {Float64Array} B - P-by-N matrix B (overwritten)
* @param {integer} strideB1 - stride of first dimension of B
* @param {integer} strideB2 - stride of second dimension of B
* @param {NonNegativeInteger} offsetB - starting index for B
* @param {Float64Array} ALPHA - output array for alpha values (length N)
* @param {integer} strideALPHA - stride for ALPHA
* @param {NonNegativeInteger} offsetALPHA - starting index for ALPHA
* @param {Float64Array} BETA - output array for beta values (length N)
* @param {integer} strideBETA - stride for BETA
* @param {NonNegativeInteger} offsetBETA - starting index for BETA
* @param {Float64Array} U - M-by-M orthogonal matrix U
* @param {integer} strideU1 - stride of first dimension of U
* @param {integer} strideU2 - stride of second dimension of U
* @param {NonNegativeInteger} offsetU - starting index for U
* @param {Float64Array} V - P-by-P orthogonal matrix V
* @param {integer} strideV1 - stride of first dimension of V
* @param {integer} strideV2 - stride of second dimension of V
* @param {NonNegativeInteger} offsetV - starting index for V
* @param {Float64Array} Q - N-by-N orthogonal matrix Q
* @param {integer} strideQ1 - stride of first dimension of Q
* @param {integer} strideQ2 - stride of second dimension of Q
* @param {NonNegativeInteger} offsetQ - starting index for Q
* @param {Float64Array} WORK - workspace of length at least `N + W` (WORK(1:N) holds TAU and `dggsvp3` gets the rest), where W is `dggsvp3`'s minimum: `max(1, 3*N+1, P if jobv = 'compute-V', M if jobu = 'compute-U' or (P > 0 and N > 1))` when `M + P > 0`, else 1; 0 when `N = 0`; for optimum performance the reference's LWKOPT, `max(2*N, N + LWKOPT(DGGSVP3))` with `LWKOPT(DGGSVP3) = max(2*N + (N+1)*NB, M, min(N,P), P if jobv = 'compute-V', N if jobq = 'compute-Q')` (`NB = 32`), which enables `dgeqp3`'s blocked path
* @param {integer} strideWork - stride for WORK
* @param {NonNegativeInteger} offsetWork - starting index for WORK
* @param {Int32Array} IWORK - integer array of length at least `N`; on exit, the sorting information, 0-based: for `i = K, ..., min(M,K+L)-1`, swapping `ALPHA[i]` with `ALPHA[IWORK[i]]` sorts the generalized singular values in decreasing order (the reference stores the same positions 1-based)
* @param {integer} strideIWork - stride for IWORK
* @param {NonNegativeInteger} offsetIWork - starting index for IWORK
* @returns {integer} info - 0 for success, 1 if Jacobi procedure failed to converge
*/
function dggsvd3( jobu, jobv, jobq, M, N, p, K, l, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, ALPHA, strideALPHA, offsetALPHA, BETA, strideBETA, offsetBETA, U, strideU1, strideU2, offsetU, V, strideV1, strideV2, offsetV, Q, strideQ1, strideQ2, offsetQ, WORK, strideWork, offsetWork, IWORK, strideIWork, offsetIWork ) {
	let isub, smax, temp, i, j;

	// Compute the Frobenius norm of matrices A and B
	const anorm = dlange( 'one-norm', M, N, A, strideA1, strideA2, offsetA, WORK, strideWork, offsetWork );
	const bnorm = dlange( 'one-norm', p, N, B, strideB1, strideB2, offsetB, WORK, strideWork, offsetWork );

	// Get machine precision and set up threshold for determining

	// The effective numerical rank of the matrices A and B.
	const tola = Math.max( M, N ) * maxnum( anorm, UNFL ) * ULP;
	const tolb = Math.max( p, N ) * maxnum( bnorm, UNFL ) * ULP;

	// Preprocessing
	dggsvp3( jobu, jobv, jobq, M, p, N, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, tola, tolb, K, l, U, strideU1, strideU2, offsetU, V, strideV1, strideV2, offsetV, Q, strideQ1, strideQ2, offsetQ, IWORK, strideIWork, offsetIWork, WORK, strideWork, offsetWork, WORK, strideWork, offsetWork + ( N * strideWork ) );

	const kval = K[ 0 ];
	const lval = l[ 0 ];

	// Compute the GSVD of two upper "triangular" matrices
	const ncycle = NCYCLE;
	// Reference xGGSVD3 forwards JOBU/JOBV/JOBQ = 'U'/'V'/'Q' to xTGSJA, where they
	// mean "update the matrices xGGSVP3 produced" (xTGSJA's 'update' option):
	const info = dtgsja( ( jobu === 'none' ) ? 'none' : 'update', ( jobv === 'none' ) ? 'none' : 'update', ( jobq === 'none' ) ? 'none' : 'update', M, p, N, kval, lval, A, strideA1, strideA2, offsetA, B, strideB1, strideB2, offsetB, tola, tolb, ALPHA, strideALPHA, offsetALPHA, BETA, strideBETA, offsetBETA, U, strideU1, strideU2, offsetU, V, strideV1, strideV2, offsetV, Q, strideQ1, strideQ2, offsetQ, WORK, strideWork, offsetWork, ncycle);

	// Sort the singular values and store the pivot indices in IWORK (0-based positions; the reference stores K + ISUB, 1-based)

	// Copy ALPHA to WORK, then sort ALPHA in WORK
	dcopy( N, ALPHA, strideALPHA, offsetALPHA, WORK, strideWork, offsetWork );
	const ibnd = Math.min( lval, M - kval );
	for ( i = 0; i < ibnd; i++ ) {
		// Scan for largest ALPHA(K+I)
		isub = i;
		smax = WORK[ offsetWork + ( ( kval + i ) * strideWork ) ];
		for ( j = i + 1; j < ibnd; j++ ) {
			temp = WORK[ offsetWork + ( ( kval + j ) * strideWork ) ];
			if ( temp > smax ) {
				isub = j;
				smax = temp;
			}
		}
		if ( isub !== i ) {
			WORK[ offsetWork + ( ( kval + isub ) * strideWork ) ] = WORK[ offsetWork + ( ( kval + i ) * strideWork ) ];
			WORK[ offsetWork + ( ( kval + i ) * strideWork ) ] = smax;
			IWORK[ offsetIWork + ( ( kval + i ) * strideIWork ) ] = kval + isub;
		} else {
			IWORK[ offsetIWork + ( ( kval + i ) * strideIWork ) ] = kval + i;
		}
	}

	return info;
}


// EXPORTS //

export default dggsvd3;
export { computeWorkSize, computeOptimalWorkSize };
