/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dggsvd3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('compute-V'|'none')} jobv - `'compute-V'`: Orthogonal matrix V is computed; `'none'`: V is not computed.
* @param {('compute-Q'|'none')} jobq - `'compute-Q'`: Orthogonal matrix Q is computed; `'none'`: Q is not computed.
* @param {NonNegativeInteger} M - the number of rows of the matrix A.
* @param {NonNegativeInteger} N - the number of columns of the matrices A and B.
* @param {NonNegativeInteger} p - the number of rows of the matrix B.
* @param {(Float64Array|null)} WORK - workspace of length at least `N + W` (WORK(1:N) holds TAU and `dggsvp3` gets the rest), where W is `dggsvp3`'s minimum: `max(1, 3*N+1, P if jobv = 'compute-V', M if jobu = 'compute-U' or (P > 0 and N > 1))` when `M + P > 0`, else 1; 0 when `N = 0`; for optimum performance the reference's LWKOPT, `max(2*N, N + LWKOPT(DGGSVP3))` with `LWKOPT(DGGSVP3) = max(2*N + (N+1)*NB, M, min(N,P), P if jobv = 'compute-V', N if jobq = 'compute-Q')` (`NB = 32`), which enables `dgeqp3`'s blocked path; if `null`, LWKOPT elements are allocated
* @param {(Int32Array|null)} IWORK - caller-provided workspace of at least `N` elements
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( jobv, jobq, M, N, p, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT, which enables dgeqp3's blocked path in dggsvp3:
		WORK = new Float64Array( computeOptimalWorkSize( jobv, jobq, M, N, p ) );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, N );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
