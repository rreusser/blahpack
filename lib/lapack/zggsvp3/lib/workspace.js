/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zggsvp3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('compute-V'|'none')} jobv - specifies the operation type
* @param {('compute-Q'|'none')} jobq - specifies the operation type
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} p - the number of rows of the matrix B.
* @param {NonNegativeInteger} N - number of columns
* @param {(Int32Array|null)} IWORK - integer workspace of length at least N, or `null` to allocate it
* @param {(Float64Array|null)} RWORK - real workspace of length at least 2*N, or `null` to allocate it
* @param {(Complex128Array|null)} WORK - complex workspace of length at least `max(1, N+1, P if jobv = 'compute-V', M if jobu = 'compute-U' or (P > 0 and N > 1))` when `N > 0` and `M + P > 0`, 1 when `M = P = 0`, 0 when `N = 0` (the reference checks only `LWORK >= 1`; `ZGEQP3` rejects less than `N+1`, and the unblocked orthogonal-factor callees write up to M or P for data of full rank); for optimum performance the reference's LWKOPT, `max((N+1)*NB, M, min(N,P), P if jobv = 'compute-V', N if jobq = 'compute-Q')` (`NB = 32`), which enables `zgeqp3`'s blocked path; if `null`, LWKOPT elements are allocated
* @returns {{IWORK: Int32Array, RWORK: Float64Array, WORK: Complex128Array}} the workspace arrays (`IWORK`, `RWORK`, `WORK`), each as given or newly allocated
*/
function workspace( jobv, jobq, M, p, N, IWORK, RWORK, WORK ) {
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, N );
		IWORK = new Int32Array( minIwork );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, 2 * N );
		RWORK = new Float64Array( minRwork );
	}
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT, which enables zgeqp3's blocked path:
		WORK = new Complex128Array( computeOptimalWorkSize( jobv, jobq, M, p, N ) );
	}
	return {
		'IWORK': IWORK,
		'RWORK': RWORK,
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
