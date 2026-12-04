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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zggsvd3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('compute-V'|'none')} jobv - `'compute-V'` or `'none'`
* @param {('compute-Q'|'none')} jobq - `'compute-Q'` or `'none'`
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A and B
* @param {NonNegativeInteger} p - number of rows of B
* @param {(Complex128Array|null)} WORK - complex workspace of length at least `N + W` (WORK(1:N) holds TAU and `zggsvp3` gets the rest), where W is `zggsvp3`'s minimum: `max(1, N+1, P if jobv = 'compute-V', M if jobu = 'compute-U' or (P > 0 and N > 1))` when `M + P > 0`, else 1; 0 when `N = 0`; for optimum performance the reference's LWKOPT, `max(2*N, N + LWKOPT(ZGGSVP3))` with `LWKOPT(ZGGSVP3) = max((N+1)*NB, M, min(N,P), P if jobv = 'compute-V', N if jobq = 'compute-Q')` (`NB = 32`), which enables `zgeqp3`'s blocked path; if `null`, LWKOPT elements are allocated
* @param {(Float64Array|null)} RWORK - real workspace (length at least 2*N)
* @param {(Int32Array|null)} IWORK - integer workspace (length N)
* @returns {{WORK: Complex128Array, RWORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `RWORK`, `IWORK`), each as given or newly allocated
*/
function workspace( jobv, jobq, M, N, p, WORK, RWORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT, which enables zgeqp3's blocked path in zggsvp3:
		WORK = new Complex128Array( computeOptimalWorkSize( jobv, jobq, M, N, p ) );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, 2 * N );
		RWORK = new Float64Array( minRwork );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, N );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
