/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dgees` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvs - `'no-vectors'`: Schur vectors are not computed; `'compute-vectors'`: Schur vectors are computed.
* @param {NonNegativeInteger} N - the order of the matrix A.
* @param {(Float64Array|null)} WORK - workspace of at least `max(1,3*N)` elements, or `null` to allocate the reference's optimum (MAXWRK, with the callees' optima, NB from `ilaenv`: dgehrd `N*NB + 4160`, dorghr `(N-1)*NB` with Schur vectors, and dhseqr's LWKOPT)
* @param {(Uint8Array|null)} BWORK - caller-provided workspace of at least `N` elements
* @returns {{WORK: Float64Array, BWORK: Uint8Array}} the workspace arrays (`WORK`, `BWORK`), each as given or newly allocated
*/
function workspace( jobvs, N, WORK, BWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's optimum (MAXWRK), with the JS callees' optima:
		WORK = new Float64Array( computeOptimalWorkSize( jobvs, N ) );
	}
	if ( BWORK === null || BWORK === void 0 ) {
		const minBwork = Math.max( 1, 3 * N);
		BWORK = new Uint8Array( minBwork );
	}
	return {
		'WORK': WORK,
		'BWORK': BWORK
	};
}


// EXPORTS //

export default workspace;
