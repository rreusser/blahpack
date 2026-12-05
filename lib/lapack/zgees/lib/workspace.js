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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zgees` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvs - `'no-vectors'`: Schur vectors are not computed; `'compute-vectors'`: Schur vectors are computed.
* @param {NonNegativeInteger} N - the order of the matrix A.
* @param {(Complex128Array|null)} WORK - workspace of at least `max(1,2*N)` complex elements, or `null` to allocate the reference's optimum (MAXWRK, with the callees' optima, NB from `ilaenv`: zgehrd `N*NB + 4160`, zunghr `(N-1)*NB` with Schur vectors, and zhseqr's LWKOPT)
* @param {(Float64Array|null)} RWORK - caller-provided workspace of at least `N` elements
* @param {(Uint8Array|null)} BWORK - caller-provided workspace of at least `N` elements
* @returns {{WORK: Complex128Array, RWORK: Float64Array, BWORK: Uint8Array}} the workspace arrays (`WORK`, `RWORK`, `BWORK`), each as given or newly allocated
*/
function workspace( jobvs, N, WORK, RWORK, BWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's optimum (MAXWRK), with the JS callees' optima:
		WORK = new Complex128Array( computeOptimalWorkSize( jobvs, N ) );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, N );
		RWORK = new Float64Array( minRwork );
	}
	if ( BWORK === null || BWORK === void 0 ) {
		const minBwork = Math.max( 1, 2 * N);
		BWORK = new Uint8Array( minBwork );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK,
		'BWORK': BWORK
	};
}


// EXPORTS //

export default workspace;
