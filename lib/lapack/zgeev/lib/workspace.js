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
* Allocates each workspace array `zgeev` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvl - `'no-vectors'`: left eigenvectors of A are not computed; `'compute-vectors'`: left eigenvectors of are computed.
* @param {('no-vectors'|'compute-vectors')} jobvr - `'no-vectors'`: right eigenvectors of A are not computed; `'compute-vectors'`: right eigenvectors of A are computed.
* @param {NonNegativeInteger} N - the order of the matrix A.
* @param {(Complex128Array|null)} WORK - workspace of at least `max(1,2*N)` complex elements, or `null` to allocate the reference's optimum (MAXWRK, with the callees' optima, NB from `ilaenv`: zgehrd `N*NB + 4160`, zunghr `(N-1)*NB`, ztrevc3 `N + 2*N*NB` with eigenvectors, and zhseqr's LWKOPT)
* @param {(Float64Array|null)} RWORK - caller-provided workspace of at least `2 * N` elements
* @returns {{WORK: Complex128Array, RWORK: Float64Array}} the workspace arrays (`WORK`, `RWORK`), each as given or newly allocated
*/
function workspace( jobvl, jobvr, N, WORK, RWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's optimum (MAXWRK), with the JS callees' optima:
		WORK = new Complex128Array( computeOptimalWorkSize( jobvl, jobvr, N ) );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, 2 * N );
		RWORK = new Float64Array( minRwork );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK
	};
}


// EXPORTS //

export default workspace;
