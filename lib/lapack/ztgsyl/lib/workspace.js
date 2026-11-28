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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `ztgsyl` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - the order of the matrices A and D, and the row dimension of the matrices C, F, R and L.
* @param {NonNegativeInteger} N - the order of the matrices B and E, and the column dimension of the matrices C, F, R and L.
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(1, 2*M*N)` when `trans = 'no-transpose'` and `ijob` is 1 or 2, otherwise 1; allocated (`max(1, 2*M*N)`) when `null`
* @param {(Int32Array|null)} IWORK - workspace of length at least `M+N+2`; allocated when `null`
* @returns {{WORK: Complex128Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( M, N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, 2 * M * N);
		WORK = new Complex128Array( minWork );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, M + N + 2 );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
