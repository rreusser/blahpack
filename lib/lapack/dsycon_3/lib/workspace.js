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

import Float64Array from '@stdlib/array/float64/lib/index.js';
import Int32Array from '@stdlib/array/int32/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `dsycon3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix `A`
* @param {(Float64Array|null)} WORK - workspace array of length at least `2*N`
* @param {(Int32Array|null)} IWORK - workspace array of length at least `N`
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( 2 * N );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		IWORK = new Int32Array( N );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
