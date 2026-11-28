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
* Allocates each workspace array `dgesvx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - the number of linear equations, i.e., the order of the matrix A.
* @param {(Float64Array|null)} [WORK=null] - workspace array (length >= max(1, 4*N)); auto-allocated if null
* @param {(Int32Array|null)} [IWORK=null] - integer workspace array (length >= N); auto-allocated if null
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( Math.max( 1, 4 * N ) );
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
