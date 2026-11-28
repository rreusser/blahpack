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
import max from '@stdlib/math/base/special/fast/max/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `dlarrd` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {(Float64Array|null)} WORK - workspace, length >= 4*N; if `null`, allocated internally
* @param {(Int32Array|null)} IWORK - integer workspace, length >= 3*N; if `null`, allocated internally
* @returns {{WORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( N, WORK, IWORK ) {
	if ( WORK === null ) {
		WORK = new Float64Array( max( 1, 4 * N ) );
	}
	if ( IWORK === null ) {
		IWORK = new Int32Array( max( 1, 3 * N ) );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
