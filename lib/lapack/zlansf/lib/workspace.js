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

import Float64Array from '@stdlib/array/float64/lib/index.js';
import max from '@stdlib/math/base/special/fast/max/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zlansf` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {integer} N - order of the matrix
* @param {(Float64Array|null)} WORK - workspace array, length >= N
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, WORK ) {
	// WORK has length N (referenced only for one-/inf-norms).
	if ( WORK === null ) {
		WORK = new Float64Array( max( 1, N ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
