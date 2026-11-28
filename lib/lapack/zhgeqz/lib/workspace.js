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
import max from '@stdlib/math/base/special/fast/max/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zhgeqz` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of matrices H, T, Q, Z
* @param {(Complex128Array|null)} WORK - input array
* @param {(Float64Array|null)} RWORK - input array
* @returns {{WORK: Complex128Array, RWORK: Float64Array}} the workspace arrays (`WORK`, `RWORK`), each as given or newly allocated
*/
function workspace( N, WORK, RWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( max( 1, N ) );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, N );
		RWORK = new Float64Array( minRwork );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK
	};
}


// EXPORTS //

export default workspace;
