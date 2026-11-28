/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Float64Array from '@stdlib/array/float64/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `dstqrb` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix
* @param {(Float64Array|null)} WORK - workspace array (length >= 2*(N-1))
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, WORK ) {
	const minWork = ( N <= 1 ) ? 0 : ( 2 * ( N - 1 ) );
	if ( WORK === null || WORK === void 0 ) {
		// WORK is documented as nullable: allocate max(1,2*N-2) (ticket 0074).
		WORK = new Float64Array( Math.max( 1, minWork ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
