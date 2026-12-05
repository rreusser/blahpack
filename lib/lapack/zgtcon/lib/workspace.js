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


// MAIN //

/**
* Allocates each workspace array `zgtcon` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - the order of the matrix A.
* @param {(Complex128Array|null)} WORK - caller-provided workspace of at least `2 * N` elements
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, 2 * N );
		WORK = new Complex128Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
