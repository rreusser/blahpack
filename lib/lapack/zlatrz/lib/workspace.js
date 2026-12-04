/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zlatrz` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows
* @param {(Complex128Array|null)} work - workspace array (length at least `M`)
* @returns {{work: Complex128Array}} the workspace arrays (`work`), each as given or newly allocated
*/
function workspace( M, work ) {
	if ( work === null || work === void 0 ) {
		const minWork = Math.max( 1, M );
		work = new Complex128Array( minWork );
	}
	return {
		'work': work
	};
}


// EXPORTS //

export default workspace;
