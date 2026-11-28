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


// MAIN //

/**
* Allocates each workspace array `zunbdb1` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - total number of rows
* @param {NonNegativeInteger} Q - number of columns
* @param {(Complex128Array|null)} WORK - workspace (length at least `max(P, M-P, Q)` complex elements, the reference minimum and optimum `LWORK`)
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, Q, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = M - Q;
		WORK = new Complex128Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
