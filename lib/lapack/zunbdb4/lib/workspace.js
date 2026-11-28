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
* Allocates each workspace array `zunbdb4` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - total number of rows
* @param {integer} P - number of rows in `X11`
* @param {NonNegativeInteger} Q - number of columns
* @param {(Complex128Array|null)} WORK - workspace (length at least `max(P, M-P, Q+1)` complex elements, the reference minimum and optimum `LWORK`)
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, P, Q, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// Reference LWORKMIN = max( ILARF+LLARF-1, IORBDB5+LORBDB5-1 ) with ILARF = IORBDB5 = 2 (ticket 0074):
		WORK = new Complex128Array( max( max( Q - 1, P - 1 ), max( M - P - 1, Q ) ) + 1 );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
