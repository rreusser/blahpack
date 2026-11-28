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

import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zunm22` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - specifies the operation type
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {(Complex128Array|null)} WORK - output array
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The optimal size is M*N, but LWORK must also be at least NW = NQ (reference ZUNM22), which M*N is not when the other dimension is zero (ticket 0074):
		WORK = new Complex128Array( max( max( 1, M*N ), ( side === 'left' ) ? M : N ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
