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
* Allocates each workspace array `ztpmqrt` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` to apply Q from the left, `'right'` from the right
* @param {NonNegativeInteger} M - number of rows of B
* @param {NonNegativeInteger} N - number of columns of B
* @param {integer} nb - block size used to construct T
* @param {(Complex128Array|null)} WORK - workspace buffer (`>= N*nb` if `side='left'` or `M*nb` if `side='right'`, in complex elements)
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, nb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( ( side === 'left' ) ? N*nb : M*nb );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
