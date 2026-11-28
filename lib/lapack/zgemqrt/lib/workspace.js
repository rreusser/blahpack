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
* Allocates each workspace array `zgemqrt` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` to apply Q from the left, `'right'` from the right
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {integer} nb - block size used to build T
* @param {(Complex128Array|null)} WORK - workspace buffer
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, nb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( max( 1, ( ( side === 'left' ) ? N : M ) * nb ) ); // Fortran: N*NB if SIDE = 'L', M*NB if SIDE = 'R'
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
