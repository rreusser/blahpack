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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zunmr2` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'`: apply Q or Q**H from the Left `'right'`: apply Q or Q**H from the Right.
* @param {NonNegativeInteger} M - the number of rows of the matrix C.
* @param {NonNegativeInteger} N - the number of columns of the matrix C.
* @param {(Complex128Array|null)} WORK - caller-provided workspace of at least `N` elements
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( ( side === 'left' ) ? N : M );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
