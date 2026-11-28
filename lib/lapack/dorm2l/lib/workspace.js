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

import max from '@stdlib/math/base/special/fast/max/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `dorm2l` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'`: apply Q or Q**T from the Left `'right'`: apply Q or Q**T from the Right.
* @param {NonNegativeInteger} M - the number of rows of the matrix C.
* @param {NonNegativeInteger} N - the number of columns of the matrix C.
* @param {(Float64Array|null)} WORK - caller-provided workspace of at least `N` elements
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( max( 1, ( side === 'left' ) ? N : M ) ); // Fortran: WORK(N) if SIDE = 'L', WORK(M) if SIDE = 'R'
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
