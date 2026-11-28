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
* Allocates each workspace array `zlarz` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` applies `H` from the left; `'right'` applies `H` from the right
* @param {integer} M - number of rows of `C`
* @param {NonNegativeInteger} N - number of columns of `C`
* @param {(Complex128Array|null)} WORK - workspace
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, WORK ) {
	const nwork = ( side === 'left' ) ? N : M;
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( nwork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
