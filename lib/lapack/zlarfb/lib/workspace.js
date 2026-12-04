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
* Allocates each workspace array `zlarfb` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {NonNegativeInteger} M - rows of C
* @param {NonNegativeInteger} N - columns of C
* @param {NonNegativeInteger} K - number of elementary reflectors
* @param {(Complex128Array|null)} WORK - input matrix
* @param {PositiveInteger} LDWORK - leading dimension of `WORK`
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, K, WORK, LDWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, LDWORK * Math.max( K, ( side === 'left' ) ? N : M ) ); // LDWORK-by-K (column-major) or (N or M)-by-LDWORK (row-major)
		WORK = new Complex128Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
