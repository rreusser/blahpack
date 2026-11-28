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


// MAIN //

/**
* Allocates each workspace array `dtprfb` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {Layout} order - storage layout ('row-major' or 'column-major')
* @param {OperationSide} side - specifies the operation type
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {NonNegativeInteger} K - number of superdiagonals
* @param {(Float64Array|null)} WORK - output matrix
* @param {PositiveInteger} LDWORK - leading dimension of `WORK`
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( order, side, M, N, K, WORK, LDWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// Fortran WORK(LDWORK,N) if SIDE = 'L' (K-by-N), WORK(LDWORK,K) if SIDE = 'R' (M-by-K)
		WORK = new Float64Array( max( 1, ( order === 'column-major' ) ? LDWORK * ( ( side === 'left' ) ? N : K ) : ( ( side === 'left' ) ? K : M ) * LDWORK ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
