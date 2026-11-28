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
import Float64Array from '@stdlib/array/float64/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `dlarzb` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` or `'right'`
* @param {integer} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {NonNegativeInteger} K - order of the block reflector
* @param {(Float64Array|null)} WORK - workspace
* @param {PositiveInteger} LDWORK - leading dimension of `WORK`
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, K, WORK, LDWORK ) {
	// WORK is (N or M)-by-K; LDWORK*max(rows,cols) covers either layout.
	if ( WORK === null ) {
		WORK = new Float64Array( LDWORK * max( 1, max( K, ( side === 'left' ) ? N : M ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
