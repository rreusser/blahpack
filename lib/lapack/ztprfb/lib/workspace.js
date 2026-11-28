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
* Allocates each workspace array `ztprfb` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - specifies the operation type
* @param {NonNegativeInteger} M - number of rows
* @param {NonNegativeInteger} N - number of columns
* @param {NonNegativeInteger} K - number of superdiagonals
* @param {(Complex128Array|null)} WORK - output matrix
* @param {PositiveInteger} LDWORK - leading dimension of `WORK`
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, K, WORK, LDWORK ) {
	// WORK is K-by-N (left) or M-by-K (right); LDWORK*max(rows,cols) covers either layout.
	if ( WORK === null ) {
		WORK = new Complex128Array( LDWORK * max( 1, max( K, ( side === 'left' ) ? N : M ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
