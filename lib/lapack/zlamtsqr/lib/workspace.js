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
* Allocates each workspace array `zlamtsqr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {OperationSide} side - `'left'` to apply Q from the left, `'right'` from the right
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {integer} nb - inner block size used by the compact-WY representation
* @param {(Complex128Array|null)} WORK - workspace buffer (length `>= max(1, N)*nb` when `side='left'`, `>= max(1, M)*nb` when `side='right'`, in complex elements); `null` requests internal allocation
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, M, N, nb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( ( side === 'left' ) ? max( 1, N ) * nb : max( 1, M ) * nb );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
