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
import ilaenv from './../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `zhetri3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - specifies the operation type
* @param {NonNegativeInteger} N - number of columns
* @param {(Complex128Array|null)} WORK - output array
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	let nb;

	if ( WORK === null || WORK === void 0 ) {
		nb = Math.max( 1, ilaenv( 1, 'ZHETRI_3', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 ) );
		WORK = new Complex128Array( ( N+nb+1 ) * ( nb+3 ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
