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
import ilaenv from '../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `zgetri` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of the matrix A
* @param {(Complex128Array|null)} WORK - workspace (length >= max(1,N); N*NB, with NB from `ilaenv`, enables the blocked path); if `null`, a workspace of optimal size is allocated
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( max( 1, N * ilaenv( 1, 'ZGETRI', ' ', N, -1, -1, -1 ) ) ); // optimal size: LWKOPT = N*NB
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
