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
import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import ilaenv from './../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `zgebrd` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of A
* @param {NonNegativeInteger} N - number of columns of A
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(1,M,N)`; `(M+N)*NB` (NB from ilaenv) enables the blocked path; if `null`, that optimum is allocated
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's optimum LWKOPT = ( M+N )*NB enables the blocked path.
		WORK = new Complex128Array( max( 1, ( M + N ) * max( 1, ilaenv( 1, 'ZGEBRD', ' ', M, N, -1, -1 ) ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
