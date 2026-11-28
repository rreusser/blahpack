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

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import max from '@stdlib/math/base/special/fast/max/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zlarfx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of C
* @param {NonNegativeInteger} N - number of columns of C
* @param {(Complex128Array|null)} WORK - caller-owned workspace, referenced only by the general-order path (H order > 10); length N if side=`'left'`, length M if side=`'right'`. If `null`, a workspace is allocated internally.
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// Single sanctioned allocation site (base/strided never allocate). The
		// general-order path needs length N (side='left') or M (side='right');
		// max(1,M,N) is a safe upper bound covering both.
		WORK = new Complex128Array( max( 1, max( M, N ) ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
