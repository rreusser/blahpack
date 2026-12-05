/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zungtr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'`: Upper triangle of A contains elementary reflectors from ZHETRD; `'lower'`: Lower triangle of A contains elementary reflectors from ZHETRD.
* @param {NonNegativeInteger} N - the order of the matrix Q.
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(1,N-1)` (complex elements); for optimum performance it should hold `(N-1)*NB` elements (`NB = 32`, the zungql/zungqr block size), which enables the blocked path; if `null`, a workspace of the optimal size is allocated
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWKOPT, the zungql/zungqr optimum:
		WORK = new Complex128Array( computeOptimalWorkSize( uplo, N ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
