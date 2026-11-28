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

import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dsyev` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {(Float64Array|null)} WORK - workspace (length >= `max( 1, 3*N-1 )`; `(NB+2)*N`, with NB from `ilaenv`, is optimal); if `null`, a workspace of optimal size is allocated
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( computeOptimalWorkSize( uplo, N ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
