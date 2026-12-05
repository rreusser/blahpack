/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zheev` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` 0 `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {(Complex128Array|null)} WORK - workspace (length >= `max( 1, 2*N-1 )`, the reference's minimum; `(NB+1)*N`, with NB from `ilaenv`, is optimal); if `null`, a workspace of optimal size is allocated
* @param {(Float64Array|null)} RWORK - real workspace (length >= `max( 1, 3*N-2 )`, the reference's declared extent); if `null`, one of that length is allocated
* @returns {{WORK: Complex128Array, RWORK: Float64Array}} the workspace arrays (`WORK`, `RWORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK, RWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Complex128Array( computeOptimalWorkSize( uplo, N ) );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, Math.max( 1, 3 * N - 2) );
		RWORK = new Float64Array( minRwork );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK
	};
}


// EXPORTS //

export default workspace;
