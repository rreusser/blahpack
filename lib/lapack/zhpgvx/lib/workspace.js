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


// MAIN //

/**
* Allocates each workspace array `zhpgvx` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {(Complex128Array|null)} WORK - complex workspace (length >= 2*N)
* @param {(Float64Array|null)} RWORK - real workspace (length >= 7*N)
* @param {(Int32Array|null)} IWORK - integer workspace (length >= 5*N)
* @returns {{WORK: Complex128Array, RWORK: Float64Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `RWORK`, `IWORK`), each as given or newly allocated
*/
function workspace( N, WORK, RWORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 1, 2 * N );
		WORK = new Complex128Array( minWork );
	}
	if ( RWORK === null || RWORK === void 0 ) {
		const minRwork = Math.max( 1, 7 * N );
		RWORK = new Float64Array( minRwork );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		const minIwork = Math.max( 1, 5 * N );
		IWORK = new Int32Array( minIwork );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
