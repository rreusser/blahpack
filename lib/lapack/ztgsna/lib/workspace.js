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
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `ztgsna` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('eigenvalues'|'eigenvectors'|'both')} job - specifies the operation type
* @param {NonNegativeInteger} N - number of columns
* @param {(Complex128Array|null)} WORK - complex workspace; auto-allocated when `null`
* @param {(Int32Array|null)} IWORK - integer workspace; auto-allocated when `null`
* @returns {{WORK: Complex128Array, IWORK: Int32Array}} the workspace arrays (`WORK`, `IWORK`), each as given or newly allocated
*/
function workspace( job, N, WORK, IWORK ) {
	if ( WORK === null || WORK === void 0 ) {
		// The reference's LWMIN (= its query's result): 2N^2 for job 'eigenvectors'/'both', N for 'eigenvalues', 1 for N = 0.
		WORK = new Complex128Array( computeOptimalWorkSize( job, N ) );
	}
	if ( IWORK === null || IWORK === void 0 ) {
		// IWORK's declared dimension N+2:
		IWORK = new Int32Array( N + 2 );
	}
	return {
		'WORK': WORK,
		'IWORK': IWORK
	};
}


// EXPORTS //

export default workspace;
