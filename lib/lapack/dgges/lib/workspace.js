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
import Float64Array from '@stdlib/array/float64/lib/index.js';
import Uint8Array from '@stdlib/array/uint8/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dgges` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvsl - `'compute-vectors'` to compute left Schur vectors, `'no-vectors'` to not
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {(Float64Array|null)} WORK - caller-provided workspace of length at least max(8*N, 6*N+16, 1), or null to auto-allocate
* @param {(Uint8Array|null)} BWORK - caller-provided logical workspace of length at least N, or null to auto-allocate
* @returns {{WORK: Float64Array, BWORK: Uint8Array}} the workspace arrays (`WORK`, `BWORK`), each as given or newly allocated
*/
function workspace( jobvsl, N, WORK, BWORK ) {
	if ( WORK === null ) {
		WORK = new Float64Array( computeOptimalWorkSize( jobvsl, N ) );
	}
	if ( BWORK === null ) {
		BWORK = new Uint8Array( max( 1, N ) );
	}
	return {
		'WORK': WORK,
		'BWORK': BWORK
	};
}


// EXPORTS //

export default workspace;
