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
import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import Uint8Array from '@stdlib/array/uint8/lib/index.js';
import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `zgges` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('no-vectors'|'compute-vectors')} jobvsl - `'compute-vectors'` or `'no-vectors'`
* @param {NonNegativeInteger} N - order of matrices A and B
* @param {(Complex128Array|null)} WORK - caller-provided complex workspace of length at least max(1,2*N), or null to auto-allocate
* @param {(Float64Array|null)} RWORK - caller-provided real workspace of length at least 8*N, or null to auto-allocate
* @param {(Uint8Array|null)} BWORK - caller-provided logical workspace of length at least N, or null to auto-allocate
* @returns {{WORK: Complex128Array, RWORK: Float64Array, BWORK: Uint8Array}} the workspace arrays (`WORK`, `RWORK`, `BWORK`), each as given or newly allocated
*/
function workspace( jobvsl, N, WORK, RWORK, BWORK ) {
	if ( WORK === null ) {
		WORK = new Complex128Array( computeOptimalWorkSize( jobvsl, N ) );
	}
	if ( RWORK === null ) {
		RWORK = new Float64Array( max( 1, 8 * N ) );
	}
	if ( BWORK === null ) {
		BWORK = new Uint8Array( max( 1, N ) );
	}
	return {
		'WORK': WORK,
		'RWORK': RWORK,
		'BWORK': BWORK
	};
}


// EXPORTS //

export default workspace;
