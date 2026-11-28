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

import Float64Array from '@stdlib/array/float64/lib/index.js';
import Int32Array from '@stdlib/array/int32/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `dgerfs` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - the order of the matrix A.
* @param {(Float64Array|null)} work - caller-provided workspace (size >= 3*N), or null to auto-allocate
* @param {(Int32Array|null)} iwork - caller-provided integer workspace (size >= N), or null to auto-allocate
* @returns {{work: Float64Array, iwork: Int32Array}} the workspace arrays (`work`, `iwork`), each as given or newly allocated
*/
function workspace( N, work, iwork ) {
	if ( work === null ) {
		work = new Float64Array( 3 * N );
	}
	if ( iwork === null ) {
		iwork = new Int32Array( N );
	}
	return {
		'work': work,
		'iwork': iwork
	};
}


// EXPORTS //

export default workspace;
