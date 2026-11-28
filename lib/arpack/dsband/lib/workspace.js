/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from ARPACK (arpack-ng 3.9.1), Copyright (c) 1996-2008 Rice
* University. Developed by D.C. Sorensen, R.B. Lehoucq, C. Yang, and
* K. Maschhoff, under the BSD-3-Clause license. See LICENSE.txt in the
* repository root for the full license text and upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import max from '@stdlib/math/base/special/fast/max/lib/index.js';
import Float64Array from '@stdlib/array/float64/lib/index.js';
import Int32Array from '@stdlib/array/int32/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `dsband` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {integer} N - order of the problem
* @param {integer} ncv - number of Lanczos vectors
* @param {(Float64Array|null)} workd - reverse-communication workspace (length >= 3*N)
* @param {(Float64Array|null)} workl - private workspace (length >= ncv^2 + 8*ncv)
* @param {(Int32Array|null)} iwork - integer pivot workspace (length >= N)
* @returns {{workd: Float64Array, workl: Float64Array, iwork: Int32Array}} the workspace arrays (`workd`, `workl`, `iwork`), each as given or newly allocated
*/
function workspace( N, ncv, workd, workl, iwork ) {
	if ( workd === null ) {
		workd = new Float64Array( 3 * N );
	}
	if ( workl === null ) {
		workl = new Float64Array( ( ncv * ncv ) + ( 8 * ncv ) );
	}
	if ( iwork === null ) {
		iwork = new Int32Array( max( 1, N ) );
	}
	return {
		'workd': workd,
		'workl': workl,
		'iwork': iwork
	};
}


// EXPORTS //

export default workspace;
