/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, camelcase */

// MAIN //

/**
* Allocates each workspace array `dorgtsqr_row` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - number of columns
* @param {integer} nb - the column block size used by DLATSQR to return arrays A and T.
* @param {(Float64Array|null)} WORK - output array
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, nb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const nblocal = ( nb < N ) ? nb : N;
		const minWork = Math.max( 1, nblocal * Math.max( nblocal, N - nblocal ) );
		WORK = new Float64Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
