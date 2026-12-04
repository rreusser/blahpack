/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, camelcase */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zungtsqr_row` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} N - number of columns of `A` (`M >= N >= 0`)
* @param {integer} nb - column block size used by `zlatsqr` (`nb >= 1`)
* @param {(Complex128Array|null)} WORK - workspace
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( N, nb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const nblocal = Math.min( nb, N );
		const minWork = Math.max( 1, nblocal * Math.max( nblocal, N - nblocal ) );
		WORK = new Complex128Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
