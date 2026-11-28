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
import min from '@stdlib/math/base/special/fast/min/lib/index.js';


// MAIN //

/**
* Allocates each workspace array `zungtsqr` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {NonNegativeInteger} M - number of rows of `A` (`M >= 0`)
* @param {NonNegativeInteger} N - number of columns of `A` (`0 <= N <= M`)
* @param {integer} nb - column block size used by `zlatsqr` (`nb >= 1`)
* @param {(Complex128Array|null)} WORK - workspace of length at least `max(2, M*N + N*min(nb,N))` complex elements (the reference's minimum, which is also its optimum `LWORKOPT`; its LWORK documentation states `(M+NB)*N`, but its code checks `M*N + N*min(NB,N)`); if `null`, a workspace of that length is allocated
* @returns {{WORK: Complex128Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( M, N, nb, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		const minWork = Math.max( 2, ( M * N ) + ( N * min( nb, N ) ) );
		WORK = new Complex128Array( minWork );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
