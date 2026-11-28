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
import ilaenv from '../../ilaenv/lib/base.js';


// MAIN //

/**
* Allocates each workspace array `dsytrd` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether the upper ('upper') or lower ('lower') triangular part of A is stored
* @param {NonNegativeInteger} N - order of the matrix A
* @param {(Float64Array|null)} WORK - workspace (length >= 1; N*NB, with NB from `ilaenv`, enables the full blocked algorithm); if `null`, a workspace of optimal size is allocated
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( uplo, N, WORK ) {
	if ( WORK === null ) {
		WORK = new Float64Array( max( 1, N * ilaenv( 1, 'DSYTRD', uplo.charAt( 0 ).toUpperCase(), N, -1, -1, -1 ) ) ); // optimal size: LWKOPT = N*NB
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
