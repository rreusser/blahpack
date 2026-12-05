/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import { computeOptimalWorkSize } from './base.js';


// MAIN //

/**
* Allocates each workspace array `dtrevc3` was given as `null`, at the size its layout wrapper uses.
*
* @private
* @param {('left'|'right'|'both')} side - `'right'`: compute right eigenvectors only; `'left'`: compute left eigenvectors only; `'both'`: compute both right and left eigenvectors.
* @param {('all'|'backtransform'|'selected')} howmny - `'all'`: compute all right and/or left eigenvectors; `'backtransform'`: compute all right and/or left eigenvectors, backtransformed by the matrices in VR and/or VL; `'selected'`: compute selected right and/or left eigenvectors, as indicated by the logical array SELECT.
* @param {NonNegativeInteger} N - the order of the matrix T.
* @param {(Float64Array|null)} WORK - caller-provided workspace of at least `max( 1, 3 * N )` elements; when back-transforming, at least `N + 2*N*8` enables the blocked back-transformation; `null` allocates the optimal size `max( 1, N + 2*N*NB )`, with NB from `ilaenv`
* @returns {{WORK: Float64Array}} the workspace arrays (`WORK`), each as given or newly allocated
*/
function workspace( side, howmny, N, WORK ) {
	if ( WORK === null || WORK === void 0 ) {
		WORK = new Float64Array( computeOptimalWorkSize( side, howmny, N ) );
	}
	return {
		'WORK': WORK
	};
}


// EXPORTS //

export default workspace;
