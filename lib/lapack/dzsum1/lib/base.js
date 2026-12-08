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

import { reinterpret, hypot } from '../../../util.js';


// MAIN //

/**
* Takes the sum of the absolute values of a complex vector and returns a
* double precision result.
*
* Based on DZASUM from Level 1 BLAS. The change is to use the 'genuine'
* absolute value (`hypot`, which matches gfortran's `ABS`) rather than dcabs1.
*
* @private
* @param {NonNegativeInteger} N - number of complex elements
* @param {Complex128Array} x - complex input vector
* @param {integer} strideX - stride for `CX` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `CX` (in complex elements)
* @returns {number} sum of absolute values
*/
function dzsum1( N, x, strideX, offsetX ) {
	let stemp, ix, i;

	stemp = 0.0;
	if ( N <= 0 ) {
		return 0.0;
	}

	const xv = reinterpret( x, 0 );
	ix = offsetX * 2;
	const sx = strideX * 2;

	for ( i = 0; i < N; i++ ) {
		stemp += hypot( xv[ ix ], xv[ ix + 1 ] );
		ix += sx;
	}
	return stemp;
}


// EXPORTS //

export default dzsum1;
