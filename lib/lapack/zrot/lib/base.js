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

import mixed from '../../../mixed.js';
import { reinterpret } from '../../../util.js';


// MAIN //

/**
* Applies a plane rotation, where the cos (C) is real and the sin (S) is.
* complex, to a pair of complex vectors CX and CY:
*
* `CX(i) =  C*CX(i) + S*CY(i)`
* `CY(i) = -conjg(S)*CX(i) + C*CY(i)`
*
* @private
* @param {NonNegativeInteger} N - number of complex elements
* @param {Complex128Array} x - first input/output array
* @param {integer} strideX - stride for `cx` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `cx` (in complex elements)
* @param {Complex128Array} y - second input/output array
* @param {integer} strideY - stride for `cy` (in complex elements)
* @param {NonNegativeInteger} offsetY - starting index for `cy` (in complex elements)
* @param {number} c - cosine of rotation (real)
* @param {Complex128} s - sine of rotation as an `[re, im]` pair
* @returns {Complex128Array} cx
*/
function zrot( N, x, strideX, offsetX, y, strideY, offsetY, c, s ) {
	let stemp_r, stemp_i, cxr, cxi, cyr, cyi, ix, iy, i;

	if ( N <= 0 ) {
		return y;
	}

	const sr = s[ 0 ];
	const si = s[ 1 ];
	const nsi = -si;

	const cxv = reinterpret( x, 0 );
	const cyv = ( y === x ) ? cxv : reinterpret( y, 0 );

	// Each complex element spans 2 doubles
	const sx = strideX * 2;
	const sy = strideY * 2;
	ix = offsetX * 2;
	iy = offsetY * 2;

	for ( i = 0; i < N; i++ ) {
		cxr = cxv[ ix ];
		cxi = cxv[ ix + 1 ];
		cyr = cyv[ iy ];
		cyi = cyv[ iy + 1 ];

		// STEMP = C*CX( I ) + S*CY( I ); C*CX( I ) is a real times a complex value (lib/mixed.js, ticket 0152).
		stemp_r = mixed.rmulRe( c, cxr, cxi ) + ( (sr * cyr) - (si * cyi) );
		stemp_i = mixed.rmulIm( c, cxr, cxi ) + ( (sr * cyi) + (si * cyr) );

		// CY( I ) = C*CY( I ) - DCONJG( S )*CX( I ), with DCONJG( S ) = ( sr, nsi ).
		cyv[ iy ] = mixed.rmulRe( c, cyr, cyi ) - ( (sr * cxr) - (nsi * cxi) );
		cyv[ iy + 1 ] = mixed.rmulIm( c, cyr, cyi ) - ( (sr * cxi) + (nsi * cxr) );

		cxv[ ix ] = stemp_r;
		cxv[ ix + 1 ] = stemp_i;

		ix += sx;
		iy += sy;
	}
	return y;
}


// EXPORTS //

export default zrot;
