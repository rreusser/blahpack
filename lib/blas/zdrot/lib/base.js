/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import mixed from '../../../mixed.js';
import { reinterpret } from '../../../util.js';


// MAIN //

/**
* Applies a plane rotation.
*
* `zx(i) = c*zx(i) + s*zy(i)`
* `zy(i) = c*zy(i) - s*zx(i)`
*
* where c and s are real scalars (cosine and sine of a Givens rotation).
*
* @private
* @param {NonNegativeInteger} N - number of complex elements
* @param {Complex128Array} x - first complex input/output vector
* @param {integer} strideX - stride for `zx` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `zx` (in complex elements)
* @param {Complex128Array} y - second complex input/output vector
* @param {integer} strideY - stride for `zy` (in complex elements)
* @param {NonNegativeInteger} offsetY - starting index for `zy` (in complex elements)
* @param {number} c - cosine of rotation (real)
* @param {number} s - sine of rotation (real)
* @returns {Complex128Array} `zx`
*/
function zdrot( N, x, strideX, offsetX, y, strideY, offsetY, c, s ) {
	let xr, xi, yr, yi, ix, iy, i;

	if ( N <= 0 ) {
		return y;
	}

	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	ix = offsetX * 2;
	iy = offsetY * 2;

	// Each complex element spans 2 doubles, so multiply stride by 2
	const sx = strideX * 2;
	const sy = strideY * 2;

	// C*ZX( I ) is a real times a complex value: lib/mixed.js (ticket 0152).
	for ( i = 0; i < N; i++ ) {
		xr = xv[ ix ];
		xi = xv[ ix + 1 ];
		yr = yv[ iy ];
		yi = yv[ iy + 1 ];
		xv[ ix ] = mixed.rmulRe( c, xr, xi ) + mixed.rmulRe( s, yr, yi );
		xv[ ix + 1 ] = mixed.rmulIm( c, xr, xi ) + mixed.rmulIm( s, yr, yi );
		yv[ iy ] = mixed.rmulRe( c, yr, yi ) - mixed.rmulRe( s, xr, xi );
		yv[ iy + 1 ] = mixed.rmulIm( c, yr, yi ) - mixed.rmulIm( s, xr, xi );
		ix += sx;
		iy += sy;
	}
	return y;
}


// EXPORTS //

export default zdrot;
