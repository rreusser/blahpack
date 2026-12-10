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

import { reinterpret } from '../../../util.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';


// VARIABLES //

// The parts `zdotu` reads back from `zdotuAssign` before returning them as a Complex128
const PARTS = new Float64Array( 2 );


// MAIN //

/**
* Computes the unconjugated dot product of two complex vectors.
*
* Writes the real and imaginary parts to `out` instead of returning a `Complex128`, so a caller allocates nothing per call.
* `ZDOTU = X^T * Y = sum_i x_i * y_i`
*
* @private
* @param {NonNegativeInteger} N - number of complex elements
* @param {Complex128Array} x - first complex input vector
* @param {integer} strideX - stride for `x` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `x` (in complex elements)
* @param {Complex128Array} y - second complex input vector
* @param {integer} strideY - stride for `y` (in complex elements)
* @param {NonNegativeInteger} offsetY - starting index for `y` (in complex elements)
* @param {Float64Array} out - output array receiving the real and imaginary parts
* @param {NonNegativeInteger} offsetOut - index in `out` of the real part (the imaginary part follows)
* @returns {Float64Array} `out`
*/
function zdotuAssign( N, x, strideX, offsetX, y, strideY, offsetY, out, offsetOut ) {
	let tempR, tempI, xr, xi, yr, yi, ix, iy, i;

	tempR = 0.0;
	tempI = 0.0;

	if ( N <= 0 ) {
		out[ offsetOut ] = 0.0;
		out[ offsetOut + 1 ] = 0.0;
		return out;
	}

	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );

	ix = offsetX * 2;
	iy = offsetY * 2;
	const sx = strideX * 2;
	const sy = strideY * 2;

	for ( i = 0; i < N; i++ ) {
		xr = xv[ ix ];
		xi = xv[ ix + 1 ];
		yr = yv[ iy ];
		yi = yv[ iy + 1 ];

		// x * y = (xr + xi*i) * (yr + yi*i)

		//       = (xr*yr - xi*yi) + (xr*yi + xi*yr)*i
		tempR += (xr * yr) - (xi * yi);
		tempI += (xr * yi) + (xi * yr);
		ix += sx;
		iy += sy;
	}

	out[ offsetOut ] = tempR;
	out[ offsetOut + 1 ] = tempI;
	return out;
}


/**
* Computes the unconjugated dot product of two complex vectors.
* `ZDOTU = X^T * Y = sum_i x_i * y_i`
*
* @private
* @param {NonNegativeInteger} N - number of complex elements
* @param {Complex128Array} x - first complex input vector
* @param {integer} strideX - stride for `x` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `x` (in complex elements)
* @param {Complex128Array} y - second complex input vector
* @param {integer} strideY - stride for `y` (in complex elements)
* @param {NonNegativeInteger} offsetY - starting index for `y` (in complex elements)
* @returns {Complex128} unconjugated dot product
*/
function zdotu( N, x, strideX, offsetX, y, strideY, offsetY ) {
	zdotuAssign( N, x, strideX, offsetX, y, strideY, offsetY, PARTS, 0 );
	return new Complex128( PARTS[ 0 ], PARTS[ 1 ] );
}


// EXPORTS //

export default zdotu;
export { zdotuAssign };
