/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params */

// MODULES //

import Complex128Array from '@stdlib/array/complex128/lib/index.js';
import { reinterpret, hypot } from '../../../util.js';
import { zdotcAssign } from '../../../blas/zdotc/lib/base.js';
import zaxpy from '../../../blas/zaxpy/lib/base.js';
import zlarfg from '../../zlarfg/lib/base.js';
import dlas2 from '../../dlas2/lib/base.js';


// VARIABLES //

// Complex scalar arguments, reused: set before the calls that read them (callees only read `.re` and `.im`)
const C = { 're': 0.0, 'im': 0.0 }; // c

// zdotc/zdotu results: filled by zdot?Assign and read back right after the call
const DOT = new Float64Array( 2 );

const ZERO = 0.0;
const tauArr = new Complex128Array( 1 );
const tauv = reinterpret( tauArr, 0 );

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SSMIN_OUT = new Float64Array( 1 );
const SSMAX = new Float64Array( 1 );


// MAIN //

/**
* Measures the linear dependence of two vectors.
*
* On exit, X and Y are overwritten.
*
* @private
* @param {NonNegativeInteger} N - length of the vectors
* @param {Complex128Array} x - first complex vector (overwritten)
* @param {integer} strideX - stride for x (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for x (in complex elements)
* @param {Complex128Array} y - second complex vector (overwritten)
* @param {integer} strideY - stride for y (in complex elements)
* @param {NonNegativeInteger} offsetY - starting index for y (in complex elements)
* @param {Float64Array} ssmin - output: `ssmin[0]` receives the smallest singular value
* @returns {Complex128Array} `y`
*/
function zlapll( N, x, strideX, offsetX, y, strideY, offsetY, ssmin ) {
	const ssminOut = SSMIN_OUT;
	const ssmax = SSMAX;

	// Quick return if possible
	if ( N <= 1 ) {
		ssmin[ 0 ] = ZERO;
		return y;
	}

	const xv = reinterpret( x, 0 );
	const yv = reinterpret( y, 0 );
	const sy = strideY * 2;
	const ix = offsetX * 2;
	const iy = offsetY * 2;

	// Compute the QR factorization of the N-by-2 matrix ( X Y )

	// First Householder: CALL ZLARFG( N, X(1), X(1+INCX), INCX, TAU )
	zlarfg( N, x, offsetX, x, strideX, offsetX + strideX, tauArr, 0 );

	// A11 = X(1)
	const a11R = xv[ ix ];
	const a11I = xv[ ix + 1 ];

	// X(1) = CONE = (1, 0)
	xv[ ix ] = 1.0;
	xv[ ix + 1 ] = 0.0;

	// C = -DCONJG(TAU) * ZDOTC(N, X, INCX, Y, INCY)
	zdotcAssign( N, x, strideX, offsetX, y, strideY, offsetY, DOT, 0 );
	const dotR = DOT[ 0 ];
	const dotI = DOT[ 1 ];

	// -conj(tau) * dot: conj(tau) = (tauR, -tauI), negate: (-tauR, tauI)

	// c = (-tauR, tauI) * (dotR, dotI)

	// c_real = (-tauR)*dotR - tauI*dotI

	// c_imag = (-tauR)*dotI + tauI*dotR
	const cR = (( -tauv[ 0 ] ) * dotR) - (tauv[ 1 ] * dotI);
	const cI = (( -tauv[ 0 ] ) * dotI) + (tauv[ 1 ] * dotR);

	C.re = cR;
	C.im = cI;
	zaxpy( N, C, x, strideX, offsetX, y, strideY, offsetY );

	// Second Householder: CALL ZLARFG( N-1, Y(1+INCY), Y(1+2*INCY), INCY, TAU )
	zlarfg( N - 1, y, offsetY + strideY, y, strideY, offsetY + ( 2 * strideY ), tauArr, 0 );

	// A12 = Y(1)
	const a12R = yv[ iy ];
	const a12I = yv[ iy + 1 ];

	// A22 = Y(1+INCY)
	const a22R = yv[ iy + sy ];
	const a22I = yv[ iy + sy + 1 ];

	// Compute the SVD of 2-by-2 upper triangular matrix

	// CALL DLAS2( ABS(A11), ABS(A12), ABS(A22), SSMIN, SSMAX )
	const absA11 = hypot( a11R, a11I );
	const absA12 = hypot( a12R, a12I );
	const absA22 = hypot( a22R, a22I );
	dlas2( absA11, absA12, absA22, ssminOut, ssmax );
	ssmin[ 0 ] = ssminOut[ 0 ];
	return y;
}


// EXPORTS //

export default zlapll;
