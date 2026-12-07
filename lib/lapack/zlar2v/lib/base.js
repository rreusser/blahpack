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

import { reinterpret } from '../../../util.js';
import mixed from '../../../mixed.js';


// MAIN //

/**
* Applies a vector of complex plane rotations with real cosines from both sides to a sequence of 2-by-2 complex Hermitian matrices.
*
* For `i = 0, 1, ..., N-1`:
*
* ```text
*  (       x(i)  z(i) ) :=
*  ( conj(z(i)) y(i) )
*
*    (  c(i) conj(s(i)) ) (       x(i)  z(i) ) ( c(i) -conj(s(i)) )
*    ( -s(i)       c(i) ) ( conj(z(i)) y(i) ) ( s(i)        c(i) )
* ```
*
* The elements of `x` and `y` are assumed to be real.
*
* @private
* @param {NonNegativeInteger} N - number of plane rotations to apply
* @param {Complex128Array} x - first input array (elements assumed real)
* @param {integer} strideX - stride for `x` (in complex elements)
* @param {NonNegativeInteger} offsetX - starting index for `x` (in complex elements)
* @param {Complex128Array} y - second input array (elements assumed real)
* @param {integer} strideY - stride for `y` (in complex elements)
* @param {NonNegativeInteger} offsetY - starting index for `y` (in complex elements)
* @param {Complex128Array} z - third input array (complex)
* @param {integer} strideZ - stride for `z` (in complex elements)
* @param {NonNegativeInteger} offsetZ - starting index for `z` (in complex elements)
* @param {Float64Array} c - array of cosines of the plane rotations (real)
* @param {integer} strideC - stride for `c`
* @param {NonNegativeInteger} offsetC - starting index for `c`
* @param {Complex128Array} s - array of sines of the plane rotations (complex)
* @param {integer} strideS - stride for `s` (in complex elements)
* @param {NonNegativeInteger} offsetS - starting index for `s` (in complex elements)
* @returns {Complex128Array}
*/
function zlar2v( N, x, strideX, offsetX, y, strideY, offsetY, z, strideZ, offsetZ, c, strideC, offsetC, s, strideS, offsetS ) {
	let t4r, t4i, t3r, t3i, t2r, t2i, t1r, t1i, sir, sii, zir, zii, xi, yi, ci;
	let ix, iy, iz, ic, is, t5, t6, i;

	if ( N <= 0 ) {
		return z;
	}

	// Reinterpret complex arrays as Float64Array views
	const xv = reinterpret( x, 0 );
	const yv = ( y === x ) ? xv : reinterpret( y, 0 );
	const zv = reinterpret( z, 0 );
	const sv = reinterpret( s, 0 );

	// Convert complex-element strides/offsets to Float64 strides/offsets
	const sx = strideX * 2;
	const sy = strideY * 2;
	const sz = strideZ * 2;
	const ss = strideS * 2;
	ix = offsetX * 2;
	iy = offsetY * 2;
	iz = offsetZ * 2;
	is = offsetS * 2;
	ic = offsetC;

	for ( i = 0; i < N; i += 1 ) {
		// X and Y elements are assumed real (take real part only)
		xi = xv[ ix ];
		yi = yv[ iy ];

		// Z is complex
		zir = zv[ iz ];
		zii = zv[ iz + 1 ];

		// C is real, S is complex
		ci = c[ ic ];
		sir = sv[ is ];
		sii = sv[ is + 1 ];

		// t1 = s(i) * z(i)  (complex multiply, inlined)
		t1r = (sir * zir) - (sii * zii);
		t1i = (sir * zii) + (sii * zir);

		// t2 = c(i) * z(i)  (real * complex)
		t2r = mixed.rmulRe( ci, zir, zii );
		t2i = mixed.rmulIm( ci, zir, zii );

		// t3 = t2 - conj(s(i)) * x(i)  (complex * real)
		t3r = t2r - mixed.rmulRe( xi, sir, -sii );
		t3i = t2i - mixed.rmulIm( xi, sir, -sii );

		// t4 = conj(t2) + s(i) * y(i)  (complex * real)
		t4r = t2r + mixed.rmulRe( yi, sir, sii );
		t4i = -t2i + mixed.rmulIm( yi, sir, sii );

		// t5 = c(i) * x(i) + real(t1)
		t5 = (ci * xi) + t1r;

		// t6 = c(i) * y(i) - real(t1)
		t6 = (ci * yi) - t1r;

		// x(i) = c(i)*t5 + ( sir*real(t4) + sii*imag(t4) )
		xv[ ix ] = (ci * t5) + ((sir * t4r) + (sii * t4i));
		xv[ ix + 1 ] = 0.0;

		// y(i) = c(i)*t6 - ( sir*real(t3) - sii*imag(t3) )
		yv[ iy ] = (ci * t6) - ((sir * t3r) - (sii * t3i));
		yv[ iy + 1 ] = 0.0;

		// z(i) = c(i)*t3 + conj(s(i)) * (t6 + t1i*i)

		// conj(s) * (t6 + t1i*i) = (sir*t6 + sii*t1i) + (-sii*t6 + sir*t1i)*i
		zv[ iz ] = mixed.rmulRe( ci, t3r, t3i ) + ((sir * t6) + (sii * t1i));
		zv[ iz + 1 ] = mixed.rmulIm( ci, t3r, t3i ) + ((-sii * t6) + (sir * t1i));

		ix += sx;
		iy += sy;
		iz += sz;
		ic += strideC;
		is += ss;
	}
	return z;
}


// EXPORTS //

export default zlar2v;
