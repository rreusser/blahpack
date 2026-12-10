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

import dlaev2 from '../../dlaev2/lib/index.js';
import { real, imag, reinterpret, hypot } from '../../../util.js';
import mixed from '../../../mixed.js';

// VARIABLES //

// Scratch, reused across calls: zeroed where it used to be allocated, unless every element is written before it is read
const SN1_OUT = new Float64Array( 1 );


// MAIN //

/**
* Computes the eigendecomposition of a 2-by-2 Hermitian matrix.
*
* The matrix is:
*
* ```text
* [    A     B    ]
* [ conj(B)  C    ]
* ```
*
* where A and C are real (imaginary parts ignored) and B is complex.
*
* On return:
*
* -   `rt1`: eigenvalue of larger absolute value
* -   `rt2`: eigenvalue of smaller absolute value
* -   `cs1`: cosine of the rotation (real)
* -   `sn1r`: real part of the sine of the rotation (complex)
* -   `sn1i`: imaginary part of the sine of the rotation (complex)
*
* @private
* @param {Complex128} a - (1,1) element of the 2-by-2 Hermitian matrix
* @param {Complex128} b - (1,2) element of the 2-by-2 Hermitian matrix
* @param {Complex128} c - (2,2) element of the 2-by-2 Hermitian matrix
* @param {Float64Array} rt1 - output (length-1 array): the eigenvalue of larger absolute value
* @param {Float64Array} rt2 - output (length-1 array): the eigenvalue of smaller absolute value
* @param {Float64Array} cs1 - output (length-1 array): `cs1`
* @param {Complex128Array} sn1 - output (length-1 array): the vector (CS1, SN1) is a unit right eigenvector for RT1
* @param {NonNegativeInteger} offsetSn1 - starting index for `sn1` (in complex elements)
*/
function zlaev2( a, b, c, rt1, rt2, cs1, sn1, offsetSn1 ) {
	const sn1v = reinterpret( sn1, 0 );
	const sn1Out = SN1_OUT;
	sn1Out[ 0 ] = 0.0;
	let wr, wi;

	const br = real( b );
	const bi = imag( b );

	// babs = |B| = sqrt(br^2 + bi^2)
	const babs = hypot( br, bi );

	if ( babs === 0.0 ) {
		// W = 1.0 (real)
		wr = 1.0;
		wi = 0.0;
	} else {
		// W = conj(B) / |B|:
		wr = mixed.rdivRe( br, -bi, babs );
		wi = mixed.rdivIm( br, -bi, babs );
	}

	// Call real dlaev2 with (real(A), |B|, real(C))
	dlaev2( real( a ), babs, real( c ), rt1, rt2, cs1, sn1Out );

	// SN1 = W * T:
	const t = sn1Out[ 0 ];
	const sn1r = mixed.rmulRe( t, wr, wi );
	const sn1i = mixed.rmulIm( t, wr, wi );

	sn1v[ offsetSn1 * 2 ] = sn1r;
	sn1v[ ( offsetSn1 * 2 ) + 1 ] = sn1i;
}


// EXPORTS //

export default zlaev2;
