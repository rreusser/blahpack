/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable max-len, max-params, object-curly-newline, object-property-newline */

// MODULES //

import { maxnum, minnum } from '../../../util.js';


// MAIN //

/**
* Computes row and column scalings intended to equilibrate a symmetric positive definite band matrix and reduce its condition number.
*
* ## Notes
*
* -   `S(i) = 1 / sqrt(A(i,i))`. The choice of S puts the condition number of
*     `B = S*A*S` within a factor N of the smallest possible condition number.
*
* @private
* @param {MatrixTriangle} uplo - specifies whether the upper or lower triangle is stored (`upper` or `lower`)
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} kd - number of superdiagonals (if upper) or subdiagonals (if lower)
* @param {Float64Array} AB - input band matrix in band storage
* @param {integer} strideAB1 - stride of the first dimension of `AB`
* @param {integer} strideAB2 - stride of the second dimension of `AB`
* @param {NonNegativeInteger} offsetAB - starting index for `AB`
* @param {Float64Array} s - output scale factors, length N
* @param {integer} strideS - stride for `s`
* @param {NonNegativeInteger} offsetS - starting index for `s`
* @param {Float64Array} scond - output (length-1 array): if INFO = 0, S contains the ratio of the smallest S(i) to the largest S(i)
* @param {Float64Array} amax - output (length-1 array): absolute value of largest matrix element
* @returns {integer} status code (0 = success)
*/
function dpbequ( uplo, N, kd, AB, strideAB1, strideAB2, offsetAB, s, strideS, offsetS, scond, amax ) {
	let smin, amaxLocal, si, j, i;

	// Quick return if possible:
	if ( N === 0 ) {
		scond[ 0 ] = 1.0;
		amax[ 0 ] = 0.0;
		return 0;
	}

	// Determine which row of band storage holds the diagonal:
	if ( uplo === 'upper' ) {
		// Upper band storage: diagonal at row KD (0-based)
		j = kd;
	} else {
		// Lower band storage: diagonal at row 0 (0-based)
		j = 0;
	}

	// Initialize SMIN and AMAX from the first diagonal element:
	si = offsetS;
	s[ si ] = AB[ offsetAB + ( j * strideAB1 ) ];
	smin = s[ si ];
	amaxLocal = s[ si ];

	// Find the minimum and maximum diagonal elements:
	for ( i = 1; i < N; i += 1 ) {
		si = offsetS + ( i * strideS );
		s[ si ] = AB[ offsetAB + ( j * strideAB1 ) + ( i * strideAB2 ) ];
		smin = minnum( smin, s[ si ] );
		amaxLocal = maxnum( amaxLocal, s[ si ] );
	}

	if ( smin <= 0.0 ) {
		// Find the first non-positive diagonal element and return:
		for ( i = 0; i < N; i += 1 ) {
			if ( s[ offsetS + ( i * strideS ) ] <= 0.0 ) {
				scond[ 0 ] = 0.0;
				amax[ 0 ] = amaxLocal;
				return i + 1;
			}
		}
	}

	// Set the scale factors to the reciprocals of the diagonal elements:
	for ( i = 0; i < N; i += 1 ) {
		si = offsetS + ( i * strideS );
		s[ si ] = 1.0 / Math.sqrt( s[ si ] );
	}

	// Compute SCOND = sqrt(min(diag)) / sqrt(max(diag)):
	scond[ 0 ] = Math.sqrt( smin ) / Math.sqrt( amaxLocal );
	amax[ 0 ] = amaxLocal;
	return 0;
}


// EXPORTS //

export default dpbequ;
