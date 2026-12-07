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

import mixed from '../../../mixed.js';
import { reinterpret } from '../../../util.js';
import dlamch from '../../dlamch/lib/base.js';


// VARIABLES //

const THRESH = 0.1;
const SMALL = dlamch( 'safe-minimum' ) / dlamch( 'precision' );
const LARGE = 1.0 / SMALL;


// MAIN //

/**
* Equilibrates a complex Hermitian band matrix using the scaling factors in the vector S.
*
* This sets `AB(i,j) = S(i) * AB(i,j) * S(j)` when the matrix is poorly scaled.
* Diagonal elements are made real (imaginary parts zeroed) since a Hermitian matrix has real diagonal.
*
* Returns the equilibration type:
*
* -   `'none'` - no equilibration was needed
* -   `'yes'` - equilibration was done
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {NonNegativeInteger} kd - number of super-diagonals (upper) or sub-diagonals (lower)
* @param {Complex128Array} AB - input/output band matrix, dimension (LDAB, N)
* @param {integer} strideAB1 - stride of the first dimension of `AB` (complex elements)
* @param {integer} strideAB2 - stride of the second dimension of `AB` (complex elements)
* @param {NonNegativeInteger} offsetAB - starting index for `AB` (complex elements)
* @param {Float64Array} S - scaling factors, length N
* @param {integer} strideS - stride for `S`
* @param {NonNegativeInteger} offsetS - index offset for `S`
* @param {number} scond - ratio of smallest to largest scaling factor
* @param {number} amax - absolute value of largest matrix element
* @param {Array<string>} equed - specifies whether or not equilibration was done. `'none'`: No equilibration. `'yes'`: Equilibration was done, i.e., A has been replaced by diag(S) * A * diag(S).
* @returns {Complex128Array} `AB`
*/
function zlaqhb( uplo, N, kd, AB, strideAB1, strideAB2, offsetAB, S, strideS, offsetS, scond, amax, equed ) {
	let cj, sf, zr, zi, ia, i, j;

	// Quick return if possible:
	if ( N <= 0 ) {
		equed[ 0 ] = 'none';
		return AB;
	}

	// Check whether equilibration is needed:
	if ( scond >= THRESH && amax >= SMALL && amax <= LARGE ) {
		equed[ 0 ] = 'none';
		return AB;
	}

	// Get Float64 view and compute double-based strides:
	const ABv = reinterpret( AB, 0 );
	const sa1 = strideAB1 * 2;
	const sa2 = strideAB2 * 2;
	const oAB = offsetAB * 2;

	// Equilibrate the matrix:
	if ( uplo === 'upper' ) {
		// Upper triangle of A is stored in band format.
		// AB(KD+1+i-j, j) = A(i,j) for max(1, j-KD) <= i <= j (1-based)
		// With 0-based: AB[oAB + (kd+i-j)*sa1 + j*sa2]
		for ( j = 0; j < N; j++ ) {
			cj = S[ offsetS + ( j * strideS ) ];

			// Off-diagonal entries: i from max(0, j-kd) to j-1
			for ( i = max( 0, j - kd ); i < j; i++ ) {
				ia = oAB + ( ( kd + i - j ) * sa1 ) + ( j * sa2 );
				sf = cj * S[ offsetS + ( i * strideS ) ];
				zr = ABv[ ia ];
				zi = ABv[ ia + 1 ];
				ABv[ ia ] = mixed.rmulRe( sf, zr, zi );
				ABv[ ia + 1 ] = mixed.rmulIm( sf, zr, zi );
			}

			// Diagonal entry: take real part only, then scale by cj*cj
			ia = oAB + ( kd * sa1 ) + ( j * sa2 );
			ABv[ ia ] *= cj * cj; // real part: cj^2 * DBLE(AB)
			ABv[ ia + 1 ] = 0.0; // imag part zeroed (Hermitian diagonal is real)
		}
	} else {
		// Lower triangle of A is stored in band format.
		// AB(1+i-j, j) = A(i,j) for j <= i <= min(N, j+KD) (1-based)
		// With 0-based: AB[oAB + (i-j)*sa1 + j*sa2]
		for ( j = 0; j < N; j++ ) {
			cj = S[ offsetS + ( j * strideS ) ];

			// Diagonal entry: take real part only, then scale by cj*cj
			ia = oAB + ( j * sa2 );
			ABv[ ia ] *= cj * cj; // real part: cj^2 * DBLE(AB)
			ABv[ ia + 1 ] = 0.0; // imag part zeroed (Hermitian diagonal is real)

			// Off-diagonal entries: i from j+1 to min(N-1, j+kd)
			for ( i = j + 1; i <= min( N - 1, j + kd ); i++ ) {
				ia = oAB + ( ( i - j ) * sa1 ) + ( j * sa2 );
				sf = cj * S[ offsetS + ( i * strideS ) ];
				zr = ABv[ ia ];
				zi = ABv[ ia + 1 ];
				ABv[ ia ] = mixed.rmulRe( sf, zr, zi );
				ABv[ ia + 1 ] = mixed.rmulIm( sf, zr, zi );
			}
		}
	}

	equed[ 0 ] = 'yes';
	return AB;
}

/**
* Returns the maximum of two integers.
*
* @private
* @param {integer} a - first value
* @param {integer} b - second value
* @returns {integer} maximum value
*/
function max( a, b ) {
	if ( a > b ) {
		return a;
	}
	return b;
}

/**
* Returns the minimum of two integers.
*
* @private
* @param {integer} a - first value
* @param {integer} b - second value
* @returns {integer} minimum value
*/
function min( a, b ) {
	if ( a < b ) {
		return a;
	}
	return b;
}


// EXPORTS //

export default zlaqhb;
