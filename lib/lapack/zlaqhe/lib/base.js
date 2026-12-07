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
* Equilibrates a Hermitian matrix A using the scaling factors in the vector S.
*
* This sets A(i,j) = S(i) _ A(i,j) _ S(j) for the stored triangle. The
* diagonal is forced real: A(j,j) = S(j)^2 * real(A(j,j)).
*
* Returns the equilibration type:
* - 'none' - no equilibration was needed
* - 'yes' - equilibration was done
*
* @private
* @param {MatrixTriangle} uplo - 'upper' if upper triangle stored, 'lower' if lower
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Complex128Array} A - input/output N-by-N Hermitian matrix
* @param {integer} strideA1 - stride of the first dimension of A (in complex elements)
* @param {integer} strideA2 - stride of the second dimension of A (in complex elements)
* @param {NonNegativeInteger} offsetA - index offset for A (in complex elements)
* @param {Float64Array} s - scaling factors, length N
* @param {integer} strideS - stride for s
* @param {NonNegativeInteger} offsetS - index offset for s
* @param {number} scond - ratio of smallest to largest scaling factor
* @param {number} amax - absolute value of largest matrix element
* @param {Array<string>} equed - specifies whether or not equilibration was done. `'none'`: No equilibration. `'yes'`: Equilibration was done, i.e., A has been replaced by diag(S) * A * diag(S).
* @returns {Complex128Array} `A`
*/
function zlaqhe( uplo, N, A, strideA1, strideA2, offsetA, s, strideS, offsetS, scond, amax, equed ) {
	let cj, si, sf, zr, zi, da, re, im, i, j;

	// Quick return if possible
	if ( N <= 0 ) {
		equed[ 0 ] = 'none';
		return A;
	}

	// Check whether equilibration is needed
	if ( scond >= THRESH && amax >= SMALL && amax <= LARGE ) {
		equed[ 0 ] = 'none';
		return A;
	}

	// Get Float64 view
	const Av = reinterpret( A, 0 );
	const sa1 = strideA1 * 2;
	const sa2 = strideA2 * 2;
	const oA = offsetA * 2;

	// Equilibrate the matrix
	if ( uplo === 'upper' ) {
		// Upper triangle
		for ( j = 0; j < N; j++ ) {
			cj = s[ offsetS + ( j * strideS ) ];
			da = oA + ( j * sa2 );

			// Off-diagonal: rows 0..j-1
			for ( i = 0; i < j; i++ ) {
				si = s[ offsetS + ( i * strideS ) ];
				re = da + ( i * sa1 );
				im = re + 1;

				// A(i,j) = cj * s(i) * A(i,j)
				sf = cj * si;
				zr = Av[ re ];
				zi = Av[ im ];
				Av[ re ] = mixed.rmulRe( sf, zr, zi );
				Av[ im ] = mixed.rmulIm( sf, zr, zi );
			}
			// Diagonal: A(j,j) = cj^2 * real(A(j,j)), forced real
			re = da + ( j * sa1 );
			Av[ re ] = cj * cj * Av[ re ];
			Av[ re + 1 ] = 0.0;
		}
	} else {
		// Lower triangle
		for ( j = 0; j < N; j++ ) {
			cj = s[ offsetS + ( j * strideS ) ];
			da = oA + ( j * sa2 );

			// Diagonal: A(j,j) = cj^2 * real(A(j,j)), forced real
			re = da + ( j * sa1 );
			Av[ re ] = cj * cj * Av[ re ];
			Av[ re + 1 ] = 0.0;

			// Off-diagonal: rows j+1..N-1
			for ( i = j + 1; i < N; i++ ) {
				si = s[ offsetS + ( i * strideS ) ];
				re = da + ( i * sa1 );
				im = re + 1;

				// A(i,j) = cj * s(i) * A(i,j)
				sf = cj * si;
				zr = Av[ re ];
				zi = Av[ im ];
				Av[ re ] = mixed.rmulRe( sf, zr, zi );
				Av[ im ] = mixed.rmulIm( sf, zr, zi );
			}
		}
	}

	equed[ 0 ] = 'yes';
	return A;
}


// EXPORTS //

export default zlaqhe;
