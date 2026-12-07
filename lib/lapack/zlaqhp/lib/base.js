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
* Equilibrates a Hermitian matrix A in packed storage using the scaling factors in the vector S.
*
* This sets `A(i,j) = S(i) * A(i,j) * S(j)` when the matrix is poorly scaled.
* Diagonal elements are forced real: `A(j,j) = S(j)^2 * real(A(j,j))`.
*
* Returns the equilibration type:
*
* -   `'none'` - no equilibration was needed
* -   `'yes'` - equilibration was done
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Complex128Array} AP - input/output packed Hermitian matrix, length N*(N+1)/2
* @param {integer} strideAP - stride length for `AP` (in complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for `AP` (in complex elements)
* @param {Float64Array} S - scaling factors, length N
* @param {integer} strideS - stride for S
* @param {NonNegativeInteger} offsetS - index offset for S
* @param {number} scond - ratio of smallest to largest scaling factor
* @param {number} amax - absolute value of largest matrix element
* @param {Array<string>} equed - specifies whether or not equilibration was done. `'none'`: No equilibration. `'yes'`: Equilibration was done, i.e., A has been replaced by diag(S) * A * diag(S).
* @returns {Complex128Array} `AP`
*/
function zlaqhp( uplo, N, AP, strideAP, offsetAP, S, strideS, offsetS, scond, amax, equed ) {
	let cj, si, sf, zr, zi, jc, re, im, i, j;

	// Quick return if possible:
	if ( N <= 0 ) {
		equed[ 0 ] = 'none';
		return AP;
	}

	// Check whether equilibration is needed:
	if ( scond >= THRESH && amax >= SMALL && amax <= LARGE ) {
		equed[ 0 ] = 'none';
		return AP;
	}

	// Get Float64 view of the Complex128Array:
	const Av = reinterpret( AP, 0 );
	const sAP = strideAP * 2;
	const oA = offsetAP * 2;

	// Equilibrate the matrix:
	if ( uplo === 'upper' ) {
		// Upper triangle of A is stored in packed format.
		// Column j contains rows 0..j, starting at position jc.
		jc = 0;
		for ( j = 0; j < N; j++ ) {
			cj = S[ offsetS + ( j * strideS ) ];

			// Off-diagonal elements: rows 0..j-1
			for ( i = 0; i < j; i++ ) {
				si = S[ offsetS + ( i * strideS ) ];
				re = oA + ( ( jc + i ) * sAP );
				im = re + 1;
				sf = cj * si;
				zr = Av[ re ];
				zi = Av[ im ];
				Av[ re ] = mixed.rmulRe( sf, zr, zi );
				Av[ im ] = mixed.rmulIm( sf, zr, zi );
			}

			// Diagonal element: A(j,j) = cj^2 * real(A(j,j)), forced real
			re = oA + ( ( jc + j ) * sAP );
			Av[ re ] *= cj * cj;
			Av[ re + 1 ] = 0.0;

			jc += j + 1;
		}
	} else {
		// Lower triangle of A is stored in packed format.
		// Column j contains rows j..N-1, starting at position jc.
		jc = 0;
		for ( j = 0; j < N; j++ ) {
			cj = S[ offsetS + ( j * strideS ) ];

			// Diagonal element: A(j,j) = cj^2 * real(A(j,j)), forced real
			re = oA + ( jc * sAP );
			Av[ re ] *= cj * cj;
			Av[ re + 1 ] = 0.0;

			// Off-diagonal elements: rows j+1..N-1
			for ( i = j + 1; i < N; i++ ) {
				si = S[ offsetS + ( i * strideS ) ];
				re = oA + ( ( jc + i - j ) * sAP );
				im = re + 1;
				sf = cj * si;
				zr = Av[ re ];
				zi = Av[ im ];
				Av[ re ] = mixed.rmulRe( sf, zr, zi );
				Av[ im ] = mixed.rmulIm( sf, zr, zi );
			}

			jc += N - j;
		}
	}

	equed[ 0 ] = 'yes';
	return AP;
}


// EXPORTS //

export default zlaqhp;
