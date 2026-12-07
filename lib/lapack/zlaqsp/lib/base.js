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
* Equilibrates a complex symmetric matrix A in packed storage using the scaling factors in the vector S.
*
* This sets `A(i,j) = S(i) * A(i,j) * S(j)` when the matrix is poorly scaled.
*
* Returns the equilibration type:
*
* -   `'none'` - no equilibration was needed
* -   `'yes'` - equilibration was done
*
* @private
* @param {MatrixTriangle} uplo - `'upper'` or `'lower'`
* @param {NonNegativeInteger} N - order of the matrix A
* @param {Complex128Array} AP - input/output packed symmetric matrix, length N*(N+1)/2
* @param {integer} strideAP - stride length for `AP` (complex elements)
* @param {NonNegativeInteger} offsetAP - starting index for `AP` (complex elements)
* @param {Float64Array} S - scaling factors, length N
* @param {integer} strideS - stride for S
* @param {NonNegativeInteger} offsetS - index offset for S
* @param {number} scond - ratio of smallest to largest scaling factor
* @param {number} amax - absolute value of largest matrix element
* @param {Array<string>} equed - specifies whether or not equilibration was done. `'none'`: No equilibration. `'yes'`: Equilibration was done, i.e., A has been replaced by diag(S) * A * diag(S).
* @returns {Complex128Array} `AP`
*/
function zlaqsp( uplo, N, AP, strideAP, offsetAP, S, strideS, offsetS, scond, amax, equed ) {
	let cj, sc, zr, zi, jc, ia, i, j;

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

	// Reinterpret Complex128Array as Float64Array for element access:
	const Av = reinterpret( AP, 0 );
	const sAP = strideAP * 2;
	const oAP = offsetAP * 2;

	// Equilibrate the matrix:
	if ( uplo === 'upper' ) {
		// Upper triangle of A is stored in packed format.
		// Column j contains rows 1..j, starting at position jc.
		jc = 0;
		for ( j = 0; j < N; j++ ) {
			cj = S[ offsetS + ( j * strideS ) ];
			for ( i = 0; i <= j; i++ ) {
				sc = cj * S[ offsetS + ( i * strideS ) ];
				ia = oAP + ( ( jc + i ) * sAP );
				zr = Av[ ia ];
				zi = Av[ ia + 1 ];
				Av[ ia ] = mixed.rmulRe( sc, zr, zi );
				Av[ ia + 1 ] = mixed.rmulIm( sc, zr, zi );
			}
			jc += j + 1;
		}
	} else {
		// Lower triangle of A is stored in packed format.
		// Column j contains rows j..N-1, starting at position jc.
		jc = 0;
		for ( j = 0; j < N; j++ ) {
			cj = S[ offsetS + ( j * strideS ) ];
			for ( i = j; i < N; i++ ) {
				sc = cj * S[ offsetS + ( i * strideS ) ];
				ia = oAP + ( ( jc + i - j ) * sAP );
				zr = Av[ ia ];
				zi = Av[ ia + 1 ];
				Av[ ia ] = mixed.rmulRe( sc, zr, zi );
				Av[ ia + 1 ] = mixed.rmulIm( sc, zr, zi );
			}
			jc += N - j;
		}
	}

	equed[ 0 ] = 'yes';
	return AP;
}


// EXPORTS //

export default zlaqsp;
